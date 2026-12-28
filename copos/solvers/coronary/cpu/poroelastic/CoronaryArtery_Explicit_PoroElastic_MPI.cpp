/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Explicit_PoroElastic_MPI.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        staggered coupling, on several processes.
 *
 * The blood (P1/P1) moves in the lumen and the wall (P1) is a layered Yeoh solid. The
 * artery and the reduced ventricle of Rodin/Heart/PoroelasticSphere form a closed loop
 * with the values of the step before:
 *   ventricle -> artery : the arterial pressure enters the lumen, the pressure of the
 *                         tissue is the reference of the outlets, and the displacement
 *                         of the wall of the ventricle moves the patch in contact;
 *   artery -> ventricle : the flow through the inlet leaves the aorta, and the flow
 *                         q_v of the outlets feeds the tissue.
 * Outlet i has a resistance R_a, taken in the new step, and a compartment:
 *   p_out = p_c + R_a chi_a Q,   C dp_tm/dt = Q - q_v,   p_tm = p_c - p_tissue,
 *   q_v = max(p_tm, 0) / (R_v chi_v).
 * -coronary_scenario {healthy, aortic_stenosis, hyperviscosity, lvh} changes the blood
 * and the ventricle; see Copos/Ventricle/PoroelasticLV.h.
 *
 * The step of the fluid is OseenStep with orthogonal subscales: BDF1, transport and
 * viscosity of the step before, and the exact change of volume of the moving mesh. The
 * wall follows Newmark. A Robin condition on each side couples them (Burman, Durst,
 * Fernandez, Guzman and Ruz 2025):
 *   wall  : P n_s + alpha v = alpha u_f + T,
 *   fluid : J sigma n_f + alpha u_f = alpha v - T,
 *   T <- T + alpha (u_f - v),
 * with v = (d^{n+1} - d^n) / dt the velocity of the interface, T the traction per
 * reference area and J = dS / dS_0. When the iterations converge, u_f = v and
 * P n_s = -J sigma n_f for any alpha. IQN-ILS accelerates them. With -coronary_coupling
 * theta the fluid takes the traction that the wall has just had, see
 * Copos/Coupling/ExplicitCoupling.h.
 *
 * The meshes of the fluid and of the wall are divided on their own, and their nodes on
 * the interface coincide. Each linear problem has a prefix for its options:
 *   coronary_fluid_   blood                      GMRES(200), ASM(1) with ILU(1)
 *   coronary_solid_   Newton of the wall         LU of MUMPS
 *   coronary_ale_     motion of the fluid mesh   CG with GAMG
 *   coronary_aux_     two harmonic fields        CG with GAMG
 *   coronary_mass_    gradient of the velocity   CG with Jacobi
 *
 *   mpirun -n 50 CoronaryArtery_Explicit_PoroElastic_MPI -coronary_scenario healthy
 */

#include <array>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <string>

#include <boost/mpi.hpp>

#include <Rodin/Alert.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryOutput.h"
#include "Copos/Coronary/ArteryWall.h"
#include "Copos/Coronary/ClosedLoop.h"
#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/NewmarkOptions.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/RobinInterface.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/InterfaceQuasiNewton.h"
#include "Copos/Coupling/Options.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/Progress.h"

using namespace Rodin;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;

namespace
{
  /// @brief Parameters of the program.
  struct Config : PoroelasticArtery
  {
    /// Steps between two outputs of the fields. The table has all the steps.
    std::size_t outputEvery = 10;

    /// Exchange between the wall and the blood. The tolerance is the relative residual
    /// of the data of the interface that ends the iterations of a step.
    Copos::Coupling::Parameters coupling{.tolerance = 1.0e-4};

    /// Acceleration of these iterations.
    Copos::Coupling::QuasiNewtonParameters quasiNewton;
  };

  /// @brief Sets the linear solvers that the options do not change.
  void setDefaultSolvers()
  {
    // The blood is a saddle point that is not symmetric.
    const std::string blood = "-coronary_fluid_";
    Copos::Run::setDefaultOption(blood + "ksp_type", "gmres");
    Copos::Run::setDefaultOption(blood + "ksp_gmres_restart", "200");
    Copos::Run::setDefaultOption(blood + "ksp_rtol", "1e-8");
    Copos::Run::setDefaultOption(blood + "ksp_max_it", "2000");
    Copos::Run::setDefaultOption(blood + "pc_type", "asm");
    Copos::Run::setDefaultOption(blood + "pc_asm_overlap", "1");
    Copos::Run::setDefaultOption(blood + "sub_pc_type", "ilu");
    Copos::Run::setDefaultOption(blood + "sub_pc_factor_levels", "1");

    Copos::Run::setMultigridSolver("coronary_ale_");
    Copos::Run::setMultigridSolver("coronary_aux_");

    // The wall is nearly incompressible, with stiff penalties.
    Copos::Run::setDirectSolver("coronary_solid_");
  }

  /**
   * @brief Reads the options of the command line.
   * @return Parameters of the program.
   */
  Config readConfig()
  {
    Config cfg;
    readOptions(cfg);
    Copos::Run::readOption("-coronary_output_every", cfg.outputEvery, 1);
    Copos::Coupling::readOptions(cfg.coupling, "coronary_");
    Copos::Coupling::readOptions(cfg.quasiNewton, "coronary_");
    readNewmarkOptions(cfg.newmark, "coronary_",
      Copos::Coupling::getSmallestNewmarkGamma(cfg.coupling.scheme));
    return cfg;
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    setDefaultSolvers();
    Config cfg = readConfig();
    const boost::mpi::environment environment(argc, argv);
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Context::MPI context(environment, world);
    const bool isRoot = Copos::Run::isRoot();

    const auto scenario = prepareScenario(cfg, "results_poroelastic_");
    ClosedLoop loop(cfg, scenario);
    DistributedMesh fluidMesh =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, 3, prepareMesh<BoundaryFluid>);
    DistributedMesh solidMesh =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, 3, prepareMesh<BoundarySolid>);

    // Spaces and weak forms. The interface adds a Robin condition to each side.
    ArteryBlood blood(cfg, fluidMesh, loop.getOpenFaces(), "coronary_ale_");
    ArteryWall wall(cfg, solidMesh, "coronary_solid_", "coronary_aux_");
    const Copos::Coupling::ExplicitCoupling coupling(
      cfg.coupling, cfg.getWallImpedance());
    RobinInterface<DistributedMesh, InterfaceScatter> interface(
      cfg, coupling.getCoefficient(), blood, wall);
    if (isRoot)
      Alert::Info() << "Coupling " << Copos::Coupling::getName(cfg.coupling.scheme)
                    << " with coefficient " << coupling.getCoefficient() << " Pa s/m"
                    << Alert::Raise;
    Solver::KSP flowSolver(blood.flow);
    flowSolver.setPrefix("coronary_fluid_");
    wall.prepare();
    loop.setOutlets(blood.getOutletAreas());

    const std::string stem = cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic";
    ArteryOutput output(stem, blood, wall, &interface.traction);
    std::ofstream csv = openTable(
      stem + ".csv", ",e_interface,slip_rms,q_interface_slip,coupling_rel,coupling_its");

    if (cfg.load.prestressSteps > 0)
    {
      wall.prestress(loop.getStartPressure());
      interface.start(loop.getStartPressure());
    }

    // One sweep takes the data x = (T, g) of the interface to H(x): the wall under g, the
    // mesh, the blood under T, and the new T and g. IQN-ILS looks for x = H(x).
    using InterfaceData = std::array<decltype(interface.datum), 2>;
    Copos::Coupling::InterfaceQuasiNewton<InterfaceData> quasiNewton(cfg.quasiNewton);

    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      loop.advance(step, blood.getOutletAreas());
      wall.start(step, loop.getHeartMotion());
      quasiNewton.start();
      if (isRoot)
      {
        Copos::Run::warnUnreadOptions();
        Alert::Info() << Copos::Run::progress(step, cfg.nsteps) << "Explicit step "
                      << step << " / " << cfg.nsteps << Alert::Raise;
        loop.print();
      }

      Real residual = 0.0;
      std::size_t sweep = 0;
      bool isDone = false;
      while (!isDone)
      {
        ++sweep;
        const InterfaceData data{interface.traction, interface.datum};
        wall.solve();
        interface.moveMesh();
        // With theta the blood takes the traction that the wall has just had. It comes
        // from g and not from T and u, which do not correspond to each other after an
        // update of IQN-ILS.
        if (coupling.updatesBeforeFluid())
          interface.takeWallTraction();
        blood.assemble().setFieldSplits();
        Copos::Run::solve(flowSolver);
        interface.updateTraction();

        residual = quasiNewton.add(data, {interface.traction, interface.datum});
        if (isRoot)
          Alert::Info() << "  sweep " << sweep << "  |H(x) - x| / |H(x)| = " << residual
                        << Alert::Raise;
        isDone = residual <= cfg.coupling.tolerance || sweep == cfg.coupling.iterations;
        if (!isDone)
        {
          const InterfaceData next = quasiNewton.getNext();
          interface.traction = next[0];
          interface.datum = next[1];
          interface.sendDatum();
        }
      }

      const ArteryFlows flows = blood.getFlows();
      const InterfaceSlip slip = blood.getSlip();
      const Real power = interface.getPower();
      blood.print(flows, slip);
      loop.finish(flows);
      blood.commit();
      wall.commit();

      if (step % cfg.outputEvery == 0 || step == cfg.nsteps)
        output.write(loop.getTime());
      if (isRoot)
      {
        loop.write(csv, flows);
        csv << ',' << power << ',' << slip.rms << ',' << slip.flow << ',' << residual
            << ',' << sweep << '\n';
        csv.flush();
      }
    }
    return EXIT_SUCCESS;
  });
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Monolithic_PoroElastic_MPI.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        monolithic coupling, on several processes.
 *
 * The model, the meshes, the options and the output are those of
 * CoronaryArtery_Explicit_PoroElastic_MPI.cpp, whose header gives the equations. Here
 * the fluid and the wall solve the same step together. The displacement d of the wall
 * satisfies (Fernandez and Moubachir, INRIA RR-5085)
 *   R(d) = d - S(F(d)) = 0,
 * where F solves the Oseen problem with the velocity (d - d^n) / dt on the wall and
 * gives its reaction, and S solves the wall under this load. Newton iterates with
 *   J z = z - dS dF z,
 * applied in GMRES without a matrix. The fluid is linear in the step, and dS uses the
 * factors of the last Newton iteration of the wall.
 *
 * The mesh of the fluid is fixed during these iterations, so J has no shape
 * derivatives. It starts at a prediction, -coronary_geometry_predictor, and then takes
 * the displacement of the solution, until |d - d_mesh| / |d - d^n| is below
 * -coronary_geometry_rtol or after -coronary_geometry_iterations passes. With one pass
 * the geometry is explicit.
 *
 * Each linear problem has a prefix for its options:
 *   coronary_newton_  iterations between fluid and wall   GMRES(100)
 *   coronary_fluid_   blood                               LU of MUMPS
 *   coronary_solid_   Newton of the wall                  LU of MUMPS
 *   coronary_ale_     motion of the fluid mesh            CG with GAMG
 *   coronary_aux_     two harmonic fields                 CG with GAMG
 *   coronary_mass_    gradient and load of the wall       CG with Jacobi
 *
 *   mpirun -n 50 CoronaryArtery_Monolithic_PoroElastic_MPI -coronary_scenario healthy
 */

#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include <boost/mpi.hpp>

#include <petscvec.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryOutput.h"
#include "Copos/Coronary/ArteryWall.h"
#include "Copos/Coronary/ClosedLoop.h"
#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Flow/MassSolver.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/MatrixFreeSolver.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/Progress.h"
#include "DirichletBlood.h"

using namespace Rodin;
using namespace Rodin::Variational;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;

namespace
{
  /// Relative residual of the traction that has the load of the fluid. It is far below
  /// the tolerance of the Newton iterations.
  constexpr Real LoadTolerance = 1.0e-10;

  /// @brief Parameters of the program.
  struct Config : PoroelasticArtery
  {
    /// Steps between two outputs of the fields. The table has all the steps.
    std::size_t outputEvery = 10;

    /// Newton between the fluid and the wall: iterations, and tolerances of
    /// |R| / |d - d^n| and of |R| (m).
    std::size_t newtonMaxIterations = 15;
    Real newtonRelTolerance = 1.0e-5;
    Real newtonAbsTolerance = 1.0e-12;

    /// First position of the mesh of the fluid: 0 for d^n, 1 for d^n + dt v^n and 2 for
    /// the predictor of Newmark.
    std::size_t geometryPredictor = 1;

    /// Passes that put the mesh at the last solution, one for an explicit geometry, and
    /// tolerance of |d - d_mesh| / |d - d^n|.
    std::size_t geometryIterations = 3;
    Real geometryRelTolerance = 1.0e-3;
  };

  /// @brief Sets the linear solvers that the options do not change.
  void setDefaultSolvers()
  {
    // The blood solves 10 to 20 systems with the same matrix, so its factors pay off.
    // An iterative alternative is -coronary_fluid_ksp_type gmres
    // -coronary_fluid_pc_type asm -coronary_fluid_sub_pc_type ilu
    // -coronary_fluid_ksp_rtol 1e-10.
    Copos::Run::setDirectSolver("coronary_fluid_");
    Copos::Run::setMultigridSolver("coronary_ale_");
    Copos::Run::setMultigridSolver("coronary_aux_");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_type", "gmres");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_gmres_restart", "100");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_rtol", "1e-4");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_max_it", "100");
    Copos::Run::setDefaultOption("-coronary_newton_pc_type", "none");
    // The wall is nearly incompressible, with stiff penalties.
    Copos::Run::setDirectSolver("coronary_solid_");
  }

  /**
   * @brief Reads the options of the command line.
   * @return Parameters of the program.
   */
  Config readConfig()
  {
    using Copos::Run::readOption;
    Config cfg;
    readOptions(cfg);
    readOption("-coronary_output_every", cfg.outputEvery, 1);
    readOption("-coronary_newton_max_iterations", cfg.newtonMaxIterations);
    readOption("-coronary_newton_rtol", cfg.newtonRelTolerance, 0.0);
    readOption("-coronary_newton_atol", cfg.newtonAbsTolerance, 0.0);
    readOption("-coronary_geometry_predictor", cfg.geometryPredictor, 0, 2);
    readOption("-coronary_geometry_iterations", cfg.geometryIterations, 1);
    readOption("-coronary_geometry_rtol", cfg.geometryRelTolerance, 0.0);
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

    const auto scenario = prepareScenario(cfg, "results_monolithic_");
    ClosedLoop loop(cfg, scenario);
    DistributedMesh fluidMesh =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, 3, prepareMesh<BoundaryFluid>);
    DistributedMesh solidMesh =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, 3, prepareMesh<BoundarySolid>);

    ArteryBlood blood(cfg, fluidMesh, loop.getOpenFaces(), "coronary_ale_");
    ArteryWall wall(cfg, solidMesh, "coronary_solid_", "coronary_aux_");
    const InterfaceScatter interface(wall.displacement,
      {BoundarySolid::FSI, BoundarySolid::FSIRing}, blood.wallDisplacement,
      {BoundaryFluid::FSI, BoundaryFluid::FSIRing});
    loop.setOutlets(blood.getOutletAreas());

    // Terms of the interface. The one of the blood balances the flux of the convection,
    // which is cubic, and the wall takes the traction of the blood.
    auto convection = BoundaryIntegral(0.5 * cfg.fluidDensity *
      Dot(blood.getTransport(), BoundaryNormal(fluidMesh)) * Dot(blood.u, blood.v));
    convection.over(BoundaryFluid::FSI).setOrder(3);
    blood.flow -= convection;
    auto traction = wall.displacement;
    wall.equilibrium -= BoundaryIntegral(traction, wall.w).over(BoundarySolid::FSI);
    wall.prepare();

    // Traction with the load that the blood gives. The system is singular away from the
    // interface and consistent there.
    PETSc::Variational::TrialFunction t(wall.displacement.getFiniteElementSpace());
    PETSc::Variational::TestFunction s(wall.displacement.getFiniteElementSpace());
    Problem loadToTraction(t, s);
    loadToTraction = BoundaryIntegral(t, s).over(BoundarySolid::FSI);
    loadToTraction.assemble();
    Solver::KSP tractionSolver(loadToTraction);
    Copos::Flow::configureMassSolver(tractionSolver, "coronary_mass_");
    tractionSolver.setTolerances(
      LoadTolerance, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);

    const std::string stem = cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic";
    ArteryOutput output(stem, blood, wall);
    std::ofstream csv = openTable(
      stem + ".csv", ",slip_rms,q_interface_slip,coupling_rel,coupling_its,gmres_its");

    if (cfg.load.prestressSteps > 0)
    {
      wall.prestress(loop.getStartPressure());
      interface.copyToFluid(wall.displacement, blood.wallDisplacement);
      blood.motion.start();
    }

    // R(d) = d - S(F(d)): F is the blood and S the wall under its load. The product with
    // the tangent, J z = z - dS dF z, uses the factors of the last S.
    DirichletBlood load(cfg, blood, wall, interface);
    auto d = wall.displacement;
    auto residual = d, update = d, loadChange = d, response = d;
    Copos::Run::MatrixFreeSolver tangentSolver(
      d.getData(), "coronary_newton_", [&](::Vec z, ::Vec y) {
        load.applyTangent(z, loadChange.getData());
        wall.solveTangent(loadChange.getData(), response.getData());
        Copos::Run::checkPETSc(VecWAXPY(y, -1.0, response.getData(), z));
      });
    const auto applyWall = [&](const auto& displacement) {
      update = displacement;
      update -= wall.oldDisplacement;
      load.apply(update.getData(), loadToTraction.getLinearSystem().getVector());
      Copos::Run::solve(tractionSolver);
      traction.setData(t.getSolution().getData());
      wall.solve();
    };
    // Norm of a - S relative to the increment of the step, S - d^n.
    auto difference = d;
    const auto getChange = [&](const auto& a) {
      difference = a;
      difference -= wall.displacement;
      const Real change = difference.norm();
      difference = wall.displacement;
      difference -= wall.oldDisplacement;
      const Real increment = difference.norm();
      return increment > 0.0 ? change / increment : change;
    };

    auto meshDisplacement = d;
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      loop.advance(step, blood.getOutletAreas());
      wall.start(step, loop.getHeartMotion());
      if (isRoot)
      {
        Copos::Run::warnUnreadOptions();
        Alert::Info() << Copos::Run::progress(step, cfg.nsteps) << "Monolithic step "
                      << step << " / " << cfg.nsteps << Alert::Raise;
        loop.print();
      }

      // The prediction moves the mesh of the blood only.
      d = wall.newmark.getDisplacementPredictor();
      meshDisplacement = cfg.geometryPredictor == 2 ? d : wall.oldDisplacement;
      if (cfg.geometryPredictor == 1)
        meshDisplacement.axpy(cfg.dt, wall.newmark.getVelocity());

      Real relativeResidual = 0.0, meshChange = 0.0;
      std::size_t newtonIterations = 0, linearIterations = 0;
      for (std::size_t pass = 1; pass <= cfg.geometryIterations; ++pass)
      {
        interface.copyToFluid(meshDisplacement, blood.wallDisplacement);
        blood.motion.move(cfg.dt);
        load.assemble();

        for (std::size_t k = 0;; ++k)
        {
          applyWall(d);
          residual = d;
          residual -= wall.displacement;
          relativeResidual = getChange(d);
          if (isRoot)
            Alert::Info() << "  Newton " << k
                          << "  |R| / |d - d^n| = " << relativeResidual << Alert::Raise;
          if (residual.norm() <= cfg.newtonAbsTolerance ||
            relativeResidual <= cfg.newtonRelTolerance)
            break;
          if (k == cfg.newtonMaxIterations)
          {
            std::ostringstream message;
            message << "The coupling did not converge in step " << step
                    << ": |R| / |d - d^n| = " << relativeResidual << " after " << k
                    << " iterations.";
            throw std::runtime_error(message.str());
          }
          // An update that is not exact only slows Newton down.
          residual *= -1.0;
          linearIterations += tangentSolver.solve(residual.getData(), update.getData());
          d.axpy(1.0, update);
          ++newtonIterations;
        }

        meshChange = getChange(meshDisplacement);
        if (isRoot)
          Alert::Info() << "  pass " << pass
                        << "  |d - d_mesh| / |d - d^n| = " << meshChange << Alert::Raise;
        if (meshChange <= cfg.geometryRelTolerance)
          break;
        meshDisplacement = wall.displacement;
      }
      load.store();

      // The slip only comes from the mesh, which follows the wall up to a tolerance.
      const ArteryFlows flows = blood.getFlows();
      const InterfaceSlip slip = blood.getSlip();
      blood.print(flows, slip);
      loop.finish(flows);
      blood.commit();
      wall.commit();

      if (step % cfg.outputEvery == 0 || step == cfg.nsteps)
        output.write(loop.getTime());
      if (isRoot)
      {
        loop.write(csv, flows);
        csv << ',' << slip.rms << ',' << slip.flow << ',' << relativeResidual << ','
            << newtonIterations << ',' << linearIterations << '\n';
        csv.flush();
      }
    }
    return EXIT_SUCCESS;
  });
}

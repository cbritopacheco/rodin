/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Explicit_PoroElastic.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        staggered coupling, on one process.
 *
 * The model is the one of CoronaryArtery_Explicit_PoroElastic_MPI.cpp, whose header
 * gives the equations. The differences are:
 *   - each linear system but the masses is solved with MUMPS;
 *   - the coupling iterations are plain, without IQN-ILS, and end when the displacement
 *     of the wall changes less than -coronary_coupling_tolerance. The last column of
 *     the CSV, coupling_change, is this relative change;
 *   - the fields are written in each step.
 */

#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <string>

#include <Rodin/Alert.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryOutput.h"
#include "Copos/Coronary/ArteryWall.h"
#include "Copos/Coronary/ClosedLoop.h"
#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/NewmarkOptions.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/RobinInterface.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/Options.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/ReusedSolve.h"

using namespace Rodin;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;

namespace
{
  /// @brief Parameters of the program.
  struct Config : PoroelasticArtery
  {
    Copos::Coupling::Parameters coupling;
  };

  /**
   * @brief Reads the options of the command line.
   * @return Parameters of the program.
   */
  Config readConfig()
  {
    Config cfg;
    readOptions(cfg);
    Copos::Coupling::readOptions(cfg.coupling, "coronary_");
    readNewmarkOptions(cfg.newmark, "coronary_",
      Copos::Coupling::getSmallestNewmarkGamma(cfg.coupling.scheme));
    return cfg;
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system but the masses. Its factors stay for the
    // next systems of the blood.
    Copos::Run::setDirectSolver();
    Copos::Run::setFactorizedSolver("coronary_fluid_");
    Copos::Run::requireOneProcess();
    Config cfg = readConfig();

    const auto scenario = prepareScenario(cfg, "results_poroelastic_");
    ClosedLoop loop(cfg, scenario);
    LocalMesh fluidMesh = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    prepareMesh<BoundaryFluid>(fluidMesh);
    LocalMesh solidMesh = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    prepareMesh<BoundarySolid>(solidMesh);

    // Spaces and weak forms. The interface adds a Robin condition to each side.
    ArteryBlood blood(cfg, fluidMesh, loop.getOpenFaces(), "");
    ArteryWall wall(cfg, solidMesh, "", "");
    const Copos::Coupling::ExplicitCoupling coupling(
      cfg.coupling, cfg.getWallImpedance());
    RobinInterface<LocalMesh, InterfacePairs> interface(
      cfg, coupling.getCoefficient(), blood, wall);
    Alert::Info() << "Coupling " << Copos::Coupling::getName(cfg.coupling.scheme)
                  << " with coefficient " << coupling.getCoefficient() << " Pa s/m"
                  << Alert::Raise;
    Solver::KSP flowSolver(blood.flow);
    flowSolver.setPrefix("coronary_fluid_");
    Copos::Run::ReusedFactors reusedFactors(flowSolver);
    wall.prepare();
    loop.setOutlets(blood.getOutletAreas());

    const std::string stem = cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic";
    ArteryOutput output(stem, blood, wall, &interface.traction);
    std::ofstream csv =
      openTable(stem + ".csv", ",e_interface,slip_rms,q_interface_slip,coupling_change");

    if (cfg.load.prestressSteps > 0)
    {
      wall.prestress(loop.getStartPressure());
      interface.start(loop.getStartPressure());
    }

    auto lastDisplacement = wall.displacement;
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      loop.advance(step, blood.getOutletAreas());
      wall.start(step, loop.getHeartMotion());
      lastDisplacement = wall.newmark.getDisplacementPredictor();
      Copos::Run::warnUnreadOptions();
      Alert::Info() << Copos::Run::progress(step, cfg.nsteps) << "Explicit step " << step
                    << " / " << cfg.nsteps << Alert::Raise;
      loop.print();

      const auto solveWall = [&] {
        wall.solve();
        lastDisplacement -= wall.displacement;
        const Real change = lastDisplacement.norm();
        const Real size = wall.displacement.norm();
        lastDisplacement = wall.displacement;
        return size > 0.0 ? change / size : change;
      };
      const auto moveMesh = [&] { interface.moveMesh(); };
      const auto updateTraction = [&] { interface.updateTraction(); };
      const auto solveBlood = [&] {
        blood.assemble().setFieldSplits();
        if (!reusedFactors.solve())
          Copos::Run::checkConverged(flowSolver.getHandle());
      };
      const auto [sweeps, change] =
        coupling.advance(solveWall, moveMesh, updateTraction, solveBlood);
      Alert::Info() << "  " << sweeps << " sweep(s), relative change of the wall "
                    << change << Alert::Raise;

      const ArteryFlows flows = blood.getFlows();
      const InterfaceSlip slip = blood.getSlip();
      const Real power = interface.getPower();
      blood.print(flows, slip);
      loop.finish(flows);
      blood.commit();
      wall.commit();

      output.write(loop.getTime());
      loop.write(csv, flows);
      csv << ',' << power << ',' << slip.rms << ',' << slip.flow << ',' << change << '\n';
      csv.flush();
    }
    return EXIT_SUCCESS;
  });
}

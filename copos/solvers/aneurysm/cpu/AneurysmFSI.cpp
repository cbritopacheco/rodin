/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AneurysmFSI.cpp
 * @brief Artery with an aneurysm on the CPU: blood and shell wall coupled with Robin
 *        conditions, the ventricle at the inlet and a windkessel at each outlet.
 *
 * The wall has one layer of wedges with displacement and pressure
 * (Copos/Aneurysm/ShellWall.h): neo-Hookean in the parent artery and Mooney-Rivlin
 * with the term C11 in the sac, `H` the stiffer one or `S`. Nothing holds it but the
 * axial motion of its ends. The mesh is the lumen observed under the reference
 * pressure: the unloaded shape is recovered once per sac, written in the folder of the
 * results and read by the runs of the other laws of the blood.
 *
 * The blood has degree one with orthogonal subscales on the mesh that follows the wall
 * (Blood.h): Newtonian (`N`), Carreau-Yasuda (`CY`) or viscoelastic (`VE`,
 * BloodElasticity.h). The inlet has the arterial pressure of the reduced ventricle and
 * each outlet a windkessel of three elements. Each step solves the wall and the blood a
 * few times with the Robin-Robin coupling of Copos/Coupling/ExplicitCoupling.h.
 *
 * Labels of the mesh: 1 inlet, 2 and 3 outlets, 4 wall of the artery, 5 wall of the
 * sac. Linear solvers: `aneurysm_fluid_` and `aneurysm_ale_`. It runs with one
 * process, because the wall is solved in it.
 *
 *   AneurysmFSI -aneurysm_mesh bif_h060.mesh -aneurysm_sac H -aneurysm_rheology CY
 */
#include <Rodin/Alert.h>

#include "Copos/Run/Program.h"
#include "Run.h"

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    using namespace Copos::Aneurysm;
    Copos::Run::requireOneProcess();
    Case data;
    data.readOptions();
    BloodOptions options;
    options.readOptions();
    const RunResult result = run(data, options);
    Rodin::Alert::Info() << "Seconds in the wall " << result.wallSeconds
                         << ", in the mesh " << result.meshSeconds << ", in the blood "
                         << result.bloodSeconds
                         << ", in the shear of the wall and the rheology "
                         << result.shearSeconds << Rodin::Alert::Raise;
    if (data.rheology == Rheology::Viscoelastic)
    {
      Rodin::Alert::Info() << "Conformation: largest trace " << result.largestTrace
                           << ", smallest eigenvalue " << result.smallestEigenvalue
                           << Rodin::Alert::Raise;
    }
    return EXIT_SUCCESS;
  });
}

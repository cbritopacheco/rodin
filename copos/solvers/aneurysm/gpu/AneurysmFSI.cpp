/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AneurysmFSI.cpp
 * @brief Artery with an aneurysm with the blood on the device (Kokkos): blood and shell
 *        wall coupled with Robin conditions, the ventricle at the inlet and a
 *        windkessel at each outlet.
 *
 * The case, its options, the wall, its preload and the history are those of the CPU
 * program (include/Copos/Aneurysm). The blood has degree one with algebraic subgrid
 * scales on the mesh that follows the wall, assembled and solved on the device
 * (AneurysmDevice.h): Newtonian (`N`), Carreau-Yasuda (`CY`) or Owens' viscoelastic
 * blood (`VE`). The wall is solved on the host.
 *
 * Labels of the mesh: 1 inlet, 2 and 3 outlets, 4 wall of the artery, 5 wall of the
 * sac. The linear solver of the blood takes the options of PETSc without prefix
 * (`-ksp_rtol`, `-ksp_type`). It runs with one process.
 *
 *   KokkosAneurysmFSI -aneurysm_mesh bif_h060.mesh -aneurysm_sac H -aneurysm_rheology CY
 */
#include <Rodin/Alert.h>

#include "Copos/Run/Program.h"
#include "Simulation.h"

int main(int argc, char** argv)
{
  const Kokkos::ScopeGuard kokkos(argc, argv);
  return Copos::Run::program(argc, argv, [&] {
    using namespace Copos::Aneurysm;
    Copos::Run::requireOneProcess();
    Case data;
    data.readOptions();
    Device::BloodOptions options;
    options.readOptions();
    Device::Simulation simulation(data, options);
    simulation.run();
    Rodin::Alert::Info() << "Seconds in the wall " << simulation.getSeconds(0)
                         << ", in the mesh " << simulation.getSeconds(1)
                         << ", in the blood " << simulation.getSeconds(2)
                         << ", in the copies between the host and the device "
                         << simulation.getSeconds(3) << "; "
                         << simulation.getLinearIterations()
                         << " iterations of the linear solver" << Rodin::Alert::Raise;
    if (data.rheology == Rheology::Viscoelastic)
    {
      Rodin::Alert::Info() << "Conformation: largest trace "
                           << simulation.getStress().largestTrace
                           << ", largest Weissenberg number "
                           << simulation.getStress().largestWeissenberg
                           << Rodin::Alert::Raise;
    }
    return EXIT_SUCCESS;
  });
}

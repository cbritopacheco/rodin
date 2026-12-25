/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery.cpp
 * @brief Driver of the coupled 0D left ventricle / 3D coronary flow example.
 *
 * Configures and runs CoupledLV0DCoronary3D. The mesh, the output basename
 * and every physical default are taken from CoupledLV0DCoronary3D::Config and
 * may be overridden through the PETSc option database:
 *
 * - `-coronary_flow_mode <newton|oseen>`
 *   3D linearization. `oseen` (default) assembles one lagged linear
 *   Oseen/Picard system per time step and solves it with PETSc KSP; `newton`
 *   assembles the full Jacobian of the convective term and of the
 *   Carreau-Yasuda viscosity and solves it with PETSc SNES.
 * - `-coronary_dt <seconds>`
 *   Nominal physical time step.
 * - `-coronary_nsteps <count>`
 *   Number of accepted coupled time steps.
 * - `-coronary_time_adaptivity_reduction_factor <value>` in (0, 1)
 *   Factor applied to the 3D time step after a failed KSP/SNES solve.
 * - `-coronary_time_adaptivity_max_levels <count>`
 *   Maximum number of reductions attempted for one accepted step.
 * - `-coronary_outlet_backflow_stabilization <value>`
 *   Multiplies the outlet damping term <0.5 rho max(-(u_old.n), 0) u, v>.
 *   0 disables it.
 * - `-coronary_inlet_backflow_stabilization <value>`
 *   Multiplies the inlet damping term <0.5 rho max(-(u_old.n), 0) u, v>. It
 *   arms on entering flow, so at the pressure inlet it acts on the intended
 *   inflow as a quadratic entrance resistance 0.5 rho |u_old.n|; 0 disables it.
 * - `-coronary_operating_pra <Pa>`
 *   Right atrial pressure seen by the running outlets, with the calibration
 *   left at the healthy baseline (venous-hypertension scenarios).
 * - `-coronary_alpha_im <value>` in [0, 1]
 *   Intramyocardial transmission fraction, p_im = alpha p_LV.
 * - `-coronary_compliance_total <m^3/Pa>`
 *   Total microvascular compliance, split across outlets by the Murray weight.
 * - `-coronary_constant_outlet <bool>`
 *   Freezes the reduced outlet closure at its high-shear plateau, giving a
 *   constant outlet resistance while the 3D field stays non-Newtonian.
 * - `-coronary_output_prefix <dir>`
 *   Writes <dir>/CoronaryArtery.{xdmf,csv}.
 *
 * Unless overridden on the command line, the executable installs the PETSc
 * defaults `-ksp_type preonly`, `-pc_type lu`,
 * `-pc_factor_mat_solver_type mumps`, `-mat_mumps_icntl_20 0` and
 * `-mat_mumps_icntl_21 0`.
 *
 * The time step adapts: when the PETSc KSP/SNES solve of the 3D flow fails, the
 * whole step (3D, ventricle, outlets and clock) is repeated with half of `dt`,
 * down to 8 reductions, and `dt` grows back to its nominal value once steps are
 * accepted again. Failures of the 0D Newton are not retried.
 *
 * The mesh is `LCA_volumen_v22_smooth.mesh` (left coronary tree, left main
 * ostium plus four distal outlets, coordinates in millimetres). The simulation
 * defaults inherited from `CoupledLV0DCoronary3D::Config` include
 * `dt = 1e-3 s`, `nsteps = 2550`, `rho = 1060 kg/m^3`, `eps = 1e-12`,
 * `meshScale = 1e-3`, inlet/outlet backflow stabilization `1`, wall attribute
 * `2`, inlet attribute `40`, outlet attributes `36, 37, 38, 39`, and a
 * lumped inlet resistance `R_in = 2.578e7 Pa s/m^3` assembled as the normal
 * impedance `Z = R_in A_in`.
 * Each outlet is a Starling resistor in an intramyocardial bed with a single
 * state, the microvascular transmural pressure `p_tm = p_c - p_im`; its three
 * lumped constants `(R_a, R_v, C)` are produced by the calibration from
 * `lcaTargetFlow`, `venularPressureFraction` and `coronaryComplianceTotal`.
 * The arteriolar resistance is assembled implicitly on the outlet boundary,
 * so the 3D-0D coupling is unconditionally stable in `dt`. See the `RCR`
 * documentation in `CoronaryArtery/CoupledLV0DCoronary3D.h`.
 * The default Carreau-Yasuda blood model is
 * `(mu0, muInf, lambda, n, yasuda, gammaReg) =
 * (0.346, 0.0053, 17.41, 0.22, 0.69, 1e-3)`.
 * The non-Newtonian outlet update evaluates the WRMS closure through the
 * universal apparent-viscosity table `mu_ap(tau_w) = tau_w^4 / (4 I(tau_w))`,
 * built once (`Copos/Coronary/TubeViscosity.h`); the outlet Newton tolerances
 * are stored in `Config::outletFlowLaw`. The rheological operating
 * point of each limb is set by `arteriolarShearRate` and `venularShearRate`,
 * and the modulation is normalized by `newtonianCalibrationViscosity`, never
 * by the running rheology, so a change of blood properties moves the flow.
 * The 0D LV model defaults, initial conditions, activation waveform, and
 * atrial pressure waveform are stored in `Config::lv`, `Config::activation`,
 * and `Config::atrialPressure`.
 *
 *   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
 *   mpirun -n 8 ./copos/bin/CoronaryArtery \
 *     -snes_atol 1e-8 -snes_rtol 1e-8 -snes_stol 1e-10 \
 *     -mat_mumps_icntl_7 7 \
 *     -ksp_converged_reason -snes_monitor -snes_converged_reason -ksp_monitor
 */
#include <algorithm>
#include <cctype>
#include <limits>
#include <stdexcept>
#include <string>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>
#include <petscsys.h>

#include <Rodin/MPI.h>

#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "CoupledLV0DCoronary3D.h"

int main(int argc, char** argv)
{
  using Rodin::Examples::Heart::CoupledLV0DCoronary3D;
  using Copos::Run::readOption;

  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::setDirectSolver();

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);

    // Lower bound of the options that must be positive.
    constexpr Rodin::Real Positive = std::numeric_limits<Rodin::Real>::min();

    CoupledLV0DCoronary3D::Config cfg;
    cfg.meshPath =
      "../resources/examples/Heart/CoronaryArtery/LCA_volumen_v22_smooth.mesh";

    std::string mode = "oseen";
    readOption("-coronary_flow_mode", mode);
    std::ranges::transform(mode, mode.begin(),
      [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (mode == "newton")
      cfg.flowMode = CoupledLV0DCoronary3D::FlowMode::Newton;
    else if (mode == "oseen")
      cfg.flowMode = CoupledLV0DCoronary3D::FlowMode::Oseen;
    else
      throw std::runtime_error("Invalid -coronary_flow_mode. Expected newton or oseen.");

    readOption(
      "-coronary_outlet_backflow_stabilization", cfg.outletBackflowStabilization);
    readOption("-coronary_inlet_backflow_stabilization", cfg.inletBackflowStabilization);
    readOption("-coronary_dt", cfg.dt, Positive);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_time_adaptivity_reduction_factor",
      cfg.timeAdaptivityReductionFactor, Positive,
      1.0 - std::numeric_limits<Rodin::Real>::epsilon());
    readOption("-coronary_time_adaptivity_max_levels", cfg.timeAdaptivityMaxLevels, 0);

    // Venous hypertension: pressure where the outlets drain. The calibration keeps the
    // healthy value, so the vessels stay the same.
    readOption("-coronary_operating_pra", cfg.operatingRightAtrialPressure, Positive);

    // Pressure overload or subendocardial territory: transmission fraction
    // p_im = alpha p_LV. Baseline 0.7, subendocardium up to ~0.9.
    readOption("-coronary_alpha_im", cfg.intramyocardialFraction, 0.0, 1.0);

    // Total microvascular compliance (m^3/Pa). Moves the retrograde spike
    // and hardly the mean flow; identified range 1e-10 to 3e-9.
    readOption("-coronary_compliance_total", cfg.coronaryComplianceTotal, Positive);

    // Constant-resistance outlet closure (the mu_inf comparison run): the
    // reduced outlets lose their shear dependence while the 3D field is left
    // untouched, so the pair of runs isolates the closure.
    readOption("-coronary_constant_outlet", cfg.constantOutletResistance);

    // Per-scenario output directory: <prefix>/CoronaryArtery.{xdmf,csv}.
    std::string prefix = "results";
    readOption("-coronary_output_prefix", prefix);
    cfg.xdmfBasename = prefix + "/CoronaryArtery";
    cfg.csvPath = prefix + "/CoronaryArtery.csv";

    CoupledLV0DCoronary3D simulation(context, cfg);
    return simulation.initialize().run();
  });
}

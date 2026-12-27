/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery.cpp
 * @brief Blood in the left coronary tree with a fixed wall, coupled to a ventricle of
 *        ordinary differential equations.
 *
 * CoupledLV0DCoronary3D has the equations and every default value. Options:
 *   -coronary_mesh <file>                mesh, with the labels of Config
 *   -coronary_output_prefix <folder>     folder of CoronaryArtery.{xdmf,h5,csv}
 *   -coronary_flow_mode <oseen|newton>   oseen solves one linear system in each step,
 *                                        newton solves the nonlinear equations
 *   -coronary_dt, -coronary_nsteps       step (s) and number of steps
 *   -coronary_time_adaptivity_reduction_factor, -coronary_time_adaptivity_max_levels
 *                                        a step whose flow does not converge is
 *                                        repeated with the step times this factor, at
 *                                        most this number of times
 *   -coronary_inlet_backflow_stabilization, -coronary_outlet_backflow_stabilization
 *                                        factor of the damping (rho/2) max(-u.n, 0) u
 *                                        of the blood that enters. At the inlet it acts
 *                                        on the normal flow as a resistance
 *   -coronary_operating_pra              pressure of the right atrium (Pa); the
 *                                        calibration of the outlets does not change
 *   -coronary_alpha_im                   part of the pressure of the ventricle that the
 *                                        tissue transmits to the vessels
 *   -coronary_compliance_total           compliance of all the small vessels (m^3/Pa)
 *   -coronary_constant_outlet            small vessels with a constant viscosity; the
 *                                        tree keeps its law
 *
 * The flow is solved with the factors of MUMPS, which serve several steps. The fields
 * for the output use CG with Jacobi and the prefixes coronary_visc_proj_,
 * coronary_gradrec_proj_ and coronary_wss_proj_.
 *
 *   mpirun -n 8 CoronaryArtery -coronary_flow_mode newton -snes_monitor
 */
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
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
  using Copos::Run::readTimeSteps;

  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::setFactorizedSolver();

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);

    // Lower bound of the options that must be positive.
    constexpr Rodin::Real Positive = std::numeric_limits<Rodin::Real>::min();

    CoupledLV0DCoronary3D::Config cfg;
    cfg.meshPath =
      "../resources/examples/Heart/CoronaryArtery/LCA_volumen_v22_smooth.mesh";

    readOption("-coronary_mesh", cfg.meshPath);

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
    readTimeSteps("-coronary_dt", "-coronary_nsteps", cfg.dt, cfg.nsteps);
    readOption("-coronary_time_adaptivity_reduction_factor",
      cfg.timeAdaptivityReductionFactor, Positive,
      1.0 - std::numeric_limits<Rodin::Real>::epsilon());
    readOption("-coronary_time_adaptivity_max_levels", cfg.timeAdaptivityMaxLevels, 0);

    // Venous hypertension: pressure where the outlets drain. The calibration keeps the
    // healthy value, so the vessels stay the same.
    readOption("-coronary_operating_pra", cfg.operatingRightAtrialPressure, Positive);

    // Part of the pressure of the ventricle that the tissue transmits, p_im = alpha p_LV.
    readOption("-coronary_alpha_im", cfg.intramyocardialFraction, 0.0, 1.0);

    // Total microvascular compliance (m^3/Pa). Moves the retrograde spike
    // and hardly the mean flow; identified range 1e-10 to 3e-9.
    readOption("-coronary_compliance_total", cfg.coronaryComplianceTotal, Positive);

    // With a constant viscosity in the small vessels alone, two runs show their effect.
    readOption("-coronary_constant_outlet", cfg.constantOutletResistance);

    std::string prefix = "results";
    readOption("-coronary_output_prefix", prefix);
    cfg.xdmfBasename = prefix + "/CoronaryArtery";
    cfg.csvPath = prefix + "/CoronaryArtery.csv";
    if (world.rank() == 0)
      std::filesystem::create_directories(prefix);
    world.barrier();

    CoupledLV0DCoronary3D(context, cfg).initialize().run();
    return EXIT_SUCCESS;
  });
}

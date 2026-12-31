/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_rest.cpp
 * @brief Rest: with the inlet held at the reference pressure and the beds of both
 *        outlets at that pressure, the blood, the wall and the windkessels of the
 *        device program stay where the preload left them.
 *
 * The run is the one of the program with `-aneurysm_ramp 1e30` and both
 * `-aneurysm_outletK_venous` at the reference pressure. The wall of the preload
 * balances the reference pressure, the blood starts at that pressure and the traction
 * of the start is the one whose work is that of the pressure, so every residual of the
 * first step is zero but for the tolerances of the preload and of the solvers.
 *
 * Control: the blood and its traction started at zero pressure, with the wall still
 * preloaded. The wall then falls inwards and the same measures must show it.
 */
#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;

namespace
{
  /// Steps of each run.
  constexpr std::size_t Steps = 20;

  /// @brief What a run leaves to compare.
  struct Rest
  {
    Real speed = 0; ///< Largest velocity of the blood over the run (m/s).
    Real slip = 0; ///< Largest slip on the wall over the run (m/s).
    Real pressure = 0; ///< Largest distance of the pressure to the reference (Pa).
    Real motion = 0; ///< Largest change of the displacement of the wall (m).
    Real flow = 0; ///< Largest flow through an opening (m^3/s).
    Real outlet = 0; ///< Largest distance of an outlet pressure to the reference (Pa).
    Real residual = 0; ///< Largest residual of the system of the blood over its size.
  };

  /**
   * @brief Runs the case at rest.
   * @param[in] data Data of the run.
   * @param[in] start Pressure of the blood at the start, negative for the reference.
   * @return Measures of the run.
   */
  Rest run(const Case& data, Real start)
  {
    RunControls controls;
    controls.isQuiet = true;
    controls.startPressure = start;
    Simulation simulation(data, BloodOptions(), controls);
    Rest rest;
    const Real first = simulation.getCoupling().getWall().getLargestDisplacement();
    for (std::size_t step = 0; step < Steps; ++step)
    {
      const StepRecord& record = simulation.advance();
      rest.speed = Copos::Check::larger(rest.speed, simulation.getSums().largestSpeed);
      rest.slip = Copos::Check::larger(rest.slip, record.slip);
      rest.pressure = Copos::Check::larger(rest.pressure,
        Test::getLargestDistance(
          simulation.getState().pressure, Test::ReferencePressure));
      rest.motion = Copos::Check::larger(rest.motion,
        std::abs(simulation.getCoupling().getWall().getLargestDisplacement() - first));
      rest.residual =
        Copos::Check::larger(rest.residual, simulation.getSystem().getResidualNorm());
      rest.flow = Copos::Check::larger(rest.flow, std::abs(record.inletFlow));
      for (int k = 0; k < 2; ++k)
      {
        rest.flow = Copos::Check::larger(rest.flow, std::abs(record.outletFlow[k]));
        rest.outlet = Copos::Check::larger(
          rest.outlet, std::abs(record.outletPressure[k] - Test::ReferencePressure));
      }
    }
    return rest;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv, "Rest of the artery with an aneurysm",
    [](const std::string& mesh, const std::string& results) {
      Case data = Test::makeCase(mesh, results);
      // The options of the brief: the inlet never leaves the reference pressure and the
      // beds of the outlets are at it.
      data.ramp = 1.0e30;
      data.outlets[0].venous = Test::ReferencePressure;
      data.outlets[1].venous = Test::ReferencePressure;
      data.steps = Steps;

      // Velocities that the blood of a beat has are of 0.1 to 1 m/s and its flows of
      // 1e-6 m^3/s; the pressure is 12000 Pa and the wall moves 1e-5 m in a beat.
      static constexpr Real SmallSpeed = 1e-8;
      static constexpr Real SmallPressure = 1e-4;
      static constexpr Real SmallMotion = 1e-10;
      static constexpr Real SmallFlow = 1e-14;
      const Rest rest = run(data, -1.0);
      check(rest.speed < SmallSpeed, "largest velocity of the blood at rest (m/s)",
        rest.speed, SmallSpeed);
      // The linear solver stops at once when the state of rest already solves the
      // system to its tolerance, so the velocity above can be exactly zero. The
      // residual is then that of the state of rest; it is bounded by the tolerance and
      // says no more than that. test_translation.cpp solves from another guess.
      static constexpr Real SmallResidual = 1e-10;
      check(rest.residual < SmallResidual, "residual of the system at rest (relative)",
        rest.residual, SmallResidual);
      check(
        rest.slip < SmallSpeed, "largest slip on the wall (m/s)", rest.slip, SmallSpeed);
      check(rest.pressure < SmallPressure, "pressure stays at the reference (Pa)",
        rest.pressure, SmallPressure);
      check(rest.motion < SmallMotion, "the wall keeps its displacement (m)", rest.motion,
        SmallMotion);
      check(rest.flow < SmallFlow, "no flow through the openings (m^3/s)", rest.flow,
        SmallFlow);
      check(rest.outlet < SmallPressure, "the windkessels stay at the reference (Pa)",
        rest.outlet, SmallPressure);

      // Control: the same run with the blood started at zero pressure.
      const Rest control = run(data, 0.0);
      check(control.speed > SmallSpeed, "control, blood from zero pressure: it moves",
        control.speed, SmallSpeed);
      check(control.pressure > SmallPressure,
        "control: the pressure leaves the reference", control.pressure, SmallPressure);
      check(control.motion > SmallMotion, "control: the wall moves", control.motion,
        SmallMotion);
      check(control.flow > SmallFlow, "control: blood crosses the openings", control.flow,
        SmallFlow);
    });
}

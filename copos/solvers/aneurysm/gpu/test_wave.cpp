/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_wave.cpp
 * @brief Pressure wave in the elastic tube: its speed against Moens and Korteweg.
 *
 * The inlet of the tube rises 1000 Pa over the reference pressure in half a
 * millisecond and the outlet has the impedance of the wave, so nothing comes back
 * while the front crosses. The speed is the distance of two slices of the tube over
 * the time between the instants at which their mean pressure has risen one half.
 *
 * The formula of Moens and Korteweg, @f$ c^2 = E e / (\rho D) @f$, is for a thin wall
 * and a flat profile, and the run has neither. A wave that travels one way gives two
 * numbers, its speed @f$ c @f$ and its impedance @f$ Z = \Delta p / Q @f$ at the
 * inlet, and they are the compliance and the inertance of the tube per length,
 * @f$ C = 1 / (Z c) @f$ and @f$ L = Z / c @f$, with @f$ c = 1 / \sqrt{L C} @f$. Each
 * one is compared with what it should be:
 *
 *  - Compliance: that of the wall. The wall is thick (@f$ e / R = 0.3 @f$) and
 *    incompressible. The static inflation of the same wall, whose ends cannot move
 *    along the axis, gives its distensibility without axial strain, and with it the
 *    speed of Bramwell and Hill, @f$ c^2 = A / (\rho \, dA/dp) @f$. A wave is shorter
 *    than the tube and the wall between its ends is free to slide, which for a thick
 *    incompressible tube of radii @f$ a @f$ and @f$ b @f$ multiplies the
 *    distensibility by @f$ 1 + a^2 / (3 b^2) @f$ (Lame's solution with no axial
 *    force). The compliance of the wave must lie between both.
 *  - Inertance: @f$ \rho / A @f$ for a flat profile. The blood sticks to the wall and
 *    the Stokes layer of a wave this fast (some 0.05 mm) is far below the cells
 *    (0.8 mm, five across the diameter), so the discrete flow is slower to start than
 *    a flat one. It is a discretisation error: the check bounds it and prints it.
 *
 * The speed itself is then compared with that of the wall free along the axis, from
 * below, with a tolerance that is the error of the inertance.
 *
 * Control: a wall ten times stiffer. Its wave must be out of the band of the nominal
 * wall, faster by the root of ten, and its compliance ten times smaller.
 */
#include <numbers>

#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;

namespace
{
  /// Rise of the pressure of the inlet (Pa): small, so that the wall answers linearly.
  constexpr Real Rise = 1000.0;

  /// Time of that rise (s).
  constexpr Real RiseTime = 5.0e-4;

  /// Time step (s): a fortieth of the rise.
  constexpr Real TimeStep = 2.0e-5;

  /// Radius of the tube of the mesh (m).
  constexpr Real Radius = 2.0e-3;

  /// Axial coordinates of the two slices (m), of a tube of 50 mm.
  constexpr Real Stations[2] = {15.0e-3, 35.0e-3};

  /// Half of the width of a slice (m).
  constexpr Real HalfSlice = 1.0e-3;

  /// @brief What a run of the wave leaves.
  struct Wave
  {
    Real speed = 0; ///< Speed between the two slices (m/s).
    Real arrival[2] = {-1, -1}; ///< Times of arrival at the slices (s).
    Real area = 0; ///< Area of the section of the mesh (m^2).
    Real impedance = 0; ///< Rise of the pressure of the inlet over its flow (Pa s/m^3).
    Real distensibility = 0; ///< Static dA/dp of the wall held along the axis (m^2/Pa).
    Real slip = 0; ///< Largest slip on the wall (m/s).
    Real moensKorteweg = 0; ///< Speed of the thin-wall formula (m/s).
    Real tethered = 0; ///< Speed of Bramwell and Hill of the wall held along the axis.
    Real released = 0; ///< The same for the wall free along the axis (m/s).
  };

  /**
   * @brief Mean of a field over the vertices of a slice of the tube near its axis.
   * @param[in] field Values at the vertices. @param[in] x Coordinates, by components.
   * @param[in] station Centre of the slice (m). @param[in] half Half of its width (m).
   * @param[in] radius Largest distance to the axis (m).
   * @return Mean; a slice without vertices stops the check.
   */
  Real getSliceMean(
    const Real* field, const std::vector<Real>& x, Real station, Real half, Real radius)
  {
    const std::size_t N = x.size() / 3;
    Real sum = 0;
    int count = 0;
    for (std::size_t i = 0; i < N; ++i)
    {
      if (std::abs(x[i + 2 * N] - station) < half && std::hypot(x[i], x[i + N]) < radius)
      {
        sum += field[i];
        ++count;
      }
    }
    if (count == 0)
      throw std::runtime_error("A slice of the tube has no vertices.");
    return sum / count;
  }

  /**
   * @brief Sends the wave along the tube and times it.
   * @param[in] data Data of the run, with its wall. @param[in] steps Most steps.
   * @return Speeds and what explains them.
   */
  Wave run(Case data, std::size_t steps)
  {
    Wave wave;
    data.dt = TimeStep;
    data.steps = steps;
    const Real young = 3 * data.wall.artery.getShearModulus();
    wave.moensKorteweg =
      std::sqrt(young * data.wall.arteryThickness / (data.density * 2 * Radius));
    // The outlet takes the wave: its resistance is the impedance of the tube, and its
    // bed is far and large.
    const Real section = std::numbers::pi * Radius * Radius;
    data.outlets[0].proximal = data.density * wave.moensKorteweg / section;
    data.outlets[0].distal = 1.0e3 * data.outlets[0].proximal;
    data.outlets[0].compliance = 1.0e-6;
    data.outlets[0].venous = Test::ReferencePressure;
    RunControls controls;
    controls.isQuiet = true;
    controls.inletPressure = [](Real t) {
      const Real s = std::min(t / RiseTime, 1.0);
      return Test::ReferencePressure + Rise * s * s * (3 - 2 * s);
    };
    Simulation simulation(data, BloodOptions(), controls);

    // Distensibility of the same wall, from its static inflation.
    {
      const Lumen& lumen = simulation.getLumen();
      ShellWall wall(lumen.surface, data.wall);
      prepareWall(data, lumen, Test::ReferencePressure, wall);
      const auto getRadius = [&] {
        Real sum = 0;
        int count = 0;
        for (int v = 0; v < wall.getVertexCount(); ++v)
        {
          const Vector3 x = wall.getPosition(v);
          if (std::abs(x(2) - 0.5 * (Stations[0] + Stations[1])) <
            0.5 * (Stations[1] - Stations[0]))
          {
            sum += std::hypot(x(0), x(1));
            ++count;
          }
        }
        return sum / count;
      };
      const Real before = getRadius();
      if (!wall.solveStatic(Test::ReferencePressure + Rise).isConverged)
        throw std::runtime_error("The static inflation of the wall did not converge.");
      const Real after = getRadius();
      // A / (dA/dp) = r / (2 dr/dp).
      wave.tethered = std::sqrt(before * Rise / (2 * data.density * (after - before)));
      wave.distensibility = 2 * (after - before) / (before * Rise);
      const Real outer = Radius + data.wall.arteryThickness;
      wave.released =
        wave.tethered / std::sqrt(1 + Radius * Radius / (3 * outer * outer));
    }

    const std::size_t N = static_cast<std::size_t>(simulation.getMesh().nodes);
    const std::vector<Real>& x = simulation.getMesh().coordinates;
    Real last[2] = {0, 0};
    for (std::size_t step = 1; step <= steps && wave.arrival[1] < 0; ++step)
    {
      const StepRecord& record = simulation.advance();
      wave.slip = Copos::Check::larger(wave.slip, record.slip);
      const auto p = fetchToHost(simulation.getState().pressure);
      for (int k = 0; k < 2; ++k)
      {
        const Real rise = getSliceMean(p.data(), x, Stations[k], HalfSlice, 2 * Radius) -
          Test::ReferencePressure;
        if (wave.arrival[k] < 0 && rise >= 0.5 * Rise)
        {
          wave.arrival[k] =
            record.time - TimeStep * (rise - 0.5 * Rise) / (rise - last[k]);
        }
        last[k] = rise;
      }
      if (wave.arrival[0] >= 0 && wave.impedance == 0)
      {
        // At the inlet, when the front is at the first slice and no echo has come back:
        // the rise of the pressure over the flow.
        wave.impedance =
          (record.inletPressure - Test::ReferencePressure) / record.inletFlow;
        wave.area = simulation.getSums().openings[0].area;
        wave.distensibility *= wave.area;
      }
    }
    if (wave.arrival[1] < 0)
      throw std::runtime_error("The wave did not reach the second slice.");
    wave.speed = (Stations[1] - Stations[0]) / (wave.arrival[1] - wave.arrival[0]);
    return wave;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv, "Pressure wave in the elastic tube",
    [](const std::string& mesh, const std::string& results) {
      const Case data = Test::makeCase(mesh, results, 1);
      static constexpr std::size_t Steps = 170;
      const Wave wave = run(data, Steps);
      const Real outer = Radius + data.wall.arteryThickness;
      const Real released = 1 + Radius * Radius / (3 * outer * outer);
      const Real compliance = 1 / (wave.impedance * wave.speed);
      const Real inertance = wave.impedance / wave.speed / (data.density / wave.area);
      std::printf("  Moens-Korteweg, thin wall and flat profile     %8.3f m/s\n",
        wave.moensKorteweg);
      std::printf(
        "  wall held along the axis (static inflation)    %8.3f m/s\n", wave.tethered);
      std::printf(
        "  wall free along the axis (Lame)                %8.3f m/s\n", wave.released);
      std::printf(
        "  measured, time of flight                       %8.3f m/s\n", wave.speed);
      std::printf("  measured over Moens-Korteweg                   %8.3f\n",
        wave.speed / wave.moensKorteweg);
      std::printf(
        "  compliance of the wave                         %8.3e m^2/Pa\n", compliance);
      std::printf("  of the wall, held and free along the axis      %8.3e to %.3e\n",
        wave.distensibility, released * wave.distensibility);
      std::printf(
        "  largest slip on the wall                       %8.2e m/s\n", wave.slip);

      // The compliance: between the two states of the wall. The tolerance is for the
      // inertia of the wall, which the static inflation does not have.
      static constexpr Real Tolerance = 0.05;
      const Real low = (1 - Tolerance) * wave.distensibility;
      const Real high = (1 + Tolerance) * released * wave.distensibility;
      check(compliance > low, "compliance above the wall held along the axis (m^2/Pa)",
        compliance, low);
      check(compliance < high, "compliance below the wall free along the axis (m^2/Pa)",
        compliance, high);
      // The inertance: above that of a flat profile, by the error of five cells across
      // the diameter. With a mesh of 0.5 mm it is 1.20 (README.md).
      static constexpr Real LargestInertance = 1.4;
      check(inertance > 1 && inertance < LargestInertance,
        "inertance over that of a flat profile", inertance, LargestInertance);
      // The speed: below that of the wall free along the axis by half that error.
      const Real ratio = wave.speed / wave.released;
      const Real slowest = 1 / std::sqrt(LargestInertance);
      check(ratio > slowest && ratio < 1 + Tolerance,
        "speed over that of the wall free along the axis", ratio, 1);

      // Control: ten times the stiffness of the wall, in its own folder, because the
      // state of its preload is another.
      Case stiff = Test::makeCase(mesh, results + "/stiff", 1);
      static constexpr Real Stiffer = 10.0;
      stiff.wall.artery.c10 *= Stiffer;
      stiff.wall.artery.bulk *= Stiffer;
      const Wave control = run(stiff, Steps);
      std::printf("  control: Moens-Korteweg %.3f m/s, measured %.3f m/s\n",
        control.moensKorteweg, control.speed);
      const Real fastest = (1 + Tolerance) * wave.released;
      check(control.speed > fastest, "control, stiffer wall: out of the band (m/s)",
        control.speed, fastest);
      const Real faster = control.speed / wave.speed / std::sqrt(Stiffer) - 1;
      check(std::abs(faster) < Tolerance, "control: faster by the root of ten (relative)",
        faster, Tolerance);
      const Real stiffer = 1 / (control.impedance * control.speed);
      check(stiffer < low, "control: its compliance is out of the band (m^2/Pa)", stiffer,
        low);
      const Real softer = compliance / stiffer / Stiffer - 1;
      static constexpr Real ComplianceTolerance = 0.1;
      check(std::abs(softer) < ComplianceTolerance,
        "control: and ten times smaller (relative)", softer, ComplianceTolerance);
    });
}

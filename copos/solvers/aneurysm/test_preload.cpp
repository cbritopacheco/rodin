/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_preload.cpp
 * @brief Checks of the unloaded shape, of its file, of the windkessel and of the
 *        traction of the start of the coupling.
 */
#include <cstdio>
#include <filesystem>

#include "../atrium/gpu/Check.h"
#include "Copos/Aneurysm/Preload.h"
#include "Copos/Aneurysm/WallCoupling.h"
#include "Copos/Aneurysm/Windkessel.h"
#include "TestShapes.h"

using namespace Copos::Aneurysm;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  constexpr Real Pressure = 12000.0; ///< Ninety millimetres of mercury (Pa).

  /// @brief Compliance pressure of a windkessel under a sinusoidal flow, exact.
  double getExactPressure(const WindkesselParameters& w, double start, double mean,
    double amplitude, double omega, double t)
  {
    // C p' + p / Rd = mean + amplitude sin(omega t), with p_v = 0.
    const double tau = w.distal * w.compliance;
    const double gain = amplitude * w.distal / (1 + omega * omega * tau * tau);
    const double steady = mean * w.distal;
    const double forced =
      gain * (std::sin(omega * t) - omega * tau * std::cos(omega * t));
    const double forcedStart = -gain * omega * tau;
    return steady + forced + (start - steady - forcedStart) * std::exp(-t / tau);
  }
}

int main()
{
  std::printf("Preload\n");

  // P1: a sphere. Its unloaded radius is the one that the exact inflation takes to the
  // observed radius, and loading it again gives the observed lumen back.
  for (const char* name : {"S", "H"})
  {
    ShellParameters parameters;
    parameters.sac = makeSac(name);
    parameters.sac.bulk *= 1000.0;
    const Real observed = 3.5e-3;
    ShellWall wall(Test::makeHemisphere(observed, 3, Region::Sac), parameters);
    PreloadOptions options;
    options.pressure = Pressure;
    options.diameter = 2 * observed;
    const PreloadReport report = recoverUnloaded(wall, options);
    Real rest = 0;
    for (int v = 0; v < wall.getVertexCount(); ++v)
      rest += wall.getReference()[v].norm() / wall.getVertexCount();
    // Exact unloaded radius by bisection of the exact inflation.
    Real low = 0.5 * observed;
    Real high = observed;
    static constexpr int Bisections = 60;
    for (int k = 0; k < Bisections; ++k)
    {
      const Real middle = 0.5 * (low + high);
      const Real inflated = Test::getInflatedRadius(
        parameters.sac, middle, middle + parameters.sacThickness, Pressure, true);
      (inflated < observed ? low : high) = middle;
    }
    const Real error = (rest - low) / (observed - low);
    std::printf(" sac %s: unloaded radius %.5g mm, exact %.5g mm, %d corrections\n", name,
      1e3 * rest, 1e3 * low, report.iterations);
    check(report.isAccepted(), "P1 the unloaded sphere gives the lumen back",
      report.rootMeanSquare);
    check(report.rootMeanSquare < 1e-4, "P1 distance to the observed lumen over D",
      report.rootMeanSquare);
    check(std::abs(error) < 0.02, "P1 unloaded radius against the exact one", error);
  }

  // P2: a tube with a sac region, its file, and the control of the two goals.
  {
    ShellParameters parameters;
    parameters.sac = makeFlexibleSac();
    const LumenSurface surface = Test::makeTube(2.0e-3, 12.0e-3, 16, 16, 0.5);
    ShellWall wall(surface, parameters);
    PreloadOptions options;
    options.pressure = Pressure;
    const PreloadReport report = recoverUnloaded(wall, options);
    check(report.isAccepted(), "P2 tube of two regions: goals of the protocol met",
      report.rootMeanSquare);
    check(std::abs(report.sacVolumeError) < 1e-4, "P2 volume of the sac, relative error",
      report.sacVolumeError);

    const std::string path =
      (std::filesystem::temp_directory_path() / "copos_test_preload.bin").string();
    writePreload(path, wall, surface.points);
    // Another run numbers the vertices of the lumen in another order.
    LumenSurface turned = surface;
    const int count = static_cast<int>(surface.points.size());
    std::vector<int> moved(count);
    for (int v = 0; v < count; ++v)
      moved[v] = (v * 7 + 3) % count;
    for (int v = 0; v < count; ++v)
    {
      turned.points[moved[v]] = surface.points[v];
      turned.opening[moved[v]] = surface.opening[v];
    }
    for (auto& triangle : turned.triangles)
    {
      for (int& v : triangle)
        v = moved[v];
    }
    ShellWall other(turned, parameters);
    const Real pressure = readPreload(path, other);
    Real difference = 0;
    for (int v = 0; v < count; ++v)
    {
      difference =
        larger(difference, (other.getPosition(moved[v]) - wall.getPosition(v)).norm());
      difference = larger(difference,
        (other.getPosition(moved[v] + count) - wall.getPosition(v + count)).norm());
    }
    check(pressure == Pressure && difference < 1e-15,
      "P2 the state read by a run with another order (m)", difference);
    // The state read is an equilibrium: one more solve does not move it.
    const SolveReport still = other.solveStatic(pressure);
    check(still.isConverged && still.change < 1e-9, "P2 the state read is at rest (m)",
      still.change);

    // Controls: a wall with another sac refuses the state, and a wall that is not
    // unloaded misses the goals.
    ShellParameters stiff = parameters;
    stiff.sac = makeStiffSac();
    ShellWall wrong(surface, stiff);
    bool isRefused = false;
    try
    {
      readPreload(path, wrong);
    }
    catch (const std::runtime_error&)
    {
      isRefused = true;
    }
    check(isRefused, "P2 control: the state of S is refused by a wall H");
    std::filesystem::remove(path);

    ShellWall loaded(surface, parameters);
    loaded.solveStatic(Pressure, 4);
    Real sum = 0;
    for (int v = 0; v < count; ++v)
      sum += (loaded.getPosition(v) - surface.points[v]).squaredNorm();
    const Real missed = std::sqrt(sum / count) / options.diameter;
    check(missed > 0.01, "P2 control: loading the observed shape misses 0.01 D", missed);

    // P3: the traction of the start. Its work on the faces is that of the pressure, so
    // with it and no motion of the blood the wall stays where the preload left it.
    WallCoupling coupling(wall, surface.points, 2000.0);
    coupling.setPressure(Pressure);
    coupling.beginStep(1.0e-3);
    coupling.solveWall();
    Real moved3 = 0;
    for (int v = 0; v < count; ++v)
      moved3 = larger(moved3, 1.0e-3 * coupling.getWallVelocity(v).norm());
    check(moved3 < 1e-9, "P3 a step under the traction of the pressure (m)", moved3);
    Real largest = 0;
    for (int v = 0; v < count; ++v)
      largest = larger(largest, coupling.getMeshDisplacement(v).norm());
    check(largest < 1e-4 * options.diameter,
      "P3 the mesh of the blood starts unmoved (m)", largest);
  }

  // P4: the windkessel. Order one against the exact pressure, the energy of each step,
  // and the pressure of a constant flow.
  std::printf("Windkessel\n");
  {
    const WindkesselParameters elements;
    const double mean = 2.0e-6;
    const double amplitude = 1.5e-6;
    const double omega = 2 * std::numbers::pi / 0.85;
    const double start = 9000.0;
    const double end = 1.7;
    double errors[2] = {0, 0};
    double defect = 0;
    int k = 0;
    for (const int steps : {200, 400})
    {
      Windkessel windkessel(elements, start);
      const double dt = end / steps;
      for (int n = 1; n <= steps; ++n)
      {
        const double flow = mean + amplitude * std::sin(omega * n * dt);
        const auto law = windkessel.getLaw(dt);
        const double before = windkessel.getEnergy();
        const double lost = windkessel.advance(flow, dt);
        const double outlet = windkessel.getOutletPressure();
        // The pressure that the blood was given is the one of the new state.
        defect =
          larger(defect, std::abs(law.base + law.impedance * flow - outlet) / outlet);
        defect = larger(defect,
          std::abs(windkessel.getEnergy() - before + lost - dt * outlet * flow) /
            (dt * outlet * flow));
        errors[k] = larger(errors[k],
          std::abs(windkessel.getPressure() -
            getExactPressure(elements, start, mean, amplitude, omega, n * dt)));
      }
      ++k;
    }
    check(defect < 1e-11, "P4 law of the outlet and energy of each step", defect);
    const double order = std::log2(errors[0] / errors[1]);
    check(order > 0.9 && order < 1.1, "P4 order in time of the pressure", order, 1);
    check(errors[1] < 20.0, "P4 error with 400 steps (Pa)", errors[1]);
    Windkessel steady(elements, 0.0);
    for (int n = 0; n < 20000; ++n)
      steady.advance(mean, 1.0e-2);
    check(std::abs(
            steady.getOutletPressure() / (mean * (elements.proximal + elements.distal)) -
            1) < 1e-9,
      "P4 pressure of a constant flow over (Rp + Rd) Q", steady.getOutletPressure());
  }
  return Copos::Check::finish();
}

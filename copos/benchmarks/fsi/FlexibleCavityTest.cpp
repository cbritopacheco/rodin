/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Cavity with a moving lid and a thin elastic bottom.
 *
 * The lid of a unit square has the velocity 1 - cos(2 pi t / 5), and an elastic membrane
 * with a thickness of 1/500 closes its bottom. The fluid enters through the upper eighth
 * of the left side, with a velocity that grows from zero to that of the lid, and leaves
 * without stress through that of the right side. The membrane swells in a few periods
 * and then beats around a mean position. The benchmark is that of
 *
 *   W. A. Wall, Fluid-Struktur-Interaktion mit stabilisierten Finiten Elementen,
 *   thesis, Stuttgart (1999), and
 *   D. P. Mok, Partitionierte Loesungsansaetze in der Strukturdynamik und der
 *   Fluid-Struktur-Interaktion, thesis, Stuttgart (2001).
 *
 * Those theses were not at hand. The reference is a pair of solutions that the authors of
 * solids4foam compare in the request 77 of github.com/philipcardiff/paper-fsi-verification:
 * two independent codes with openings that do not move, as here, a mesh of 96 x 96 and a
 * step of 0.025 s. The middle of the bottom has in each period
 *
 *   peak 0.2839, trough 0.2059, mean 0.2442 (Kratos),
 *   peak 0.2861, trough 0.2044, mean 0.2445 (solids4foam).
 *
 * The coupling is that of PlaneInteraction.h, with a wall that weighs as much as the
 * fluid over it. Control: without the update of the traction, the Robin conditions let
 * the fluid cross the membrane.
 *
 * CoefficientDoesNotMatter iterates each step until the end with two coefficients, and the
 * bottom moves in the same way. Control: a wall that receives the velocity of the P1 fluid
 * alone, which is not its own inside the edges.
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

#include "PlaneInteraction.h"

using namespace Copos::Benchmarks;
using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  using Vector = Math::SpatialVector<Real>;
  using Matrix = Math::SpatialMatrix<Real>;
  using Position = PlaneMesh::Position;

  // Data of the benchmark, in SI units. The side of the cavity is one.
  constexpr Real Opening = 0.125;   ///< Height of the inlet and of the outlet.
  constexpr Real Thickness = 0.002; ///< Of the membrane.
  constexpr Real Period = 5;        ///< Of the lid.
  constexpr Real Density = 1;       ///< Of the fluid.
  constexpr Real Viscosity = 0.01;
  constexpr WallMaterial Membrane{.density = 500, .shear = 125, .poisson = 0};

  /// @brief Attributes of the edges.
  enum Edge : Attribute
  {
    Moving = 1, ///< Lid and inlet.
    Side = 2, ///< Sides at rest, and the free face of the membrane.
    Outlet = 3,
    Interface = 4,
    Clamp = 5
  };

  /// @brief Velocity of the lid and of the inlet, and an outlet without stress.
  ExactFlow<2> makeData()
  {
    return {Density, [](Real) { return Viscosity; },
      [](const Point& x, Real t) {
        Vector u = Vector::Zero(2);
        u(0) = (1 - std::cos(2 * std::numbers::pi * t / Period)) *
          std::clamp((x.y() - 1 + Opening) / Opening, Real(0), Real(1));
        return u;
      },
      [](const Point&, Real) {
        Matrix g(2, 2);
        g.setZero();
        return g;
      },
      [](const Point&, Real) { return Real(0); }};
  }

  /// @brief Mesh of the cavity with a number of cells on each side.
  MeshType makeFluid(size_t n)
  {
    PlaneMesh mesh;
    mesh.addBlock(
      n, n, [n](size_t i, size_t j) { return Position{Real(i) / n, Real(j) / n}; });
    return mesh.build([](const Position& x) -> Attribute {
      constexpr Real Tolerance = 1e-9;
      if (x[1] < Tolerance)
        return Interface;
      if (x[1] > 1 - Tolerance || (x[0] < Tolerance && x[1] > 1 - Opening))
        return Moving;
      return x[1] > 1 - Opening ? Outlet : Side;
    });
  }

  /// @brief Mesh of the membrane, with the edges of the bottom of the cavity.
  MeshType makeMembrane(size_t n)
  {
    PlaneMesh mesh;
    mesh.addBlock(n, 1, [n](size_t i, size_t j) {
      return Position{Real(i) / n, (Real(j) - 1) * Thickness};
    });
    return mesh.build([](const Position& x) -> Attribute {
      constexpr Real Tolerance = 1e-9;
      if (x[1] > -Tolerance)
        return Interface;
      return x[0] < Tolerance || x[0] > 1 - Tolerance ? Clamp : Side;
    });
  }

  /// @brief Height of the middle of the bottom in one period of the lid.
  struct Cycle
  {
    Real peak = std::numeric_limits<Real>::lowest();
    Real trough = std::numeric_limits<Real>::max();
    Real mean = 0;
  };

  constexpr Cycle Reference{.peak = 0.2839, .trough = 0.2059, .mean = 0.2442};

  /// @brief Resolution of a run.
  struct Resolution
  {
    size_t cells; ///< On each side of the cavity.
    size_t steps; ///< In each period.
    size_t cycles; ///< Number of periods.
  };

  constexpr Copos::Coupling::Parameters Robin{.coefficient = 5};

  /**
   * @brief Advances from rest and gives the last period.
   * @param[in] resolution Mesh and steps.
   * @param[in] coupling Data of the coupling.
   * @param[in] options Choices of the step.
   */
  Cycle run(const Resolution& resolution,
    const Copos::Coupling::Parameters& coupling = Robin, InteractionOptions options = {})
  {
    const auto [n, steps, cycles] = resolution;
    options.newmark = Copos::Coronary::getNewmarkParameters(1);
    const auto data = makeData();
    PlaneInteraction flow(data, makeFluid(n), makeMembrane(n), Period / steps, {},
      Membrane,
      {.interface = Interface, .clamp = Clamp, .walls = {Moving, Side}, .open = {Outlet}},
      coupling, options);
    Cycle cycle;
    size_t step = 0, iterations = 0;
    flow.interact(steps * cycles, [&](const auto& report) {
      if (step++ % steps == 0)
      {
        cycle = {};
        iterations = 0;
      }
      const Real height = getValueAt(flow.getDisplacement(), {0.5, 0})(1);
      cycle.peak = std::max(cycle.peak, height);
      cycle.trough = std::min(cycle.trough, height);
      cycle.mean += height / steps;
      iterations += report.iterations;
      if (step % steps == 0)
      {
        std::cout << "n " << n << ", steps " << steps << ", period " << step / steps
                  << ": peak " << cycle.peak << ", trough " << cycle.trough << ", mean "
                  << cycle.mean << ", iterations " << Real(iterations) / steps
                  << std::endl;
      }
    });
    return cycle;
  }

  TEST(Copos_FlexibleCavity, BottomBeats)
  {
    constexpr size_t Cells = 16, Steps = 50, Cycles = 7;
    const Cycle cycle = run({Cells, Steps, Cycles});
    EXPECT_NEAR(cycle.peak / Reference.peak, 1, 0.1);
    EXPECT_NEAR(cycle.trough / Reference.trough, 1, 0.05);
    EXPECT_NEAR(cycle.mean / Reference.mean, 1, 0.05);

    // The control is periodic after five periods.
    const Cycle control =
      run({Cells, Steps, Cycles - 2}, Robin, {.updatesTraction = false});
    EXPECT_GT(std::abs(control.mean / Reference.mean - 1), 0.2);
  }

  TEST(Copos_FlexibleCavity, CoefficientDoesNotMatter)
  {
    // Only the start, where the wall moves the most, until the iterations converge.
    const auto getChange = [](const InteractionOptions& options) {
      constexpr Resolution Start{16, 50, 1};
      Copos::Coupling::Parameters coupling{
        .coefficient = 5, .iterations = 60, .tolerance = 1e-7};
      const Real peak = run(Start, coupling, options).peak;
      coupling.coefficient *= 10;
      return std::abs(run(Start, coupling, options).peak / peak - 1);
    };
    EXPECT_LT(getChange({}), 1e-4);
    // Control: the P2 wall keeps the load of the slip that P1 does not see.
    EXPECT_GT(getChange({.cancelsSlip = false}), 0.03);
  }

  /// @brief Finer meshes and steps, to look at by hand.
  TEST(Copos_FlexibleCavity, DISABLED_FineMesh)
  {
    std::vector<Real> peak, trough, mean;
    for (size_t n : {16, 32, 64})
    {
      const Cycle cycle = run({n, 100, 7});
      peak.push_back(std::abs(cycle.peak / Reference.peak - 1));
      trough.push_back(std::abs(cycle.trough / Reference.trough - 1));
      mean.push_back(std::abs(cycle.mean / Reference.mean - 1));
    }
    getOrders("peak", peak);
    getOrders("trough", trough);
    getOrders("mean", mean);
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Flow around a cylinder in a channel, benchmark 2D-1 of the DFG.
 *
 * A circle of diameter 0.1 lies slightly below the axis of a channel of height 0.41,
 * at Reynolds number 20. The flow is steady, separates behind the circle and has no
 * closed form: the reference is the one that the community uses to compare codes,
 *
 *   M. Schaefer, S. Turek, Benchmark computations of laminar flow around a cylinder,
 *   Notes on Numerical Fluid Mechanics 52 (1996), 547-566,
 *
 * with the digits of G. Nabh (1998), computed with a spectral method:
 * drag 5.57953523384, lift 0.010618948146, difference of pressure 0.11752016697.
 *
 * The step is that of the coronary solvers (OseenStep and SplitSubscales, P1/P1),
 * advanced until it stops changing. It checks what the exact flows do not see: the
 * convection of a separated flow, a curved wall and a force on it.
 *
 * Control: with the whole pressure gradient in the stabilization, instead of its part
 * orthogonal to P1, the drag is several times farther from the reference.
 */

#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

#include "ExactFlow.h"

using namespace Copos::Benchmarks;
using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  using Vector = Math::SpatialVector<Real>;
  using Matrix = Math::SpatialMatrix<Real>;

  // Geometry and fluid of the benchmark, in SI units.
  constexpr Real Height = 0.41;
  constexpr Real Length = 2.2;
  constexpr Real Center = 0.2; ///< Both coordinates of the centre of the circle.
  constexpr Real Radius = 0.05;
  constexpr Real Density = 1;
  constexpr Real Viscosity = 1e-3;
  constexpr Real MaximumSpeed = 0.3;
  constexpr Real MeanSpeed = 2 * MaximumSpeed / 3;

  // Reference values.
  constexpr Real Drag = 5.57953523384;
  constexpr Real Lift = 0.010618948146;
  constexpr Real PressureDrop = 0.11752016697;

  /// @brief Attributes of the boundary.
  enum Face : Attribute
  {
    Inlet = 1,
    Outlet = 2,
    Wall = 3,
    Circle = 4
  };

  /// @brief Distance to the centre of the circle.
  Real getRadius(const Vector& x)
  {
    return std::hypot(x(0) - Center, x(1) - Center);
  }

  /**
   * @brief Mesh of the channel.
   *
   * Rays go from the circle to a square of the height of the channel, with cells that
   * grow with the radius. A grid fills the rest, with cells that grow downstream.
   *
   * @param[in] n Cells across the channel, a quarter of those around the circle.
   */
  MeshType makeMesh(size_t n)
  {
    const size_t rays = 4 * n, rings = n, columns = 5 * n / 2;
    const auto getSquare = [n](size_t ray) {
      const Real s = Height * Real(ray % n) / n;
      switch (ray / n % 4)
      {
        case 0:
          return std::array<Real, 2>{Height, s};
        case 1:
          return std::array<Real, 2>{Height - s, Height};
        case 2:
          return std::array<Real, 2>{0, Height - s};
        default:
          return std::array<Real, 2>{s, 0};
      }
    };

    std::vector<std::array<Real, 2>> vertices;
    for (size_t ring = 0; ring <= rings; ++ring)
    {
      // The first cells are as thick as they are long.
      constexpr Real Stretch = 1.6;
      const Real t = std::expm1(Stretch * Real(ring) / rings) / std::expm1(Stretch);
      for (size_t ray = 0; ray < rays; ++ray)
      {
        const auto [x, y] = getSquare(ray);
        const Real angle = std::atan2(y - Center, x - Center);
        vertices.push_back({(1 - t) * (Center + Radius * std::cos(angle)) + t * x,
          (1 - t) * (Center + Radius * std::sin(angle)) + t * y});
      }
    }
    const auto getRing = [rays](
                           size_t ring, size_t ray) { return ring * rays + ray % rays; };
    // The first column of the grid is the side of the square downstream, whose last
    // vertex is the first one of the next side.
    const size_t first = vertices.size();
    for (size_t column = 1; column <= columns; ++column)
    {
      constexpr Real Stretch = 1;
      const Real t = std::expm1(Stretch * Real(column) / columns) / std::expm1(Stretch);
      for (size_t row = 0; row <= n; ++row)
        vertices.push_back({Height + t * (Length - Height), Height * Real(row) / n});
    }
    const auto getGrid = [&](size_t column, size_t row) {
      return column == 0 ? getRing(rings, row) : first + (column - 1) * (n + 1) + row;
    };

    std::vector<std::array<Index, 3>> cells;
    // The diagonals alternate, so the mesh prefers no direction.
    const auto split = [&](size_t a, size_t b, size_t c, size_t d, bool other) {
      if (other)
      {
        cells.push_back({a, b, d});
        cells.push_back({b, c, d});
      }
      else
      {
        cells.push_back({a, b, c});
        cells.push_back({a, c, d});
      }
    };
    for (size_t ring = 0; ring < rings; ++ring)
    {
      for (size_t ray = 0; ray < rays; ++ray)
      {
        split(getRing(ring, ray), getRing(ring + 1, ray), getRing(ring + 1, ray + 1),
          getRing(ring, ray + 1), (ring + ray) % 2 == 0);
      }
    }
    for (size_t column = 0; column < columns; ++column)
    {
      for (size_t row = 0; row < n; ++row)
      {
        split(getGrid(column, row), getGrid(column + 1, row),
          getGrid(column + 1, row + 1), getGrid(column, row + 1),
          (column + row) % 2 == 0);
      }
    }

    MeshType::Builder build;
    build.initialize(2).nodes(vertices.size());
    for (const auto& [x, y] : vertices)
      build.vertex({x, y});
    build.reserve(2, cells.size());
    for (const auto& [a, b, c] : cells)
      build.polytope(Polytope::Type::Triangle, {a, b, c});
    MeshType mesh = build.finalize();
    for (size_t d = 0; d <= 2; ++d)
    {
      for (size_t dp = 0; dp <= 2; ++dp)
        mesh.getConnectivity().compute(d, dp);
    }
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      Vector x = Vector::Zero(2);
      for (auto v = it->getVertex(); v; ++v)
        x += Vector(v->getCoordinates()) / 2;
      constexpr Real Tolerance = 1e-9;
      Attribute face = Wall;
      if (x(0) < Tolerance)
        face = Inlet;
      else if (x(0) > Length - Tolerance)
        face = Outlet;
      else if (getRadius(x) < 1.5 * Radius)
        face = Circle;
      mesh.setAttribute({1, it->getIndex()}, face);
    }
    return mesh;
  }

  /**
   * @brief Data of the flow: the parabola of the inlet, and rest on the circle.
   *
   * The outlet takes the traction that the parabola leaves with a zero pressure. It is
   * the condition of the benchmark, mu du/dn = p n, for a stress with both gradients.
   */
  ExactFlow<2> makeData()
  {
    constexpr Real Curvature = 4 * MaximumSpeed / (Height * Height);
    return {Density, [](Real) { return Viscosity; },
      [](const Point& x, Real) {
        Vector u = Vector::Zero(2);
        if (getRadius(x.getPhysicalCoordinates()) > 1.001 * Radius)
          u(0) = Curvature * x(1) * (Height - x(1));
        return u;
      },
      [](const Point& x, Real) {
        Matrix g(2, 2);
        g(0, 0) = g(1, 0) = g(1, 1) = 0;
        g(0, 1) = Curvature * (Height - 2 * x(1));
        return g;
      },
      [](const Point&, Real) { return Real(0); }};
  }

  /// @brief Results of the benchmark.
  struct Coefficients
  {
      Real drag;
      Real lift;
      Real pressureDrop;
  };

  /**
   * @brief Pressure at the front or at the back of the circle.
   *
   * No vertex has to be there: it interpolates between the two nearest ones.
   */
  Real getCirclePressure(const FixedMeshFlow<2>& flow, bool front)
  {
    Real above = 0, below = 0;
    Real angleAbove = std::numbers::pi, angleBelow = -std::numbers::pi;
    for (auto v = flow.mesh.getVertex(); v; ++v)
    {
      const Vector x = v->getCoordinates();
      if (getRadius(x) > 1.001 * Radius)
        continue;
      const Real angle = std::atan2(x(1) - Center, front ? Center - x(0) : x(0) - Center);
      const PetscInt row = flow.ph.getGlobalIndex({0, v->getIndex()}, 0);
      PetscScalar value = 0;
      Copos::Run::checkPETSc(VecGetValues(flow.p.getData(), 1, &row, &value));
      if (angle >= 0 && angle < angleAbove)
      {
        angleAbove = angle;
        above = value;
      }
      if (angle < 0 && angle > angleBelow)
      {
        angleBelow = angle;
        below = value;
      }
    }
    return (above * -angleBelow + below * angleAbove) / (angleAbove - angleBelow);
  }

  /**
   * @brief Force on the circle over that of the mean flow, and difference of pressure.
   *
   * The force is the weak form of the momentum equation tested with a function that is
   * a unit vector on the circle and zero on the rest of the boundary. It converges
   * twice as fast as the integral of the stress of P1 velocities on the circle.
   */
  Coefficients measure(const FixedMeshFlow<2>& flow)
  {
    // One on the circle, and zero from the radius of the nearest wall.
    const auto getWeight = [](Real radius) {
      return std::clamp((Center - radius) / (Center - Radius), Real(0), Real(1));
    };
    Vector force = Vector::Zero(2);
    const auto gradient = Jacobian(flow.u);
    visitQuadrature(flow.mesh, DataOrder, [&](const IntegrationPoint& ip, Real weight) {
      const Vector x = ip.getPoint().getPhysicalCoordinates();
      const Real radius = getRadius(x);
      if (radius >= Center)
        return;
      const Vector u = flow.u.getValue(ip);
      const Matrix g = gradient.getValue(ip);
      const Real p = flow.p.getValue(ip);
      Vector slope(2);
      slope(0) = -(x(0) - Center) / radius / (Center - Radius);
      slope(1) = -(x(1) - Center) / radius / (Center - Radius);
      for (int i = 0; i < 2; ++i)
      {
        Real density = -p * slope(i);
        for (int j = 0; j < 2; ++j)
        {
          density += Viscosity * (g(i, j) + g(j, i)) * slope(j) +
            Density * u(j) * g(i, j) * getWeight(radius);
        }
        force(i) -= weight * density;
      }
    });
    Coefficients result{};
    const Real scale = 2 / (Density * MeanSpeed * MeanSpeed * 2 * Radius);
    result.drag = scale * force(0);
    result.lift = scale * force(1);
    result.pressureDrop = getCirclePressure(flow, true) - getCirclePressure(flow, false);
    return result;
  }

  /**
   * @brief Advances the flow from the parabola until the drag stops changing.
   * @param[in] n Cells across the channel, see @ref makeMesh.
   * @param[in] scheme The scheme, or a control.
   */
  Coefficients solveSteady(size_t n, const Scheme& scheme = {})
  {
    constexpr Real Step = 1;
    constexpr size_t MaximumSteps = 200;
    constexpr Real Tolerance = 1e-5;
    const ExactFlow<2> data = makeData();
    FixedMeshFlow<2> flow(data, makeMesh(n), Step, scheme);
    Coefficients last{};
    for (size_t i = 0; i < MaximumSteps; ++i)
    {
      flow.step({Inlet, Wall, Circle}, {Outlet});
      const Coefficients now = measure(flow);
      const bool isSteady = std::abs(now.drag - last.drag) < Tolerance * Drag &&
        std::abs(now.lift - last.lift) < Tolerance;
      last = now;
      if (isSteady)
      {
        std::cout << "n = " << n << ", cells " << flow.mesh.getCellCount() << ", steps "
                  << i + 1 << ": drag " << now.drag << ", lift " << now.lift
                  << ", pressure " << now.pressureDrop << std::endl;
        return now;
      }
    }
    ADD_FAILURE() << "The flow is not steady after " << MaximumSteps << " steps.";
    return last;
  }

  /// @brief Relative errors at a sequence of resolutions.
  struct Errors
  {
      std::vector<Real> drag, lift, pressureDrop;

      void add(const Coefficients& c)
      {
        drag.push_back(std::abs(c.drag / Drag - 1));
        lift.push_back(std::abs(c.lift / Lift - 1));
        pressureDrop.push_back(std::abs(c.pressureDrop / PressureDrop - 1));
      }
  };

  TEST(Copos_Cylinder, SteadyForces)
  {
    Errors errors;
    for (size_t n : {16, 32})
      errors.add(solveSteady(n));
    EXPECT_GT(getOrders("drag", errors.drag).back(), 1.8);
    EXPECT_GT(getOrders("lift", errors.lift).back(), 1.8);
    // The value at two points of the wall converges as a pressure P1 does there.
    EXPECT_GT(getOrders("pressure", errors.pressureDrop).back(), 0.8);
    EXPECT_LT(errors.drag.back(), 2e-3);
    EXPECT_LT(errors.lift.back(), 0.15);
    EXPECT_LT(errors.pressureDrop.back(), 0.015);

    Errors control;
    control.add(solveSteady(16, {.pressureProjection = false}));
    EXPECT_GT(control.drag.back(), 5 * errors.drag.front());
  }

  /// @brief A finer mesh, to look at by hand: about a minute.
  TEST(Copos_Cylinder, DISABLED_FineMesh)
  {
    Errors errors;
    for (size_t n : {32, 64})
      errors.add(solveSteady(n));
    getOrders("drag", errors.drag);
    getOrders("lift", errors.lift);
    getOrders("pressure", errors.pressureDrop);
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

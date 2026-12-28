/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Benchmark of Turek and Hron: a channel with an elastic beam behind a circle.
 *
 * A beam of length 0.35 and thickness 0.02 is clamped to a fixed circle, a little below
 * the axis of a channel. The reference is the one that the community uses to compare
 * codes,
 *
 *   S. Turek, J. Hron, Proposal for numerical benchmarking of fluid-structure
 *   interaction between an elastic object and laminar incompressible flow, Lecture
 *   Notes in Computational Science and Engineering 53 (2006), 371-385,
 *
 * and the digits are those of the finest meshes of its web pages (featflow, FSI
 * benchmark, partial tests): CFD1 has drag 14.29 and lift 1.119; CSM1, level 5+1, moves
 * the end of the beam by (-7.18767, -66.1023) mm; FSI1, level 7+0, has drag 14.29426,
 * lift 0.7637460 and displacement (0.02270493, 0.8208773) mm.
 * They were read in excerpts of a search engine, because the pages were not reachable. A
 * separate steady solver, P2/P1 on meshes without structure, tends to the same values:
 * with 58284 cells CFD1 has 14.2906 and 1.1188, and CSM1 moves (-7.1858, -66.092) mm; with
 * 15107 cells FSI1 has 14.2854, 0.7644 and (0.02269, 0.8181) mm.
 *
 * - RigidBeam (CFD1): the step of the coronary solvers, OseenStep and SplitSubscales in
 *   P1/P1, advanced until it stops changing.
 *   Control: the whole pressure gradient in the stabilization.
 * - BeamUnderGravity (CSM1): the law of Saint Venant and Kirchhoff in plane strain, P2,
 *   with large rotations. Controls: linear elasticity, and a beam of degree one.
 * - SteadyInteraction (FSI1): both, with the mesh that follows the beam (MeshLift) and
 *   the Robin conditions of ExplicitCoupling, see PlaneInteraction.h. The fluid is as
 *   dense as the beam. The beam bends by a millimetre, and that takes away a third of
 *   the lift. Control: without the update of the traction, the Robin conditions let the
 *   fluid cross the beam with a velocity that is the traction over the coefficient.
 *
 * The other tests are run by hand, with --gtest_also_run_disabled_tests. VortexShedding is
 * CFD3 and Oscillation is FSI3 or FSI2, where the beam vibrates. The tables of Turek and
 * Hron (2006) give, with mean and amplitude,
 *
 *   CFD3: drag 439.45 +- 5.6183, lift -11.893 +- 437.81, 4.3956 Hz;
 *   FSI2: x -14.58 +- 12.44 mm, 3.8 Hz; y 1.23 +- 80.6 mm, 2.0 Hz;
 *         drag 208.83 +- 73.75, lift 0.88 +- 234.2;
 *   FSI3: x -2.69 +- 2.53 mm, 10.9 Hz; y 1.48 +- 34.38 mm, 5.3 Hz;
 *         drag 457.3 +- 22.66, lift 2.22 +- 149.78.
 *
 * They were read in articles and reports that copy them. The beam vibrates with P2/P1 and
 * BDF2, -degree 2 -order 2 -convection 0, and not with the stabilized pair P1/P1. The
 * measurements are in the README of the benchmarks.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

#include "Copos/Coronary/Harmonic.h"
#include "Copos/Run/Mesh.h"

#include "MultistepInteraction.h"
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

  // Geometry of the benchmark, in SI units.
  constexpr Real Height = 0.41;
  constexpr Real Length = 2.5;
  constexpr Real Center = 0.2; ///< Both coordinates of the centre of the circle.
  constexpr Real Radius = 0.05;
  constexpr Real Tip = 0.6;         ///< End of the beam.
  constexpr Real HalfWidth = 0.01;  ///< Of the beam.

  constexpr Real Density = 1000; ///< Of the fluid.
  constexpr Real Viscosity = 1;
  constexpr WallMaterial SoftBeam{
    .density = 1000, .shear = 0.5e6, .poisson = 0.4}; ///< CSM1 and FSI1.
  constexpr WallMaterial HeavyBeam{
    .density = 10000, .shear = 0.5e6, .poisson = 0.4}; ///< FSI2.
  constexpr WallMaterial StiffBeam{
    .density = 1000, .shear = 2e6, .poisson = 0.4}; ///< FSI3.

  /// @brief Attributes of the edges.
  enum Edge : Attribute
  {
    Inlet = 1,
    Outlet = 2,
    Wall = 3,
    Circle = 4,
    Interface = 5
  };

  /// @brief Tells whether a point is on the circle.
  bool isOnCircle(Real x, Real y)
  {
    return std::hypot(x - Center, y - Center) < 1.001 * Radius;
  }

  /// @brief Tells whether a point is on the beam at rest.
  bool isOnBeam(Real x, Real y)
  {
    constexpr Real Tolerance = 1e-9;
    return std::abs(y - Center) < HalfWidth + Tolerance && x > Center &&
      x < Tip + Tolerance;
  }

  /// @brief Meshes of the channel and of the beam, with the same edges on the interface.
  struct Grid
  {
    size_t n; ///< Cells across the channel, a multiple of 16.
    size_t rings = 3 * n / 4; ///< Cells from the circle to a square around it.
    size_t strip = 3 * n / 4; ///< Cells along the rest of the beam.
    size_t wake = 3 * n / 2; ///< Cells behind the beam.
    size_t rows = n / 8; ///< Cells through the beam.

    /// @brief Points along the sides of the beam, from the circle to the end.
    Real getAbscissa(size_t i) const
    {
      const Real root = Center + std::sqrt(Radius * Radius - HalfWidth * HalfWidth);
      if (i <= rings)
        return root + (Height - root) * getGraded(i, rings, 1);
      return Tip - (Tip - Height) * getGraded(strip + rings - i, strip, 0.7);
    }

    /**
     * @brief Mesh of the fluid.
     *
     * Rays go from the circle to the square, and both ends of the fan are the sides of
     * the beam. Grids over and under the beam and behind it fill the rest.
     */
    MeshType makeFluid() const
    {
      const size_t half = n / 2;
      PlaneMesh mesh;
      // Heights over the beam at the right side of the square and downstream.
      const auto getHeight = [half](size_t i) {
        return HalfWidth + (Height - Center - HalfWidth) * getGraded(i, half, 1);
      };
      const Real start = std::asin(HalfWidth / Radius);
      // Rays from the circle to a square, in the direction of the angle.
      mesh.addBlock(4 * n, rings, [&](size_t ray, size_t ring) {
        const Real quarter = std::numbers::pi / 2;
        Real angle = quarter / 2 + quarter * (Real(ray) - half) / n;
        Position side;
        if (ray <= half)
        {
          angle = start + (quarter / 2 - start) * Real(ray) / half;
          side = {Height, Center + getHeight(ray)};
        }
        else if (ray >= 4 * n - half)
        {
          angle = -start - (quarter / 2 - start) * Real(4 * n - ray) / half;
          side = {Height, getLow(getHeight(4 * n - ray))};
        }
        else if (ray <= half + n)
          side = {Height - Height * Real(ray - half) / n, Height};
        else if (ray <= half + 2 * n)
          side = {0, Height - Height * Real(ray - half - n) / n};
        else
          side = {Height * Real(ray - half - 2 * n) / n, 0};
        const Real t = getGraded(ring, rings, 1);
        return Position{(1 - t) * (Center + Radius * std::cos(angle)) + t * side[0],
          (1 - t) * (Center + Radius * std::sin(angle)) + t * side[1]};
      });
      const auto getWake = [&](size_t i) {
        return Tip + (Length - Tip) * getGraded(i, wake, 2);
      };
      for (const bool upper : {true, false})
      {
        const auto getOrdinate = [&, upper](size_t j) {
          return upper ? Center + getHeight(j) : getLow(getHeight(j));
        };
        mesh.addBlock(strip, half, [&](size_t i, size_t j) {
          return Position{getAbscissa(rings + i), getOrdinate(j)};
        });
        mesh.addBlock(wake, half,
          [&](size_t i, size_t j) { return Position{getWake(i), getOrdinate(j)}; });
      }
      mesh.addBlock(wake, rows, [&](size_t i, size_t j) {
        return Position{getWake(i), Center - HalfWidth + 2 * HalfWidth * j / rows};
      });
      return mesh.build([](const Position& x) -> Attribute {
        constexpr Real Tolerance = 1e-9;
        if (x[0] < Tolerance)
          return Inlet;
        if (x[0] > Length - Tolerance)
          return Outlet;
        if (isOnBeam(x[0], x[1]) && !isOnCircle(x[0], x[1]))
          return Interface;
        return isOnCircle(x[0], x[1]) ? Circle : Wall;
      });
    }

    /// @brief Ordinate under the beam for a height over it. The lower wall is nearer.
    static Real getLow(Real height)
    {
      return Center - HalfWidth -
        (height - HalfWidth) * (Center - HalfWidth) / (Height - Center - HalfWidth);
    }

    /// @brief Mesh of the beam, whose clamped side is an arc of the circle.
    MeshType makeBeam() const
    {
      PlaneMesh mesh;
      const size_t columns = rings + strip;
      mesh.addBlock(columns, rows, [&](size_t i, size_t j) {
        const Real height = HalfWidth * (2 * Real(j) / rows - 1);
        const Real root = Center + std::sqrt(Radius * Radius - height * height);
        const Real s = (Tip - getAbscissa(i)) / (Tip - getAbscissa(0));
        return Position{Tip - s * (Tip - root), Center + height};
      });
      return mesh.build([](const Position& x) -> Attribute {
        return isOnCircle(x[0], x[1]) ? Circle : Interface;
      });
    }
  };

  /// @brief Factor of the speed of the inlet, which grows from rest in two seconds.
  Real getRamp(Real t)
  {
    constexpr Real Duration = 2;
    return t < Duration ? (1 - std::cos(std::numbers::pi * t / Duration)) / 2 : 1;
  }

  /**
   * @brief The parabola of the inlet, and rest on the circle and on the beam.
   * @param[in] meanSpeed Mean velocity of the inlet.
   * @param[in] ramp Factor of the velocity as a function of time.
   */
  ExactFlow<2> makeData(Real meanSpeed, Real (*ramp)(Real) = [](Real) { return Real(1); })
  {
    const Real curvature = 6 * meanSpeed / (Height * Height);
    return {Density, [](Real) { return Viscosity; },
      [=](const Point& x, Real t) {
        Vector u = Vector::Zero(2);
        if (!isOnCircle(x.x(), x.y()) && !isOnBeam(x.x(), x.y()))
          u(0) = ramp(t) * curvature * x.y() * (Height - x.y());
        return u;
      },
      [=](const Point& x, Real t) {
        Matrix g(2, 2);
        g.setZero();
        g(0, 1) = ramp(t) * curvature * (Height - 2 * x.y());
        return g;
      },
      [](const Point&, Real) { return Real(0); }};
  }

  /// @brief Field that is one on the circle and the beam and zero on the other edges.
  template <class Flow>
  auto makeWeight(const Flow& flow)
  {
    typename Flow::Pressure weight(flow.ph);
    Copos::Coronary::setHarmonic(
      weight, {{Inlet, 0}, {Outlet, 0}, {Wall, 0}, {Circle, 1}, {Interface, 1}}, "");
    return weight;
  }

  /**
   * @brief Force of the flow on the circle and the beam, see CylinderTest.cpp.
   * @param[in] flow Flow after a step, whose mesh does not move any more.
   * @param[in] weight Field of @ref makeWeight.
   * @param[in] inertia Factor of the time derivative, zero in a steady flow.
   */
  template <class Flow, class Weight>
  Vector getForce(const Flow& flow, const Weight& weight, Real inertia = 1)
  {
    Vector force = Vector::Zero(2);
    const auto gradient = Jacobian(flow.u);
    const auto slope = Grad(weight);
    visitQuadrature(flow.mesh, DataOrder, [&](const IntegrationPoint& ip, Real scale) {
      const Vector u = flow.u.getValue(ip);
      const Matrix g = gradient.getValue(ip);
      const Real p = flow.p.getValue(ip), value = weight.getValue(ip);
      const Vector s = slope.getValue(ip), rate = inertia * flow.rate.getValue(ip);
      const Vector relative = u - flow.getMeshVelocity().getValue(ip);
      for (int i = 0; i < 2; ++i)
      {
        Real density = Density * rate(i) * value - p * s(i);
        for (int j = 0; j < 2; ++j)
        {
          density += Viscosity * (g(i, j) + g(j, i)) * s(j) +
            Density * relative(j) * g(i, j) * value;
        }
        force(i) -= scale * density;
      }
    });
    return force;
  }

  /// @brief Middle of the end of the beam, point A of the benchmark.
  constexpr Position End{Tip, Center};

  // Reference values: forces per unit of depth (N/m) and displacements of the end (m).
  constexpr Position RigidForce{14.29, 1.119};
  constexpr Position GravityDisplacement{-7.18767e-3, -66.1023e-3};
  constexpr Position SteadyForce{14.29426, 0.7637460};
  constexpr Position SteadyDisplacement{2.270493e-5, 8.208773e-4};

  constexpr Real SlowSpeed = 0.2; ///< Mean velocity of the inlet, for Reynolds 20.
  constexpr Real RigidStep = 1; ///< Time step with a rigid beam.

  /// @brief Relative errors of the two components of a vector.
  std::array<Real, 2> getErrors(const Vector& value, const Position& reference)
  {
    return {std::abs(value(0) / reference[0] - 1), std::abs(value(1) / reference[1] - 1)};
  }

  /**
   * @brief Displacement of the end of the beam under its weight (CSM1).
   * @tparam Degree Degree of the displacement.
   * @param[in] n Resolution, see @ref Grid.
   * @param[in] iterations Largest number of iterations of Newton. One gives linear
   *            elasticity.
   */
  template <size_t Degree>
  Vector solveGravity(size_t n, size_t iterations = 20)
  {
    constexpr Real Gravity = 2;
    constexpr Real Tolerance = 1e-10;
    const MeshType mesh = Grid{n}.makeBeam();
    H1 space(std::integral_constant<size_t, Degree>{}, mesh, 2);
    PETSc::Variational::GridFunction displacement(space);
    PETSc::Variational::TrialFunction d(space);
    PETSc::Variational::TestFunction v(space);
    const VectorFunction zero(0.0, 0.0);
    displacement = zero;
    const auto law = SoftBeam.getLaw();
    Problem beam(d, v);
    beam = Rodin::Solid::InternalVirtualWorkTangent(law, d, v, displacement) +
      Rodin::Solid::InternalVirtualWorkResidual(law, v, displacement) +
      Integral(VectorFunction(0.0, SoftBeam.density * Gravity), v) +
      DirichletBC(d, zero).on(Circle);
    for (size_t i = 0; i < iterations; ++i)
    {
      beam.assemble();
      Copos::Run::solve(beam, "");
      displacement += d.getSolution();
      if (d.getSolution().norm() < Tolerance * displacement.norm())
        break;
    }
    const Vector end = getValueAt(displacement, End);
    std::cout << "gravity, degree " << Degree << ", cells " << mesh.getCellCount()
              << ": displacement " << end(0) << ' ' << end(1) << std::endl;
    return end;
  }

  /// @brief Forces on the obstacle and displacement of the end of the beam.
  struct Steady
  {
    Vector force = Vector::Zero(2);
    Vector end = Vector::Zero(2);
  };

  /**
   * @brief Advances until the forces and the displacement stop changing.
   * @param[in] flow Flow, for the forces.
   * @param[in] step Advances one step and returns the displacement of the end.
   */
  template <class Function>
  Steady advanceToSteady(const FixedMeshFlow<2>& flow, const Function& step)
  {
    constexpr size_t MaximumSteps = 200;
    constexpr Real Tolerance = 5e-5;
    const auto weight = makeWeight(flow);
    Steady last;
    for (size_t i = 1; i <= MaximumSteps; ++i)
    {
      const Vector end = step();
      const Steady now{getForce(flow, weight, 0), end};
      const bool isSteady =
        (now.force - last.force).norm() < Tolerance * now.force.norm() &&
        (now.end - last.end).norm() <= Tolerance * now.end.norm();
      last = now;
      if (isSteady)
      {
        std::cout << "cells " << flow.mesh.getCellCount() << ", steps " << i << ": force "
                  << now.force(0) << ' ' << now.force(1) << ", displacement "
                  << now.end(0) << ' ' << now.end(1) << std::endl;
        return now;
      }
    }
    ADD_FAILURE() << "The flow is not steady after " << MaximumSteps << " steps.";
    return last;
  }

  /// @brief Force of the flow with a rigid beam (CFD1).
  Vector solveRigid(FixedMeshFlow<2>& flow)
  {
    return advanceToSteady(flow, [&] {
      flow.step({Inlet, Wall, Circle, Interface}, {Outlet});
      return Vector(Vector::Zero(2));
    }).force;
  }

  /**
   * @brief Coupled problem of the benchmark.
   * @param[in] data Flow of the inlet. It must outlive the result.
   * @param[in] grid Resolution.
   * @param[in] step Time step.
   * @param[in] beam Material of the beam.
   * @param[in] coupling Data of the coupling.
   * @param[in] gamma Parameter of the Newmark scheme of the beam.
   */
  PlaneInteraction makeInteraction(const ExactFlow<2>& data, const Grid& grid, Real step,
    const WallMaterial& beam, const Copos::Coupling::Parameters& coupling, Real gamma)
  {
    return {data, grid.makeFluid(), grid.makeBeam(), step, beam,
      {.interface = Interface,
        .clamp = Circle,
        .walls = {Inlet, Wall, Circle},
        .open = {Outlet}},
      coupling, Copos::Coronary::getNewmarkParameters(gamma)};
  }

  /**
   * @brief Steady state of the flow and the beam (FSI1).
   *
   * The steps are large and the scheme of the wall damps, because only the end counts.
   * The coefficient does not change the end: with 500 and 2000 the forces and the
   * displacement change by less than 0.1 %.
   *
   * @param[in] n Resolution, see @ref Grid.
   * @param[in] updatesTraction False in the control.
   */
  Steady solveInteraction(size_t n, bool updatesTraction = true)
  {
    constexpr Real Step = 0.5;
    constexpr Real Coefficient = 1000;
    const auto data = makeData(SlowSpeed);
    PlaneInteraction flow =
      makeInteraction(data, {n}, Step, SoftBeam, {.coefficient = Coefficient}, 1);
    flow.updatesTraction = updatesTraction;
    solveRigid(flow);
    return advanceToSteady(flow, [&] {
      flow.interact();
      return Vector(getValueAt(flow.getDisplacement(), End));
    });
  }

  TEST(Copos_TurekHron, RigidBeam)
  {
    const auto data = makeData(SlowSpeed);
    std::vector<Real> drag, lift;
    for (size_t n : {16, 32})
    {
      FixedMeshFlow<2> flow(data, Grid{n}.makeFluid(), RigidStep);
      const auto [d, l] = getErrors(solveRigid(flow), RigidForce);
      drag.push_back(d);
      lift.push_back(l);
    }
    EXPECT_GT(getOrders("drag", drag).back(), 1.5);
    EXPECT_GT(getOrders("lift", lift).back(), 1.5);
    EXPECT_LT(drag.back(), 0.01);
    EXPECT_LT(lift.back(), 0.012);

    FixedMeshFlow<2> control(
      data, Grid{16}.makeFluid(), RigidStep, {.pressureProjection = false});
    EXPECT_GT(getErrors(solveRigid(control), RigidForce)[0], 1.5 * drag.front());
  }

  TEST(Copos_TurekHron, BeamUnderGravity)
  {
    std::vector<Real> x, y;
    for (size_t n : {16, 32})
    {
      const auto [ex, ey] = getErrors(solveGravity<2>(n), GravityDisplacement);
      x.push_back(ex);
      y.push_back(ey);
    }
    EXPECT_GT(getOrders("x", x).back(), 1.7);
    EXPECT_GT(getOrders("y", y).back(), 1.7);
    EXPECT_LT(x.back(), 2e-3);
    EXPECT_LT(y.back(), 1e-3);

    // A linear beam does not get shorter, and one of degree one is too stiff.
    EXPECT_GT(getErrors(solveGravity<2>(16, 1), GravityDisplacement)[0], 0.99);
    EXPECT_GT(getErrors(solveGravity<1>(16), GravityDisplacement)[1], 0.3);
  }

  TEST(Copos_TurekHron, SteadyInteraction)
  {
    const Steady result = solveInteraction(16);
    const auto [drag, lift] = getErrors(result.force, SteadyForce);
    const auto [x, y] = getErrors(result.end, SteadyDisplacement);
    EXPECT_LT(drag, 0.025);
    EXPECT_LT(lift, 0.025);
    EXPECT_LT(x, 0.08);
    EXPECT_LT(y, 0.04);

    const Steady control = solveInteraction(16, false);
    EXPECT_GT(getErrors(control.force, SteadyForce)[1], 0.2);
  }

  /// @brief Finer meshes, to look at by hand.
  TEST(Copos_TurekHron, DISABLED_SteadyInteractionFine)
  {
    std::array<std::vector<Real>, 4> errors;
    for (size_t n : {16, 32, 64})
    {
      const Steady result = solveInteraction(n);
      const auto force = getErrors(result.force, SteadyForce);
      const auto end = getErrors(result.end, SteadyDisplacement);
      errors[0].push_back(force[0]);
      errors[1].push_back(force[1]);
      errors[2].push_back(end[0]);
      errors[3].push_back(end[1]);
    }
    getOrders("drag", errors[0]);
    getOrders("lift", errors[1]);
    getOrders("x", errors[2]);
    getOrders("y", errors[3]);
  }

  /// @brief Mean, amplitude and frequency of an oscillation, as the benchmark takes them.
  struct Oscillation
  {
    Real mean, amplitude, frequency;
  };

  /**
   * @brief Measures the last periods of a signal.
   *
   * The mean and the amplitude come from the extremes, and the frequency from the times
   * at which the signal rises through its mean.
   *
   * @param[in] signal Values at a constant step.
   * @param[in] dt Step.
   * @param[in] window Duration of the end that counts.
   */
  Oscillation measureOscillation(const std::vector<Real>& signal, Real dt, Real window)
  {
    const size_t first = signal.size() -
      std::min(signal.size(), static_cast<size_t>(std::llround(window / dt)));
    const auto [low, high] = std::minmax_element(signal.begin() + first, signal.end());
    Oscillation result{(*high + *low) / 2, (*high - *low) / 2, 0};
    std::vector<Real> crossings;
    for (size_t i = first + 1; i < signal.size(); ++i)
    {
      const Real a = signal[i - 1] - result.mean, b = signal[i] - result.mean;
      if (a < 0 && b >= 0)
        crossings.push_back((i + a / (a - b)) * dt);
    }
    if (crossings.size() > 1)
      result.frequency = (crossings.size() - 1) / (crossings.back() - crossings.front());
    return result;
  }

  /// @brief Prints an oscillation in the way of the tables of the benchmark.
  void printOscillation(const char* name, const Oscillation& value)
  {
    std::cout << name << ": " << value.mean << " +- " << value.amplitude << " ["
              << value.frequency << " Hz]" << std::endl;
  }

  /**
   * @brief Runs the flow around the rigid beam at Reynolds 200 (CFD3).
   * @tparam Degree Degree of the velocity.
   * @param[in] scheme Scheme.
   */
  template <size_t Degree>
  void runVortexShedding(const Scheme& scheme)
  {
    size_t n = 16;
    Real dt = 0.002, end = 6, window = 1;
    using Copos::Run::readOption;
    readOption("-n", n);
    readOption("-dt", dt);
    readOption("-T", end);
    readOption("-window", window);
    const auto data = makeData(2, getRamp);
    std::string file;
    readOption("-mesh", file);
    FixedMeshFlow<2, Degree> flow(data,
      file.empty() ? Grid{n}.makeFluid() : Copos::Run::loadMesh(file, 1, 2), dt, scheme);
    const auto weight = makeWeight(flow);
    std::vector<Real> drag, lift;
    size_t solves = 0;
    while (flow.time < end - dt / 2)
    {
      flow.step({Inlet, Wall, Circle, Interface}, {Outlet});
      const Vector force = getForce(flow, weight);
      std::cout << flow.time << ' ' << force(0) << ' ' << force(1) << std::endl;
      drag.push_back(force(0));
      lift.push_back(force(1));
      solves += flow.report.iterations;
    }
    if (solves > 0)
      std::cout << "solves per step: " << Real(solves) / drag.size() << std::endl;
    printOscillation("drag", measureOscillation(drag, dt, window));
    printOscillation("lift", measureOscillation(lift, dt, window));
  }

  /**
   * @brief Reads how a step with FlowHistory.h knows its projections and its convection.
   *
   * -projections is last or extrapolated, with the subscales in the order of the scheme.
   * -flow_iterations is the largest number of solves of a step, -flow_tolerance ends them,
   * -flow_newton linearises the convection, and -flow_projections takes the projections
   * from the iterates. With a beam the solves are those of the coupling, and
   * -flow_iterations 2 makes all of them refresh the convection. -form is the form of the
   * convection: skew or convective.
   *
   * @param[in,out] scheme Scheme.
   */
  void readIterations(Scheme& scheme)
  {
    using Copos::Run::readOption;
    std::string start;
    if (readOption("-projections", start))
    {
      if (start != "last" && start != "extrapolated")
        throw std::invalid_argument("-projections is last or extrapolated.");
      scheme.projections = start == "last" ? Heart::ProjectionStart::Last
                                           : Heart::ProjectionStart::Extrapolated;
    }
    std::string form;
    if (readOption("-form", form))
    {
      if (form != "skew" && form != "convective")
        throw std::invalid_argument("-form is skew or convective.");
      using Copos::Flow::ConvectionForm;
      scheme.form =
        form == "skew" ? ConvectionForm::SkewSymmetric : ConvectionForm::Convective;
    }
    readOption("-flow_iterations", scheme.iterations.maximum);
    readOption("-flow_tolerance", scheme.iterations.tolerance);
    readOption("-flow_newton", scheme.iterations.isNewton);
    readOption("-flow_projections", scheme.iterations.updatesProjections);
  }

  /**
   * @brief Flow around the rigid beam at Reynolds 200 (CFD3).
   *
   * It prints the time and the forces, which should be 439.45 +- 5.62 and
   * -11.89 +- 437.81 at 4.396 Hz. -degree 2 takes P2/P1, -order the order in time and
   * -convection the factor of the convective subscale.
   */
  TEST(Copos_TurekHron, DISABLED_VortexShedding)
  {
    size_t degree = 1;
    Scheme scheme;
    using Copos::Run::readOption;
    readOption("-degree", degree);
    readOption("-order", scheme.order);
    readOption("-convection", scheme.convection);
    readOption("-divergence", scheme.divergence);
    readIterations(scheme);
    if (degree == 1)
      runVortexShedding<1>(scheme);
    else
      runVortexShedding<2>(scheme);
  }

  /**
   * @brief Runs the beam that the vortices move with the coupling of any order.
   * @tparam Degree Degree of the velocity.
   * @param[in] grid Resolution.
   * @param[in] dt Time step.
   * @param[in] end End of the run.
   * @param[in] isStiff Whether it is FSI3 or FSI2.
   * @param[in] scheme Scheme of the fluid, with the order in time of both sides.
   * @param[in] coupling Data of the coupling.
   */
  template <size_t Degree>
  void runOscillation(const Grid& grid, Real dt, Real end, bool isStiff,
    const Scheme& scheme, const Copos::Coupling::Parameters& coupling)
  {
    Real window = 1;
    Copos::Run::readOption("-window", window);
    const auto data = makeData(isStiff ? 2 : 1, getRamp);
    MultistepInteraction<Degree> flow(data, grid.makeFluid(), grid.makeBeam(), dt, scheme,
      isStiff ? StiffBeam : HeavyBeam,
      {.interface = Interface,
        .clamp = Circle,
        .walls = {Inlet, Wall, Circle},
        .open = {Outlet}},
      coupling);
    const auto weight = makeWeight(flow);
    std::array<std::vector<Real>, 4> signals;
    flow.interact(std::llround(end / dt), [&](const auto& report) {
      const Vector tip = getValueAt(flow.getDisplacement(), End);
      const Vector force = getForce(flow, weight);
      std::cout << flow.time << ' ' << tip(0) << ' ' << tip(1) << ' ' << force(0) << ' '
                << force(1) << ' ' << report.iterations << ' ' << report.change
                << std::endl;
      signals[0].push_back(tip(0));
      signals[1].push_back(tip(1));
      signals[2].push_back(force(0));
      signals[3].push_back(force(1));
    });
    printOscillation("x", measureOscillation(signals[0], dt, window));
    printOscillation("y", measureOscillation(signals[1], dt, window));
    printOscillation("drag", measureOscillation(signals[2], dt, window));
    printOscillation("lift", measureOscillation(signals[3], dt, window));
  }

  /**
   * @brief Beam that the vortices should move, FSI2 or FSI3 with -case.
   *
   * With -speed 0 the fluid is at rest, and -push moves the beam: an acceleration (m/s^2)
   * that lasts until -release. It is the test of the coefficient of the coupling, because
   * the beam swings without vortices.
   *
   * It prints the time, the displacement of the end, the iterations of the step and the
   * last change of the wall.
   *
   * With -order the step is that of MultistepInteraction.h, -degree 2 takes P2/P1, and the
   * forces are printed too.
   */
  TEST(Copos_TurekHron, DISABLED_Oscillation)
  {
    size_t n = 16, number = 3;
    Real dt = 0.002, end = 6, gamma = 0.5, push = 0, release = 0.02;
    Copos::Coupling::Parameters coupling{.coefficient = 5e4};
    using Copos::Run::readOption;
    readOption("-n", n);
    readOption("-case", number);
    readOption("-dt", dt);
    readOption("-T", end);
    readOption("-gamma", gamma);
    readOption("-push", push);
    readOption("-release", release);
    readOption("-alpha", coupling.coefficient);
    readOption("-iterations", coupling.iterations);
    readOption("-tolerance", coupling.tolerance);
    std::string scheme = getName(coupling.scheme);
    readOption("-scheme", scheme);
    coupling.scheme = Copos::Coupling::getScheme(scheme);
    const bool isStiff = number == 3;
    Scheme step;
    if (readOption("-order", step.order))
    {
      size_t degree = 2;
      readOption("-degree", degree);
      readOption("-convection", step.convection);
      readOption("-divergence", step.divergence);
      readIterations(step);
      if (degree == 1)
        runOscillation<1>({n}, dt, end, isStiff, step, coupling);
      else
        runOscillation<2>({n}, dt, end, isStiff, step, coupling);
      return;
    }
    Real speed = isStiff ? 2 : 1;
    readOption("-speed", speed);
    const auto data = makeData(speed, getRamp);
    PlaneInteraction flow =
      makeInteraction(data, {n}, dt, isStiff ? StiffBeam : HeavyBeam, coupling, gamma);
    while (flow.time < end - 0.5 * dt)
    {
      flow.push = {0, flow.time < release - 0.5 * dt ? push : 0};
      const auto report = flow.interact();
      const Vector tip = getValueAt(flow.getDisplacement(), End);
      std::cout << flow.time << ' ' << tip(0) << ' ' << tip(1) << ' ' << report.iterations
                << ' ' << report.change << std::endl;
    }
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

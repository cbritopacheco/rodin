/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Exact flows of the stabilized Oseen step on a fixed mesh.
 *
 * The step is that of the coronary solvers, P1/P1 with orthogonal subscales
 * and backward Euler (OseenStep and SplitSubscales), with the exact stress on
 * the open faces and the exact velocity on the others:
 *
 * - Taylor vortices with a variable amplitude and a load, at a cell Reynolds
 *   number above ten, and the three-dimensional flow of Ethier and Steinman:
 *   with dt proportional to h^2 order two for the velocity, and between 1.8 and
 *   2.3 for the pressure on these coarse meshes.
 *   Control: with the whole pressure gradient in the stabilization instead of
 *   its part orthogonal to P1, the order of the velocity falls to one.
 * - The pulsatile flow of a plane channel (Womersley), order two in space and
 *   one in time. Control: half of the inertia, which does not converge.
 * - The steady parabola, whose discrete flow rate is that of its interpolant up
 *   to one percent of the error, and whose affine pressure is exact. Control:
 *   the whole pressure gradient in the stabilization.
 *
 * - The vortices with BDF2 and P2/P1 (FlowHistory.h): order two in time, three in
 *   space for the velocity and two for the pressure. Controls: backward Euler, and the
 *   convective subscale with its lagged projection, both of order one in time.
 *
 * These orders do not see the skew term of the convection, the dynamic part of
 * the subscale nor the projection of the divergence: without them the errors
 * change by less than a fifth. StabilizedFlowTest checks those terms.
 */

#include <array>
#include <complex>
#include <iostream>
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

  /// @brief Taylor vortices with the amplitude T(t) = 1 + sin(3t)/2, held by a load.
  ExactFlow<2> makeVortices()
  {
    constexpr Real rho = 1.3, mu = 0.002, wave = 2;
    const auto amplitude = [](Real t) { return 1 + std::sin(3 * t) / 2; };
    const auto shape = [](const Point& x) {
      const Real a = wave * x(0) + 0.3, b = wave * x(1) + 0.5;
      return std::array{std::sin(a), std::cos(a), std::sin(b), std::cos(b)};
    };
    const auto velocity = [=](const Point& x, Real t) {
      const auto [sa, ca, sb, cb] = shape(x);
      Vector u(2);
      u(0) = amplitude(t) * sa * cb;
      u(1) = -amplitude(t) * ca * sb;
      return u;
    };
    return {rho, [](Real) { return mu; }, velocity,
      [=](const Point& x, Real t) {
        const auto [sa, ca, sb, cb] = shape(x);
        Matrix g(2, 2);
        g(0, 0) = wave * amplitude(t) * ca * cb;
        g(0, 1) = -wave * amplitude(t) * sa * sb;
        g(1, 0) = wave * amplitude(t) * sa * sb;
        g(1, 1) = -wave * amplitude(t) * ca * cb;
        return g;
      },
      [=](const Point& x, Real t) {
        return rho * std::pow(amplitude(t), 2) / 4 *
          (std::cos(2 * wave * x(0) + 0.6) + std::cos(2 * wave * x(1) + 1.0));
      },
      // The pressure balances the convection; Laplace(u) = -2 wave^2 u.
      [=](const Point& x, Real t) {
        const Real rate = 1.5 * std::cos(3 * t) / amplitude(t);
        return Vector((rho * rate + 2 * wave * wave * mu) * velocity(x, t));
      }};
  }

  /// @brief Errors of the velocity and of the pressure at a sequence of resolutions.
  struct Errors
  {
    std::vector<Real> velocity, pressure;

    template <int D, size_t Degree>
    void add(const FixedMeshFlow<D, Degree>& flow)
    {
      velocity.push_back(flow.getVelocityError());
      pressure.push_back(flow.getPressureError());
    }
  };

  /**
   * @brief Errors at t = 1/2.
   * @tparam Degree Degree of the velocity.
   * @param[in] resolutions Cells along a side and steps of each run.
   * @param[in] scheme Scheme.
   */
  template <size_t Degree = 1>
  Errors solveVortices(
    const std::vector<std::array<size_t, 2>>& resolutions, const Scheme& scheme = {})
  {
    const auto exact = makeVortices();
    Errors errors;
    for (const auto& [n, steps] : resolutions)
    {
      FixedMeshFlow<2, Degree> flow(exact, makeUnitBox<2>(n), 0.5 / steps, scheme);
      for (size_t i = 0; i < steps; ++i)
      {
        flow.step(
          {getFace(0, false), getFace(1, false), getFace(1, true)}, {getFace(0, true)});
      }
      errors.add(flow);
    }
    return errors;
  }

  TEST(Copos_ExactFlow, Vortices)
  {
    const Errors errors = solveVortices({{8, 4}, {16, 16}, {32, 64}});
    for (Real order : getOrders("vortices, velocity", errors.velocity))
      EXPECT_GT(order, 1.8);
    for (Real order : getOrders("vortices, pressure", errors.pressure))
      EXPECT_GT(order, 1.8);
    // The whole pressure gradient leaves tau_p grad p, of size h, in the equations.
    const Errors control =
      solveVortices({{8, 4}, {16, 16}}, {.pressureProjection = false});
    EXPECT_LT(getOrders("vortices, control", control.velocity).back(), 1.3);
  }

  /**
   * @brief BDF2 with P2/P1, order two in time.
   *
   * The convective subscale takes the projection of the last step. That lag leaves an
   * error of order one, so this pair keeps the subscale of the pressure alone.
   */
  TEST(Copos_ExactFlow, VorticesInTimeWithTaylorHood)
  {
    const Errors errors =
      solveVortices<2>({{32, 5}, {32, 10}, {32, 20}}, {.order = 2, .convection = 0});
    for (Real order : getOrders("BDF2, velocity", errors.velocity))
      EXPECT_NEAR(order, 2, 0.2);
    for (Real order : getOrders("BDF2, pressure", errors.pressure))
      EXPECT_GT(order, 1.4);
    const Errors euler = solveVortices<2>({{16, 10}, {16, 20}}, {.convection = 0});
    EXPECT_LT(getOrders("backward Euler, control", euler.velocity).back(), 1.1);
    const Errors lagged = solveVortices<2>({{16, 10}, {16, 20}}, {.order = 2});
    EXPECT_LT(getOrders("lagged subscale, control", lagged.velocity).back(), 1.1);
  }

  /// @brief Orders of P2/P1 with a step proportional to h^(3/2).
  TEST(Copos_ExactFlow, VorticesInSpaceWithTaylorHood)
  {
    const std::vector<std::array<size_t, 2>> resolutions{{4, 8}, {8, 23}, {16, 64}};
    const Errors errors = solveVortices<2>(resolutions, {.order = 2, .convection = 0});
    for (Real order : getOrders("P2/P1, velocity", errors.velocity))
      EXPECT_GT(order, 2.6);
    for (Real order : getOrders("P2/P1, pressure", errors.pressure))
      EXPECT_GT(order, 1.9);
    const Errors control = solveVortices<2>(resolutions, {.convection = 0});
    EXPECT_LT(getOrders("backward Euler, control", control.velocity).back(), 2);
  }

  /**
   * @brief Flow of a plane channel under the gradient G cos(omega t).
   *
   * With lambda^2 = i omega rho / mu the velocity is the real part of
   * G/(i omega rho) (1 - cosh(lambda (y - 1/2)) / cosh(lambda/2)) exp(i omega t).
   */
  ExactFlow<2> makePulsatileChannel(Real length)
  {
    using Complex = std::complex<Real>;
    constexpr Real rho = 1.3, mu = 0.13, omega = 6, gradient = 8;
    const Complex imaginary(0, 1);
    const Complex lambda = std::sqrt(imaginary * omega * rho / mu);
    const Complex scale = gradient / (imaginary * omega * rho);
    return {rho, [](Real) { return mu; },
      [=](const Point& x, Real t) {
        Vector u(2);
        u(0) = std::real(scale * std::exp(imaginary * omega * t) *
          (Real(1) - std::cosh(lambda * (x(1) - 0.5)) / std::cosh(lambda / Real(2))));
        u(1) = 0;
        return u;
      },
      [=](const Point& x, Real t) {
        Matrix g(2, 2);
        g(0, 0) = g(1, 0) = g(1, 1) = 0;
        g(0, 1) = -std::real(scale * std::exp(imaginary * omega * t) * lambda *
          std::sinh(lambda * (x(1) - 0.5)) / std::cosh(lambda / Real(2)));
        return g;
      },
      [=](const Point& x, Real t) {
        return gradient * std::cos(omega * t) * (length - x(0));
      }};
  }

  /// @brief Errors at t = 1/2 for the given cells along and across, and steps.
  Errors solvePulse(
    const std::vector<std::array<size_t, 3>>& resolutions, const Scheme& scheme = {})
  {
    Errors errors;
    for (const auto& [length, n, steps] : resolutions)
    {
      const auto exact = makePulsatileChannel(Real(length) / n);
      FixedMeshFlow<2> flow(exact, makeChannelMesh(n, length), 0.5 / steps, scheme);
      advanceChannel(flow, steps);
      errors.add(flow);
    }
    return errors;
  }

  TEST(Copos_ExactFlow, PulsatileChannelInSpace)
  {
    const Errors errors = solvePulse({{2, 8, 8}, {4, 16, 32}, {8, 32, 128}});
    for (Real order : getOrders("pulse, velocity", errors.velocity))
      EXPECT_GT(order, 1.8);
    for (Real order : getOrders("pulse, pressure", errors.pressure))
      EXPECT_GT(order, 1.8);
  }

  TEST(Copos_ExactFlow, PulsatileChannelInTime)
  {
    const std::vector<std::array<size_t, 3>> steps{{4, 64, 8}, {4, 64, 16}, {4, 64, 32}};
    const Errors errors = solvePulse(steps);
    for (Real order : getOrders("time, velocity", errors.velocity))
      EXPECT_NEAR(order, 1, 0.1);
    for (Real order : getOrders("time, pressure", errors.pressure))
      EXPECT_NEAR(order, 1, 0.1);
    // Half of the inertia is a fluid of half the density: nothing converges.
    const Errors control = solvePulse(steps, {.inertia = 0.5});
    EXPECT_LT(getOrders("time, control", control.velocity).back(), 0.3);
  }

  /// @brief Steady parabola under the pressure gradient G.
  ExactFlow<2> makeParabola(Real length)
  {
    constexpr Real rho = 1.3, mu = 0.13, gradient = 1.5;
    return {rho, [](Real) { return mu; },
      [](const Point& x, Real) {
        Vector u(2);
        u(0) = gradient / (2 * mu) * x(1) * (1 - x(1));
        u(1) = 0;
        return u;
      },
      [](const Point& x, Real) {
        Matrix g(2, 2);
        g(0, 0) = g(1, 0) = g(1, 1) = 0;
        g(0, 1) = gradient / (2 * mu) * (1 - 2 * x(1));
        return g;
      },
      [=](const Point& x, Real) { return gradient * (length - x(0)); }};
  }

  TEST(Copos_ExactFlow, FlowRateOfTheParabola)
  {
    std::vector<Real> errors;
    for (size_t n : {8, 16, 32})
    {
      const auto exact = makeParabola(Real(4) / n);
      FixedMeshFlow<2> flow(exact, makeChannelMesh(n), 2);
      advanceChannel(flow, 20);
      const auto getRate = [&](const auto& velocity) {
        return integrate(flow.mesh, DataOrder, velocity);
      };
      const Real rate =
        getRate([&](const IntegrationPoint& ip) { return flow.u.getValue(ip)(0); });
      const Real reference = getRate(
        [&](const IntegrationPoint& ip) { return exact.velocity(ip.getPoint(), 0)(0); });
      errors.push_back(1 - rate / reference);
      // The nodal interpolant of the parabola carries 1 - 1/n^2 of its flow rate.
      EXPECT_NEAR(errors.back() * n * n, 1, 0.01);
    }
    for (Real order : getOrders("flow rate", errors))
      EXPECT_NEAR(order, 2, 0.05);
  }

  /**
   * @brief The pressure stays affine when the steady channel advances.
   *
   * The pressure term is addPressureStabilization, the one of the atrium with
   * degree one. The projection of a constant gradient is the gradient, so the
   * term vanishes at each step. Control: without the projection it pulls the
   * gradient towards zero.
   *
   * The projections of the components share one solution vector. If a component
   * starts from the solution of the previous one and its load is 1e4 times
   * smaller, PETSc stops at once with KSP_DIVERGED_DTOL and the component keeps
   * the values of the previous one: the error then jumps from 1e-6 to 4e-3 in
   * the second step.
   */
  TEST(Copos_ExactFlow, SteadyPressureStaysAffine)
  {
    constexpr size_t n = 32;
    const auto exact = makeParabola(1);
    FixedMeshFlow<2> flow(exact, makeUnitBox<2>(n), 2);
    for (int i = 0; i < 6; ++i)
    {
      advanceChannel(flow, 1);
      std::cout << "steady pressure: error " << flow.getPressureError() << std::endl;
      EXPECT_LT(flow.getPressureError(), 1e-5);
    }

    FixedMeshFlow<2> control(exact, makeUnitBox<2>(n), 2, {.pressureProjection = false});
    for (int i = 0; i < 6; ++i)
      advanceChannel(control, 1);
    std::cout << "steady pressure: control " << control.getPressureError() << std::endl;
    EXPECT_GT(control.getPressureError(), 1e-3);
  }

  /// @brief The solution of Ethier and Steinman with a = pi/4 and d = pi/2.
  ExactFlow<3> makeBeltrami()
  {
    constexpr Real rho = 1.3, mu = 0.1;
    const Real a = Math::Constants::pi() / 4, d = Math::Constants::pi() / 2;
    const auto decay = [=](Real t) { return std::exp(-mu / rho * d * d * t); };
    return {rho, [](Real) { return mu; },
      [=](const Point& x, Real t) {
        Vector u(3);
        for (int i = 0; i < 3; ++i)
        {
          const Real r = x(i), s = x((i + 1) % 3), z = x((i + 2) % 3);
          u(i) = -a * decay(t) *
            (std::exp(a * r) * std::sin(a * s + d * z) +
              std::exp(a * z) * std::cos(a * r + d * s));
        }
        return u;
      },
      [=](const Point& x, Real t) {
        Matrix g(3, 3);
        for (int i = 0; i < 3; ++i)
        {
          const int j = (i + 1) % 3, k = (i + 2) % 3;
          const Real r = x(i), s = x(j), z = x(k);
          const Real f = -a * decay(t);
          const Real er = std::exp(a * r), ez = std::exp(a * z);
          g(i, i) = f * a * (er * std::sin(a * s + d * z) - ez * std::sin(a * r + d * s));
          g(i, j) =
            f * (a * er * std::cos(a * s + d * z) - d * ez * std::sin(a * r + d * s));
          g(i, k) =
            f * (d * er * std::cos(a * s + d * z) + a * ez * std::cos(a * r + d * s));
        }
        return g;
      },
      [=](const Point& x, Real t) {
        Real sum = 0;
        for (int i = 0; i < 3; ++i)
        {
          const Real r = x(i), s = x((i + 1) % 3), z = x((i + 2) % 3);
          sum += std::exp(2 * a * r) +
            2 * std::sin(a * r + d * s) * std::cos(a * z + d * r) * std::exp(a * (s + z));
        }
        return -rho * a * a / 2 * decay(t) * decay(t) * sum;
      }};
  }

  TEST(Copos_ExactFlow, Beltrami)
  {
    const auto exact = makeBeltrami();
    Errors errors;
    for (size_t n : {4, 8})
    {
      const size_t steps = n * n / 8;
      FixedMeshFlow<3> flow(exact, makeUnitBox<3>(n), 0.25 / steps);
      for (size_t i = 0; i < steps; ++i)
      {
        flow.step({getFace(0, false), getFace(1, false), getFace(1, true),
                    getFace(2, false), getFace(2, true)},
          {getFace(0, true)});
      }
      errors.add(flow);
    }
    EXPECT_GT(getOrders("beltrami, velocity", errors.velocity).back(), 1.8);
    EXPECT_GT(getOrders("beltrami, pressure", errors.pressure).back(), 1.8);
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief The explicit couplings on one mode of a tube full of fluid.
 *
 * In a mode of the interface the fluid is a mass with friction, and the wall a mass with
 * a spring, all per area:
 *
 *   m_f u' + c u = f - lambda,   m_s w' + k d = lambda,   d' = w,   u = w,
 *
 * with f the load on the fluid. The mass of the fluid is fifty times that of the wall,
 * as in a long wave of a coronary artery, so a coupling without the Robin conditions
 * blows up when the step resolves the mode. Both sides use the implicit Euler scheme. One
 * test has the Newmark scheme of the solvers in the wall.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "Copos/Coronary/Newmark.h"
#include "Copos/Coupling/ExplicitCoupling.h"

using namespace Copos::Coupling;
using Rodin::Real;

namespace
{
  constexpr Real FluidMass = 26;     // kg/m^2
  constexpr Real FluidFriction = 1;  // Pa s/m
  constexpr Real WallMass = 0.53;    // kg/m^2
  constexpr Real Stiffness = 1.2e8;  // Pa/m
  constexpr Real Impedance = 2.1e4;  // Pa s/m
  constexpr Real Duration = 0.4;     // s
  constexpr Real LargestLoad = 2000; // Pa

  constexpr std::array Schemes{Scheme::Robin, Scheme::Theta};

  /// @brief State of the two sides.
  struct State
  {
    Real d = 0, w = 0, u = 0;
    Real lambda = 0; ///< Traction of the fluid on the wall.
  };

  /// @brief Load that starts and ends at rest.
  Real getLoad(Real t)
  {
    const Real s = std::sin(std::numbers::pi * t / Duration);
    return LargestLoad * s * s;
  }

  /// @brief Velocity of the wall that takes `load` and has a Robin term.
  Real solveWall(const State& old, Real load, Real alpha, Real dt)
  {
    return (WallMass * old.w / dt - Stiffness * old.d + load) /
      (WallMass / dt + Stiffness * dt + alpha);
  }

  /// @brief Velocity of the fluid that takes `load` and has a Robin term.
  Real solveFluid(Real u, Real load, Real alpha, Real dt)
  {
    return (FluidMass * u / dt + load) / (FluidMass / dt + FluidFriction + alpha);
  }

  /// @brief Makes one step with the coupling of COPOS.
  State advance(const ExplicitCoupling& coupling, const State& old, Real load, Real dt)
  {
    const Real alpha = coupling.getCoefficient();
    State state = old;
    coupling.advance(
      [&] {
        const Real last = state.d;
        const Real push = alpha * state.u + state.lambda;
        state.w = solveWall(old, push, alpha, dt);
        state.d = old.d + dt * state.w;
        return std::abs(state.d - last) / std::abs(state.d);
      },
      [] {}, [&] { state.lambda += alpha * (state.u - state.w); },
      [&] {
        const Real push = load + alpha * state.w - state.lambda;
        state.u = solveFluid(old.u, push, alpha, dt);
      });
    return state;
  }

  /// @brief Makes one step of the two sides together.
  State advanceTogether(const State& old, Real load, Real dt)
  {
    State state;
    state.w = ((FluidMass * old.u + WallMass * old.w) / dt - Stiffness * old.d + load) /
      ((FluidMass + WallMass) / dt + FluidFriction + Stiffness * dt);
    state.u = state.w;
    state.d = old.d + dt * state.w;
    return state;
  }

  /// @brief Largest errors of a run.
  struct Errors
  {
    Real displacement = 0; ///< Over the largest displacement.
    Real slip = 0;         ///< Difference of the velocities, over the largest one.
  };

  /// @brief Compares a coupling with the two sides solved together, with the same step.
  Errors getErrors(const Parameters& parameters, Real dt)
  {
    const ExplicitCoupling coupling(parameters, Impedance);
    State split, whole;
    Errors errors;
    Real d = 0, w = 0;
    for (int n = 1; n <= std::lround(Duration / dt); ++n)
    {
      split = advance(coupling, split, getLoad(n * dt), dt);
      whole = advanceTogether(whole, getLoad(n * dt), dt);
      errors.displacement = std::max(errors.displacement, std::abs(split.d - whole.d));
      errors.slip = std::max(errors.slip, std::abs(split.u - split.w));
      d = std::max(d, std::abs(whole.d));
      w = std::max(w, std::abs(whole.w));
    }
    return {errors.displacement / d, errors.slip / w};
  }

  /**
   * @brief Energy of the two sides and of the interface.
   *
   * With Scheme::Theta it is that of Lemma 4.1 of He, Wick, Yue and Zheng, and with
   * Scheme::Robin that of Burman, Durst, Fernandez, Guzman and Ruz.
   */
  Real getEnergy(Scheme scheme, const State& state, Real alpha, Real dt)
  {
    const Real sides = 0.5 *
      (FluidMass * state.u * state.u + WallMass * state.w * state.w +
        Stiffness * state.d * state.d);
    if (scheme == Scheme::Theta)
    {
      const Real datum = alpha * state.u + state.lambda;
      return sides + dt * datum * datum / (4 * alpha);
    }
    return sides + 0.5 * dt * alpha * state.u * state.u +
      0.5 * dt * state.lambda * state.lambda / alpha;
  }

  constexpr std::array TimeSteps{1e-2, 1e-3, 1e-4, 1e-5};
  constexpr std::array Scales{1e-3, 1e-1, 1.0, 1e1, 1e3};

  TEST(Copos_ExplicitCoupling, EnergyNeverGrows)
  {
    for (const Scheme scheme : Schemes)
    {
      for (const Real dt : TimeSteps)
      {
        for (const Real scale : Scales)
        {
          const ExplicitCoupling coupling(
            {.scheme = scheme, .scale = scale, .iterations = 1}, Impedance);
          const Real alpha = coupling.getCoefficient();
          // The wall is released from a deformed position.
          State state{.d = 1e-4, .w = 0.02, .u = -0.01, .lambda = 500};
          Real energy = getEnergy(scheme, state, alpha, dt);
          for (int n = 0; n < 500; ++n)
          {
            state = advance(coupling, state, 0, dt);
            const Real next = getEnergy(scheme, state, alpha, dt);
            ASSERT_LE(next, energy * (1 + 1e-12))
              << getName(scheme) << ", dt " << dt << ", scale " << scale;
            energy = next;
          }
        }
      }
    }
  }

  /**
   * @brief Largest energy of a released Newmark wall in many steps, over the first one.
   * @param[in] fluidMass Mass of the fluid (kg/m^2).
   * @param[in] stiffness Stiffness of the wall (Pa/m).
   */
  Real getNewmarkPeak(Scheme scheme, Real gamma, std::size_t iterations, Real fluidMass,
    Real stiffness, Real scale, Real dt)
  {
    const auto [beta, _] = Copos::Coronary::getNewmarkParameters(gamma);
    const ExplicitCoupling coupling(
      {.scheme = scheme, .scale = scale, .iterations = iterations, .tolerance = 0},
      Impedance);
    const Real alpha = coupling.getCoefficient();
    const Real inertia = WallMass / (beta * dt * dt);
    Real d = 1e-4, v = 0, a = 0, u = 0, lambda = 0;
    const auto getSize = [&] {
      const Real datum = alpha * u + lambda;
      return fluidMass * u * u + WallMass * (v * v + dt * dt * a * a) +
        stiffness * d * d + dt / alpha * (datum * datum + lambda * lambda);
    };
    const Real first = getSize();
    Real peak = 1;
    for (int n = 0; n < 400 && peak < 1e6; ++n)
    {
      const Real dOld = d, uOld = u;
      const Real predictor = d + dt * v + dt * dt * (0.5 - beta) * a;
      Real w = 0;
      coupling.advance(
        [&] {
          d = (inertia * predictor + alpha * (u + dOld / dt) + lambda) /
            (inertia + stiffness + alpha / dt);
          w = (d - dOld) / dt;
          return Real(1);
        },
        [] {}, [&] { lambda += alpha * (u - w); },
        [&] {
          u = (fluidMass * uOld / dt + alpha * w - lambda) / (fluidMass / dt + alpha);
        });
      const Real last = a;
      a = (d - predictor) / (beta * dt * dt);
      v += dt * ((1 - gamma) * last + gamma * a);
      peak = std::max(peak, getSize() / first);
    }
    return peak;
  }

  TEST(Copos_ExplicitCoupling, NewmarkWallStaysBounded)
  {
    for (const Scheme scheme : Schemes)
    {
      for (const std::size_t iterations : {1, 2, 3, 6})
      {
        for (const Real mass : {1e-1, 1e1, 1e3})
        {
          for (const Real stiffness : {1e4, 1e6, 1e8, 1e10})
          {
            for (const Real scale : {0.1, 1.0, 10.0})
            {
              for (const Real dt : {4e-3, 1e-3, 1e-4})
              {
                EXPECT_LT(getNewmarkPeak(scheme, getSmallestNewmarkGamma(scheme),
                            iterations, mass, stiffness, scale, dt),
                  20)
                  << getName(scheme) << ", " << iterations << " iterations, mass " << mass
                  << ", stiffness " << stiffness << ", scale " << scale << ", dt " << dt;
              }
            }
          }
        }
      }
    }
  }

  // Control: the Newmark scheme without damping is not enough for Theta.
  TEST(Copos_ExplicitCoupling, ThetaNeedsADampedWall)
  {
    EXPECT_GT(getNewmarkPeak(Scheme::Theta, 0.5, 1, 1e3, 1e4, 1, 1e-4), 1e5);
  }

  // Control: with two iterations the damping is not enough if the fluid is very light.
  TEST(Copos_ExplicitCoupling, ThetaMayGrowWithTwoIterations)
  {
    constexpr Real Mass = 7e-4, Stiff = 3.1e6, Scale = 0.04, Dt = 1e-4;
    EXPECT_GT(getNewmarkPeak(Scheme::Theta, 1.0, 2, Mass, Stiff, Scale, Dt), 20);
    EXPECT_LT(getNewmarkPeak(Scheme::Theta, 1.0, 1, Mass, Stiff, Scale, Dt), 20);
    EXPECT_LT(getNewmarkPeak(Scheme::Robin, 0.5, 2, Mass, Stiff, Scale, Dt), 20);
  }

  // Why the wall of Theta has to be damped: its interface does not absorb any energy.
  TEST(Copos_ExplicitCoupling, OnlyRobinAbsorbsEnergyInTheInterface)
  {
    constexpr Real Alpha = 3, Wall = 0.7, Fluid = -0.4; // velocities at the end
    const State old{.u = 0.2, .lambda = 5};
    for (const Scheme scheme : Schemes)
    {
      const ExplicitCoupling coupling(
        {.scheme = scheme, .coefficient = Alpha, .iterations = 1}, 1);
      State state = old;
      const Real wallTraction = old.lambda + Alpha * (old.u - Wall);
      coupling.advance(
        [&] {
          state.w = Wall;
          return Real(1);
        },
        [] {}, [&] { state.lambda += Alpha * (state.u - state.w); },
        [&] { state.u = Fluid; });

      const Real power = wallTraction * state.w - state.lambda * state.u;
      // Without masses and with a unit step, only the energy of the interface is left.
      const auto getStored = [&](const State& s) {
        const Real datum = Alpha * s.u + s.lambda;
        return scheme == Scheme::Theta
          ? datum * datum / (4 * Alpha)
          : (s.lambda * s.lambda + Alpha * Alpha * s.u * s.u) / (2 * Alpha);
      };
      const Real slip = Wall - old.u;
      const Real absorbed = scheme == Scheme::Theta ? 0 : 0.5 * Alpha * slip * slip;
      EXPECT_NEAR(power, getStored(old) - getStored(state) - absorbed, 1e-12)
        << getName(scheme);
    }
  }

  // Equations (3.8) to (3.10) of the article, which solves the fluid first and keeps
  // theta. The wall of COPOS at a step is that of the article at the step before.
  TEST(Copos_ExplicitCoupling, ThetaIsTheMethodOfTheArticle)
  {
    constexpr Real Dt = 1e-3;
    const ExplicitCoupling coupling(
      {.scheme = Scheme::Theta, .iterations = 1}, Impedance);
    const Real alpha = coupling.getCoefficient();

    State state{.d = 1e-5, .w = 0.01, .u = -0.02, .lambda = 300};
    State article = state;
    article.w = solveWall(state, alpha * state.u + state.lambda, alpha, Dt);
    article.d = state.d + Dt * article.w;
    Real theta = 2 * alpha * article.w - (alpha * state.u + state.lambda);
    for (int n = 1; n <= 200; ++n)
    {
      const Real load = getLoad(n * Dt);
      state = advance(coupling, state, load, Dt);
      ASSERT_NEAR(state.d, article.d, 1e-12);

      article.u = solveFluid(article.u, load + theta, alpha, Dt);
      ASSERT_NEAR(state.u, article.u, 1e-9);
      article.w = solveWall(article, 2 * alpha * article.u - theta, alpha, Dt);
      article.d += Dt * article.w;
      theta += 2 * alpha * (article.w - article.u);
    }
  }

  TEST(Copos_ExplicitCoupling, ErrorsAreOfFirstOrder)
  {
    for (const Scheme scheme : Schemes)
    {
      const Parameters parameters{.scheme = scheme, .iterations = 1};
      const Errors coarse = getErrors(parameters, 1e-3);
      const Errors fine = getErrors(parameters, 5e-4);
      EXPECT_GT(coarse.displacement / fine.displacement, 1.8) << getName(scheme);
      EXPECT_GT(coarse.slip / fine.slip, 1.8) << getName(scheme);
      EXPECT_LT(fine.displacement, 1e-2) << getName(scheme);
    }
  }

  // The blood crosses the wall by the slip, so this is the error of the volume.
  TEST(Copos_ExplicitCoupling, ThetaHalvesTheSlip)
  {
    for (const Real scale : {1.0, 10.0})
    {
      const Real robin =
        getErrors({.scheme = Scheme::Robin, .scale = scale, .iterations = 1}, 1e-3).slip;
      const Real theta =
        getErrors({.scheme = Scheme::Theta, .scale = scale, .iterations = 1}, 1e-3).slip;
      EXPECT_NEAR(robin / theta, 2, 0.1) << "scale " << scale;
    }
  }

  TEST(Copos_ExplicitCoupling, IterationsReachTheCoupledSolution)
  {
    for (const Scheme scheme : Schemes)
    {
      const Parameters parameters{
        .scheme = scheme, .scale = 3, .iterations = 500, .tolerance = 1e-14};
      const Errors errors = getErrors(parameters, 1e-3);
      EXPECT_LT(errors.displacement, 1e-9) << getName(scheme);
      EXPECT_LT(errors.slip, 1e-6) << getName(scheme);
    }
  }

  // The wall comes to its place by halves, and the mesh and the fluid copy what they
  // follow. Control: a step that ends right after the last wall keeps the mesh of the wall
  // before.
  TEST(Copos_ExplicitCoupling, FluidFollowsTheLastWall)
  {
    constexpr Real Tolerance = 1e-3;
    constexpr Real LeastGap = 0.25 * Tolerance;
    constexpr std::size_t MostIterations = 50;
    for (const Scheme scheme : Schemes)
    {
      const ExplicitCoupling coupling(
        {.scheme = scheme, .iterations = MostIterations, .tolerance = Tolerance},
        Impedance);
      Real wall = 0, mesh = 0, fluid = 0, step = 1;
      std::size_t fluids = 0;
      const auto report = coupling.advance(
        [&] {
          step /= 2;
          wall += step;
          return step / wall;
        },
        [&] { mesh = wall; }, [] {},
        [&] {
          fluid = mesh;
          ++fluids;
        });
      EXPECT_LT(report.iterations, MostIterations) << getName(scheme);
      EXPECT_LT(report.change, Tolerance) << getName(scheme);
      EXPECT_EQ(fluids, report.iterations) << getName(scheme);
      EXPECT_EQ(mesh, wall) << getName(scheme);
      EXPECT_EQ(fluid, wall) << getName(scheme);
    }

    Real wall = 0, mesh = 0, step = 1;
    for (std::size_t iteration = 1; iteration <= MostIterations; ++iteration)
    {
      step /= 2;
      wall += step;
      if (iteration > 1 && step / wall < Tolerance)
        break;
      mesh = wall;
    }
    EXPECT_GT(wall - mesh, LeastGap);
  }

  // Control: the mass of the fluid is what makes this problem hard.
  TEST(Copos_ExplicitCoupling, DirichletNeumannBlowsUp)
  {
    constexpr Real Dt = 1e-4;
    State state{.d = 1e-4};
    for (int n = 0; n < 100 && std::abs(state.d) < 1; ++n)
    {
      const State old = state;
      state.w = solveWall(old, old.lambda, 0, Dt);
      state.d = old.d + Dt * state.w;
      state.u = state.w;
      state.lambda = -FluidMass * (state.u - old.u) / Dt - FluidFriction * state.u;
    }
    EXPECT_GT(std::abs(state.d), 1);
  }

  // The response of a wall in a step goes from its inertia to its impedance.
  TEST(Copos_ExplicitCoupling, WallResponseHasTheTwoLimits)
  {
    constexpr Real Rho = 1000, Modulus = 1.2e7, Spring = 1e6;
    for (const Real beta : {0.25, 1.0})
    {
      constexpr Real Thin = 1e-5, Thick = 10, Dt = 1e-3;
      EXPECT_NEAR(getWallResponse(Rho, Modulus, Thin, Spring, Dt, beta) /
          (Rho * Thin / (beta * Dt) + Spring * Dt),
        1, 1e-4);
      EXPECT_NEAR(getWallResponse(Rho, Modulus, Thick, 0, Dt, beta) /
          std::sqrt(Rho * Modulus / beta),
        1, 1e-12);
    }
  }

  // With that coefficient Theta gives the coupled step in two iterations, and Robin
  // halves the error in each one, for any fluid. Control: another coefficient.
  TEST(Copos_ExplicitCoupling, WallResponseIsTheBestCoefficientOfTheta)
  {
    constexpr Real Dt = 1e-3, Thickness = 5e-4, Load = 1000;
    // A modulus so large that the waves cross the wall in no time.
    const Real response =
      getWallResponse(WallMass / Thickness, 1e15, Thickness, Stiffness, Dt);
    const State old{.d = 1e-5, .w = 0.01, .u = -0.02, .lambda = 300};
    const Real exact = advanceTogether(old, Load, Dt).d;
    const auto getError = [&](Scheme scheme, Real alpha, std::size_t iterations) {
      const ExplicitCoupling coupling({.scheme = scheme,
                                        .coefficient = alpha,
                                        .iterations = iterations,
                                        .tolerance = 0},
        0);
      return std::abs(advance(coupling, old, Load, Dt).d - exact);
    };
    const Real first = getError(Scheme::Theta, response, 1);
    EXPECT_LT(getError(Scheme::Theta, response, 2), 1e-6 * first);
    EXPECT_GT(getError(Scheme::Theta, 0.3 * response, 2), 1e-2 * first);
    EXPECT_NEAR(
      getError(Scheme::Robin, response, 6) / getError(Scheme::Robin, response, 5), 0.5,
      1e-6);
  }

  TEST(Copos_ExplicitCoupling, WrongDataThrow)
  {
    EXPECT_THROW(getScheme("Theta "), std::invalid_argument);
    for (const Scheme scheme : Schemes)
      EXPECT_EQ(getScheme(getName(scheme)), scheme);
    EXPECT_THROW(ExplicitCoupling({}, 0), std::invalid_argument);
    EXPECT_THROW(ExplicitCoupling({}, NAN), std::invalid_argument);
    EXPECT_EQ(ExplicitCoupling({.coefficient = 5}, 0).getCoefficient(), 5);
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MultistepCouplingTest.cpp
 * @brief A fluid and a wall with BDF2 on both sides: one mode of a tube, and a membrane.
 *
 * The interface has one velocity @f$ u = \dot d @f$ and one traction @f$ \lambda @f$,
 * @f[
 *   M \dot u + R u = -\lambda , \qquad m \ddot d + k d = \lambda ,
 * @f]
 * so @f$ (m + M) \ddot d + R \dot d + k d = 0 @f$ has a solution in closed form. The step
 * is the one of MultistepInteraction.h: BackwardWall and BackwardDifferences, the Robin
 * conditions of ExplicitCoupling from extrapolated data, and InterfaceAcceleration.
 *
 * - Iterated until convergence the error has order two. Control: BDF1, of order one.
 * - The G-norm of the three energies, @f$ m |v|^2 + M |u|^2 + k |d|^2 @f$, never grows
 *   for any step. It is a theorem: both sides use the same velocity. Control: BDF3, which
 *   is not A-stable, with an undamped mode.
 * - One solve of each side in a step, with the extrapolated data, leaves an error of
 *   order one and explodes. Two solves give order two, but then the energy may grow a
 *   little in some steps: only the converged iterations keep the theorem.
 *
 * Membrane does the same with finite elements: MultistepInteraction.h, P2/P1, a box of
 * fluid at rest and an elastic bottom as dense as the fluid that starts with a velocity.
 * Nothing outside works, and the G-norm of the energy falls in each step. The theorem does
 * not cover it, because the wall is not linear, the mesh moves and the box is open: this
 * is a measurement. Control: one solve of each side. The energy at the end is the same
 * with a Robin coefficient ten times larger.
 */

#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "Copos/Coronary/BackwardWall.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/InterfaceAcceleration.h"
#include "Copos/Run/BackwardDifferences.h"

#include "../Maximum.h"
#include "MultistepInteraction.h"

using namespace Copos::Benchmarks;
using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief A field with one value, with the operations that BackwardWall uses.
  struct Mode
  {
    Real value = 0;

    Mode& operator*=(Real factor)
    {
      value *= factor;
      return *this;
    }

    Mode& operator-=(const Mode& other)
    {
      value -= other.value;
      return *this;
    }

    Mode& axpy(Real factor, const Mode& other)
    {
      value += factor * other.value;
      return *this;
    }
  };

  /// @brief Coefficients of the two sides.
  struct Tube
  {
    Real blood = 50; ///< M.
    Real resistance = 5; ///< R.
    Real wall = 1; ///< m.
    Real stiffness = 2000; ///< k.

    /// @brief Displacement at a time, released from one at rest.
    Real getDisplacement(Real t) const
    {
      const Real mass = blood + wall, decay = resistance / (2 * mass);
      const Real omega = std::sqrt(stiffness / mass - decay * decay);
      return std::exp(-decay * t) *
        (std::cos(omega * t) + decay / omega * std::sin(omega * t));
    }
  };

  /// @brief Scheme of a run.
  struct Setting
  {
    size_t order = 2;
    size_t iterations = 20;
    Real coefficient = 1; ///< Over the geometric mean of the impedances.
    bool accelerates = true;
  };

  /// @brief What a run gives.
  struct Result
  {
    Real displacement = 0;
    Real growth = 0; ///< Largest relative growth of the G-norm in a step.
    Real iterations = 0; ///< Mean per step.
  };

  /// @brief G-norm of BDF2 over twice, |a|^2 at rest.
  Real getNorm(Real value, Real old)
  {
    return 1.5 * value * value - 0.5 * old * old + (value - old) * (value - old);
  }

  /**
   * @brief Releases the wall and advances the two sides.
   * @param[in] tube Coefficients.
   * @param[in] dt Step.
   * @param[in] steps Number of steps.
   * @param[in] setting Scheme.
   */
  Result run(const Tube& tube, Real dt, size_t steps, const Setting& setting)
  {
    using Copos::Coupling::InterfaceAcceleration;
    Copos::Coronary::BackwardWall<Mode> wall(setting.order, Mode{1});
    Copos::Run::BackwardDifferences scheme(setting.order);
    std::vector<Real> velocities(setting.order, 0);
    // The accelerations at the start are equal on both sides.
    const Real first = tube.stiffness * tube.blood / (tube.wall + tube.blood);
    std::vector<Real> tractions(setting.order, first);
    const Copos::Coupling::ExplicitCoupling coupling(
      {.coefficient = setting.coefficient *
          std::sqrt(
            (tube.blood / dt + tube.resistance) * (tube.wall / dt + tube.stiffness * dt)),
        .iterations = setting.iterations,
        .tolerance = 1e-12},
      1);
    const Real alpha = coupling.getCoefficient();
    InterfaceAcceleration acceleration(4);

    Result result;
    Real displacement = 1, energy = tube.stiffness;
    for (size_t i = 0; i < steps; ++i)
    {
      scheme.setStep(dt);
      wall.beginStep(dt);
      acceleration.beginStep();
      const auto extrapolation = scheme.getExtrapolation();
      const auto history = scheme.getHistory();
      const Real massStep = scheme.getMassStep();
      Real traction = 0, fluid = 0, past = 0;
      for (size_t k = 0; k < history.size(); ++k)
      {
        traction += extrapolation[k] * tractions[k];
        fluid += extrapolation[k] * velocities[k];
        past += history[k] * velocities[k];
      }
      InterfaceAcceleration::Vector iterate(2);
      iterate << traction, alpha * fluid;
      displacement = wall.getDisplacementPredictor().value;
      Real u = fluid, last = 0;
      const auto report = coupling.advance(
        [&] {
          last = displacement;
          wall.update({displacement});
          const Real residual = tube.wall * wall.getAcceleration().value +
            tube.stiffness * displacement + alpha * (wall.getVelocity().value - fluid) -
            traction;
          displacement -= residual /
            (tube.wall / (massStep * massStep) + tube.stiffness + alpha / massStep);
          wall.update({displacement});
          return std::abs(displacement - last);
        },
        [] {},
        [&] {
          const Real slip = u - wall.getVelocity().value;
          InterfaceAcceleration::Vector output(2);
          output << traction + alpha * slip, alpha * u;
          iterate = setting.accelerates ? acceleration.advance(iterate, output) : output;
          traction = iterate(0);
          fluid = iterate(1) / alpha;
        },
        [&] {
          u =
            (tube.blood / massStep * past + alpha * wall.getVelocity().value - traction) /
            (tube.blood / massStep + tube.resistance + alpha);
        });

      const Real next =
        tube.wall * getNorm(wall.getVelocity().value, wall.getOldVelocity().value) +
        tube.blood * getNorm(u, velocities[0]) +
        tube.stiffness * getNorm(displacement, wall.getOldDisplacement().value);
      result.growth = Maximum{}(result.growth, (next - energy) / tube.stiffness);
      result.iterations += Real(report.iterations) / steps;
      energy = next;
      velocities.insert(velocities.begin(), u);
      velocities.pop_back();
      tractions.insert(tractions.begin(), traction);
      tractions.pop_back();
      scheme.advance();
      wall.advance({displacement});
    }
    result.displacement = displacement;
    return result;
  }

  /// @brief Observed order between the last two steps at t = 1.
  Real getOrder(const Setting& setting)
  {
    const Tube tube;
    Real last = 0, order = 0;
    std::cout << "BDF" << setting.order << ", " << setting.iterations
              << " iterations: errors";
    for (size_t steps : {50, 100, 200, 400})
    {
      const Result result = run(tube, Real(1) / steps, steps, setting);
      const Real error = std::abs(result.displacement - tube.getDisplacement(1));
      std::cout << ' ' << error << " (" << result.iterations << " iterations)";
      order = std::log2(last / error);
      last = error;
    }
    std::cout << ", order " << order << std::endl;
    return order;
  }

  TEST(Copos_MultistepCoupling, SecondOrder)
  {
    EXPECT_NEAR(getOrder({}), 2, 0.1);
    EXPECT_NEAR(getOrder({.order = 1}), 1, 0.1);
  }

  TEST(Copos_MultistepCoupling, EnergyOnlyFalls)
  {
    constexpr Real Rounding = 1e-9;
    for (const Real blood : {0.01, 1.0, 50.0})
    {
      for (const Real dt : {1e-3, 1e-2, 0.1, 1.0, 10.0})
      {
        const Tube tube{.blood = blood, .resistance = 0};
        EXPECT_LT(run(tube, dt, 500, {}).growth, Rounding)
          << "blood " << blood << ", step " << dt;
      }
    }
    // The largest amplification of BDF3 is near omega dt = 1.
    const Tube tube{.resistance = 0};
    const Real omega = std::sqrt(tube.stiffness / (tube.wall + tube.blood));
    EXPECT_GT(run(tube, 1 / omega, 500, {.order = 3}).growth, 1);
  }

  TEST(Copos_MultistepCoupling, FewIterations)
  {
    // Extrapolated data and one solve of each side leave an error of order one, and the
    // energy explodes. The second solve recovers the order.
    const Setting once{.iterations = 1}, twice{.iterations = 2};
    EXPECT_LT(getOrder(once), 1.2);
    EXPECT_NEAR(getOrder(twice), 2, 0.1);
    const Tube tube{.resistance = 0};
    const Real growth = run(tube, 0.1, 500, once).growth;
    EXPECT_GT(growth, 1e6);
    std::cout << "largest growth of the energy, two solves:";
    for (const Real dt : {1e-3, 1e-2, 0.1, 1.0})
      std::cout << ' ' << run(tube, dt, 500, twice).growth;
    std::cout << std::endl;
  }

  /// @brief Growth of the energy of a fluid at rest and a membrane that starts to move.
  struct Release
  {
    Real growth = std::numeric_limits<Real>::lowest(); ///< Largest one, relative.
    Real end = 1; ///< Energy at the end over the first one.
    size_t steps = 0;
  };

  /**
   * @brief Releases the elastic bottom of a box of side one, with an open top.
   * @param[in] dt Step.
   * @param[in] coupling Data of the coupling.
   */
  Release releaseMembrane(Real dt, const Copos::Coupling::Parameters& coupling)
  {
    enum Edge : Attribute
    {
      Bottom = 1,
      Side = 2,
      Top = 3
    };
    constexpr size_t Cells = 8, Steps = 30, Order = 6;
    constexpr Real Thickness = 0.1, Speed = 0.05, Explosion = 1e3;
    constexpr WallMaterial Rubber{.density = 1, .shear = 100, .poisson = 0.3};
    using Vector = Math::SpatialVector<Real>;
    using Matrix = Math::SpatialMatrix<Real>;
    using Position = PlaneMesh::Position;
    const auto label = [](const Position& x) -> Attribute {
      constexpr Real Tolerance = 1e-9;
      if (x[0] < Tolerance || x[0] > 1 - Tolerance)
        return Side;
      return std::abs(x[1]) < Tolerance ? Bottom : Top;
    };
    PlaneMesh fluid, solid;
    fluid.addBlock(Cells, Cells,
      [](size_t i, size_t j) { return Position{Real(i) / Cells, Real(j) / Cells}; });
    solid.addBlock(Cells, 1, [](size_t i, size_t j) {
      return Position{Real(i) / Cells, (Real(j) - 1) * Thickness};
    });
    const ExactFlow<2> rest{1, [](Real) { return 1e-3; },
      [](const Point&, Real) { return Vector(Vector::Zero(2)); },
      [](const Point&, Real) {
        Matrix gradient(2, 2);
        gradient.setZero();
        return gradient;
      },
      [](const Point&, Real) { return Real(0); }};
    MultistepInteraction<2> flow(rest, fluid.build(label), solid.build(label), dt,
      {.order = 2, .convection = 0}, Rubber,
      {.interface = Bottom, .clamp = Side, .walls = {Side}, .open = {Top}}, coupling);
    flow.startWall(VectorFunction(size_t(2), [](const Point& x) {
      return Vector{{0, Speed * std::sin(std::numbers::pi * x.x())}};
    }));

    // Twice the elastic energy at a point, for a gradient of the displacement.
    const auto getElastic = [&](const auto& gradient) {
      const Matrix strain =
        0.5 * (gradient + gradient.transpose() + gradient.transpose() * gradient);
      const Real lame = 2 * Rubber.shear * Rubber.poisson / (1 - 2 * Rubber.poisson);
      return 2 * Rubber.shear * strain.squaredNorm() + lame * std::pow(strain.trace(), 2);
    };
    const auto& wall = flow.getWallHistory();
    const auto& d = flow.getDisplacement();
    const MeshType& wallMesh = d.getFiniteElementSpace().getMesh();
    const auto getEnergy = [&](bool isStart) {
      const auto gradient = Jacobian(d),
                 oldGradient = Jacobian(wall.getOldDisplacement());
      const Real solidEnergy =
        integrate(wallMesh, Order, [&](const IntegrationPoint& ip) {
          const Vector old = wall.getOldVelocity().getValue(ip);
          if (isStart)
            return Rubber.density * old.squaredNorm();
          const Vector v = wall.getVelocity().getValue(ip);
          const Matrix f = gradient.getValue(ip), g = oldGradient.getValue(ip);
          return Rubber.density *
            (1.5 * v.squaredNorm() - 0.5 * old.squaredNorm() + (v - old).squaredNorm()) +
            1.5 * getElastic(f) - 0.5 * getElastic(g) + getElastic(Matrix(f - g));
        });
      if (isStart)
        return solidEnergy;
      return solidEnergy + integrate(flow.mesh, Order, [&](const IntegrationPoint& ip) {
        const Vector u = flow.u.getValue(ip);
        const Vector old = flow.history->getVelocity(0).getValue(ip);
        return 1.5 * u.squaredNorm() +
          flow.history->getMotion(ip).ratios[0] *
          ((u - old).squaredNorm() - 0.5 * old.squaredNorm());
      });
    };

    Release result;
    const Real first = getEnergy(true);
    Real energy = first;
    try
    {
      flow.interact(Steps, [&](const auto&) {
        const Real next = getEnergy(false);
        result.growth = Maximum{}(result.growth, (next - energy) / first);
        result.end = next / first;
        ++result.steps;
        energy = next;
        if (!(next < Explosion * first))
          throw std::overflow_error("The energy explodes.");
      });
    }
    catch (const std::exception& error)
    {
      std::cout << error.what() << ' ';
    }
    std::cout << "membrane, step " << dt << ", at most " << coupling.iterations
              << " iterations: largest growth " << result.growth << ", energy at step "
              << result.steps << ' ' << result.end << std::endl;
    return result;
  }

  TEST(Copos_MultistepCoupling, Membrane)
  {
    constexpr Real Coefficient = 10;
    Copos::Coupling::Parameters coupling{
      .coefficient = Coefficient, .iterations = 40, .tolerance = 1e-7};
    std::vector<Real> ends;
    for (const Real dt : {0.1, 0.01})
    {
      const Release result = releaseMembrane(dt, coupling);
      EXPECT_EQ(result.steps, 30);
      EXPECT_LT(result.growth, 0);
      EXPECT_LT(result.end, 1);
      ends.push_back(result.end);
    }
    // The coefficient of the iterations does not change what they converge to.
    coupling.coefficient *= 10;
    EXPECT_NEAR(releaseMembrane(0.01, coupling).end, ends.back(), 1e-3 * ends.back());
    EXPECT_GT(
      releaseMembrane(0.01, {.coefficient = Coefficient, .iterations = 1}).end, 2);
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

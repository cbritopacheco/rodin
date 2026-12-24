/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Time integration and tube flow of the 0D circulation.
 *
 * Time. The variable-step BDF2 formula differentiates 1, t and t^2 exactly on
 * any grid, and t^3 up to -dt (dt + dt'), dt' being the previous step. The
 * control uses the coefficients (3/2, -2, 1/2)/dt of a uniform grid, whose
 * derivative of t is off by (1 - dt'/dt)/2.
 *
 * With the ventricle at rest and the valves closed, the arterial and distal
 * pressures of both ventricle models follow the linear network
 *
 *   Cp p' = -(p - d)/Rp,   Cd d' = (p - d)/Rp - (d - s)/Rd,
 *
 * whose solution is a matrix exponential. The steppers must reach order 1 with
 * backward Euler and order 2 with BDF2, on uniform steps and on steps that
 * alternate between 3/4 and 5/4 of their mean. With the uniform coefficients
 * the errors of a short and a long step cancel to leading order only, and the
 * order on alternating steps falls to 1.
 *
 * Space. A tube of radius R and length L under the drop dp has the wall stress
 * tau = R dp / (2 L) and the flow
 *
 *   q = pi R^4 dp / (8 mu L)                          for a Newtonian fluid,
 *   q = n pi R^3 / (3 n + 1) (tau / m)^(1/n)          for mu(g) = m g^(n - 1).
 *
 * The integrand of the general kernel is then proportional to g^(3n), which
 * Simpson's rule integrates exactly for n = 1/3, 2/3 and 1. The Cross law with
 * a unit exponent has an explicit shear rate g(tau), so its flow
 * pi R^3 / tau^3 int_0^tau s^2 g(s) ds is computed apart. The control changes
 * the exponent of the power law by one percent.
 */

#include <array>
#include <cmath>
#include <numbers>
#include <random>
#include <vector>

#include <Eigen/Dense>

#include <gtest/gtest.h>

#include <Rodin/Heart/CCMLC2014/CCMLC2014.h>
#include <Rodin/Heart/PoroelasticSphere/PoroelasticSphere.h>
#include <Rodin/Math/RungeKutta/RK4.h>

#include "../Maximum.h"

using namespace Rodin;

namespace
{
  using CCMLC = Heart::CCMLC2014T<>;
  using Poroelastic = Heart::PoroelasticSphereT<>;
  using Scheme = Heart::CCMLC2014::Model::TimeScheme;
  using Coefficients = Heart::CCMLC2014::Numerics::TimeCoefficients<Real>;

  namespace Rheology = Heart::CCMLC2014::Physics::Rheology;

  /// @brief Rounding of formulas on quantities of order one.
  constexpr Real Rounding = 1e-12;

  /// @brief Coefficients of BDF2 on a uniform grid, whatever the previous step.
  Coefficients uniformCoefficients(Scheme, Real, Real, Real dt)
  {
    return {1.5 / dt, -2.0 / dt, 0.5 / dt};
  }

  /// @brief Coefficients of the library.
  Coefficients coefficients(Scheme scheme, Real tn, Real tnm1, Real dt)
  {
    return Heart::CCMLC2014::Numerics::getTimeCoefficients(scheme, tn, tnm1, dt);
  }

  /// @brief Two compartments, with a venous pressure other than zero.
  struct Network
  {
    static constexpr Real Cp = 0.7;
    static constexpr Real Cd = 1.6;
    static constexpr Real Rp = 0.5;
    static constexpr Real Rd = 2.3;
    static constexpr Real Venous = 0.2;
    static constexpr Real Duration = 2.0;

    static Eigen::Vector2d initial()
    {
      return {1.0, 0.4};
    }

    static Eigen::Matrix2d matrix()
    {
      Eigen::Matrix2d a;
      a << -1 / (Rp * Cp), 1 / (Rp * Cp), 1 / (Rp * Cd), -(1 / Rp + 1 / Rd) / Cd;
      return a;
    }

    /**
     * @brief exp(tA) = exp(mt) (cosh(dt) I + sinh(dt)/d (A - m I)), with
     * m the half trace and d^2 = m^2 - det A > 0, applied about equilibrium.
     */
    static Eigen::Vector2d exact(Real t)
    {
      const Eigen::Matrix2d a = matrix(), id = Eigen::Matrix2d::Identity();
      const Real m = 0.5 * a.trace();
      const Real d = std::sqrt(m * m - a.determinant());
      const Eigen::Matrix2d e =
        std::exp(m * t) * (std::cosh(d * t) * id + std::sinh(d * t) / d * (a - m * id));
      const Eigen::Vector2d rest = Eigen::Vector2d::Constant(Venous);
      return rest + e * (initial() - rest);
    }

    /// @brief Steps of mean Duration / count, alternating by the given fraction.
    static std::vector<Real> steps(int count, Real alternation)
    {
      std::vector<Real> dt(count);
      for (int i = 0; i < count; ++i)
        dt[i] = Duration / count * (i % 2 == 0 ? 1 - alternation : 1 + alternation);
      return dt;
    }

    /// @brief Integrates the network with a derivative formula of three levels.
    template <class Formula>
    static Eigen::Vector2d integrate(
      const std::vector<Real>& steps, Scheme scheme, const Formula& formula)
    {
      const Eigen::Vector2d source(0, Venous / (Rd * Cd));
      Eigen::Vector2d now = initial(), old = now;
      Real t = 0, tOld = 0;
      for (const Real dt : steps)
      {
        // The first step has no past: backward Euler in every case.
        const Coefficients c =
          t == 0 ? coefficients(scheme, t, tOld, dt) : formula(scheme, t, tOld, dt);
        const Eigen::Matrix2d m = c.current * Eigen::Matrix2d::Identity() - matrix();
        const Eigen::Vector2d next =
          m.partialPivLu().solve(source - c.previous * now - c.previousPrevious * old);
        old = now;
        now = next;
        tOld = t;
        t += dt;
      }
      return now;
    }

    /// @brief Integrates the same network with the stepper of a ventricle at rest.
    template <class Model>
    static Eigen::Vector2d integrate(const std::vector<Real>& steps, Scheme scheme)
    {
      typename Model::Input input;
      input.Cp = Cp;
      input.Cd = Cd;
      input.Rp = Rp;
      input.Rd = Rd;
      input.pSv = [](Real) { return Venous; };
      input.timeScheme = scheme;

      typename Model::State state;
      state.par = initial()[0];
      state.pd = initial()[1];
      if constexpr (requires { state.phi; })
      {
        state.phi = input.phi0;
        input.venousConductance = 0;
      }

      Model model(input);
      model.setAbsoluteTolerance(1e-14).setMaxIterations(20);
      model.initialize(state);
      for (const Real dt : steps)
        EXPECT_TRUE(model.step(dt).converged);
      return {model.getState().par, model.getState().pd};
    }
  };

  /// @brief Observed orders of the final error over three doublings of the steps.
  template <class Integrator>
  std::vector<Real> orders(const Integrator& integrate, Real alternation)
  {
    std::vector<Real> observed;
    Real coarse = 0;
    for (int count = 80; count <= 640; count *= 2)
    {
      // An error that is not a number gives an order that is not one either.
      const Real error = (integrate(Network::steps(count, alternation)) -
        Network::exact(Network::Duration))
                           .norm();
      if (count > 80)
        observed.push_back(std::log2(coarse / error));
      coarse = error;
    }
    return observed;
  }

  template <class Model>
  void expectOrders()
  {
    for (const Real alternation : {0.0, 0.25})
    {
      for (const auto& [scheme, order] :
        {std::pair{Scheme::BackwardEuler, 1.0}, std::pair{Scheme::BDF2, 2.0}})
      {
        const auto observed = orders(
          [&](const std::vector<Real>& steps) {
            return Network::integrate<Model>(steps, scheme);
          },
          alternation);
        for (const Real value : observed)
          EXPECT_NEAR(value, order, 0.05) << "alternation " << alternation;
      }
    }
  }

  TEST(Copos_Circulation, BDF2IsExactForQuadraticsOnRandomSteps)
  {
    std::mt19937 generator(7);
    std::uniform_real_distribution<Real> length(0.05, 0.095);
    Real old = 0, now = length(generator), control = 0;
    for (int i = 0; i < 1000; ++i)
    {
      const Real dt = length(generator), previous = now - old, next = now + dt;
      auto error = [&](const Coefficients& c, int k, Real derivative) {
        // Powers about the current time keep the rounding at that of the steps.
        const Real y = std::pow(dt, k), z = std::pow(-previous, k);
        return c.current * y + c.previous * (k == 0) + c.previousPrevious * z -
          derivative;
      };
      const auto c = coefficients(Scheme::BDF2, now, old, dt);
      EXPECT_NEAR(error(c, 0, 0) * dt, 0, Rounding);
      EXPECT_NEAR(error(c, 1, 1), 0, Rounding);
      EXPECT_NEAR(error(c, 2, 2 * dt), 0, Rounding);
      EXPECT_NEAR(error(c, 3, 3 * dt * dt), -dt * (dt + previous), Rounding);

      const auto uniform = uniformCoefficients(Scheme::BDF2, now, old, dt);
      EXPECT_NEAR(error(uniform, 1, 1), 0.5 * (1 - previous / dt), Rounding);
      control = Copos::Benchmarks::Maximum{}(control, std::abs(error(uniform, 1, 1)));
      old = now;
      now = next;
    }
    EXPECT_GT(control, 0.1);
  }

  TEST(Copos_Circulation, ActiveSphereIntegratesTheNetwork)
  {
    expectOrders<CCMLC>();
  }

  TEST(Copos_Circulation, PoroelasticSphereIntegratesTheNetwork)
  {
    expectOrders<Poroelastic>();
  }

  TEST(Copos_Circulation, SteppersUseTheVariableStepFormula)
  {
    const auto steps = Network::steps(80, 0.25);
    const auto reference = Network::integrate(steps, Scheme::BDF2, coefficients);
    EXPECT_NEAR(
      (Network::integrate<CCMLC>(steps, Scheme::BDF2) - reference).norm(), 0, Rounding);
    EXPECT_NEAR((Network::integrate<Poroelastic>(steps, Scheme::BDF2) - reference).norm(),
      0, Rounding);
  }

  TEST(Copos_Circulation, UniformCoefficientsLoseAnOrderOnAlternatingSteps)
  {
    auto integrate = [](const std::vector<Real>& steps) {
      return Network::integrate(steps, Scheme::BDF2, uniformCoefficients);
    };
    for (const Real order : orders(integrate, 0.0))
      EXPECT_NEAR(order, 2, 0.05);
    for (const Real order : orders(integrate, 0.25))
      EXPECT_NEAR(order, 1, 0.05);
  }

  /// @brief A tube and a drop of order one.
  constexpr Real Radius = 0.8;
  constexpr Real Length = 3.0;
  constexpr Real Drop = 5.0;
  constexpr Real WallStress = Radius * Drop / (2 * Length);
  constexpr Real Volume = std::numbers::pi_v<Real> * Radius * Radius * Radius;

  struct PowerLaw
  {
    Real m = 1.3;
    Real n = 1.0;

    Rheology::ShearViscosity operator()(Real g) const
    {
      const Real mu = m * std::pow(g, n - 1);
      return {mu, (n - 1) * mu};
    }

    Real flow() const
    {
      return n * Volume / (3 * n + 1) * std::pow(WallStress / m, 1 / n);
    }

    /// @brief The general kernel, with half the wall viscosity as lower bound.
    std::pair<Real, Real> kernel(Real drop) const
    {
      const Real wall = (*this)(std::pow(WallStress / m, 1 / n)).value;
      return Rheology::tubeFlow(drop, Length, Radius, 2 * wall, wall / 2, *this);
    }
  };

  TEST(Copos_Circulation, NewtonianTubeFollowsPoiseuille)
  {
    constexpr Real mu = 1.3;
    const Real slope = std::numbers::pi_v<Real> * std::pow(Radius, 4) / (8 * mu * Length);
    for (const Real drop : {Drop, -Drop})
    {
      const auto [q, dq] = PowerLaw{mu, 1}.kernel(drop);
      EXPECT_NEAR(q, slope * drop, Rounding * std::abs(slope * drop));
      EXPECT_NEAR(dq, slope, Rounding * slope);
    }
  }

  TEST(Copos_Circulation, PowerLawTubeHasItsClosedForm)
  {
    for (const Real n : {1.0 / 3, 2.0 / 3, 1.0})
    {
      const PowerLaw law{1.3, n};
      const Real exact = law.flow();
      const auto [q, dq] = law.kernel(Drop);
      EXPECT_NEAR(q, exact, Rounding * exact);
      EXPECT_NEAR(dq, exact / (n * Drop), Rounding * exact);

      CCMLC::Input input;
      input.m = law.m;
      input.n = n;
      const auto [qLaw, dqLaw] =
        Rheology::PowerLaw::flowLaw(-Drop, Length, Radius, 1.0, input);
      EXPECT_NEAR(qLaw, -exact, 1e-14 * exact);
      EXPECT_NEAR(dqLaw, exact / (n * Drop), 1e-14 * exact);

      // One percent on the exponent of the kernel is seen far above the tolerance.
      const Real control = PowerLaw{1.3, 1.01 * n}.kernel(Drop).first;
      EXPECT_GT(std::abs(control - exact), 1e-3 * exact);
    }
  }

  /// @brief Cross fluid with a unit exponent, of the contrast of blood.
  CCMLC::Input crossFluid()
  {
    CCMLC::Input input;
    input.mu_0 = 0.056;
    input.mu_Inf = 0.0035;
    input.lambda = 1.9;
    input.n = 1;
    return input;
  }

  TEST(Copos_Circulation, CrossTubeMatchesItsExplicitShearRate)
  {
    const auto fluid = crossFluid();
    // g (muInf + (mu0 - muInf) / (1 + lambda g)) = s is quadratic in g; this
    // root is written without a difference of nearly equal terms.
    auto shearRate = [&](Real s) {
      const Real a = fluid.mu_Inf * fluid.lambda;
      const Real b = fluid.mu_0 - fluid.lambda * s;
      const Real root = std::sqrt(b * b + 4 * a * s);
      return b > 0 ? 2 * s / (b + root) : (root - b) / (2 * a);
    };
    const Real gauss = std::sqrt(0.6);
    constexpr int Panels = 4000;
    Real integral = 0;
    for (int i = 0; i < Panels; ++i)
    {
      const Real h = WallStress / Panels, middle = (i + 0.5) * h;
      for (const auto& [x, w] : {std::pair{-gauss, 5.0 / 18}, std::pair{0.0, 8.0 / 18},
             std::pair{gauss, 5.0 / 18}})
      {
        const Real s = middle + 0.5 * h * x;
        integral += w * h * s * s * shearRate(s);
      }
    }
    const Real exact = Volume / std::pow(WallStress, 3) * integral;
    const auto [q, dq] = Rheology::Cross::flowLaw(Drop, Length, Radius, 1.0, fluid);
    // What remains is the error of Simpson's rule in the general kernel.
    EXPECT_NEAR(q, exact, 1e-7 * exact);
    EXPECT_NEAR(dq, (Volume * shearRate(WallStress) - 3 * exact) / Drop, 1e-7 * dq);
  }

  TEST(Copos_Circulation, SlopeOfTheFlowMatchesDifferences)
  {
    auto cross = crossFluid();
    auto carreau = cross;
    carreau.n = 0.22;
    carreau.yasuda = 1.25;
    auto check = [](const auto& flow) {
      for (const Real drop : {1e-3, 1e-1, 1e1, 1e3})
      {
        const Real h = 1e-4 * drop;
        const Real slope = (flow(drop + h).first - flow(drop - h).first) / (2 * h);
        EXPECT_NEAR(slope, flow(drop).second, 1e-7 * slope);
      }
    };
    check([&](Real drop) {
      return Rheology::Cross::flowLaw(drop, Length, Radius, 1.0, cross);
    });
    check([&](Real drop) {
      return Rheology::CarreauYasuda::flowLaw(drop, Length, Radius, 1.0, carreau);
    });
  }

  TEST(Copos_Circulation, SimpsonIsRungeKuttaOnAQuadrature)
  {
    const auto fluid = crossFluid();
    auto viscosity = [&](Real g) -> Rheology::ShearViscosity {
      const Real x = fluid.lambda * g;
      const Real excess = (fluid.mu_0 - fluid.mu_Inf) / (1 + x);
      return {fluid.mu_Inf + excess, -excess * x / (1 + x)};
    };
    const auto [q, dq] = Rheology::Cross::flowLaw(Drop, Length, Radius, 1.0, fluid);
    const Real wall = (dq * Drop + 3 * q) / Volume;

    int calls = 0;
    auto integrand = [&](Real g, Real) {
      ++calls;
      const auto mu = viscosity(g);
      return g * g * g * mu.value * mu.value * (mu.value + mu.slope);
    };
    constexpr int Panels = Heart::CCMLC2014::Physics::SolverConfig::integralSteps;
    const Math::RungeKutta::RK4 scheme;
    Real integral = 0;
    for (int i = 0; i < Panels; ++i)
      scheme.step(integral, i * wall / Panels, wall / Panels, Real(integral), integrand);
    EXPECT_NEAR(Volume * integral / std::pow(WallStress, 3), q, Rounding * q);
    EXPECT_EQ(calls, 4 * Panels);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

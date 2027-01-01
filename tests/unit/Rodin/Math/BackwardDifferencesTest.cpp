/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BackwardDifferencesTest.cpp
 * @brief Coefficients, order and energy of BDF1, BDF2 and BDF3.
 */
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Math/BackwardDifferences.h>

using Rodin::Math::BackwardDifferences;
using Rodin::Real;

namespace
{
  using Complex = std::complex<Real>;

  /// @brief Weights of a scheme applied to the last values, the newest first.
  Complex combine(std::span<const Real> weights, const std::vector<Complex>& values)
  {
    Complex sum = 0;
    for (size_t k = 0; k < weights.size(); ++k)
      sum += weights[k] * values[k];
    return sum;
  }

  /**
   * @brief Solves x' = rate x until t = 1 from exact first values.
   * @param[in] rate Rate of the equation.
   * @param[in] order Order of the scheme.
   * @param[in] count Number of steps.
   * @param[in] uneven Ratio between a step and the ones next to it.
   * @return Value at the end over the exact one.
   */
  Complex solve(Complex rate, size_t order, size_t count, Real uneven = 1)
  {
    BackwardDifferences scheme(order);
    std::vector<Complex> values{1};
    const Real pair = 2.0 / static_cast<Real>(count);
    Real t = 0;
    for (size_t n = 0; n < count; ++n)
    {
      const Real dt = pair * (n % 2 == 0 ? uneven : 1) / (1 + uneven);
      t += dt;
      scheme.setStep(dt);
      const Complex next = n + 1 < order
        ? std::exp(rate * t)
        : combine(scheme.getHistory(), values) / (1.0 - rate * scheme.getMassStep());
      values.insert(values.begin(), next);
      scheme.advance();
    }
    return values.front() / std::exp(rate * t);
  }

  /// @brief Order between 64 and 128 steps.
  Real getOrder(size_t order, Real uneven)
  {
    const auto getError = [&](size_t count) {
      return std::abs(solve(Complex(-1, 2), order, count, uneven) - 1.0);
    };
    return std::log2(getError(64) / getError(128));
  }
}

TEST(RodinMathBackwardDifferences, EqualStepsGiveTheKnownCoefficients)
{
  const std::vector<std::vector<Real>> history{
    {1}, {4.0 / 3, -1.0 / 3}, {18.0 / 11, -9.0 / 11, 2.0 / 11}};
  const std::vector<std::vector<Real>> extrapolation{{1}, {2, -1}, {3, -3, 1}};
  const std::vector<Real> mass{1, 2.0 / 3, 6.0 / 11};
  constexpr Real Step = 0.1;
  BackwardDifferences scheme(3);
  for (size_t order = 1; order <= 3; ++order)
  {
    scheme.setStep(Step);
    ASSERT_EQ(scheme.getOrder(), order);
    EXPECT_NEAR(scheme.getMassStep(), mass[order - 1] * Step, 1e-15);
    for (size_t k = 0; k < order; ++k)
    {
      EXPECT_NEAR(scheme.getHistory()[k], history[order - 1][k], 1e-14);
      EXPECT_NEAR(scheme.getExtrapolation()[k], extrapolation[order - 1][k], 1e-14);
    }
    scheme.advance();
  }
}

TEST(RodinMathBackwardDifferences, UnevenStepsAreExactForPolynomials)
{
  const std::vector<Real> steps{0.1, 0.3, 0.05, 0.2};
  for (size_t order = 1; order <= 3; ++order)
  {
    BackwardDifferences scheme(order);
    std::vector<Real> times{0};
    for (const Real dt : steps)
    {
      scheme.setStep(7 * dt); // A step that is rejected.
      scheme.setStep(dt);
      const Real t = times.front() + dt;
      const int degree = static_cast<int>(scheme.getOrder());
      std::vector<Complex> values;
      for (const Real s : times)
        values.push_back(std::pow(s, degree));
      const Complex derivative =
        (std::pow(t, degree) - combine(scheme.getHistory(), values)) /
        scheme.getMassStep();
      EXPECT_NEAR(derivative.real(), degree * std::pow(t, degree - 1), 1e-13);
      // The extrapolation is exact for one degree less.
      for (Complex& value : values)
        value = degree > 1 ? std::pow(value, Real(degree - 1) / degree) : 1.0;
      EXPECT_NEAR(combine(scheme.getExtrapolation(), values).real(),
        std::pow(t, degree - 1), 1e-13);
      times.insert(times.begin(), t);
      scheme.advance();
    }
  }
}

TEST(RodinMathBackwardDifferences, ErrorFallsWithTheOrder)
{
  for (size_t order = 1; order <= 3; ++order)
  {
    for (const Real uneven : {1.0, 1.5})
      EXPECT_NEAR(getOrder(order, uneven), static_cast<Real>(order), 0.1) << uneven;
  }
}

TEST(RodinMathBackwardDifferences, OnlyTheThirdOrderAmplifiesAnOscillation)
{
  constexpr Real Frequency = 200;
  constexpr size_t Steps = 400;
  const auto getGrowth = [&](size_t order) {
    return std::abs(solve(Complex(0, Frequency), order, Steps));
  };
  EXPECT_LT(getGrowth(1), 1);
  EXPECT_LT(getGrowth(2), 1);
  EXPECT_GT(getGrowth(3), 1);
}

TEST(RodinMathBackwardDifferences, WrongDataStops)
{
  EXPECT_THROW(BackwardDifferences(0), Rodin::Alert::Exception);
  EXPECT_THROW(BackwardDifferences(4), Rodin::Alert::Exception);
  for (Real dt : {Real(0), Real(-1), std::numeric_limits<Real>::infinity(),
         std::numeric_limits<Real>::quiet_NaN()})
    EXPECT_THROW(BackwardDifferences(2).setStep(dt), Rodin::Alert::Exception);
}

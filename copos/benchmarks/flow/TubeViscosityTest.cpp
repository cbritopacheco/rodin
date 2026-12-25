/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TubeViscosityTest.cpp
 * @brief Checks the apparent viscosity of the blood in the small vessels.
 *
 * A pressure gradient moves a fluid in a tube of radius one, where the stress is
 * proportional to the radius. The table must give the viscosity that makes the formula
 * of Hagen and Poiseuille return the flow of the exact profile. The control builds the
 * table with a wrong derivative of the law.
 */
#include <cmath>
#include <numbers>

#include <gtest/gtest.h>

#include "Copos/Coronary/TubeViscosity.h"

#include "../Maximum.h"

using Copos::Benchmarks::Maximum;
using Copos::Coronary::TubeViscosity;
using Rodin::Real;
using Rodin::Examples::Heart::BloodRheology;

namespace
{
  /**
   * @brief Finds the shear rate of a stress by bisection.
   * @tparam Viscosity Callable that gives the viscosity at a shear rate.
   * @param[in] viscosity Law of the fluid.
   * @param[in] stress Shear stress.
   * @return Shear rate, from 1e-12 to 1e12.
   */
  template <class Viscosity>
  Real getShearRate(const Viscosity& viscosity, Real stress)
  {
    Real low = std::log(1e-12), high = std::log(1e12);
    for (int i = 0; i < 60; ++i)
    {
      const Real middle = 0.5 * (low + high);
      (viscosity(std::exp(middle)) * std::exp(middle) < stress ? low : high) = middle;
    }
    return std::exp(low);
  }

  /**
   * @brief Largest relative error of a table for stresses at the wall of 0.03 to 30 Pa.
   *
   * The flow is @f$ Q = \pi \int_0^1 r^2 \dot\gamma(\tau_w r) \, dr @f$, the integral of
   * the profile by parts, with the midpoint rule.
   *
   * @tparam Viscosity Callable that gives the viscosity at a shear rate.
   * @param[in] viscosity Law of the fluid.
   * @param[in] table Table to check.
   * @return Error of the apparent viscosity.
   */
  template <class Viscosity>
  Real getError(const Viscosity& viscosity, const TubeViscosity& table)
  {
    constexpr int Points = 2000;
    Real error = 0;
    for (const Real wall : {0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0})
    {
      Real flow = 0;
      for (int i = 0; i < Points; ++i)
      {
        const Real r = (i + 0.5) / Points;
        flow += std::numbers::pi * r * r * getShearRate(viscosity, wall * r) / Points;
      }
      const Real shear = 4 * flow / std::numbers::pi;
      error = Maximum{}(error, std::abs(table(shear) * shear / wall - 1));
    }
    return error;
  }

  /// @brief Interpolation error that the table declares.
  constexpr Real Tolerance = 1e-3;

  TEST(TubeViscosity, KeepsTheViscosityOfANewtonianFluid)
  {
    constexpr Real Viscosity = 0.0035;
    const TubeViscosity table(
      [](Real) { return Viscosity; }, [](Real) { return Real(0); }, Viscosity);
    for (const Real shear : {1e-3, 1.0, 1e3})
      EXPECT_NEAR(table(shear) / Viscosity, 1, 1e-10);
  }

  // The logarithms of this law are a straight line, so the interpolation is exact.
  TEST(TubeViscosity, GivesTheFormulaOfAPowerLaw)
  {
    constexpr Real Consistency = 0.02, Index = 0.6;
    const TubeViscosity table([](Real g) { return Consistency * std::pow(g, Index - 1); },
      [](Real g) { return Consistency * (Index - 1) * std::pow(g, Index - 2); }, 1e-8);
    for (const Real shear : {0.1, 10.0, 1e3})
    {
      const Real exact = Consistency * std::pow((3 * Index + 1) / (4 * Index), Index) *
        std::pow(shear, Index - 1);
      EXPECT_NEAR(table(shear) / exact, 1, 1e-6);
    }
  }

  TEST(TubeViscosity, GivesTheFlowOfBlood)
  {
    const BloodRheology blood;
    EXPECT_LT(getError(blood, TubeViscosity(blood)), Tolerance);
  }

  TEST(TubeViscosity, ControlWithoutDerivativeOfTheLaw)
  {
    const BloodRheology blood;
    const TubeViscosity wrong(blood, [](Real) { return Real(0); }, blood.muInf);
    EXPECT_GT(getError(blood, wrong), 10 * Tolerance);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TimeIntegration.h
 * @brief Implicit time-derivative formulas shared by the 0D ventricular models.
 */
#ifndef RODIN_HEART_NUMERICS_TIMEINTEGRATION_H
#define RODIN_HEART_NUMERICS_TIMEINTEGRATION_H

#include "Rodin/Math/BackwardDifferences.h"

namespace Rodin::Heart::Numerics
{
  /// @brief Implicit time-integration scheme for the 0D state equations.
  enum class TimeScheme
  {
    BackwardEuler, ///< First-order L-stable backward Euler.
    BDF2 ///< Second-order stiffly-damped BDF2 with BE startup.
  };

  /**
   * @brief Coefficients of @f$ \dot q_{n+1} = a_0 q_{n+1} + a_1 q_n + a_2 q_{n-1} @f$.
   *
   * @tparam Scalar Scalar numeric type.
   */
  template <class Scalar>
  struct TimeCoefficients
  {
    Scalar current = 0.0; ///< @f$ a_0 @f$.
    Scalar previous = 0.0; ///< @f$ a_1 @f$.
    Scalar previousPrevious = 0.0; ///< @f$ a_2 @f$.
  };

  /**
   * @brief Largest step ratio @f$ \Delta t_n / \Delta t_{n-1} @f$ integrated
   * with BDF2.
   *
   * Variable-step BDF2 is zero-stable for ratios below @f$ 1 + \sqrt{2} @f$.
   * Larger ratios, and the first step, use backward Euler.
   */
  inline constexpr Real MaxBDF2StepRatio = 2.0;

  /**
   * @brief Time-derivative coefficients at @f$ t_{n+1} = t_n + \Delta t @f$.
   *
   * With the step ratio @f$ r = \Delta t / (t_n - t_{n-1}) @f$, BDF2 reads
   * @f[
   *   a_0 = \frac{1 + 2r}{(1 + r)\Delta t}, \quad
   *   a_1 = -\frac{1 + r}{\Delta t}, \quad
   *   a_2 = \frac{r^2}{(1 + r)\Delta t},
   * @f]
   * which is exact for quadratics on any time grid and reduces to
   * @f$ (3/2, -2, 1/2)/\Delta t @f$ for a uniform step.
   *
   * @param scheme Time-integration scheme.
   * @param tn Time @f$ t_n @f$.
   * @param tnm1 Time @f$ t_{n-1} @f$ (equal to @f$ t_n @f$ at start-up).
   * @param dt Time-step size.
   * @return BDF2 coefficients when the step ratio allows them, those of
   * backward Euler otherwise.
   */
  template <class Scalar>
  TimeCoefficients<Scalar> getTimeCoefficients(
    TimeScheme scheme, Scalar tn, Scalar tnm1, Scalar dt)
  {
    const Scalar dtPrevious = tn - tnm1;
    Math::BackwardDifferences bdf(2);
    if (scheme == TimeScheme::BDF2 && dt < MaxBDF2StepRatio * dtPrevious)
      bdf.setStep(dtPrevious).advance();
    bdf.setStep(dt);
    const Scalar current = Scalar(1) / Scalar(bdf.getMassStep());
    const auto history = bdf.getHistory();
    return {current, -current * Scalar(history[0]),
      history.size() == 2 ? -current * Scalar(history[1]) : Scalar(0)};
  }

  /**
   * @brief Evaluates the discrete time derivative.
   * @param current Value at @f$ t_{n+1} @f$.
   * @param previous Value at @f$ t_n @f$.
   * @param previousPrevious Value at @f$ t_{n-1} @f$.
   * @param tc Time coefficients.
   * @return Discrete time derivative at @f$ t_{n+1} @f$.
   */
  template <class Scalar>
  Scalar timeDerivative(Scalar current, Scalar previous, Scalar previousPrevious,
    const TimeCoefficients<Scalar>& tc)
  {
    return tc.current * current + tc.previous * previous +
      tc.previousPrevious * previousPrevious;
  }
}

#endif

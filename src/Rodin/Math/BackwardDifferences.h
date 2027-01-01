/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BackwardDifferences.h
 * @brief Coefficients of BDF1, BDF2 and BDF3 with steps of any length.
 */
#ifndef RODIN_MATH_BACKWARDDIFFERENCES_H
#define RODIN_MATH_BACKWARDDIFFERENCES_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <cmath>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Alert/Raise.h"
#include "Rodin/Types.h"

namespace Rodin::Math
{
  /**
   * @brief Time derivative and extrapolation of the backward difference schemes.
   *
   * The derivative at the end of a step is that of the polynomial through the new value
   * and the last ones, and it is written as that of backward Euler,
   * @f[
   *   \partial_t x(t^{n+1}) \approx \frac{1}{\Delta t_m}
   *     \Bigl(x^{n+1} - \sum_k h_k x^{n-k}\Bigr),
   * @f]
   * so a program for backward Euler only changes its step to @f$ \Delta t_m @f$ and
   * @f$ x^n @f$ to the sum. A term that is explicit takes
   * @f$ x^{n+1} \approx \sum_k e_k x^{n-k} @f$, with an error of the order of the scheme.
   *
   * The order of the first steps is the number of values that exist. One step of BDF1
   * leaves an error @f$ O(\Delta t^2) @f$: BDF2 keeps its order, and BDF3 needs a run
   * that starts smoothly from rest, or a short first step.
   *
   * BDF1 and BDF2 never make the energy of a linear oscillation grow. BDF3 does: it is
   * stable for a decay of any speed, but it amplifies an oscillation of frequency
   * @f$ \omega @f$ without damping while @f$ \omega \Delta t < 1.94 @f$, by a relative
   * @f$ \tfrac14 (\omega \Delta t)^4 @f$ in each step when that is small.
   */
  class BackwardDifferences
  {
    public:
      /// @brief Scalar type of the coefficients and time steps.
      using Real = Rodin::Real;

      /// @brief Largest order.
      static constexpr size_t MaximumOrder = 3;

      /**
       * @brief Prepares a scheme with one known value, the initial one.
       * @param[in] order Order in time, from 1 to @ref MaximumOrder.
       */
      explicit BackwardDifferences(size_t order)
        : m_maximum(order)
      {
        if (order < 1 || order > MaximumOrder)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "The order must lie between 1 and " << MaximumOrder << "." << Alert::Raise;
        }
      }

      /**
       * @brief Computes the coefficients of the next step.
       *
       * It can be called again with another length when a step is rejected.
       *
       * @param[in] dt Length of the step.
       * @returns This object.
       */
      BackwardDifferences& setStep(Real dt)
      {
        if (!(dt > 0) || !std::isfinite(dt))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "The time step must be finite and positive." << Alert::Raise;
        }
        m_steps[0] = dt;
        const size_t order = getOrder();
        // How long before the end of the step each value was.
        std::array<Real, MaximumOrder> age{};
        Real sum = 0;
        for (size_t k = 0; k < order; ++k)
          age[k] = sum += m_steps[k];

        // Over the last step, so that order one gives dt and 1 to the last bit.
        Real mass = 0;
        for (size_t k = 0; k < order; ++k)
        {
          m_extrapolation[k] = 1;
          for (size_t j = 0; j < order; ++j)
          {
            if (j != k)
              m_extrapolation[k] *= age[j] / (age[j] - age[k]);
          }
          mass += dt / age[k];
        }
        m_massStep = dt / mass;
        for (size_t k = 0; k < order; ++k)
          m_history[k] = m_extrapolation[k] * m_massStep / age[k];
        return *this;
      }

      /// @brief Accepts the step: its value is the last known one from now on.
      void advance()
      {
        std::copy_backward(m_steps.begin(), m_steps.end() - 1, m_steps.end());
        m_known = std::min(m_known + 1, m_maximum);
      }

      /// @return Order of the next step, which is lower while there are few values.
      size_t getOrder() const
      {
        return m_known;
      }

      /// @return @f$ \Delta t_m @f$, the denominator of the time derivative.
      Real getMassStep() const
      {
        return m_massStep;
      }

      /// @return History weights in the derivative, newest value first.
      std::span<const Real> getHistory() const
      {
        return {m_history.data(), getOrder()};
      }

      /// @return @f$ e_k @f$, the weights of @f$ x^n, x^{n-1}, \dots @f$ at the new time.
      std::span<const Real> getExtrapolation() const
      {
        return {m_extrapolation.data(), getOrder()};
      }

    private:
      size_t m_maximum;
      size_t m_known = 1; ///< Values used by the next step.
      std::array<Real, MaximumOrder> m_steps{}; ///< Lengths, the next step first.
      std::array<Real, MaximumOrder> m_history{};
      std::array<Real, MaximumOrder> m_extrapolation{};
      Real m_massStep = 0;
  };
}

#endif

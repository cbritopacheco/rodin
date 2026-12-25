/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file KaplanMeier.h
 * @brief Fraction that remains after a time, when some exits are not seen.
 */
#ifndef COPOS_TRANSPORT_KAPLANMEIER_H
#define COPOS_TRANSPORT_KAPLANMEIER_H

#include <algorithm>
#include <cassert>
#include <iterator>
#include <limits>
#include <utility>
#include <vector>

#include <Rodin/Types.h>

namespace Copos::Transport
{
  /**
   * @brief Kaplan-Meier estimate of the fraction that remains.
   *
   * Each member of a sample is followed for some time. At the end either it has
   * left, or it is censored: it could still be inside, and the time is only a
   * lower bound. If @f$d_i@f$ members leave at the time @f$t_i@f$ and
   * @f$n_i@f$ were followed at least until then,
   * @f[
   *   S(t)=\prod_{t_i\le t}\Bigl(1-\frac{d_i}{n_i}\Bigr).
   * @f]
   * Without censored members this is the fraction of the times above @f$t@f$.
   */
  class KaplanMeier
  {
    public:
      using Real = Rodin::Real;

      /// @brief Time of a member, and whether it is censored.
      using Member = std::pair<Real, bool>;

      /**
       * @brief Builds the estimate.
       * @param[in] sample The members, at least one, with positive times.
       */
      explicit KaplanMeier(std::vector<Member> sample)
      {
        assert(!sample.empty());
        std::ranges::sort(sample);
        Real remaining = 1;
        for (auto it = sample.begin(); it != sample.end();)
        {
          const Real time = it->first;
          const auto next = std::ranges::upper_bound(
            it, sample.end(), time * (1 + Rounding), {}, &Member::first);
          const auto exits = std::ranges::count(it, next, false, &Member::second);
          remaining *= 1 - Real(exits) / std::distance(it, sample.end());
          m_steps.emplace_back(time, remaining);
          it = next;
        }
      }

      /**
       * @brief The fraction that remains after a time.
       * @param[in] time Time. After the last one of the sample the fraction
       *            keeps its last value.
       * @return S(time).
       */
      Real operator()(Real time) const
      {
        const auto next =
          std::ranges::upper_bound(m_steps, time, {}, &std::pair<Real, Real>::first);
        return next == m_steps.begin() ? 1 : std::prev(next)->second;
      }

      /**
       * @brief The first time when a fraction of the sample has left.
       * @param[in] fraction Fraction, 0.5 for the half-life.
       * @return The time, or NaN if so many exits were not seen.
       */
      Real getQuantile(Real fraction) const
      {
        const auto step = std::ranges::find_if(
          m_steps, [&](const auto& s) { return s.second <= 1 - fraction + Rounding; });
        return step == m_steps.end() ? std::numeric_limits<Real>::quiet_NaN()
                                     : step->first;
      }

      /**
       * @brief The longest time of the sample.
       * @return The time, of an exit or of a censored member.
       */
      Real getLastTime() const
      {
        return m_steps.back().first;
      }

    private:
      /// @brief Relative rounding of the times, and of the product of factors.
      static constexpr Real Rounding = 1e-9;

      std::vector<std::pair<Real, Real>> m_steps; ///< Times and S after each one.
  };
}

#endif

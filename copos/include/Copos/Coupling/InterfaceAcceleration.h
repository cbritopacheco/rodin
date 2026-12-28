/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file InterfaceAcceleration.h
 * @brief Quasi-Newton iterations on the data that a fluid and a wall exchange (IQN-ILS).
 */
#ifndef COPOS_COUPLING_INTERFACEACCELERATION_H
#define COPOS_COUPLING_INTERFACEACCELERATION_H

#include <cstddef>
#include <deque>

#include <Eigen/Dense>

#include <Rodin/Types.h>

namespace Copos::Coupling
{
  /**
   * @brief Accelerates a fixed point @f$ x = H(x) @f$ of the interface.
   *
   * With the residual @f$ r = H(x) - x @f$, the differences between iterations of
   * @f$ r @f$ and of @f$ H(x) @f$ are the columns of @f$ V @f$ and @f$ W @f$. The next
   * iterate is
   * @f[
   *   x^{k+1} = H(x^k) + W c, \qquad c = \arg\min_c | V c + r^k | ,
   * @f]
   * and without columns it is @f$ H(x^k) @f$ (Degroote, Bathe and Vierendeels, Computers
   * and Structures 87, 2009). The fixed point does not change. The columns of the last
   * steps are kept, because the interface answers almost in the same way in all of them.
   */
  class InterfaceAcceleration
  {
    public:
      using Real = Rodin::Real;
      using Vector = Eigen::Matrix<Real, Eigen::Dynamic, 1>;

      /**
       * @brief Prepares an acceleration without memory.
       * @param[in] reuse Number of past steps whose differences are kept.
       */
      explicit InterfaceAcceleration(size_t reuse)
        : m_reuse(reuse)
      {}

      /// @brief Begins a time step.
      void beginStep()
      {
        ++m_step;
        m_hasLast = false;
        while (!m_columns.empty() && m_columns.back().step + m_reuse < m_step)
          m_columns.pop_back();
      }

      /**
       * @brief Computes the next iterate.
       * @param[in] x Iterate that the two sides have received.
       * @param[in] output What they have returned, @f$ H(x) @f$.
       * @return Next iterate.
       */
      Vector advance(const Vector& x, const Vector& output)
      {
        const Vector residual = output - x;
        if (m_hasLast)
        {
          m_columns.push_front({residual - m_residual, output - m_output, m_step});
          if (m_columns.size() > MaximumColumns)
            m_columns.pop_back();
        }
        m_residual = residual;
        m_output = output;
        m_hasLast = true;
        const Eigen::Index count = m_columns.size();
        if (count == 0)
          return output;

        // Columns of unit length: the threshold drops those that depend on others.
        Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> v(x.size(), count);
        Vector scale(count);
        for (Eigen::Index i = 0; i < count; ++i)
        {
          const Real length = m_columns[i].residual.norm();
          scale(i) = length > 0 ? 1 / length : 0;
          v.col(i) = scale(i) * m_columns[i].residual;
        }
        Eigen::ColPivHouseholderQR<decltype(v)> factors;
        factors.setThreshold(Dependence);
        factors.compute(v);
        const Vector weights = -factors.solve(residual);
        Vector next = output;
        for (Eigen::Index i = 0; i < count; ++i)
          next += weights(i) * scale(i) * m_columns[i].output;
        return next;
      }

    private:
      /// @brief Differences between two iterations.
      struct Column
      {
        Vector residual;
        Vector output;
        size_t step;
      };

      static constexpr size_t MaximumColumns = 40;

      /// @brief Pivot, relative to the largest one, below which a column is dropped.
      static constexpr Real Dependence = 1e-6;

      size_t m_reuse;
      size_t m_step = 0;
      bool m_hasLast = false;
      Vector m_residual; ///< Of the last iteration.
      Vector m_output;
      std::deque<Column> m_columns; ///< The newest first.
  };
}

#endif

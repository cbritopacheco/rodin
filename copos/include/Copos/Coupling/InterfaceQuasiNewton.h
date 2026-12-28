/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file InterfaceQuasiNewton.h
 * @brief IQN-ILS acceleration of the iterations between a fluid and a wall.
 */
#ifndef COPOS_COUPLING_INTERFACEQUASINEWTON_H
#define COPOS_COUPLING_INTERFACEQUASINEWTON_H

#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <optional>
#include <utility>

#include <petscvec.h>

#include <Eigen/Dense>

#include <Rodin/Types.h>

#include "Copos/Run/Options.h"

namespace Copos::Coupling
{
  /// @brief Data of the acceleration.
  struct QuasiNewtonParameters
  {
    std::size_t isOn = 1; ///< Zero for plain iterations.
    std::size_t reusedSteps = 4; ///< Earlier time steps whose columns are used too.
    std::size_t columns = 40; ///< Most columns kept. The oldest ones go first.
  };

  /**
   * @brief Quasi-Newton iterations for a fixed point @f$ x = H(x) @f$ of the interface
   *        (Degroote, Bathe and Vierendeels, Comput. Struct. 87, 2009).
   *
   * One sweep of the wall and of the fluid takes the data @f$ x @f$ of the interface to
   * @f$ H(x) @f$, with the residual @f$ r = H(x) - x @f$. The differences between two
   * sweeps of a step are a column of @f$ V @f$ (of the residuals) and one of @f$ W @f$
   * (of the images). The next iterate is
   * @f[
   *   x = H(x_k) + W c, \qquad c = \arg\min | V c + r_k | .
   * @f]
   * The columns of the last time steps stay, because the fixed point hardly changes from
   * one step to the next.
   *
   * @tparam Field Grid function of PETSc.
   */
  template <class Field>
  class InterfaceQuasiNewton
  {
    public:
      using Real = Rodin::Real;

      /// @brief Data of the interface: the two fields that change together.
      using State = std::array<Field, 2>;

      /// @param[in] parameters Data of the acceleration.
      explicit InterfaceQuasiNewton(const QuasiNewtonParameters& parameters)
        : m_parameters(parameters)
      {}

      /**
       * @brief Starts a time step: forgets the last sweep and the columns that are old.
       * @param[in] step Number of the step.
       */
      void start(std::size_t step)
      {
        m_step = step;
        m_last.reset();
        while (
          !m_columns.empty() && m_columns.back().step + m_parameters.reusedSteps < step)
          m_columns.pop_back();
      }

      /**
       * @brief Takes the result of a sweep.
       * @param[in] x Data of the sweep.
       * @param[in] image Result @f$ H(x) @f$.
       * @return Relative residual @f$ |H(x) - x| / |H(x)| @f$.
       */
      Real add(const State& x, const State& image)
      {
        Sweep sweep{subtract(image, x), image};
        if (m_last && m_parameters.isOn)
        {
          Column column{subtract(sweep.residual, m_last->residual),
            subtract(sweep.image, m_last->image), m_step};
          if (dot(column.residual, column.residual) > 0.0)
            m_columns.push_front(std::move(column));
          while (m_columns.size() > m_parameters.columns)
            m_columns.pop_back();
        }
        m_last.emplace(std::move(sweep));
        const Real residual = std::sqrt(dot(m_last->residual, m_last->residual));
        const Real size = std::sqrt(dot(image, image));
        return size > 0 ? residual / size : residual;
      }

      /**
       * @brief Gives the data of the next sweep.
       * @return @f$ H(x_k) + W c @f$, or @f$ H(x_k) @f$ while there are no columns.
       */
      State getNext() const
      {
        State next = m_last->image;
        const auto size = static_cast<Eigen::Index>(m_columns.size());
        if (size == 0)
          return next;
        // Normal equations of the least squares. The rank decides for the columns that
        // are almost a combination of the others.
        constexpr Real RankTolerance = 1e-12;
        Eigen::MatrixXd matrix(size, size);
        Eigen::VectorXd rhs(size);
        for (Eigen::Index i = 0; i < size; ++i)
        {
          rhs(i) = -dot(m_columns[i].residual, m_last->residual);
          for (Eigen::Index j = 0; j <= i; ++j)
            matrix(i, j) = matrix(j, i) =
              dot(m_columns[i].residual, m_columns[j].residual);
        }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(matrix);
        qr.setThreshold(RankTolerance);
        const Eigen::VectorXd c = qr.solve(rhs);
        if (!c.allFinite())
          return next;
        for (Eigen::Index i = 0; i < size; ++i)
          for (std::size_t field = 0; field < next.size(); ++field)
            next[field].axpy(c(i), m_columns[i].image[field]);
        return next;
      }

    private:
      /// @brief Result of a sweep.
      struct Sweep
      {
        State residual;
        State image;
      };

      /// @brief Differences between two sweeps of a time step.
      struct Column
      {
        State residual;
        State image;
        std::size_t step;
      };

      /**
       * @brief Subtracts two data of the interface.
       * @param[in] a Data.
       * @param[in] b Data to subtract.
       * @return Difference a - b.
       */
      static State subtract(const State& a, const State& b)
      {
        State difference = a;
        for (std::size_t field = 0; field < difference.size(); ++field)
          difference[field] -= b[field];
        return difference;
      }

      /**
       * @brief Product of two data of the interface, over all the processes.
       * @param[in] a Data.
       * @param[in] b Data.
       * @return Sum of the products of their values at the nodes.
       */
      static Real dot(const State& a, const State& b)
      {
        Real sum = 0;
        for (std::size_t field = 0; field < a.size(); ++field)
        {
          PetscScalar product = 0;
          Run::checkPETSc(VecDot(a[field].getData(), b[field].getData(), &product));
          sum += PetscRealPart(product);
        }
        return sum;
      }

      QuasiNewtonParameters m_parameters;
      std::size_t m_step = 0;
      std::optional<Sweep> m_last; ///< Last sweep of this time step.
      std::deque<Column> m_columns; ///< The newest one first.
  };
}

#endif

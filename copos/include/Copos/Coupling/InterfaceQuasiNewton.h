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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <optional>
#include <utility>
#include <vector>

#include <petscvec.h>

#include <Eigen/Core>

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

  /// @brief Product of two vectors of one process.
  inline Rodin::Real dot(const Eigen::VectorXd& a, const Eigen::VectorXd& b)
  {
    return a.dot(b);
  }

  /// @brief Adds a multiple of a vector, @f$ y \leftarrow y + a x @f$.
  inline void axpy(Eigen::VectorXd& y, Rodin::Real a, const Eigen::VectorXd& x)
  {
    y += a * x;
  }

  /// @brief Product of two pairs of PETSc fields at their nodes, over all the processes.
  template <class Field>
  Rodin::Real dot(const std::array<Field, 2>& a, const std::array<Field, 2>& b)
  {
    Rodin::Real sum = 0;
    for (std::size_t field = 0; field < a.size(); ++field)
    {
      PetscScalar product = 0;
      Run::checkPETSc(VecDot(a[field].getData(), b[field].getData(), &product));
      sum += PetscRealPart(product);
    }
    return sum;
  }

  /// @brief Adds a multiple of a pair of PETSc fields, @f$ y \leftarrow y + a x @f$.
  template <class Field>
  void axpy(std::array<Field, 2>& y, Rodin::Real a, const std::array<Field, 2>& x)
  {
    for (std::size_t field = 0; field < y.size(); ++field)
      y[field].axpy(a, x[field]);
  }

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
   * The fixed point does not change. The columns of the last time steps stay, because the
   * interface answers almost in the same way in all of them.
   *
   * Gram-Schmidt makes the columns of @f$ V @f$ orthogonal, from the newest to the oldest
   * one, and repeats each operation on those of @f$ W @f$. The same operation on
   * @f$ (r_k, H(x_k)) @f$ then gives the next iterate. A column of which almost
   * nothing remains is left out: it depends on newer ones, or it comes from sweeps that
   * only differ in the error of their linear solvers. The normal equations would see the
   * angle between two columns squared, under the rounding error from 1e-8 on.
   *
   * With @f$ n @f$ columns the next iterate takes about @f$ n^2 @f$ products and
   * @f$ 2 n^2 @f$ additions of vectors, some six times the time of the normal equations,
   * and as much memory again as the columns.
   *
   * @tparam Vector Data of the interface. It needs the functions `dot(a, b)` and
   *         `axpy(y, a, x)`, as those of this file.
   */
  template <class Vector>
  class InterfaceQuasiNewton
  {
    public:
      using Real = Rodin::Real;

      /// @param[in] parameters Data of the acceleration.
      explicit InterfaceQuasiNewton(const QuasiNewtonParameters& parameters = {})
        : m_parameters(parameters)
      {}

      /// @brief Starts a time step: forgets the last sweep and the columns that are old.
      void start()
      {
        ++m_step;
        m_last.reset();
        while (
          !m_columns.empty() && m_columns.back().step + m_parameters.reusedSteps < m_step)
          m_columns.pop_back();
      }

      /**
       * @brief Takes the result of a sweep.
       * @param[in] x Data of the sweep.
       * @param[in] image Result @f$ H(x) @f$.
       * @return Relative residual @f$ |H(x) - x| / |H(x)| @f$.
       */
      Real add(const Vector& x, const Vector& image)
      {
        Sweep sweep{image, image};
        axpy(sweep.residual, -1, x);
        if (m_last && m_parameters.isOn)
        {
          Sweep change = sweep;
          change.add(-1, *m_last);
          const Real square = dot(change.residual, change.residual);
          if (square > 0)
            m_columns.push_front({std::move(change), square, m_step});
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
      Vector getNext() const
      {
        Real longest = 0;
        for (const Column& column : m_columns)
          longest = std::max(longest, column.square);
        std::vector<Column> basis;
        basis.reserve(m_columns.size());
        const auto reduce = [&basis](Sweep& sweep) {
          for (const Column& column : basis)
          {
            const Real product = dot(column.change.residual, sweep.residual);
            sweep.add(-product / column.square, column.change);
          }
        };
        for (const Column& column : m_columns)
        {
          Column direction = column;
          // The second time removes the rounding errors of the first one.
          reduce(direction.change);
          reduce(direction.change);
          direction.square = dot(direction.change.residual, direction.change.residual);
          if (direction.square > Negligible * Negligible * longest)
            basis.push_back(std::move(direction));
        }
        Sweep next = *m_last;
        reduce(next);
        return next.image;
      }

    private:
      /// @brief Result of a sweep, or a difference between two of them.
      struct Sweep
      {
        Vector residual;
        Vector image;

        /// @brief Adds a multiple of another one.
        void add(Real factor, const Sweep& other)
        {
          axpy(residual, factor, other.residual);
          axpy(image, factor, other.image);
        }
      };

      /// @brief Difference between two sweeps of a time step.
      struct Column
      {
        Sweep change;
        Real square; ///< Of the length of the residual.
        std::size_t step;
      };

      /// @brief Length under which what remains of a column is left out, over the longest one.
      static constexpr Real Negligible = 1e-7;

      QuasiNewtonParameters m_parameters;
      std::size_t m_step = 0;
      std::optional<Sweep> m_last; ///< Last sweep of this time step.
      std::deque<Column> m_columns; ///< The newest one first.
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file GradientRow.h
 * @brief Row of the gradient of a velocity, as a vector to project.
 */
#ifndef COPOS_FLOW_GRADIENTROW_H
#define COPOS_FLOW_GRADIENTROW_H

#include <cstddef>

#include <Rodin/Geometry.h>
#include <Rodin/Math.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

namespace Copos::Flow
{
  /**
   * @brief Row i of a gradient: grad u_i, or grad u_i + d_i u if it is symmetric.
   *
   * A VectorFunction of the entries of the row gives the same vector, and it
   * evaluates the whole gradient once per entry. This one evaluates it once.
   * Neither declares a polynomial degree: the integral takes that of the test
   * function unless its order is given.
   *
   * @param[in] gradient Jacobian of the velocity.
   * @param[in] row Row i.
   * @param[in] symmetric Whether the row is that of grad u + (grad u)^T.
   * @return The row, a vector of the dimension of the space.
   */
  template <class Gradient>
  auto gradientRow(const Gradient& gradient, std::size_t row, bool symmetric = false)
  {
    using Vector = Rodin::Math::SpatialVector<Rodin::Real>;
    return Rodin::Variational::VectorFunction(gradient.getColumns(),
      [gradient, row, symmetric](const Rodin::Geometry::Point& x) -> Vector {
        const auto value = gradient.getValue(x);
        const auto size = value.cols();
        Vector result(size);
        for (auto j = decltype(size){0}; j < size; ++j)
        {
          result(j) = value(row, j);
          if (symmetric)
            result(j) += value(j, row);
        }
        return result;
      });
  }
}

#endif

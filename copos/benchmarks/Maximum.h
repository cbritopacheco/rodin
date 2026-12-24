/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_MAXIMUM_H
#define COPOS_BENCHMARKS_MAXIMUM_H

/**
 * @file Maximum.h
 * @brief Maxima that a value that is not a number cannot leave unseen.
 *
 * `std::max(a, b)` gives @f$a@f$ when @f$b@f$ is not a number, and so may the
 * maximum of a vector in Eigen. The largest error of a run that failed is then
 * the one of its first steps, and the test passes. The maxima of this file are
 * not a number in that case. Every comparison with them is false, so the
 * assertions of a test fail, those of its controls included.
 */

#include <cmath>

#include <Eigen/Core>

#include <Rodin/Types.h>

namespace Copos::Benchmarks
{
  /// @brief Maximum of two values, also for the reductions of MPI.
  struct Maximum
  {
    /**
     * @brief Compares two values.
     * @param[in] a First value.
     * @param[in] b Second value.
     * @return The larger one, or the one that is not a number.
     */
    Rodin::Real operator()(Rodin::Real a, Rodin::Real b) const
    {
      return a > b || std::isnan(a) ? a : b;
    }
  };

  /**
   * @brief Largest absolute value of a vector or a matrix.
   * @param[in] values Coefficients.
   * @return The largest one, not a number if one of them is not.
   */
  template <class Derived>
  Rodin::Real getLargest(const Eigen::DenseBase<Derived>& values)
  {
    return values.derived().cwiseAbs().template maxCoeff<Eigen::PropagateNaN>();
  }
}

#endif

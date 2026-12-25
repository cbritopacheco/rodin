/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DampedNewton.h
 * @brief Update of the Newton iterates of the log-conformation and the velocity.
 */
#ifndef COPOS_FLOW_DAMPEDNEWTON_H
#define COPOS_FLOW_DAMPEDNEWTON_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include <petscvec.h>

#include <Rodin/Types.h>

#include "Copos/Run/GhostedVector.h"

namespace Copos::Flow
{
  /// @brief An unknown of the Newton iterations and its iterate.
  using Iterate = std::pair<::Vec*, ::Vec*>;

  /// @brief Result of an update of the iterates.
  struct NewtonStep
  {
    Rodin::Real step = 0.0;      ///< Largest increment of psi.
    Rodin::Real increment = 0.0; ///< The same over max(1, |psi|).
    Rodin::Real part = 1.0;      ///< Part of the increment that the iterates took.
  };

  /**
   * @brief Moves the iterates towards the solution of a Newton iteration.
   *
   * An increment of psi above the largest step is scaled down to it, together with that
   * of the velocity. The solutions become their increments.
   *
   * @param[in,out] psi Solution and iterate of each part of psi.
   * @param[in,out] velocity Solution and iterate of the velocity.
   * @param[in] maxStep Largest increment of psi.
   * @return Sizes of the increment. If psi is not finite, they are not a number and the
   *         iterates stay where they are.
   */
  inline NewtonStep moveIterates(
    const std::vector<Iterate>& psi, const Iterate& velocity, Rodin::Real maxStep)
  {
    using Rodin::Real;
    const auto normOf = [](const ::Vec& x, ::NormType type = NORM_INFINITY) {
      Real norm = 0.0;
      const PetscErrorCode ierr = VecNorm(x, type, &norm);
      assert(ierr == PETSC_SUCCESS);
      (void)ierr;
      return norm;
    };

    NewtonStep result;
    Real size = 1.0;
    for (const auto& [solution, iterate] : psi)
    {
      Run::axpy(-1.0, *iterate, *solution);
      // A maximum may lose a value that is not a number, a sum does not.
      if (!std::isfinite(normOf(*solution, NORM_2)))
      {
        result.step = result.increment = std::numeric_limits<Real>::quiet_NaN();
        return result;
      }
      result.step = std::max(result.step, normOf(*solution));
      size = std::max(size, normOf(*iterate));
    }
    result.increment = result.step / size;
    if (result.step > maxStep)
      result.part = maxStep / result.step;

    for (const auto& [increment, iterate] : psi)
      Run::axpy(result.part, *increment, *iterate);
    const auto& [solution, iterate] = velocity;
    Run::axpy(-1.0, *iterate, *solution);
    Run::axpy(result.part, *solution, *iterate);
    return result;
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file GhostedVector.h
 * @brief Operations on the vectors of the distributed fields, which keep copies
 *        of the values of their neighbours.
 */
#ifndef COPOS_RUN_GHOSTEDVECTOR_H
#define COPOS_RUN_GHOSTEDVECTOR_H

#include <cassert>
#include <cmath>

#include <petscvec.h>

#include <Rodin/Types.h>

namespace Copos::Run
{
  /**
   * @brief Refreshes the copies of a vector.
   * @param[in,out] v Vector. A sequential one has no copies, and nothing changes.
   */
  inline void updateGhosts(::Vec v)
  {
    PetscErrorCode ierr = VecGhostUpdateBegin(v, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(v, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  /**
   * @brief y <- y + a x, with the copies of y refreshed.
   * @param[in] a Factor of x.
   * @param[in] x Vector to add.
   * @param[in,out] y Vector that changes.
   */
  inline void axpy(Rodin::Real a, const ::Vec& x, ::Vec& y)
  {
    PetscErrorCode ierr = VecAXPY(y, a, x);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    updateGhosts(y);
  }

  /**
   * @brief z <- a x + b y, with the copies of z refreshed.
   * @param[in] a Factor of x.
   * @param[in] x First vector.
   * @param[in] b Factor of y.
   * @param[in] y Second vector.
   * @param[out] z Sum, in a vector that is neither x nor y.
   */
  inline void combine(
    Rodin::Real a, const ::Vec& x, Rodin::Real b, const ::Vec& y, ::Vec& z)
  {
    PetscErrorCode ierr = VecCopy(y, z);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecScale(z, b);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    axpy(a, x, z);
  }

  /**
   * @brief Largest absolute value of the entries of a vector.
   *
   * A maximum over the entries or over the processes may lose an entry that is not a
   * number. The 2-norm does not, so it says whether all of them are finite.
   *
   * @param[in] v Vector.
   * @return Largest absolute value, which is not finite if an entry is not.
   */
  inline Rodin::Real getLargestEntry(const ::Vec& v)
  {
    PetscReal norm = 0.0;
    PetscErrorCode ierr = VecNorm(v, NORM_2, &norm);
    assert(ierr == PETSC_SUCCESS);
    if (std::isfinite(norm))
    {
      ierr = VecNorm(v, NORM_INFINITY, &norm);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
    return norm;
  }

  /**
   * @brief Sets a vector and its copies to zero.
   * @param[out] v Vector.
   */
  inline void setZero(::Vec& v)
  {
    PetscErrorCode ierr = VecZeroEntries(v);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    updateGhosts(v);
  }
}

#endif

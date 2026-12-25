/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file NodalAverage.h
 * @brief Average of a function of the boundary at each node.
 */
#ifndef COPOS_CORONARY_NODALAVERAGE_H
#define COPOS_CORONARY_NODALAVERAGE_H

#include <cassert>
#include <cmath>
#include <utility>

#include <petscvec.h>

#include "Copos/Run/GhostedVector.h"

namespace Copos::Coronary
{
  /**
   * @brief Sets a field to the average of a function around each node.
   *
   * The value at the node @f$ i @f$ is
   * @f$ \int f \phi_i \, dS / \int \phi_i \, dS @f$, or zero where the second integral
   * vanishes, which is outside of the surface.
   *
   * @param[in] load Assembled linear form @f$ \int f \phi_i \, dS @f$.
   * @param[in] weight Assembled linear form @f$ \int \phi_i \, dS @f$.
   * @param[out] target Field in the space of the forms.
   */
  template <class Form, class Field>
  void setNodalAverage(const Form& load, const Form& weight, Field& target)
  {
    constexpr PetscReal ZeroWeight = 1.0e-30;
    std::as_const(target).flush();
    target.flush();
    ::Vec f = load.getVector();
    ::Vec w = weight.getVector();
    ::Vec x = target.getData();

    PetscInt size = 0;
    PetscErrorCode ierr = VecGetLocalSize(x, &size);
    assert(ierr == PETSC_SUCCESS);

    const PetscScalar *loads = nullptr, *weights = nullptr;
    PetscScalar* values = nullptr;
    ierr = VecGetArrayRead(f, &loads);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetArrayRead(w, &weights);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetArray(x, &values);
    assert(ierr == PETSC_SUCCESS);
    for (PetscInt i = 0; i < size; ++i)
    {
      values[i] = (std::abs(PetscRealPart(weights[i])) > ZeroWeight)
        ? loads[i] / weights[i]
        : PetscScalar(0);
    }
    ierr = VecRestoreArray(x, &values);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecRestoreArrayRead(w, &weights);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecRestoreArrayRead(f, &loads);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    Run::updateGhosts(x);
  }
}

#endif

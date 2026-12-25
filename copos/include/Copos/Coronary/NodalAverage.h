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

#include <algorithm>
#include <cassert>
#include <cmath>
#include <utility>

#include <petscvec.h>

#include <Rodin/Types.h>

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

    PetscInt sizeF = 0, sizeW = 0, sizeX = 0;
    PetscErrorCode ierr = VecGetLocalSize(f, &sizeF);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetLocalSize(w, &sizeW);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetLocalSize(x, &sizeX);
    assert(ierr == PETSC_SUCCESS);

    const PetscScalar *loads = nullptr, *weights = nullptr;
    PetscScalar* values = nullptr;
    ierr = VecGetArrayRead(f, &loads);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetArrayRead(w, &weights);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGetArray(x, &values);
    assert(ierr == PETSC_SUCCESS);
    const PetscInt size = std::min(sizeX, std::min(sizeF, sizeW));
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

    // The product refreshes the values of the nodes of the other processes.
    target *= Rodin::Real(1.0);
  }
}

#endif

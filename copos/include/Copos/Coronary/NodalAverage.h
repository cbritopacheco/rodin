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
    Run::checkPETSc(VecGetLocalSize(x, &size));

    const PetscScalar *loads = nullptr, *weights = nullptr;
    PetscScalar* values = nullptr;
    Run::checkPETSc(VecGetArrayRead(f, &loads));
    Run::checkPETSc(VecGetArrayRead(w, &weights));
    Run::checkPETSc(VecGetArray(x, &values));
    for (PetscInt i = 0; i < size; ++i)
    {
      values[i] = (std::abs(PetscRealPart(weights[i])) > ZeroWeight)
        ? loads[i] / weights[i]
        : PetscScalar(0);
    }
    Run::checkPETSc(VecRestoreArray(x, &values));
    Run::checkPETSc(VecRestoreArrayRead(w, &weights));
    Run::checkPETSc(VecRestoreArrayRead(f, &loads));
    Run::updateGhosts(x);
  }
}

#endif

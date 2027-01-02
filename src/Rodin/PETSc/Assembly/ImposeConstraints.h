/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_ASSEMBLY_IMPOSECONSTRAINTS_H
#define RODIN_PETSC_ASSEMBLY_IMPOSECONSTRAINTS_H

/**
 * @file
 * @brief Equations of the constrained degrees of freedom of a PETSc system.
 */

#include <cassert>
#include <vector>

#include <petscmat.h>

#include "Rodin/Assembly/ConstraintMap.h"
#include "Rodin/PETSc/Assembly/FieldLayout.h"

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Writes the equations of the constrained degrees of freedom in an
   * assembled system; collective.
   *
   * The row of an identified degree of freedom becomes
   * @f$ x_s - \sum_k c_k\,x_{m_k} = d_s @f$. The row of a fixed one becomes
   * @f$ x_i = g_i @f$, and its column goes to the right-hand side.
   *
   * Each process writes the rows that it owns. MatZeroRows and
   * MatZeroRowsColumns run only when some process has a row to write: PETSc
   * takes each call for a change of the pattern, and the direct solvers then
   * repeat their symbolic factorization.
   *
   * @param constraints Constraints of the system, resolved by finalize().
   * @param matrix Operator of the system.
   * @param vector Right-hand side of the system.
   * @param doMatrix Whether the operator is assembled.
   * @param doVector Whether the right-hand side is assembled. A system with
   * identified degrees of freedom assembles both.
   * @param rowOf Row of each degree of freedom of the test functions.
   * @param columnOf Column of each degree of freedom of the trial functions.
   */
  inline void imposeConstraints(
    const Rodin::Assembly::ConstraintMap<PetscScalar>& constraints, ::Mat matrix,
    ::Vec vector, bool doMatrix, bool doVector, const FieldLayout& rowOf = {},
    const FieldLayout& columnOf = {})
  {
    PetscInt begin, end;
    [[maybe_unused]] PetscErrorCode ierr = doMatrix
      ? MatGetOwnershipRange(matrix, &begin, &end)
                                   : VecGetOwnershipRange(vector, &begin, &end);
    assert(ierr == PETSC_SUCCESS);

    const MPI_Comm communicator =
      PetscObjectComm(doMatrix ? reinterpret_cast<PetscObject>(matrix)
                               : reinterpret_cast<PetscObject>(vector));

    // Degrees of freedom whose rows are owned by this process, and those rows.
    std::vector<Index> dofs;
    std::vector<PetscInt> rows;
    const auto add = [&](Index dof) {
      const PetscInt row = rowOf(static_cast<PetscInt>(dof));
      if (begin <= row && row < end)
      {
        dofs.push_back(dof);
        rows.push_back(row);
      }
    };
    const auto isAnyRow = [&] {
      int res = rows.empty() ? 0 : 1;
      MPI_Allreduce(MPI_IN_PLACE, &res, 1, MPI_INT, MPI_MAX, communicator);
      return res != 0;
    };

    for (const Index dof : constraints.getIdentifiedRows())
      add(dof);
    if (isAnyRow())
    {
      ierr = MatZeroRows(
        matrix, static_cast<PetscInt>(rows.size()), rows.data(), 0.0, nullptr, nullptr);
      assert(ierr == PETSC_SUCCESS);
      for (size_t k = 0; k < rows.size(); ++k)
      {
        ierr = MatSetValue(
          matrix, rows[k], columnOf(static_cast<PetscInt>(dofs[k])), 1.0, ADD_VALUES);
        assert(ierr == PETSC_SUCCESS);
        for (const auto& master : constraints.expand(dofs[k]))
        {
          ierr =
            MatSetValue(matrix, rows[k], columnOf(static_cast<PetscInt>(master.index)),
              -master.coefficient, ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
        }
        ierr = VecSetValue(
          vector, rows[k], constraints.getIdentificationValue(dofs[k]), INSERT_VALUES);
        assert(ierr == PETSC_SUCCESS);
      }
      ierr = MatAssemblyBegin(matrix, MAT_FINAL_ASSEMBLY);
      assert(ierr == PETSC_SUCCESS);
      ierr = MatAssemblyEnd(matrix, MAT_FINAL_ASSEMBLY);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAssemblyBegin(vector);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAssemblyEnd(vector);
      assert(ierr == PETSC_SUCCESS);
    }

    dofs.clear();
    rows.clear();
    for (Index dof = 0; dof < constraints.size(); ++dof)
    {
      if (constraints.isFixed(dof))
        add(dof);
    }
    if (!isAnyRow())
      return;
    const auto setValues = [&](::Vec target) {
      std::vector<PetscScalar> values;
      for (const Index dof : dofs)
        values.push_back(constraints.getFixedValue(dof));
      ierr = VecSetValues(target, static_cast<PetscInt>(rows.size()), rows.data(),
        values.data(), INSERT_VALUES);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAssemblyBegin(target);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAssemblyEnd(target);
      assert(ierr == PETSC_SUCCESS);
    };
    if (!doMatrix)
    {
      setValues(vector);
      return;
    }
    ::Vec fixed = nullptr;
    if (doVector)
    {
      ierr = VecDuplicate(vector, &fixed);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecZeroEntries(fixed);
      assert(ierr == PETSC_SUCCESS);
      setValues(fixed);
    }
    ierr = MatZeroRowsColumns(matrix, static_cast<PetscInt>(rows.size()), rows.data(),
      1.0, fixed, doVector ? vector : nullptr);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDestroy(&fixed);
    assert(ierr == PETSC_SUCCESS);
  }
}

#endif

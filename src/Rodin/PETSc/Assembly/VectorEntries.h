/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_ASSEMBLY_VECTORENTRIES_H
#define RODIN_PETSC_ASSEMBLY_VECTORENTRIES_H

/**
 * @file
 * @brief Entries of a right-hand side, collected before their insertion in PETSc.
 */

#include <cassert>
#include <vector>

#include <petscvec.h>

#include "Rodin/Assembly/ConstraintMap.h"
#include "Rodin/Math/Common.h"
#include "Rodin/PETSc/Assembly/ElementMatrix.h"

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Entries of a right-hand side computed by one thread.
   *
   * It is to a vector what MatrixEntries is to an operator: each thread
   * collects its entries, and one thread then inserts those of all of them.
   */
  class VectorEntries
  {
    public:
      /**
       * @brief Appends a contribution.
       * @param row Row of the contribution.
       * @param value Value of the contribution.
       */
      void add(PetscInt row, PetscScalar value)
      {
        m_rows.push_back(row);
        m_values.push_back(value);
      }

      /**
       * @brief Appends a contribution to the equation of a degree of freedom.
       * @param constraints Constraints of the system.
       * @param dof Degree of freedom; its contribution goes to its masters.
       * @param value Value of the contribution. Nothing is appended when it is zero.
       */
      void add(const Rodin::Assembly::ConstraintMap<PetscScalar>& constraints, Index dof,
        PetscScalar value)
      {
        if (value == PetscScalar(0))
          return;
        for (const auto& master : constraints.expand(dof))
        {
          add(static_cast<PetscInt>(master.index),
            Rodin::Math::conj(master.coefficient) * value);
        }
      }

      /**
       * @brief Appends the known part of the trial functions of an element.
       * @param element Element matrix.
       */
      void add(const ElementMatrix& element)
      {
        element.visitLoad([this](PetscInt row, PetscScalar value) { add(row, value); });
      }

      /**
       * @brief Adds the entries of all the threads to a vector.
       * @param vector Right-hand side of the system.
       * @param threads Entries of each thread.
       */
      static void insert(::Vec vector, const std::vector<VectorEntries>& threads)
      {
        for (const auto& thread : threads)
        {
          const PetscErrorCode ierr =
            VecSetValues(vector, static_cast<PetscInt>(thread.m_rows.size()),
              thread.m_rows.data(), thread.m_values.data(), ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
          (void)ierr;
        }
      }

    private:
      std::vector<PetscInt> m_rows;
      std::vector<PetscScalar> m_values;
  };
}

#endif

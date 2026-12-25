/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_ASSEMBLY_MATRIXENTRIES_H
#define RODIN_PETSC_ASSEMBLY_MATRIXENTRIES_H

/**
 * @file
 * @brief Entries of an operator, collected before their insertion in PETSc.
 */

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

#include <petscmat.h>

#include "Rodin/PETSc/Assembly/ElementMatrix.h"

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Entries of an operator computed by one thread.
   *
   * Several threads cannot insert in a PETSc matrix at the same time. Each
   * one collects the entries of its elements, and one thread then inserts
   * the entries of all of them, row by row.
   */
  class MatrixEntries
  {
    public:
      /**
       * @brief Constructs an empty list.
       * @param columns Number of columns of the operator.
       */
      explicit MatrixEntries(PetscInt columns)
        : m_columns(static_cast<std::uint64_t>(columns))
      {}

      /**
       * @brief Appends the contributions of an element.
       * @param element Element matrix.
       */
      void add(const ElementMatrix& element)
      {
        element.visitOperator([&](PetscInt row, PetscInt column, PetscScalar value) {
          m_entries.push_back({static_cast<std::uint64_t>(row) * m_columns +
              static_cast<std::uint64_t>(column),
            value});
        });
      }

      /**
       * @brief Adds the entries of all the threads to an operator.
       *
       * The entries are sorted, because PETSc finds the place of an entry
       * faster when the columns of a row increase.
       *
       * @param matrix Operator of the system.
       * @param threads Entries of each thread; the first one receives those of the others.
       */
      static void insert(::Mat matrix, std::vector<MatrixEntries>& threads)
      {
        auto& entries = threads.front().m_entries;
        const std::uint64_t width = threads.front().m_columns;
        for (auto it = threads.begin() + 1; it != threads.end(); ++it)
          entries.insert(entries.end(), it->m_entries.begin(), it->m_entries.end());
        std::sort(entries.begin(), entries.end(),
          [](const Entry& a, const Entry& b) { return a.position < b.position; });
        std::vector<PetscInt> columns;
        std::vector<PetscScalar> values;
        for (auto it = entries.begin(); it != entries.end();)
        {
          const std::uint64_t first = it->position - it->position % width;
          const PetscInt row = static_cast<PetscInt>(first / width);
          columns.clear();
          values.clear();
          for (; it != entries.end() && it->position < first + width; ++it)
          {
            columns.push_back(static_cast<PetscInt>(it->position - first));
            values.push_back(it->value);
          }
          const PetscErrorCode ierr =
            MatSetValues(matrix, 1, &row, static_cast<PetscInt>(columns.size()),
              columns.data(), values.data(), ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
          (void)ierr;
        }
      }

    private:
      /// @brief Contribution to an entry of the operator.
      struct Entry
      {
        /// @brief Position of the entry when the operator is read by rows.
        std::uint64_t position;

        /// @brief Value of the contribution.
        PetscScalar value;
      };

      std::uint64_t m_columns;
      std::vector<Entry> m_entries;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_ASSEMBLY_MATRIXWRITER_H
#define RODIN_PETSC_ASSEMBLY_MATRIXWRITER_H

/**
 * @file
 * @brief Addition of element matrices to a PETSc operator.
 */

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include <petscmat.h>

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Adds element matrices to an operator during one assembly.
   *
   * The first assembly of an operator finds its pattern, and MatSetValues()
   * does that. From the second one on the pattern is known, and what costs
   * time is to find the place of each entry in its row. This class sorts the
   * columns of the element once and then goes along each row a single time.
   *
   * # Architecture
   *
   * An assembled operator of type @c MATSEQAIJ is written in place. Any other
   * operator receives its entries through MatSetValues(), and so does an entry
   * out of the pattern, which waits until close(): the options of the matrix
   * decide about it. The contributions to an entry are added in the order in
   * which they arrive, so the sum has the same bits in both ways.
   *
   * No other call may change the operator while the writer is open.
   */
  class MatrixWriter
  {
    public:
      /// @brief Contribution to an entry out of the pattern.
      struct Missing
      {
        /// @brief Row of the entry.
        PetscInt row;

        /// @brief Column of the entry.
        PetscInt column;

        /// @brief Value of the contribution.
        PetscScalar value;
      };

      /**
       * @brief Columns of an element in increasing order.
       *
       * Equal columns keep their order in the element.
       */
      class Columns
      {
        public:
          /**
           * @brief Sorts the columns of an element.
           * @param columns Columns of the element.
           */
          void sort(std::span<const PetscInt> columns)
          {
            m_columns.clear();
            for (size_t k = 0; k < columns.size(); ++k)
              m_columns.emplace_back(columns[k], static_cast<PetscInt>(k));
            std::sort(m_columns.begin(), m_columns.end());
          }

          /**
           * @brief Gets the sorted columns.
           * @returns Each column with its position in the element.
           */
          const std::vector<std::pair<PetscInt, PetscInt>>& get() const
          {
            return m_columns;
          }

        private:
          std::vector<std::pair<PetscInt, PetscInt>> m_columns;
      };

      /**
       * @brief Opens an operator that is ready for an assembly.
       * @param matrix Operator with its entries at zero, or null when the
       * operator is not assembled.
       */
      explicit MatrixWriter(::Mat matrix)
        : m_matrix(matrix),
          m_rowCount(0),
          m_rowBegin(nullptr),
          m_columnOf(nullptr),
          m_values(nullptr)
      {
        PetscBool ready = PETSC_FALSE;
        if (!m_matrix)
          return;
        [[maybe_unused]] PetscErrorCode ierr = MatAssembled(m_matrix, &ready);
        assert(ierr == PETSC_SUCCESS);
        if (ready)
        {
          ierr = PetscObjectTypeCompare(
            reinterpret_cast<PetscObject>(m_matrix), MATSEQAIJ, &ready);
          assert(ierr == PETSC_SUCCESS);
        }
        if (!ready)
          return;
        ierr = MatGetRowIJ(m_matrix, 0, PETSC_FALSE, PETSC_FALSE, &m_rowCount,
          &m_rowBegin, &m_columnOf, &ready);
        assert(ierr == PETSC_SUCCESS);
        assert(ready);
        ierr = MatSeqAIJGetArray(m_matrix, &m_values);
        assert(ierr == PETSC_SUCCESS);
      }

      /// @param[in] other Source whose internal references cannot be copied.
      MatrixWriter(const MatrixWriter& other) = delete;

      /// @param[in] other Source whose internal references cannot be copied.
      MatrixWriter& operator=(const MatrixWriter& other) = delete;

      /// @brief Closes the operator.
      ~MatrixWriter()
      {
        close();
      }

      /**
       * @brief Says whether the entries are written in place.
       * @returns True for an assembled operator of type @c MATSEQAIJ.
       */
      bool isDirect() const
      {
        return m_values != nullptr;
      }

      /**
       * @brief Adds an element matrix.
       * @param rows Rows of the element.
       * @param columns Columns of the element.
       * @param values Entries of the element by rows.
       */
      void add(std::span<const PetscInt> rows, std::span<const PetscInt> columns,
        const PetscScalar* values)
      {
        if (!isDirect())
        {
          [[maybe_unused]] PetscErrorCode ierr =
            MatSetValues(m_matrix, static_cast<PetscInt>(rows.size()), rows.data(),
              static_cast<PetscInt>(columns.size()), columns.data(), values, ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
          return;
        }
        m_columns.sort(columns);
        for (size_t i = 0; i < rows.size(); ++i)
          addRow(rows[i], m_columns, values + i * columns.size(), m_missing);
      }

      /**
       * @brief Adds a row of an element matrix in place.
       *
       * Several threads can add at the same time when their rows are
       * different.
       *
       * @param row Row of the operator.
       * @param columns Columns of the element.
       * @param values Entries of the row, in the order of the element.
       * @param missing Receives the contributions out of the pattern.
       */
      void addRow(PetscInt row, const Columns& columns, const PetscScalar* values,
        std::vector<Missing>& missing) const
      {
        assert(isDirect() && 0 <= row && row < m_rowCount);
        const PetscInt* it = m_columnOf + m_rowBegin[row];
        const PetscInt* const end = m_columnOf + m_rowBegin[row + 1];
        // A row that couples many elements is too long to visit its columns.
        const bool isLong =
          static_cast<size_t>(end - it) > LongRow * columns.get().size();
        for (const auto& [column, position] : columns.get())
        {
          if (isLong)
          {
            it = std::lower_bound(it, end, column);
          }
          else
          {
            while (it != end && *it < column)
              ++it;
          }
          if (it != end && *it == column)
            m_values[it - m_columnOf] += values[position];
          else if (values[position] != PetscScalar(0))
            missing.push_back({row, column, values[position]});
        }
      }

      /**
       * @brief Gets the first row of a part of the operator.
       *
       * The parts have about the same number of entries.
       *
       * @param part Index of the part, which can be equal to their number.
       * @param count Number of parts.
       * @returns First row of the part.
       */
      PetscInt getPartBegin(size_t part, size_t count) const
      {
        assert(isDirect());
        if (part >= count)
          return m_rowCount;
        const size_t entries = static_cast<size_t>(m_rowBegin[m_rowCount]);
        const PetscInt first = static_cast<PetscInt>(entries * part / count);
        return static_cast<PetscInt>(
          std::lower_bound(m_rowBegin, m_rowBegin + m_rowCount, first) - m_rowBegin);
      }

      /**
       * @brief Keeps contributions out of the pattern until close().
       * @param missing Contributions, in the order of the additions.
       */
      void defer(const std::vector<Missing>& missing)
      {
        m_missing.insert(m_missing.end(), missing.begin(), missing.end());
      }

      /**
       * @brief Gives the operator back to PETSc.
       *
       * MatAssemblyBegin() must come after it.
       */
      void close()
      {
        if (!isDirect())
          return;
        [[maybe_unused]] PetscErrorCode ierr = MatSeqAIJRestoreArray(m_matrix, &m_values);
        assert(ierr == PETSC_SUCCESS);
        PetscBool done = PETSC_FALSE;
        ierr = MatRestoreRowIJ(m_matrix, 0, PETSC_FALSE, PETSC_FALSE, &m_rowCount,
          &m_rowBegin, &m_columnOf, &done);
        assert(ierr == PETSC_SUCCESS);
        m_values = nullptr;
        for (const auto& [row, column, value] : m_missing)
        {
          ierr = MatSetValue(m_matrix, row, column, value, ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
        }
        m_missing.clear();
      }

    private:
      /**
       * @brief Entries of a row for each column of the element above which
       * the place of a column is found by bisection.
       */
      static constexpr size_t LongRow = 32;

      ::Mat m_matrix;

      // Pattern and values of an operator that is written in place.
      PetscInt m_rowCount;
      const PetscInt* m_rowBegin;
      const PetscInt* m_columnOf;
      PetscScalar* m_values;

      Columns m_columns;
      std::vector<Missing> m_missing;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_ASSEMBLY_ELEMENTMATRIX_H
#define RODIN_PETSC_ASSEMBLY_ELEMENTMATRIX_H

/**
 * @file
 * @brief Element matrix added to a PETSc system under linear constraints.
 */

#include <array>
#include <cassert>
#include <span>
#include <utility>
#include <vector>

#include <petscmat.h>

#include "Rodin/Assembly/ConstraintMap.h"
#include "Rodin/Math/Common.h"
#include "Rodin/PETSc/Assembly/FieldLayout.h"
#include "Rodin/PETSc/Assembly/MatrixWriter.h"

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Element matrix in the rows and columns of a system.
   *
   * The constraints write each degree of freedom of an element with its
   * masters, @f$ x_j = \sum_c C_{jc}\,x_c + d_j @f$. An element matrix
   * @f$ K @f$ then adds @f$ C^* K C @f$ to the operator and
   * @f$ -C^* K d @f$ to the right-hand side.
   *
   * # Architecture
   *
   * setRows() and setColumns() find the masters of an element once,
   * evaluate() stores @f$ K @f$, and addTo() gives all the entries to the
   * operator at once. The contributions to an entry of the system keep the order
   * of the loop over the rows and the columns of the element, so their sum
   * has the same bits as when they are added one by one.
   */
  class ElementMatrix
  {
    public:
      /// @brief Constraints of the degrees of freedom of a system.
      using ConstraintMap = Rodin::Assembly::ConstraintMap<PetscScalar>;

      /// @brief Constructs the element matrix of an operator without constraints.
      ElementMatrix()
        : m_constraints(nullptr),
          m_operator(true),
          m_rowCount(0),
          m_columnCount(0)
      {}

      /**
       * @brief Constructs the element matrix of a constrained system.
       * @param constraints Constraints of the system, which must outlive this object.
       * @param assembled Whether the operator is assembled. It then keeps the
       * columns with a prescribed value; otherwise they go to the right-hand side.
       * @param rowOf Row of each degree of freedom of the test functions.
       * @param columnOf Column of each degree of freedom of the trial functions.
       */
      ElementMatrix(const ConstraintMap& constraints, bool assembled,
        FieldLayout rowOf = {}, FieldLayout columnOf = {})
        : m_constraints(&constraints),
          m_operator(assembled),
          m_rowOf(std::move(rowOf)),
          m_columnOf(std::move(columnOf)),
          m_rowCount(0),
          m_columnCount(0)
      {}

      /**
       * @brief Sets the degrees of freedom of the test functions.
       * @param dofs Indices in the space of the test field.
       * @param offset Index in the system of the first degree of freedom of the field.
       * @returns This object.
       */
      template <class DOFs>
      ElementMatrix& setRows(const DOFs& dofs, size_t offset = 0)
      {
        m_rowCount = expand(m_rows, dofs, offset, m_rowOf);
        return *this;
      }

      /**
       * @brief Sets the degrees of freedom of the trial functions.
       * @param dofs Indices in the space of the trial field.
       * @param offset Index in the system of the first degree of freedom of the field.
       * @returns This object.
       */
      template <class DOFs>
      ElementMatrix& setColumns(const DOFs& dofs, size_t offset = 0)
      {
        m_columnCount = expand(m_columns, dofs, offset, m_columnOf);
        m_known.clear();
        if (!m_constraints)
          return *this;
        for (size_t j = 0; j < m_columnCount; ++j)
        {
          const Index column = static_cast<Index>(offset) + static_cast<Index>(dofs[j]);
          PetscScalar value = 0;
          if (m_operator && m_constraints->isIdentified(column))
            value = m_constraints->getIdentificationValue(column);
          else if (!m_operator && m_constraints->isFixed(column))
            value = m_constraints->getFixedValue(column);
          if (value != PetscScalar(0))
            m_known.emplace_back(j, value);
        }
        return *this;
      }

      /**
       * @brief Gets the number of degrees of freedom of the test functions.
       * @returns Number of rows given to setRows().
       */
      size_t getRowCount() const
      {
        return m_rowCount;
      }

      /**
       * @brief Gets the number of degrees of freedom of the trial functions.
       * @returns Number of columns given to setColumns().
       */
      size_t getColumnCount() const
      {
        return m_columnCount;
      }

      /**
       * @brief Evaluates the entries between the degrees of freedom of the element.
       * @param entry Value of the entry of a local row and a local column.
       */
      template <class Entry>
      void evaluate(const Entry& entry)
      {
        m_entries.resize(m_rowCount * m_columnCount);
        auto it = m_entries.begin();
        for (size_t i = 0; i < m_rowCount; ++i)
        {
          for (size_t j = 0; j < m_columnCount; ++j)
            *it++ = static_cast<PetscScalar>(entry(i, j));
        }
      }

      /**
       * @brief Gets the rows of the operator that receive the element.
       * @returns Masters of the degrees of freedom of the test functions.
       */
      std::span<const PetscInt> getRows() const
      {
        return m_rows.indices;
      }

      /**
       * @brief Gets the columns of the operator that receive the element.
       * @returns Masters of the degrees of freedom of the trial functions.
       */
      std::span<const PetscInt> getColumns() const
      {
        return m_columns.indices;
      }

      /**
       * @brief Gets the contributions to the operator.
       * @returns Entries between getRows() and getColumns(), by rows. They are
       * valid until the next call to evaluate().
       */
      std::span<const PetscScalar> getValues()
      {
        if (m_rows.isIdentity && m_columns.isIdentity)
          return m_entries;
        m_values.resize(m_rows.indices.size() * m_columns.indices.size());
        auto it = m_values.begin();
        for (const Master& row : m_rows.masters)
        {
          const PetscScalar weight = Rodin::Math::conj(row.coefficient);
          const PetscScalar* entries = m_entries.data() + row.local * m_columnCount;
          for (const Master& column : m_columns.masters)
            *it++ = weight * entries[column.local] * column.coefficient;
        }
        return m_values;
      }

      /**
       * @brief Visits the contributions of the known part of the trial
       * functions to the right-hand side.
       * @param add Receives the row and the value of each one.
       */
      template <class Add>
      void visitLoad(const Add& add) const
      {
        if (m_known.empty())
          return;
        for (size_t r = 0; r < m_rows.indices.size(); ++r)
        {
          const Master& row = m_rows.masters[r];
          for (const auto& [j, value] : m_known)
          {
            add(m_rows.indices[r],
              -Rodin::Math::conj(row.coefficient) *
                m_entries[row.local * m_columnCount + j] * value);
          }
        }
      }

      /**
       * @brief Adds the contributions to an operator.
       *
       * The zero ones are added too: the options of the matrix decide
       * whether they belong to its pattern.
       *
       * @param matrix Operator of the system.
       */
      void addTo(MatrixWriter& matrix)
      {
        matrix.add(getRows(), getColumns(), getValues().data());
      }

      /**
       * @brief Adds the known part of the trial functions to a right-hand side.
       * @param vector Right-hand side of the system.
       */
      void addTo(::Vec vector) const
      {
        visitLoad([&](PetscInt row, PetscScalar value) {
          [[maybe_unused]] const PetscErrorCode ierr =
            VecSetValue(vector, row, value, ADD_VALUES);
          assert(ierr == PETSC_SUCCESS);
        });
      }

      /**
       * @brief Adds the contributions to a system.
       * @param matrix Operator. It changes only when the operator is assembled.
       * @param vector Right-hand side.
       */
      void addTo(MatrixWriter& matrix, ::Vec vector)
      {
        if (m_operator)
          addTo(matrix);
        addTo(vector);
      }

      /**
       * @brief Adds an assembled operator to a system.
       *
       * Each process adds the rows that it owns.
       *
       * @param source Operator to add.
       * @param rowOffset Index in the system of the first row.
       * @param columnOffset Index in the system of the first column.
       * @param matrix Operator of the system. It changes only when the operator is
       * assembled.
       * @param vector Right-hand side of the system.
       */
      void addOperator(::Mat source, size_t rowOffset, size_t columnOffset,
        MatrixWriter& matrix, ::Vec vector)
      {
        PetscInt begin, end;
        [[maybe_unused]] PetscErrorCode ierr = MatGetOwnershipRange(source, &begin, &end);
        assert(ierr == PETSC_SUCCESS);
        for (PetscInt i = begin; i < end; ++i)
        {
          PetscInt count;
          const PetscInt* columns;
          const PetscScalar* values;
          ierr = MatGetRow(source, i, &count, &columns, &values);
          assert(ierr == PETSC_SUCCESS);
          setRows(std::array{i}, rowOffset);
          setColumns(std::span(columns, static_cast<size_t>(count)), columnOffset);
          evaluate([&](size_t, size_t j) { return values[j]; });
          addTo(matrix, vector);
          ierr = MatRestoreRow(source, i, &count, &columns, &values);
          assert(ierr == PETSC_SUCCESS);
        }
      }

    private:
      /// @brief Term of the expansion of a degree of freedom of the element.
      struct Master
      {
        /// @brief Position of the degree of freedom in the element.
        size_t local;

        /// @brief Coefficient of the master.
        PetscScalar coefficient;
      };

      /// @brief Masters of the degrees of freedom of the element.
      struct Masters
      {
        /// @brief Index of each master in the layout of PETSc.
        std::vector<PetscInt> indices;

        /// @brief Term that each master comes from.
        std::vector<Master> masters;

        /// @brief Whether each degree of freedom is its own only master.
        bool isIdentity = true;
      };

      /**
       * @brief Writes the degrees of freedom of the element with their masters.
       * @param out Masters of the degrees of freedom.
       * @param dofs Indices in the space of the field.
       * @param offset Index in the system of the first degree of freedom of the field.
       * @param layout Position of each degree of freedom of the system in PETSc.
       * @returns Number of degrees of freedom of the element.
       */
      template <class DOFs>
      size_t expand(
        Masters& out, const DOFs& dofs, size_t offset, const FieldLayout& layout) const
      {
        const size_t count = static_cast<size_t>(dofs.size());
        out.indices.clear();
        out.masters.clear();
        out.isIdentity = true;
        for (size_t k = 0; k < count; ++k)
        {
          const Index dof = static_cast<Index>(offset) + static_cast<Index>(dofs[k]);
          if (!m_constraints)
          {
            out.indices.push_back(layout(static_cast<PetscInt>(dof)));
            out.masters.push_back({k, PetscScalar(1)});
            continue;
          }
          for (const auto& master : m_constraints->expand(dof))
          {
            out.indices.push_back(layout(static_cast<PetscInt>(master.index)));
            out.masters.push_back({k, master.coefficient});
            out.isIdentity = out.isIdentity && master.index == dof &&
              master.coefficient == PetscScalar(1);
          }
          out.isIdentity = out.isIdentity && out.masters.size() == k + 1;
        }
        return count;
      }

      const ConstraintMap* m_constraints;
      bool m_operator;
      FieldLayout m_rowOf, m_columnOf;

      size_t m_rowCount, m_columnCount;
      Masters m_rows, m_columns;

      // Local columns with a known part, and its value.
      std::vector<std::pair<size_t, PetscScalar>> m_known;

      // Entries by rows: of the element, and of the call to PETSc.
      std::vector<PetscScalar> m_entries, m_values;
  };
}

#endif

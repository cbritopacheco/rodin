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
 * @brief Element matrices of a thread, collected before their insertion in PETSc.
 */

#include <span>
#include <vector>

#include <petscmat.h>

#include "Rodin/PETSc/Assembly/ElementMatrix.h"
#include "Rodin/PETSc/Assembly/MatrixWriter.h"

namespace Rodin::PETSc::Assembly
{
  /**
   * @brief Element matrices computed by one thread.
   *
   * Several threads cannot add to the same row at the same time. Each one
   * collects its element matrices. Then each one adds the rows of its own part
   * of the operator, from the elements of all the threads. When the threads
   * take the elements in order, the additions keep the order of the mesh, and
   * the operator has the same bits for any number of threads.
   *
   * A thread that works alone needs no list and adds its elements at once.
   */
  class MatrixEntries
  {
    public:
      /// @brief Constructs an empty list.
      MatrixEntries()
        : m_writer(nullptr)
      {}

      /**
       * @brief Constructs the list of a thread.
       * @param writer Open operator.
       * @param threads Number of threads.
       */
      MatrixEntries(MatrixWriter& writer, size_t threads)
        : m_writer(threads == 1 ? &writer : nullptr)
      {}

      /**
       * @brief Appends the contributions of an element.
       * @param element Element matrix.
       */
      void add(ElementMatrix& element)
      {
        if (m_writer)
        {
          element.addTo(*m_writer);
          return;
        }
        const auto rows = element.getRows();
        const auto columns = element.getColumns();
        const auto values = element.getValues();
        m_elements.push_back({rows.size(), columns.size()});
        m_indices.insert(m_indices.end(), rows.begin(), rows.end());
        m_indices.insert(m_indices.end(), columns.begin(), columns.end());
        m_values.insert(m_values.end(), values.begin(), values.end());
      }

      /**
       * @brief Adds the elements of all the threads to the rows of one part of
       * the operator.
       *
       * The operator must be written in place. All the threads can call this
       * function at the same time.
       *
       * @param writer Open operator.
       * @param threads Elements of each thread.
       * @param part Index of the part.
       * @param count Number of parts.
       * @returns Contributions out of the pattern, for MatrixWriter::defer().
       */
      static std::vector<MatrixWriter::Missing> insertPart(const MatrixWriter& writer,
        const std::vector<MatrixEntries>& threads, size_t part, size_t count)
      {
        const PetscInt begin = writer.getPartBegin(part, count);
        const PetscInt end = writer.getPartBegin(part + 1, count);
        MatrixWriter::Columns sorted;
        std::vector<MatrixWriter::Missing> missing;
        visit(threads, [&](auto rows, auto columns, const PetscScalar* values) {
          bool isSorted = false;
          for (size_t i = 0; i < rows.size(); ++i)
          {
            if (rows[i] < begin || rows[i] >= end)
              continue;
            if (!isSorted)
              sorted.sort(columns);
            isSorted = true;
            writer.addRow(rows[i], sorted, values + i * columns.size(), missing);
          }
        });
        return missing;
      }

      /**
       * @brief Adds the elements of all the threads to an operator.
       * @param writer Open operator.
       * @param threads Elements of each thread.
       */
      static void insert(MatrixWriter& writer, const std::vector<MatrixEntries>& threads)
      {
        visit(threads, [&](auto rows, auto columns, const PetscScalar* values) {
          writer.add(rows, columns, values);
        });
      }

    private:
      /// @brief Size of an element matrix.
      struct Element
      {
        /// @brief Number of rows.
          size_t rows;

        /// @brief Number of columns.
          size_t columns;
      };

      /**
       * @brief Visits the elements of all the threads.
       * @param threads Elements of each thread.
       * @param add Receives the rows, the columns and the entries of each one.
       */
      template <class Add>
      static void visit(const std::vector<MatrixEntries>& threads, const Add& add)
      {
        for (const auto& thread : threads)
        {
          const PetscInt* indices = thread.m_indices.data();
          const PetscScalar* values = thread.m_values.data();
          for (const auto& [rows, columns] : thread.m_elements)
          {
            add(std::span(indices, rows), std::span(indices + rows, columns), values);
            indices += rows + columns;
            values += rows * columns;
          }
        }
      }

      // Receives the elements of a thread that works alone.
      MatrixWriter* m_writer;

      std::vector<Element> m_elements;

      // Rows and columns of each element, and its entries by rows.
      std::vector<PetscInt> m_indices;
      std::vector<PetscScalar> m_values;
  };
}

#endif

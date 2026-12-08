/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_MATH_SPATIALMATRIX_H
#define RODIN_KOKKOS_MATH_SPATIALMATRIX_H

/**
 * @file
 * @brief Device-callable bounded spatial matrix.
 */

#include <Kokkos_Core.hpp>
#include "Rodin/Configure.h"
#include "Rodin/Types.h"

namespace Rodin::Kokkos::Math
{
  /**
   * @brief Device-local matrix with at most three rows and columns.
   *
   * Active dimensions include zero for point geometry. Storage never allocates.
   */
  class SpatialMatrix
  {
    public:
      /// @brief Largest active row or column count.
      static constexpr Index MaxSize = RODIN_MAXIMAL_SPACE_DIMENSION;

      /// @brief Constructs the empty matrix.
      KOKKOS_INLINE_FUNCTION SpatialMatrix()
        : m_rows(0),
          m_cols(0),
          m_data{}
      {}

      /**
       * @brief Constructs a zero matrix.
       * @param rows Active row count.
       * @param cols Active column count.
       */
      KOKKOS_INLINE_FUNCTION SpatialMatrix(Index rows, Index cols)
        : m_rows(rows),
          m_cols(cols),
          m_data{}
      {
        KOKKOS_ASSERT(rows <= MaxSize && cols <= MaxSize);
      }

      /// @brief Returns the row count. @return Active row count.
      KOKKOS_INLINE_FUNCTION Index rows() const
      {
        return m_rows;
      }

      /// @brief Returns the column count. @return Active column count.
      KOKKOS_INLINE_FUNCTION Index cols() const
      {
        return m_cols;
      }

      /**
       * @brief Accesses a matrix entry.
       * @param row Active row index.
       * @param col Active column index.
       * @return Mutable matrix entry.
       */
      KOKKOS_INLINE_FUNCTION Real& operator()(Index row, Index col)
      {
        KOKKOS_ASSERT(row < m_rows && col < m_cols);
        return m_data[row * MaxSize + col];
      }

      /**
       * @brief Accesses a matrix entry.
       * @param row Active row index.
       * @param col Active column index.
       * @return SpatialMatrix entry value.
       */
      KOKKOS_INLINE_FUNCTION Real operator()(Index row, Index col) const
      {
        KOKKOS_ASSERT(row < m_rows && col < m_cols);
        // Selected rather than indexed on the device, so that dynamic indices
        // do not keep the matrix in scratch memory.
        KOKKOS_IF_ON_DEVICE(
          (const Real r0 = col == 0 ? m_data[0] : (col == 1 ? m_data[1] : m_data[2]);
            const Real r1 = col == 0 ? m_data[3] : (col == 1 ? m_data[4] : m_data[5]);
            const Real r2 = col == 0 ? m_data[6] : (col == 1 ? m_data[7] : m_data[8]);
            return row == 0 ? r0 : (row == 1 ? r1 : r2);))
        KOKKOS_IF_ON_HOST((return m_data[row * MaxSize + col];))
      }

      /**
       * @brief Computes the determinant of a square matrix.
       * @return Signed determinant, with empty determinant equal to one.
       */
      KOKKOS_INLINE_FUNCTION Real determinant() const
      {
        KOKKOS_ASSERT(m_rows == m_cols);
        if (m_rows == 0)
          return 1;
        if (m_rows == 1)
          return operator()(0, 0);
        if (m_rows == 2)
        {
          return operator()(0, 0) * operator()(1, 1) -
                 operator()(0, 1) * operator()(1, 0);
        }
        return operator()(0, 0) *
          (operator()(1, 1) * operator()(2, 2) - operator()(1, 2) * operator()(2, 1)) -
               operator()(0, 1) *
          (operator()(1, 0) * operator()(2, 2) - operator()(1, 2) * operator()(2, 0)) +
               operator()(0, 2) *
          (operator()(1, 0) * operator()(2, 1) - operator()(1, 1) * operator()(2, 0));
      }

      /**
       * @brief Computes the inverse of a nonsingular square matrix.
       * @return Inverse matrix, including the empty inverse in dimension zero.
       */
      KOKKOS_INLINE_FUNCTION SpatialMatrix inverse() const
      {
        KOKKOS_ASSERT(m_rows == m_cols);
        SpatialMatrix result(m_rows, m_cols);
        const Real det = determinant();
        KOKKOS_ASSERT(det != 0);
        // One division, instead of one per entry.
        const Real inverse = 1 / det;
        if (m_rows == 1)
          result(0, 0) = inverse;
        else if (m_rows == 2)
        {
          result(0, 0) = operator()(1, 1) * inverse;
          result(0, 1) = -operator()(0, 1) * inverse;
          result(1, 0) = -operator()(1, 0) * inverse;
          result(1, 1) = operator()(0, 0) * inverse;
        }
        else if (m_rows == 3)
        {
          for (Index i = 0; i < 3; ++i)
          {
            for (Index j = 0; j < 3; ++j)
            {
              const Index r0 = (j + 1) % 3;
              const Index r1 = (j + 2) % 3;
              const Index c0 = (i + 1) % 3;
              const Index c1 = (i + 2) % 3;
              result(i, j) = (operator()(r0, c0) * operator()(r1, c1) -
                               operator()(r0, c1) * operator()(r1, c0)) *
                inverse;
            }
          }
        }
        return result;
      }

    private:
      Index m_rows;
      Index m_cols;
      ::Kokkos::Array<Real, MaxSize * MaxSize> m_data;
  };
}

#endif

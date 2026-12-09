/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_MATH_SPATIALVECTOR_H
#define RODIN_KOKKOS_MATH_SPATIALVECTOR_H

/**
 * @file
 * @brief Device-callable bounded spatial vector.
 */

#include <Kokkos_Core.hpp>
#include "Rodin/Configure.h"
#include "Rodin/Types.h"

namespace Rodin::Kokkos::Math
{
  /**
   * @brief Device-local vector with at most three active coordinates.
   *
   * Storage is independent of host Eigen evaluation and never allocates.
   */
  class SpatialVector
  {
    public:
      /// @brief Largest active dimension.
      static constexpr Index MaxSize = RODIN_MAXIMAL_SPACE_DIMENSION;

      /// @brief Constructs the empty coordinate tuple of a reference point.
      KOKKOS_INLINE_FUNCTION SpatialVector()
        : m_size(0),
          m_data{}
      {}

      /**
       * @brief Constructs a zero vector.
       * @param size Active dimension, between zero and three.
       */
      KOKKOS_INLINE_FUNCTION explicit SpatialVector(Index size)
        : m_size(size),
          m_data{}
      {
        KOKKOS_ASSERT(size <= MaxSize);
      }

      /// @brief Returns the active dimension. @return Coordinate count.
      KOKKOS_INLINE_FUNCTION Index size() const
      {
        return m_size;
      }

      /// @brief Returns the active dimension. @return Coordinate count.
      KOKKOS_INLINE_FUNCTION Index getDimension() const
      {
        return m_size;
      }

      /**
       * @brief Accesses a coordinate.
       * @param i Active coordinate index.
       * @return Mutable coordinate.
       */
      KOKKOS_INLINE_FUNCTION Real& operator()(Index i)
      {
        KOKKOS_ASSERT(i < m_size);
        return m_data[i];
      }

      /**
       * @brief Accesses a coordinate.
       * @param i Active coordinate index.
       * @return Coordinate value.
       */
      KOKKOS_INLINE_FUNCTION Real operator()(Index i) const
      {
        KOKKOS_ASSERT(i < m_size);
        // Selected rather than indexed on the device, so that a dynamic index
        // does not keep the vector in scratch memory.
        KOKKOS_IF_ON_DEVICE(
          (return i == 0 ? m_data[0] : (i == 1 ? m_data[1] : m_data[2]);))
        KOKKOS_IF_ON_HOST((return m_data[i];))
      }

      /**
       * @brief Accesses a coordinate.
       * @param i Active coordinate index.
       * @return Mutable coordinate.
       */
      KOKKOS_INLINE_FUNCTION Real& operator[](Index i)
      {
        return operator()(i);
      }

      /**
       * @brief Accesses a coordinate.
       * @param i Active coordinate index.
       * @return Coordinate value.
       */
      KOKKOS_INLINE_FUNCTION Real operator[](Index i) const
      {
        return operator()(i);
      }

    private:
      Index m_size;
      ::Kokkos::Array<Real, MaxSize> m_data;
  };
}

#endif

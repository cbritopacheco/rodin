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
#include "Rodin/Types.h"

namespace Rodin::Kokkos::Math
{
  /**
   * @brief Upper bound of a loop over the active entries of a private array.
   *
   * On the device, the loop runs to the capacity of the array and skips the
   * inactive entries, so that it unrolls with constant indices: a private
   * array accessed at a dynamic index, or in a loop of dynamic bound, is kept
   * in scratch memory instead of registers. On the host, the loop stops at the
   * active count.
   *
   * @param count Number of active entries.
   * @param capacity Capacity of the array, at least @p count.
   * @return @p capacity on the device, @p count on the host.
   */
  KOKKOS_FORCEINLINE_FUNCTION Index getLoopBound(Index count, Index capacity)
  {
    KOKKOS_ASSERT(count <= capacity);
    (void) count;
    (void) capacity;
    KOKKOS_IF_ON_DEVICE((return capacity;))
    KOKKOS_IF_ON_HOST((return count;))
  }

  /**
   * @brief Calls a function on the active indices of a spatial dimension.
   *
   * The loop takes the form of getLoopBound(), so that the spatial vectors and
   * matrices it goes through stay in registers on the device.
   *
   * @param count Active dimension, at most three.
   * @param f Function called with each index below @p count, in order.
   */
  template <class F>
  KOKKOS_FORCEINLINE_FUNCTION void forEachIndex(Index count, const F& f)
  {
    const Index bound = getLoopBound(count, 3);
#ifdef KOKKOS_ENABLE_PRAGMA_UNROLL
    _Pragma("unroll")
#endif
    for (Index i = 0; i < bound; ++i)
    {
      if (i < count)
        f(i);
    }
  }

  /**
   * @brief Device-local vector with at most three active coordinates.
   *
   * Storage is independent of host Eigen evaluation and never allocates.
   */
  class SpatialVector
  {
    public:
      /// @brief Largest active dimension.
      static constexpr Index Capacity = 3;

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
        KOKKOS_ASSERT(size <= 3);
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
        KOKKOS_IF_ON_DEVICE((return i == 0 ? m_data[0] : (i == 1 ? m_data[1] : m_data[2]);))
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
      ::Kokkos::Array<Real, 3> m_data;
  };
}

#endif

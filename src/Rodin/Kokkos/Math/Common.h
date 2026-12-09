/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_MATH_COMMON_H
#define RODIN_KOKKOS_MATH_COMMON_H

/**
 * @file
 * @brief Device-callable loops over bounded spatial storage.
 */

#include <Kokkos_Core.hpp>
#include "Rodin/Configure.h"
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
  KOKKOS_FORCEINLINE_FUNCTION Index getUpperBound(Index count, Index capacity)
  {
    KOKKOS_ASSERT(count <= capacity);
    (void)count;
    (void)capacity;
    KOKKOS_IF_ON_DEVICE((return capacity;))
    KOKKOS_IF_ON_HOST((return count;))
  }

  /**
   * @brief Calls a function on the active indices of a spatial dimension.
   *
   * The loop takes the form of getUpperBound(), so that the spatial vectors and
   * matrices it goes through stay in registers on the device.
   *
   * @param count Active dimension, at most three.
   * @param f Function called with each index below @p count, in order.
   */
  template <class F>
  KOKKOS_FORCEINLINE_FUNCTION void forEachIndex(Index count, const F& f)
  {
    const Index bound = getUpperBound(count, RODIN_MAXIMAL_SPACE_DIMENSION);
#ifdef KOKKOS_ENABLE_PRAGMA_UNROLL
    _Pragma("unroll")
#endif
      for (Index i = 0; i < bound; ++i)
    {
      if (i < count)
        f(i);
    }
  }
}

#endif

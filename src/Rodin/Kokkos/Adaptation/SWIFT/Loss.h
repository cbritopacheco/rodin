/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_ADAPTATION_SWIFT_LOSS_H
#define RODIN_KOKKOS_ADAPTATION_SWIFT_LOSS_H

#include <Kokkos_Core.hpp>

#include "Rodin/Adaptation/SWIFT/Loss.h"
#include "Rodin/Kokkos/View.h"

namespace Rodin::Kokkos
{
  /** @brief Fixed-scale SWIFT loss copied by value into a Kokkos kernel. */
  template <>
  struct View<Adaptation::SWIFT::Loss>
  {
    /**
     * @brief Copies the squared scale from the host loss.
     * @param loss Host fitting loss.
     */
    explicit View(const Adaptation::SWIFT::Loss& loss)
      : m_scale2(loss.getScaleSquared())
    {}

    /**
     * @brief Evaluates the Welsch cost without cancellation near zero.
     * @param residual Signed level-set residual.
     * @returns The robust loss value.
     */
    KOKKOS_INLINE_FUNCTION Real getValue(Real residual) const
    {
      return -Real(0.5) * m_scale2 * ::Kokkos::expm1(-residual * residual / m_scale2);
    }

    /**
     * @brief Evaluates the influence weight, including its limit at zero.
     * @param residual Signed level-set residual.
     * @returns The robust influence weight.
     */
    KOKKOS_INLINE_FUNCTION Real getWeight(Real residual) const
    {
      return ::Kokkos::exp(-residual * residual / m_scale2);
    }

    /**
     * @brief Evaluates the first derivative with respect to the residual.
     * @param residual Signed level-set residual.
     * @returns The signed influence.
     */
    KOKKOS_INLINE_FUNCTION Real getInfluence(Real residual) const
    {
      return getWeight(residual) * residual;
    }

    /**
     * @brief Evaluates the second derivative with respect to the residual.
     * @param residual Signed level-set residual.
     * @returns The curvature, which need not be positive.
     */
    KOKKOS_INLINE_FUNCTION Real getCurvature(Real residual) const
    {
      return getWeight(residual) * (Real(1) - Real(2) * residual * residual / m_scale2);
    }

    private:
      Real m_scale2;
  };
}

#endif

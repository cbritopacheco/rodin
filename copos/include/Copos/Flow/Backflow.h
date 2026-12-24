/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_FLOW_BACKFLOW_H
#define COPOS_FLOW_BACKFLOW_H

/**
 * @file Backflow.h
 * @brief The entering part of a flux, which stabilizes open boundaries.
 */

#include <Rodin/Variational.h>

namespace Copos::Flow
{
  /**
   * @brief Speed at which a fluid enters the domain, @f$\max(-c\cdot n, 0)@f$.
   *
   * The convective form with the Temam term,
   * @f[
   *   \rho\,((c\cdot\nabla)u, v) + \tfrac{\rho}{2}\,((\nabla\cdot c)\,u, v),
   * @f]
   * leaves for @f$v = u@f$ the flux
   * @f$\frac{\rho}{2}\int_\Gamma (c\cdot n)\,|u|^2@f$. It takes energy out where
   * the fluid leaves and brings it in, without a bound, where it enters. Adding
   * @f$\frac{\rho}{2}\int_\Gamma \max(-c\cdot n, 0)\,u\cdot v@f$ cancels exactly
   * the second part. The rule depends on the sign of the flux alone, so it is
   * the same on every boundary under a prescribed pressure: the inlets as much
   * as the outlets.
   *
   * @tparam Velocity Type of the convecting velocity.
   * @tparam Normal Type of the normal.
   * @param[in] c Convecting velocity, relative to the mesh when it moves.
   * @param[in] n Outward unit normal.
   * @return The entering speed as a function on the boundary.
   */
  template <class Velocity, class Normal>
  auto entering(const Velocity& c, const Normal& n)
  {
    using namespace Rodin::Variational;
    return Max(-Dot(c, n), 0.0);
  }
}

#endif

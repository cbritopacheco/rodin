/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_COPOS_FLOW_MESHTRANSPORT_H
#define RODIN_COPOS_FLOW_MESHTRANSPORT_H

/**
 * @file MeshTransport.h
 * @brief Velocity with which a moving mesh transports the fluid over one step.
 */

#include <Rodin/Variational.h>

#include "PETSc/PDEs/MeshStepGeometry.h"

namespace Copos::Flow
{
  /**
   * @brief Mesh velocity averaged over the step, @f$\hat w=\bar C^Tw@f$.
   *
   * Its divergence is the exact change of volume, @f$(1-r)/\Delta t@f$; see
   * @ref Rodin::Examples::ALE::MeshStepGeometry. The flow integrators convect
   * with @f$u^n-\hat w@f$, so a boundary term that balances their flux has to
   * use the same velocity.
   *
   * @tparam MeshVelocity Type of the mesh velocity, a P1 field.
   * @param[in] w Nodal mesh velocity on the new mesh; it is borrowed.
   * @param[in] timeStep Step size.
   * @return The averaged velocity as a function on the new mesh. It is a
   * callable: a form that contains it needs an explicit quadrature order.
   */
  template <class MeshVelocity>
  auto meshTransport(const MeshVelocity& w, Rodin::Real timeStep)
  {
    using namespace Rodin;
    const size_t dim = w.getFiniteElementSpace().getMesh().getSpaceDimension();
    return Variational::VectorFunction(dim, [&w, timeStep](const Geometry::Point& x) {
      const auto gradient = Variational::Jacobian(w).getValue(x);
      const Examples::ALE::MeshStepGeometry step(gradient, timeStep);
      return step.getTransport(w.getValue(x));
    });
  }
}

#endif

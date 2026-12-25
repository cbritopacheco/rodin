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

#include <functional>
#include <utility>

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
   * The function reports the polynomial order of @f$w@f$, because @f$\bar C@f$ is
   * constant on an affine cell. A term with @f$u^n-\hat w@f$ is then integrated
   * with the order of the whole product, as the convection that it balances. A
   * callable would report none, and @ref entering would lose its order with it.
   *
   * @tparam MeshVelocity Type of the mesh velocity, a P1 field.
   */
  template <class MeshVelocity>
  class MeshTransport final : public Rodin::Variational::VectorFunctionBase<Rodin::Real,
                                MeshTransport<MeshVelocity>>
  {
    public:
      /// @brief Parent class type.
      using Parent =
        Rodin::Variational::VectorFunctionBase<Rodin::Real, MeshTransport<MeshVelocity>>;

      /**
       * @brief Binds the mesh velocity, which is borrowed.
       * @param[in] w Nodal mesh velocity on the new mesh.
       * @param[in] timeStep Step size.
       */
      MeshTransport(const MeshVelocity& w, Rodin::Real timeStep)
        : m_velocity(w),
          m_timeStep(timeStep)
      {}

      /**
       * @brief Copy constructor.
       * @param[in] other Function to copy.
       */
      MeshTransport(const MeshTransport& other)
        : Parent(other),
          m_velocity(other.m_velocity),
          m_timeStep(other.m_timeStep)
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Function to move from.
       */
      MeshTransport(MeshTransport&& other)
        : Parent(std::move(other)),
          m_velocity(other.m_velocity),
          m_timeStep(other.m_timeStep)
      {}

      /**
       * @brief Evaluates the averaged velocity.
       * @param[in] x Point of the new mesh, also on its boundary.
       * @return @f$\hat w(x)@f$.
       */
      Rodin::Math::SpatialVector<Rodin::Real> getValue(
        const Rodin::Geometry::Point& x) const
      {
        const auto& w = m_velocity.get();
        const Rodin::Variational::Jacobian gradient(w);
        const Rodin::Examples::ALE::MeshStepGeometry step(
          gradient.getValue(x), m_timeStep);
        return step.getTransport(w.getValue(x));
      }

      /**
       * @brief Number of components.
       * @return Dimension of the space.
       */
      size_t getDimension() const
      {
        return m_velocity.get().getFiniteElementSpace().getMesh().getSpaceDimension();
      }

      /**
       * @brief Order of the mesh velocity.
       * @param[in] polytope Affine cell or face.
       * @return Polynomial order.
       */
      Rodin::Optional<size_t> getOrder(
        const Rodin::Geometry::Polytope& polytope) const noexcept
      {
        return m_velocity.get().getOrder(polytope);
      }

      /**
       * @brief Polymorphic copy.
       * @return Pointer to a copy of this function.
       */
      MeshTransport* copy() const noexcept override
      {
        return new MeshTransport(*this);
      }

    private:
      std::reference_wrapper<const MeshVelocity> m_velocity;
      Rodin::Real m_timeStep;
  };

  /**
   * @brief Builds the mesh velocity averaged over the step.
   * @tparam MeshVelocity Type of the mesh velocity, a P1 field.
   * @param[in] w Nodal mesh velocity on the new mesh; it is borrowed.
   * @param[in] timeStep Step size.
   * @return The averaged velocity as a function on the new mesh.
   */
  template <class MeshVelocity>
  auto meshTransport(const MeshVelocity& w, Rodin::Real timeStep)
  {
    return MeshTransport<MeshVelocity>(w, timeStep);
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TwinInterface.h
 * @brief Robin conditions between the meshes of the blood and of the wall, which have the
 *        same faces on the interface.
 */
#ifndef COPOS_CORONARY_TWININTERFACE_H
#define COPOS_CORONARY_TWININTERFACE_H

#include <cstddef>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Interface.h"

namespace Copos::Coronary
{
  /**
   * @brief Terms of the interface in the weak forms of the blood and of the wall.
   *
   * With the velocity @f$ w = (d - d^n) / \Delta t @f$ of the wall, which is the one of
   * the mesh, and the traction @f$ \lambda = -\sigma n @f$ of the blood on the wall per
   * present area, the conditions of Copos::Coupling::ExplicitCoupling are
   * @f[
   *   \text{blood:} \quad \sigma n + \alpha u = \alpha w - \lambda, \qquad
   *   \text{wall:} \quad P n_s + J (\alpha w - \alpha u - \lambda) = 0, \qquad
   *   \lambda \leftarrow \lambda + \alpha (u - w) .
   * @f]
   * The new @f$ \lambda @f$ is the reaction of the blood in the equations that it has
   * just solved, so the wall receives the force that the blood loses. The factor
   * @f$ J @f$, the present area of a face over the one at rest, takes the condition of the
   * wall to its reference position.
   *
   * Each point reads the fields of the other mesh in the same particle of the interface,
   * so the two meshes can have different positions. The orders of the integrals are exact
   * on flat faces.
   *
   * @tparam Velocity Vector grid function of PETSc on the mesh of the blood.
   * @tparam Displacement Vector grid function of PETSc on the mesh of the wall.
   */
  template <class Velocity, class Displacement>
  class TwinInterface
  {
    public:
      using Real = Rodin::Real;
      using Attribute = Rodin::Geometry::Attribute;
      using Point = Rodin::Geometry::Point;
      using Vector = Rodin::Math::SpatialVector<Real>;

      /**
       * @brief Pairs the faces, with both meshes in the reference position.
       * @param[in] velocity Velocity @f$ u @f$ of the blood that the wall receives. This
       *            object keeps a reference.
       * @param[in] fluidLabel Label of the interface in the mesh of the blood.
       * @param[in] iterate Displacement of the wall in the last coupling iteration. This
       *            object keeps a reference.
       * @param[in] solidLabel Label of the interface in the mesh of the wall.
       * @param[in] coefficient Coefficient @f$ \alpha @f$ (Pa s/m).
       */
      TwinInterface(const Velocity& velocity, Attribute fluidLabel,
        const Displacement& iterate, Attribute solidLabel, Real coefficient)
        : m_velocity(velocity),
          m_iterate(iterate),
          m_fluidLabel(fluidLabel),
          m_solidLabel(solidLabel),
          m_coefficient(coefficient),
          m_degree(*velocity.getOrder(*getFluidMesh().getCell())),
          m_twins(matchFaces(getFluidMesh(), fluidLabel, getSolidMesh(), solidLabel)),
          m_traction(velocity.getFiniteElementSpace())
      {}

      // The integrals refer to the fields of this object.
      TwinInterface(const TwinInterface&) = delete;
      TwinInterface& operator=(const TwinInterface&) = delete;

      /// @brief Returns the traction @f$ \lambda @f$ (Pa). Only its values on the
      ///        interface have a meaning.
      Velocity& getTraction()
      {
        return m_traction;
      }

      /// @brief Returns the last displacement of the wall, for the mesh of the blood.
      auto getWallDisplacement() const
      {
        return Rodin::Variational::VectorFunction(
          getFluidMesh().getSpaceDimension(), [this](const Point& x) -> Vector {
            return m_iterate.getValue(
              movePointToTwin(x, getSolidMesh(), m_twins.fluidToSolid));
          });
      }

      /**
       * @brief Reaction of the blood, @f$ \int (\alpha - \phi) \, u \cdot v @f$.
       * @param[in] u Trial velocity.
       * @param[in] v Test velocity.
       * @param[in] flux Term @f$ \phi = \rho \, (a \cdot n) / 2 @f$ that cancels the flux
       *            of the convection through the interface.
       * @return Bilinear integral over the interface.
       */
      template <class Trial, class Test, class Flux>
      auto getBloodReaction(const Trial& u, const Test& v, const Flux& flux) const
      {
        using namespace Rodin::Variational;
        auto reaction = BoundaryIntegral((m_coefficient - flux) * Dot(u, v));
        reaction.over(m_fluidLabel).setOrder(3 * m_degree);
        return reaction;
      }

      /**
       * @brief Load of the blood, @f$ \int (\alpha w - \lambda) \cdot v @f$.
       * @param[in] v Test velocity.
       * @param[in] meshVelocity Velocity @f$ w @f$ of the mesh, a P1 field.
       * @return Linear integral over the interface.
       */
      template <class Test, class MeshVelocity>
      auto getBloodLoad(const Test& v, const MeshVelocity& meshVelocity) const
      {
        using namespace Rodin::Variational;
        auto load = BoundaryIntegral(m_coefficient * meshVelocity - m_traction, v);
        load.over(m_fluidLabel).setOrder(2 * m_degree);
        return load;
      }

      /**
       * @brief Tangent of the wall, @f$ \int J \, \delta d \cdot z @f$. The program
       *        multiplies it by @f$ \alpha / \Delta t @f$.
       * @param[in] d Trial displacement.
       * @param[in] z Test displacement.
       * @return Bilinear integral over the interface.
       */
      template <class Trial, class Test>
      auto getWallTangent(const Trial& d, const Test& z) const
      {
        using namespace Rodin::Variational;
        const RealFunction stretch(
          [this](const Point& x) { return getArealStretch(x, m_iterate); });
        auto tangent = BoundaryIntegral(stretch * Dot(d, z));
        tangent.over(m_solidLabel).setOrder(2);
        return tangent;
      }

      /**
       * @brief Residual of the wall, @f$ \int J (\alpha w - \alpha u - \lambda) \cdot z @f$.
       * @param[in] z Test displacement.
       * @param[in] wallVelocity Velocity @f$ w = (d - d^n) / \Delta t @f$.
       * @return Linear integral over the interface.
       */
      template <class Test, class WallVelocity>
      auto getWallResidual(const Test& z, const WallVelocity& wallVelocity) const
      {
        using namespace Rodin::Variational;
        const VectorFunction force(getSolidMesh().getSpaceDimension(),
          [this, wallVelocity](const Point& x) -> Vector {
            const Point twin = movePointToTwin(x, getFluidMesh(), m_twins.solidToFluid);
            return getArealStretch(x, m_iterate) *
              (m_coefficient * (wallVelocity.getValue(x) - m_velocity.getValue(twin)) -
                m_traction.getValue(twin));
          });
        auto residual = BoundaryIntegral(force, z);
        residual.over(m_solidLabel).setOrder(m_degree + 1);
        return residual;
      }

      /**
       * @brief Updates the traction, @f$ \lambda \leftarrow \lambda + \alpha (u - w) @f$.
       * @param[in] slip Difference @f$ u - w @f$ of the velocities.
       */
      template <class Slip>
      void updateTraction(const Slip& slip)
      {
        m_traction = getNewTraction(slip);
      }

      /**
       * @brief Computes the traction of @ref updateTraction and leaves the present one.
       * @param[in] slip Difference @f$ u - w @f$ of the velocities.
       * @return New traction (Pa), zero outside the interface.
       */
      template <class Slip>
      Velocity getNewTraction(const Slip& slip) const
      {
        Velocity traction(m_traction.getFiniteElementSpace());
        traction.project(Rodin::Geometry::Region::Faces,
          m_traction + m_coefficient * slip, m_fluidLabel);
        return traction;
      }

    private:
      /// @brief Returns the mesh of the blood.
      const auto& getFluidMesh() const
      {
        return m_velocity.getFiniteElementSpace().getMesh();
      }

      /// @brief Returns the mesh of the wall.
      const auto& getSolidMesh() const
      {
        return m_iterate.getFiniteElementSpace().getMesh();
      }

      const Velocity& m_velocity;
      const Displacement& m_iterate;
      const Attribute m_fluidLabel;
      const Attribute m_solidLabel;
      const Real m_coefficient;
      const std::size_t m_degree; ///< Degree of the velocity of the blood.
      const FaceTwins m_twins;
      Velocity m_traction;
  };
}

#endif

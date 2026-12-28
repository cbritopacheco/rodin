/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file RobinInterface.h
 * @brief Robin conditions between the blood and the wall of an artery.
 */
#ifndef COPOS_CORONARY_ROBININTERFACE_H
#define COPOS_CORONARY_ROBININTERFACE_H

#include <vector>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryWall.h"
#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Run/Program.h"

namespace Copos::Coronary
{
  /**
   * @brief Robin condition on each side of the interface, so the blood and the wall are
   *        solved one after the other.
   *
   * With the velocity @f$ v = (d - d^n) / \Delta t @f$ of the interface, the traction
   * @f$ T @f$ of the blood per area of the reference position and the stretch
   * @f$ J = dS / dS_0 @f$ of the face,
   * @f[
   *   P n_s + \alpha v = g, \quad g = T + \alpha u \quad \text{(wall)}, \qquad
   *   J \sigma n_f + \alpha u = \alpha v - T \quad \text{(blood)}, \qquad
   *   T \leftarrow T + \alpha (u - v) .
   * @f]
   * When the iterations converge, @f$ u = v @f$ and @f$ P n_s = - J \sigma n_f @f$ for
   * any @f$ \alpha @f$.
   *
   * @tparam MeshType Type of the meshes, of one process or of several.
   * @tparam Transfer InterfacePairs or InterfaceScatter.
   */
  template <class MeshType, class Transfer>
  class RobinInterface
  {
    public:
      using Real = Rodin::Real;
      using Blood = ArteryBlood<MeshType>;
      using Wall = ArteryWall<MeshType>;
      using VectorField = typename Blood::VectorField;

      /**
       * @brief Adds the conditions to the weak forms of the blood and of the wall.
       * @param[in] cfg Parameters.
       * @param[in] coefficient Coefficient @f$ \alpha @f$ (Pa s/m).
       * @param[in,out] blood Blood, with the mesh in the reference position.
       * @param[in,out] wall Wall, before ArteryWall::prepare().
       */
      RobinInterface(
        const PoroelasticArtery& cfg, Real coefficient, Blood& blood, Wall& wall)
        : m_coefficient(coefficient),
          m_timeStep(cfg.dt),
          m_blood(blood),
          m_wall(wall),
          m_transfer(wall.displacement, {BoundarySolid::FSI, BoundarySolid::FSIRing},
            blood.wallDisplacement, {BoundaryFluid::FSI, BoundaryFluid::FSIRing}),
          m_referenceArea(getAreas(blood.mesh)),
          m_inverseStretch(m_referenceArea.size(), 1.0),
          m_mask(blood.velocity.getFiniteElementSpace()),
          m_wallDatum(wall.displacement.getFiniteElementSpace()),
          traction(blood.velocity.getFiniteElementSpace()),
          datum(blood.velocity.getFiniteElementSpace())
      {
        using namespace Rodin::Variational;
        if (Run::isRoot())
          Rodin::Alert::Info() << "Interface: " << m_transfer.getSize()
                               << " pairs of vertices" << Rodin::Alert::Raise;
        VectorField ones(wall.displacement.getFiniteElementSpace());
        ones = VectorFunction(1.0, 1.0, 1.0);
        m_transfer.copyToFluid(ones, m_mask);

        // The integrals of the blood are on the moving wall, with dS_0 = dS / J. The
        // coefficient also has the term -(rho/2) (a . n) (u . v), which balances the flux
        // of the convection. The degree of 1/J is unknown: one order on both sides makes
        // them cancel at u = v.
        const auto n = BoundaryNormal(blood.mesh);
        const auto inverseStretch = getInverseStretch();
        const auto coefficientOfBlood = m_coefficient * inverseStretch -
          0.5 * cfg.fluidDensity * Dot(blood.getTransport(), n);
        auto reaction = BoundaryIntegral(coefficientOfBlood * Dot(blood.u, blood.v));
        auto load = BoundaryIntegral(
          inverseStretch * (m_coefficient * blood.meshVelocity - traction), blood.v);
        reaction.over(BoundaryFluid::FSI).setOrder(3);
        load.over(BoundaryFluid::FSI).setOrder(3);
        blood.flow += reaction;
        blood.flow -= load;

        const Real rate = m_coefficient / cfg.dt;
        auto& equilibrium = wall.equilibrium;
        equilibrium +=
          rate * BoundaryIntegral(Dot(wall.d, wall.w)).over(BoundarySolid::FSI);
        equilibrium +=
          rate * BoundaryIntegral(wall.displacement, wall.w).over(BoundarySolid::FSI);
        equilibrium -=
          rate * BoundaryIntegral(wall.oldDisplacement, wall.w).over(BoundarySolid::FSI);
        equilibrium -= BoundaryIntegral(m_wallDatum, wall.w).over(BoundarySolid::FSI);
      }

      // The weak forms refer to the fields of this object.
      RobinInterface(const RobinInterface&) = delete;
      RobinInterface& operator=(const RobinInterface&) = delete;

      /**
       * @brief Puts the mesh of the blood on the prestressed wall and gives the traction
       *        the value that balances it.
       * @param[in] pressure Pressure of the prestress (Pa).
       */
      void start(Real pressure)
      {
        m_transfer.copyToFluid(m_wall.displacement, m_blood.wallDisplacement);
        m_blood.motion.start();
        updateStretch();
        Copos::Flow::setPressureTraction(traction, pressure,
          Rodin::Variational::BoundaryNormal(m_blood.mesh), getInverseStretch(),
          BoundaryFluid::FSI);
        updateDatum();
      }

      /// @brief Moves the mesh of the blood with the wall.
      void moveMesh()
      {
        m_transfer.copyToFluid(m_wall.displacement, m_blood.wallDisplacement);
        m_blood.motion.move(m_timeStep);
        updateStretch();
      }

      /// @brief Updates the traction, @f$ T \leftarrow T + \alpha (u - v) @f$, and the
      ///        datum of the wall.
      void updateTraction()
      {
        VectorField change = m_blood.velocity;
        change -= m_blood.meshVelocity;
        change *= m_mask;
        change *= m_coefficient;
        traction += change;
        updateDatum();
      }

      /// @brief Gives the blood the traction that the wall has just had,
      ///        @f$ T = g - \alpha v @f$.
      void takeWallTraction()
      {
        traction = m_blood.meshVelocity;
        traction *= -m_coefficient;
        traction += datum;
        traction *= m_mask;
      }

      /// @brief Gives the wall its datum, after a change of `datum`.
      void sendDatum()
      {
        m_transfer.copyToSolid(datum, m_wallDatum);
      }

      /**
       * @brief Computes the power that the coupling creates, which vanishes when it
       *        converges.
       * @return Integral of @f$ T \cdot (u - v) @f$ on the interface (W).
       */
      Real getPower()
      {
        using namespace Rodin::Variational;
        return m_blood.boundary.integrate(
          getInverseStretch() * Dot(traction, m_blood.velocity - m_blood.meshVelocity),
          BoundaryFluid::FSI);
      }

    private:
      /// @brief Computes the datum of the wall, @f$ g = T + \alpha u @f$.
      void updateDatum()
      {
        datum = m_blood.velocity;
        datum *= m_coefficient;
        datum += traction;
        datum *= m_mask;
        sendDatum();
      }

      /// @brief Returns the function @f$ 1 / J = dS_0 / dS @f$ of the faces.
      auto getInverseStretch() const
      {
        return Rodin::Variational::RealFunction(
          [this](const Rodin::Geometry::Point& x) -> Real {
            return m_inverseStretch[x.getPolytope().getIndex()];
          });
      }

      /**
       * @brief Computes the areas of the faces of the interface.
       * @param[in] mesh Mesh of the blood.
       * @return Area of each face that this process has, zero out of the interface (m^2).
       */
      static std::vector<Real> getAreas(const MeshType& mesh)
      {
        std::vector<Real> areas;
        for (auto it = mesh.getFace(); it; ++it)
        {
          if (it->getIndex() >= areas.size())
            areas.resize(it->getIndex() + 1, 0.0);
          if (it->getAttribute() == BoundaryFluid::FSI)
            areas[it->getIndex()] = it->getMeasure();
        }
        return areas;
      }

      /// @brief Computes the stretch of the faces with the present mesh.
      void updateStretch()
      {
        const std::vector<Real> areas = getAreas(m_blood.mesh);
        for (std::size_t face = 0; face < areas.size(); ++face)
          if (areas[face] > 0.0)
            m_inverseStretch[face] = m_referenceArea[face] / areas[face];
      }

      const Real m_coefficient, m_timeStep;
      Blood& m_blood;
      Wall& m_wall;
      const Transfer m_transfer;
      const std::vector<Real> m_referenceArea;
      std::vector<Real> m_inverseStretch;
      VectorField m_mask; ///< One on the interface and zero in the rest.
      VectorField m_wallDatum; ///< The datum, on the mesh of the wall.

    public:
      VectorField traction; ///< Traction T, on the mesh of the blood (Pa).
      VectorField datum; ///< Datum g of the wall, on the mesh of the blood (Pa).
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Penalized.h
 * @brief Law with a penalty of the change of volume.
 */
#ifndef COPOS_SOLID_PENALIZED_H
#define COPOS_SOLID_PENALIZED_H

#include <Rodin/Math.h>
#include <Rodin/Solid.h>
#include <Rodin/Types.h>

namespace Copos::Solid
{
  /**
   * @brief Adds @f$ \frac{\kappa}{2} (J - 1)^2 @f$ to a law without volumetric part.
   *
   * It has two uses.
   * - Without a pressure, it is that of IncompressibleSolid.h eliminated at each point. A
   *   large @f$ \kappa @f$ then locks an element of degree one.
   * - With a pressure, it adds nothing to a solution that keeps its volume, and it holds
   *   the elements that would fold. The pressure imposes the volume only in the mean of
   *   each patch, and a law such as that of Guccione has no force against a point that
   *   loses all of its own. Some tens of times the shear modulus are enough.
   *
   * @tparam Law Law without volumetric part.
   */
  template <class Law>
  class Penalized final : public Rodin::Solid::HyperElasticLaw<Penalized<Law>>
  {
    public:
      using Real = Rodin::Real;
      using Matrix = Rodin::Math::SpatialMatrix<Real>;

      /**
       * @brief Builds the law.
       * @param[in] law Law without volumetric part.
       * @param[in] bulk Modulus @f$ \kappa @f$ (Pa).
       */
      Penalized(const Law& law, Real bulk)
        : m_law(law),
          m_bulk(bulk)
      {}

      /// @brief Prepares the law at a point.
      Penalized& setConstitutivePoint(const Rodin::Solid::ConstitutivePoint& point)
      {
        m_law.setConstitutivePoint(point);
        return *this;
      }

      /// @brief Returns the kinematics of the prepared point.
      const Rodin::Solid::KinematicState& getKinematicState() const
      {
        return m_law.getKinematicState();
      }

      /// @brief Returns the energy per reference volume.
      Real getStrainEnergyDensity() const
      {
        const Real change = getKinematicState().getJacobian() - 1;
        return m_law.getStrainEnergyDensity() + 0.5 * m_bulk * change * change;
      }

      /// @brief Computes the first Piola-Kirchhoff stress.
      void getFirstPiolaKirchhoffStress(Matrix& P) const
      {
        const auto& state = getKinematicState();
        const Real J = state.getJacobian();
        m_law.getFirstPiolaKirchhoffStress(P);
        P += (m_bulk * (J - 1) * J) * state.getDeformationGradientInverseTranspose();
      }

      /// @brief Computes the change of the first Piola-Kirchhoff stress.
      void getMaterialTangent(Matrix& dP, const Matrix& dF) const
      {
        const auto& state = getKinematicState();
        const Real J = state.getJacobian();
        const Matrix& G = state.getDeformationGradientInverseTranspose();
        m_law.getMaterialTangent(dP, dF);
        dP += (m_bulk * (2 * J - 1) * J * G.dot(dF)) * G;
        dP += (m_bulk * (1 - J) * J) * (G * dF.transpose() * G);
      }

    private:
      Law m_law;
      Real m_bulk;
  };
}

#endif

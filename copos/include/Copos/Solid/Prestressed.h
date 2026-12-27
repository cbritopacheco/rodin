/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Prestressed.h
 * @brief Elastic law of a body that already has a stress before it moves.
 */
#ifndef COPOS_SOLID_PRESTRESSED_H
#define COPOS_SOLID_PRESTRESSED_H

#include <cstdint>
#include <functional>
#include <utility>

#include <Rodin/Geometry/Point.h>
#include <Rodin/Math/SpatialMatrix.h>
#include <Rodin/Solid/Constitutive/HyperElasticLaw.h>
#include <Rodin/Solid/Local/TangentModuli.h>
#include <Rodin/Types.h>
#include <Rodin/Variational/Jacobian.h>

namespace Copos::Solid
{
  /**
   * @brief Adds a stress @f$ S_0(x) @f$ of the reference position to a law.
   *
   * An image shows an organ under pressure, so its stress is not zero there. With
   * @f$ W = W_0(F) + \frac{1}{2} S_0 : (F^T F - I) @f$ the first Piola-Kirchhoff stress
   * is @f$ P_0(F) + F S_0 @f$. When @f$ S_0 @f$ balances the loads of the image, the
   * body stays there with zero displacement. The tension also resists the bending of a
   * thin wall, which otherwise buckles under any drop of the pressure.
   *
   * @tparam Law Law that has no stress in the reference position.
   */
  template <class Law>
  class Prestressed final : public Rodin::Solid::HyperElasticLaw<Prestressed<Law>>
  {
    public:
      using Matrix = Rodin::Math::SpatialMatrix<Rodin::Real>;

      /// Symmetric stress (Pa) of the reference position at a point.
      using StressFunction = std::function<Matrix(const Rodin::Geometry::Point&)>;

      /**
       * @brief Builds the law.
       * @param[in] law Law without stress in the reference position.
       * @param[in] stress Stress of the reference position.
       */
      Prestressed(Law law, StressFunction stress)
        : m_law(std::move(law)),
          m_stressFunction(std::move(stress))
      {}

      /**
       * @brief Evaluates the stress of the reference position and prepares the law.
       * @param[in] point Point with its position in the mesh.
       * @return This law.
       */
      Prestressed& setConstitutivePoint(const Rodin::Solid::ConstitutivePoint& point)
      {
        const auto& position = point.getPoint();
        this->require(position.has_value(), __func__);
        m_stress = m_stressFunction(position->get());
        m_law.setConstitutivePoint(point);
        return *this;
      }

      /// @brief Returns the kinematics of the prepared point.
      const Rodin::Solid::KinematicState& getKinematicState() const
      {
        return m_law.getKinematicState();
      }

      /// @brief Returns the energy per reference volume (Pa).
      Rodin::Real getStrainEnergyDensity() const
      {
        const Matrix& F = getKinematicState().getDeformationGradient();
        const Matrix FS = F * m_stress;
        Rodin::Real trace = 0.0;
        for (std::uint8_t i = 0; i < m_stress.rows(); ++i)
          trace += m_stress(i, i);
        return m_law.getStrainEnergyDensity() + 0.5 * (FS.dot(F) - trace);
      }

      /**
       * @brief Computes the first Piola-Kirchhoff stress.
       * @param[out] P Stress (Pa).
       */
      void getFirstPiolaKirchhoffStress(Matrix& P) const
      {
        m_law.getFirstPiolaKirchhoffStress(P);
        P += getKinematicState().getDeformationGradient() * m_stress;
      }

      /**
       * @brief Computes the change of the first Piola-Kirchhoff stress.
       * @param[out] dP Change of the stress (Pa).
       * @param[in] dF Change of the deformation gradient.
       */
      void getMaterialTangent(Matrix& dP, const Matrix& dF) const
      {
        m_law.getMaterialTangent(dP, dF);
        dP += dF * m_stress;
      }

      /// @brief Returns the tangent by its coefficients, if the law gives them.
      Rodin::Solid::IsotropicTangent getIsotropicTangent() const
        requires Rodin::Solid::HasIsotropicTangent<Law>
      {
        auto tangent = m_law.getIsotropicTangent();
        tangent.A += m_stress;
        return tangent;
      }

    private:
      Law m_law;
      StressFunction m_stressFunction;
      Matrix m_stress;
  };

  /**
   * @brief Stress of linear elasticity, @f$ \lambda \mathrm{tr}(\varepsilon) I + 2 \mu
   *        \varepsilon @f$.
   *
   * The displacement that solves linear elasticity under some loads gives a stress that
   * balances them in the same space, so it serves as the stress of the reference.
   *
   * @tparam Displacement Type of the displacement.
   * @param[in] displacement Displacement (m), read at each call of the result.
   * @param[in] lambda First Lame parameter (Pa).
   * @param[in] mu Shear modulus (Pa).
   * @return Stress at a point.
   */
  template <class Displacement>
  auto getLinearStress(
    const Displacement& displacement, Rodin::Real lambda, Rodin::Real mu)
  {
    return [gradient = Rodin::Variational::Jacobian(displacement), lambda, mu](
             const Rodin::Geometry::Point& x) {
      const Rodin::Math::SpatialMatrix<Rodin::Real> G = gradient.getValue(x);
      Rodin::Math::SpatialMatrix<Rodin::Real> stress = mu * (G + G.transpose());
      Rodin::Real trace = 0.0;
      for (std::uint8_t i = 0; i < G.rows(); ++i)
        trace += G(i, i);
      for (std::uint8_t i = 0; i < G.rows(); ++i)
        stress(i, i) += lambda * trace;
      return stress;
    };
  }
}

#endif

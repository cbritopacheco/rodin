/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Guccione.h
 * @brief Law of the passive heart muscle of Guccione, McCulloch and Waldman.
 */
#ifndef COPOS_SOLID_GUCCIONE_H
#define COPOS_SOLID_GUCCIONE_H

#include <cmath>
#include <cstdint>

#include <Rodin/Math/SpatialMatrix.h>
#include <Rodin/Math/SpatialVector.h>
#include <Rodin/Solid/Constitutive/HyperElasticLaw.h>
#include <Rodin/Solid/Local/FiberKinematics.h>
#include <Rodin/Types.h>

namespace Copos::Solid
{
  /**
   * @brief Exponential law with a different stiffness along the fibers.
   *
   * With the strain @f$ E = \frac{1}{2} (F^T F - I) @f$ and its components along the
   * fiber @f$ f @f$ and two directions across it, @f$ s @f$ and @f$ n @f$,
   * @f[
   *   W = \frac{C}{2} (e^Q - 1), \qquad
   *   Q = b_f E_{ff}^2 + b_t (E_{ss}^2 + E_{nn}^2 + 2 E_{sn}^2)
   *     + 2 b_{fs} (E_{fs}^2 + E_{fn}^2) .
   * @f]
   * The directions across the fiber have the same stiffness, so only @f$ f @f$ counts:
   * with @f$ e = E f @f$
   * @f[
   *   Q = b_t E : E + 2 (b_{fs} - b_t) |e|^2 + (b_f - 2 b_{fs} + b_t) (f \cdot e)^2 .
   * @f]
   * The stress is @f$ P = F S @f$ with @f$ S = \frac{C}{2} e^Q A(E) @f$, where
   * @f$ A(E) = \partial Q / \partial E @f$ is linear in @f$ E @f$.
   *
   * The law says nothing about the volume, so it goes with the pressure of
   * IncompressibleSolid.h. The fiber is that of the tag FiberDirection of the point, or
   * the axis x without one.
   *
   * J. M. Guccione, A. D. McCulloch and L. K. Waldman, Passive material properties of
   * intact ventricular myocardium determined from a cylindrical model, J. Biomech. Eng.
   * 113 (1991) 42-55.
   */
  class Guccione final : public Rodin::Solid::HyperElasticLaw<Guccione>
  {
    public:
      using Real = Rodin::Real;
      using Matrix = Rodin::Math::SpatialMatrix<Real>;

      /// @brief Constants of the muscle.
      struct Parameters
      {
        Real C; ///< Stiffness (Pa).
        Real bf; ///< Exponent along the fiber.
        Real bt; ///< Exponent across the fiber.
        Real bfs; ///< Exponent of the shear between the fiber and the plane across it.
      };

      /**
       * @brief Builds the law.
       * @param[in] parameters Constants of the muscle.
       */
      explicit Guccione(const Parameters& parameters)
        : m_parameters(parameters)
      {}

      /**
       * @brief Prepares the law at a point.
       * @param[in] point Point with its kinematics and, if it has one, its fiber.
       * @return This law.
       */
      Guccione& setConstitutivePoint(const Rodin::Solid::ConstitutivePoint& point)
      {
        m_state = point.getKinematicState();
        m_fiber = Rodin::Solid::FiberKinematics::direction(point);
        Matrix strain = 0.5 * m_state->getRightCauchyGreenTensor();
        for (std::uint8_t i = 0; i < strain.rows(); ++i)
          strain(i, i) -= 0.5;
        m_derivative = getDerivative(strain);
        // Q is a square, so it is half the product of its derivative and the strain.
        m_exponential = std::exp(0.5 * m_derivative.dot(strain));
        return *this;
      }

      /// @brief Returns the kinematics of the prepared point.
      const Rodin::Solid::KinematicState& getKinematicState() const
      {
        this->require(m_state.has_value(), __func__);
        return *m_state;
      }

      /// @brief Returns the energy per reference volume (Pa).
      Real getStrainEnergyDensity() const
      {
        this->require(m_state.has_value(), __func__);
        return 0.5 * m_parameters.C * (m_exponential - 1.0);
      }

      /**
       * @brief Computes the first Piola-Kirchhoff stress.
       * @param[out] P Stress (Pa).
       */
      void getFirstPiolaKirchhoffStress(Matrix& P) const
      {
        P = (0.5 * m_parameters.C * m_exponential) *
          (getKinematicState().getDeformationGradient() * m_derivative);
      }

      /**
       * @brief Computes the change of the first Piola-Kirchhoff stress.
       * @param[out] dP Change of the stress (Pa).
       * @param[in] dF Change of the deformation gradient.
       */
      void getMaterialTangent(Matrix& dP, const Matrix& dF) const
      {
        const Matrix& F = getKinematicState().getDeformationGradient();
        const Matrix product = F.transpose() * dF;
        const Matrix dE = 0.5 * (product + product.transpose());
        const Matrix change = getDerivative(dE) + m_derivative.dot(dE) * m_derivative;
        dP = (0.5 * m_parameters.C * m_exponential) * (dF * m_derivative + F * change);
      }

    private:
      /**
       * @brief Computes the derivative of Q, which is linear in the strain.
       * @param[in] strain Symmetric tensor.
       * @return @f$ A(E) @f$.
       */
      Matrix getDerivative(const Matrix& strain) const
      {
        const auto& [C, bf, bt, bfs] = m_parameters;
        const std::uint8_t dimension = strain.rows();
        const Rodin::Math::SpatialVector<Real> e = strain * m_fiber;
        const Real along = m_fiber.dot(e);
        Matrix derivative = (2.0 * bt) * strain;
        for (std::uint8_t i = 0; i < dimension; ++i)
        {
          for (std::uint8_t j = 0; j < dimension; ++j)
          {
            derivative(i, j) +=
              2.0 * (bfs - bt) * (m_fiber(i) * e(j) + e(i) * m_fiber(j)) +
              2.0 * (bf - 2.0 * bfs + bt) * along * m_fiber(i) * m_fiber(j);
          }
        }
        return derivative;
      }

      Parameters m_parameters;
      Rodin::Optional<Rodin::Solid::KinematicState> m_state;
      Rodin::Math::SpatialVector<Real> m_fiber;
      Matrix m_derivative; ///< @f$ A(E) @f$ at the point.
      Real m_exponential = 1.0; ///< @f$ e^Q @f$ at the point.
  };
}

#endif

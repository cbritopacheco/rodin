/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallLaw.h
 * @brief Isochoric law of Mooney and Rivlin with three coefficients, for the wall of an
 *        artery and of an aneurysm.
 */
#ifndef COPOS_ANEURYSM_WALLLAW_H
#define COPOS_ANEURYSM_WALLLAW_H

#include <cmath>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

namespace Copos::Aneurysm
{
  /// Real number of the wall, that of Rodin.
  using Real = double;

  /// Matrix of three by three.
  using Matrix3 = Eigen::Matrix<Real, 3, 3>;

  /// Vector of three components.
  using Vector3 = Eigen::Matrix<Real, 3, 1>;

  /**
   * @brief Coefficients of a wall, in pascals.
   *
   * The energy per unit of volume at rest is
   * @f[
   *   W = C_{10} (\bar I_1 - 3) + C_{01} (\bar I_2 - 3)
   *     + C_{11} (\bar I_1 - 3)(\bar I_2 - 3) + \frac{\kappa}{2} (J - 1)^2 ,
   * @f]
   * with @f$ J = \det F @f$, @f$ \bar I_1 = J^{-2/3} I_1 @f$ and
   * @f$ \bar I_2 = J^{-4/3} I_2 @f$. The last term is not in this law: the element
   * carries it through its pressure, @f$ p = \kappa (J - 1) @f$. The shear modulus at
   * rest is @f$ \mu_0 = 2 (C_{10} + C_{01}) @f$, and @f$ C_{11} @f$ only hardens the wall
   * once it is strained. A neo-Hookean wall is @f$ C_{10} = \mu / 2 @f$ alone.
   */
  struct WallMaterial
  {
    Real c10 = 0; ///< Coefficient of the first invariant (Pa).
    Real c01 = 0; ///< Coefficient of the second invariant (Pa).
    Real c11 = 0; ///< Coefficient of the product of both (Pa).
    Real bulk = 0; ///< Bulk modulus @f$ \kappa @f$ (Pa).

    /// @brief Shear modulus at rest. @return @f$ 2 (C_{10} + C_{01}) @f$ (Pa).
    Real getShearModulus() const
    {
      return 2 * (c10 + c01);
    }

    /**
     * @brief Bulk modulus of a linear solid with a shear modulus and a Poisson ratio.
     * @param[in] shear Shear modulus (Pa).
     * @param[in] poisson Poisson ratio, below one half.
     * @return @f$ 2 \mu (1 + \nu) / (3 (1 - 2 \nu)) @f$ (Pa).
     */
    static Real getBulkModulus(Real shear, Real poisson)
    {
      return 2 * shear * (1 + poisson) / (3 * (1 - 2 * poisson));
    }

    /**
     * @brief Neo-Hookean wall with the tangent of a linear one at rest.
     * @param[in] young Young modulus at rest (Pa).
     * @param[in] poisson Poisson ratio at rest.
     * @return Material with @f$ \mu = E / (2 (1 + \nu)) @f$ and
     *         @f$ \kappa = E / (3 (1 - 2 \nu)) @f$.
     */
    static WallMaterial makeNeoHookean(Real young, Real poisson)
    {
      const Real shear = young / (2 * (1 + poisson));
      return {.c10 = shear / 2, .bulk = young / (3 * (1 - 2 * poisson))};
    }
  };

  /// Poisson ratio that gives the bulk modulus of the sac from its shear modulus.
  inline constexpr Real SacPoissonRatio = 0.49;

  /**
   * @brief Flexible sac, case S: table 1 of Sanchez et al. from the tests of Costalat et
   *        al., @f$ \mu_0 = 0.100 @f$ MPa.
   * @return Material in pascals.
   */
  inline WallMaterial makeFlexibleSac()
  {
    WallMaterial m{.c10 = 0.024e6, .c01 = 0.026e6, .c11 = 0.420e6};
    m.bulk = WallMaterial::getBulkModulus(m.getShearModulus(), SacPoissonRatio);
    return m;
  }

  /**
   * @brief Stiff sac, case H: table 1 of Sanchez et al., @f$ \mu_0 = 0.780 @f$ MPa.
   * @return Material in pascals.
   */
  inline WallMaterial makeStiffSac()
  {
    WallMaterial m{.c10 = 0.390e6, .c01 = 0.0, .c11 = 22.140e6};
    m.bulk = WallMaterial::getBulkModulus(m.getShearModulus(), SacPoissonRatio);
    return m;
  }

  /// Young modulus at rest of the parent artery of Sanchez et al., @f$ E_0 @f$ (Pa).
  inline constexpr Real ParentArteryYoung = 3.0e6;

  /// Poisson ratio of the parent artery, @f$ \nu_0 @f$.
  inline constexpr Real ParentArteryPoisson = 0.49;

  /**
   * @brief Parent artery: neo-Hookean with @f$ E_0 = 3 @f$ MPa and @f$ \nu_0 = 0.49 @f$,
   *        so @f$ \mu \approx 1.007 @f$ MPa and @f$ \kappa = 50 @f$ MPa.
   * @return Material in pascals.
   */
  inline WallMaterial makeParentArtery()
  {
    return WallMaterial::makeNeoHookean(ParentArteryYoung, ParentArteryPoisson);
  }

  /**
   * @brief Sac of a case by its letter.
   * @param[in] name "H" for the stiff sac or "S" for the flexible one.
   * @return Material in pascals.
   */
  inline WallMaterial makeSac(const std::string& name)
  {
    if (name == "H")
      return makeStiffSac();
    if (name == "S")
      return makeFlexibleSac();
    throw std::invalid_argument("The sac is H or S, not '" + name + "'.");
  }

  /**
   * @brief Isochoric part of the law at a deformation gradient.
   *
   * It keeps what the stress and the tangent share, so that the element computes them
   * once per point and applies the tangent to each of its directions.
   */
  class WallPoint
  {
    public:
      /**
       * @brief Evaluates the law.
       * @param[in] material Coefficients.
       * @param[in] gradient Deformation gradient @f$ F @f$, with positive determinant.
       */
      WallPoint(const WallMaterial& material, const Matrix3& gradient)
        : m_f(gradient),
          m_c11(material.c11)
      {
        m_j = m_f.determinant();
        m_cauchy = m_f.transpose() * m_f;
        m_i1 = m_cauchy.trace();
        m_i2 = 0.5 * (m_i1 * m_i1 - (m_cauchy * m_cauchy).trace());
        m_fit = m_f.inverse().transpose();
        m_a = std::pow(m_j, -2.0 / 3.0);
        m_b = m_a * m_a;
        m_d2 = 2 * (m_i1 * m_f - m_f * m_cauchy);
        m_g1 = m_a * (2 * m_f - (2.0 / 3.0) * m_i1 * m_fit);
        m_g2 = m_b * (m_d2 - (4.0 / 3.0) * m_i2 * m_fit);
        const Real e1 = m_a * m_i1 - 3;
        const Real e2 = m_b * m_i2 - 3;
        m_w1 = material.c10 + material.c11 * e2;
        m_w2 = material.c01 + material.c11 * e1;
        m_energy = material.c10 * e1 + material.c01 * e2 + material.c11 * e1 * e2;
      }

      /// @brief Volume ratio. @return @f$ J = \det F @f$.
      Real getVolumeRatio() const
      {
        return m_j;
      }

      /// @brief Inverse transpose of the gradient. @return @f$ F^{-T} @f$.
      const Matrix3& getInverseTranspose() const
      {
        return m_fit;
      }

      /// @brief Isochoric energy. @return Energy per unit of volume at rest (Pa).
      Real getEnergy() const
      {
        return m_energy;
      }

      /// @brief Isochoric stress. @return First Piola-Kirchhoff stress (Pa).
      Matrix3 getStress() const
      {
        return m_w1 * m_g1 + m_w2 * m_g2;
      }

      /**
       * @brief Derivative of the cofactor @f$ J F^{-T} @f$ along a direction.
       * @param[in] direction Change @f$ \delta F @f$ of the gradient.
       * @return @f$ J [ (F^{-T} : \delta F) F^{-T} - F^{-T} \delta F^T F^{-T} ] @f$.
       */
      Matrix3 getCofactorChange(const Matrix3& direction) const
      {
        const Real s = m_fit.cwiseProduct(direction).sum();
        return m_j * (s * m_fit - m_fit * direction.transpose() * m_fit);
      }

      /**
       * @brief Derivative of the isochoric stress along a direction.
       * @param[in] direction Change @f$ \delta F @f$ of the gradient.
       * @return Change of the first Piola-Kirchhoff stress (Pa).
       */
      Matrix3 getStressChange(const Matrix3& direction) const
      {
        const Real s = m_fit.cwiseProduct(direction).sum();
        const Matrix3 dFit = -m_fit * direction.transpose() * m_fit;
        const Real dI1 = 2 * m_f.cwiseProduct(direction).sum();
        const Real dI2 = m_d2.cwiseProduct(direction).sum();
        const Matrix3 dC = direction.transpose() * m_f + m_f.transpose() * direction;
        const Matrix3 dD2 =
          2 * (dI1 * m_f + m_i1 * direction - direction * m_cauchy - m_f * dC);
        const Matrix3 dG1 =
          m_a * (2 * direction - (2.0 / 3.0) * (dI1 * m_fit + m_i1 * dFit)) -
          (2.0 / 3.0) * s * m_g1;
        const Matrix3 dG2 = m_b * (dD2 - (4.0 / 3.0) * (dI2 * m_fit + m_i2 * dFit)) -
          (4.0 / 3.0) * s * m_g2;
        const Real dE1 = m_g1.cwiseProduct(direction).sum();
        const Real dE2 = m_g2.cwiseProduct(direction).sum();
        return m_w1 * dG1 + m_w2 * dG2 + m_c11 * (dE2 * m_g1 + dE1 * m_g2);
      }

    private:
      Matrix3 m_f; ///< Deformation gradient.
      Matrix3 m_cauchy; ///< Right Cauchy-Green tensor.
      Matrix3 m_fit; ///< Inverse transpose of the gradient.
      Matrix3 m_d2; ///< Derivative of the second invariant.
      Matrix3 m_g1; ///< Derivative of the first isochoric invariant.
      Matrix3 m_g2; ///< Derivative of the second isochoric invariant.
      Real m_c11; ///< Coefficient of the product of the invariants (Pa).
      Real m_j = 1; ///< Volume ratio.
      Real m_i1 = 3; ///< First invariant.
      Real m_i2 = 3; ///< Second invariant.
      Real m_a = 1; ///< @f$ J^{-2/3} @f$.
      Real m_b = 1; ///< @f$ J^{-4/3} @f$.
      Real m_w1 = 0; ///< Derivative of the energy in the first isochoric invariant.
      Real m_w2 = 0; ///< Derivative of the energy in the second isochoric invariant.
      Real m_energy = 0; ///< Isochoric energy (Pa).
  };
}

#endif

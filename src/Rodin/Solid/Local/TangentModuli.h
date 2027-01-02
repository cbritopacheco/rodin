/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TangentModuli.h
 * @brief Tangent of a constitutive law at a point, contracted with nodal gradients.
 */
#ifndef RODIN_SOLID_LOCAL_TANGENTMODULI_H
#define RODIN_SOLID_LOCAL_TANGENTMODULI_H

#include <array>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <Eigen/Core>

#include "Rodin/Math/Matrix.h"
#include "Rodin/Math/SpatialMatrix.h"
#include "Rodin/Solid/Kinematics/KinematicState.h"
#include "Rodin/Types.h"

namespace Rodin::Solid
{
  /**
   * @brief Coefficients of the tangent of a law that depends on
   * @f$ \mathbf F : \mathbf F @f$ and @f$ \det \mathbf F @f$.
   *
   * With @f$ \mathbf G = \mathbf F^{-T} @f$ the tangent of such a law is
   * @f[
   *   D\mathbf P[\delta\mathbf F] = \delta\mathbf F\,\mathbf A
   *     + \beta\,(\mathbf G : \delta\mathbf F)\,\mathbf G
   *     + \gamma\,\big((\mathbf F : \delta\mathbf F)\,\mathbf G
   *       + (\mathbf G : \delta\mathbf F)\,\mathbf F\big)
   *     + \delta\,(\mathbf F : \delta\mathbf F)\,\mathbf F
   *     + \varepsilon\,\mathbf G\,\delta\mathbf F^T\,\mathbf G,
   * @f]
   * with @f$ \mathbf A @f$ symmetric: a multiple of the identity, plus the
   * stress of the reference position when there is one.
   */
  struct IsotropicTangent
  {
    Math::SpatialMatrix<Real> A;    ///< Tensor that multiplies the increment
    Real beta = 0;                  ///< Coefficient of @f$ (G : dF) G @f$
    Real gamma = 0;                 ///< Coefficient of the mixed products
    Real delta = 0;                 ///< Coefficient of @f$ (F : dF) F @f$
    Real epsilon = 0;               ///< Coefficient of @f$ G dF^T G @f$

    /**
     * @brief Sets A to a multiple of the identity.
     * @param alpha Factor of the identity.
     * @param dimension Dimension of the space.
     */
    void setIncrementFactor(Real alpha, size_t dimension)
    {
      const auto d = static_cast<std::uint8_t>(dimension);
      A.resize(d, d);
      A.setIdentity();
      A *= alpha;
    }

    /**
     * @brief Multiplies the tangent by a factor.
     * @param factor Factor.
     * @returns This tangent.
     */
    IsotropicTangent& operator*=(Real factor)
    {
      A *= factor;
      beta *= factor;
      gamma *= factor;
      delta *= factor;
      epsilon *= factor;
      return *this;
    }
  };

  /// @brief A law that gives its tangent as an IsotropicTangent.
  template <class Law>
  concept HasIsotropicTangent = requires(const Law& law) {
    { law.getIsotropicTangent() } -> std::same_as<IsotropicTangent>;
  };

  /**
   * @brief Tangent of a law at a quadrature point, ready for the whole element.
   *
   * The gradient of a vector basis function that belongs to one node and one
   * component is @f$ \mathbf e_j \otimes \nabla\phi_b @f$. The tangent is thus
   * evaluated once per point, and not once per basis function: with the
   * coefficients of the law if it gives them, else from the increments
   * @f$ \mathbf e_j \otimes \mathbf e_l @f$, whose results combine linearly.
   *
   * @tparam Dimension Dimension of the space, two or three.
   */
  template <size_t Dimension>
  class TangentModuli
  {
    public:
      /// @brief Gradient of the scalar basis function of a node.
      using Gradient = Eigen::Matrix<Real, Dimension, 1>;

      /**
       * @brief Evaluates the tangent at the point bound to the law.
       * @param law Prepared constitutive law.
       * @returns This object.
       */
      template <class Law>
      TangentModuli& setLaw(const Law& law)
      {
        const auto& state = law.getKinematicState();
        const auto& F = state.getDeformationGradient();
        const auto& G = state.getDeformationGradientInverseTranspose();
        m_F = F.getData().template topLeftCorner<Dimension, Dimension>();
        m_G = G.getData().template topLeftCorner<Dimension, Dimension>();
        m_isIsotropic = HasIsotropicTangent<Law>;
        if constexpr (HasIsotropicTangent<Law>)
          m_isotropic = law.getIsotropicTangent();
        else
        {
          m_isotropic = {};
          m_isotropic.setIncrementFactor(0, Dimension);
          Math::SpatialMatrix<Real> dF(Dimension, Dimension), dP;
          for (size_t j = 0; j < Dimension; ++j)
          {
            for (size_t l = 0; l < Dimension; ++l)
            {
              dF.setZero();
              dF(j, l) = 1;
              law.getMaterialTangent(dP, dF);
              m_increments[j][l] =
                dP.getData().template topLeftCorner<Dimension, Dimension>();
            }
          }
        }
        return *this;
      }

      /**
       * @brief Adds the tangent of the pressure stress @f$ p J \mathbf F^{-T} @f$.
       * @param pJ Pressure times the determinant of F.
       */
      void addPressure(Real pJ)
      {
        m_isotropic.beta += pJ;
        m_isotropic.epsilon -= pJ;
      }

      /**
       * @brief Adds the element matrix of this point.
       *
       * The components of a node are consecutive in the local numbering.
       *
       * @param weight Weight of the point times the volume factor.
       * @param test Gradients of the test functions, one per node.
       * @param trial Gradients of the trial functions, one per node.
       * @param[in,out] matrix Element matrix, test functions by rows.
       */
      void addTo(Math::Matrix<Real>& matrix, Real weight,
        const std::vector<Gradient>& test, const std::vector<Gradient>& trial)
      {
        assert(static_cast<size_t>(matrix.rows()) == Dimension * test.size());
        assert(static_cast<size_t>(matrix.cols()) == Dimension * trial.size());
        auto c = m_isotropic;
        c *= weight;
        const Tensor A = c.A.getData().template topLeftCorner<Dimension, Dimension>();
        m_testF.resize(test.size());
        m_testG.resize(test.size());
        for (size_t a = 0; a < test.size(); ++a)
        {
          m_testF[a].noalias() = m_F * test[a];
          m_testG[a].noalias() = m_G * test[a];
        }
        for (size_t b = 0; b < trial.size(); ++b)
        {
          const Gradient Ab = A * trial[b];
          const Gradient Fb = m_F * trial[b];
          const Gradient Gb = m_G * trial[b];
          const Gradient g = c.beta * Gb + c.gamma * Fb;
          const Gradient f = c.gamma * Gb + c.delta * Fb;
          std::array<Tensor, Dimension> dP;
          if (!m_isIsotropic)
          {
            for (size_t j = 0; j < Dimension; ++j)
            {
              dP[j].setZero();
              for (size_t l = 0; l < Dimension; ++l)
                dP[j] += (weight * trial[b][l]) * m_increments[j][l];
            }
          }
          for (size_t a = 0; a < test.size(); ++a)
          {
            const Real identity = test[a].dot(Ab);
            for (size_t j = 0; j < Dimension; ++j)
            {
              Real* column = &matrix(Dimension * a, Dimension * b + j);
              const Real transposed = c.epsilon * m_testG[a][j];
              for (size_t i = 0; i < Dimension; ++i)
              {
                column[i] +=
                  m_testG[a][i] * g[j] + m_testF[a][i] * f[j] + transposed * Gb[i];
              }
              column[j] += identity;
              if (!m_isIsotropic)
              {
                for (size_t i = 0; i < Dimension; ++i)
                {
                  for (size_t k = 0; k < Dimension; ++k)
                    column[i] += dP[j](i, k) * test[a][k];
                }
              }
            }
          }
        }
      }

    private:
      using Tensor = Eigen::Matrix<Real, Dimension, Dimension>;

      static_assert(
        !Math::Matrix<Real>::IsRowMajor, "The element matrix is written by columns.");

      Tensor m_F;
      Tensor m_G;
      IsotropicTangent m_isotropic;
      bool m_isIsotropic = false;

      // Response to the increment e_j x e_l.
      std::array<std::array<Tensor, Dimension>, Dimension> m_increments;

      // F and F^{-T} times the test gradients.
      std::vector<Gradient> m_testF;
      std::vector<Gradient> m_testG;
  };
}

#endif

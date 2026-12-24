/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_PETSC_PDES_MESHSTEPGEOMETRY_H
#define RODIN_EXAMPLES_PETSC_PDES_MESHSTEPGEOMETRY_H

/**
 * @file
 * @brief Exact discrete geometric conservation on a moving mesh.
 *
 * Let the mesh move from @f$\Omega^n@f$ to @f$\Omega^{n+1}@f$ with nodal velocity
 * @f$w@f$ and let every integral be taken on @f$\Omega^{n+1}@f$. The map
 * @f$x\mapsto x-\Delta t\,w(x)@f$ to the old mesh has gradient
 * @f$G=I-\Delta t\nabla w@f$. Define
 *
 * @f[
 *   r=\det G,\qquad
 *   \bar C=\int_0^1\operatorname{cof}(I-s\Delta t\nabla w)\,ds,\qquad
 *   \hat w=\bar C^T w.
 * @f]
 *
 * Then @f$\int_{\Omega^{n+1}}r\,f=\int_{\Omega^n}f@f$ and
 * @f$\operatorname{div}\hat w=(1-r)/\Delta t@f$. Consequently
 *
 * @f[
 *   \int_{\Omega^{n+1}}\frac{\rho r}{\Delta t}(u-u^n)\cdot v
 *   +\rho\,\nabla u\,(a-\hat w)\cdot v
 *   +\frac{\rho}{2}(\operatorname{div}a)\,u\cdot v
 * @f]
 *
 * preserves uniform flows, equals the conservative scheme with the old mass on
 * @f$\Omega^n@f$, and satisfies the kinetic energy balance without a
 * restriction on the mesh motion. Using @f$w@f$ in place of @f$\hat w@f$ and
 * @f$\operatorname{div}w@f$ in place of @f$(1-r)/\Delta t@f$ leaves an
 * @f$O(\Delta t)@f$ defect.
 *
 * The identities hold for the motion that the mesh really performs. With
 * vertex-based mesh motion @f$w@f$ must therefore be a P1 field.
 */

#include <cstddef>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/Math.h>
#include <Rodin/Types.h>

namespace Rodin::Examples::ALE
{
  /// @brief Geometry of one mesh step at a point of the new mesh.
  class MeshStepGeometry
  {
    public:
      /**
       * @brief Evaluates the step from the mesh velocity gradient.
       * @param gradW Mesh velocity gradient on the new mesh.
       * @param dt Time step size.
       */
      MeshStepGeometry(const Math::SpatialMatrix<Real>& gradW, Real dt)
      {
        const std::uint8_t dim = gradW.rows();
        if (dim != 2 && dim != 3)
        {
          Alert::Exception() << "Mesh step geometry requires dimension two or three."
                             << Alert::Raise;
        }
        const auto identity = Math::SpatialMatrix<Real>::Identity(dim, dim);
        Math::SpatialMatrix<Real> old = identity;
        Math::SpatialMatrix<Real> mid = identity;
        for (std::uint8_t i = 0; i < dim; ++i)
        {
          for (std::uint8_t j = 0; j < dim; ++j)
          {
            old(i, j) -= dt * gradW(i, j);
            mid(i, j) -= Real(0.5) * dt * gradW(i, j);
          }
        }
        m_oldCofactor = getCofactor(old);
        const auto midCofactor = getCofactor(mid);
        m_volumeRatio = 0;
        for (std::uint8_t j = 0; j < dim; ++j)
          m_volumeRatio += old(0, j) * m_oldCofactor(0, j);
        // Simpson's rule: exact because cofactors have degree at most two.
        m_averageCofactor.resize(dim, dim);
        for (std::uint8_t i = 0; i < dim; ++i)
        {
          for (std::uint8_t j = 0; j < dim; ++j)
          {
            m_averageCofactor(i, j) =
              (identity(i, j) + 4 * midCofactor(i, j) + m_oldCofactor(i, j)) / 6;
          }
        }
      }

      /**
       * @brief Returns the old volume per unit new volume.
       * @returns Determinant @f$r=\det G@f$.
       */
      Real getVolumeRatio() const
      {
        return m_volumeRatio;
      }

      /**
       * @brief Returns the mesh velocity whose divergence is the volume change.
       * @param w Nodal mesh velocity at the point.
       * @returns Transport velocity @f$\hat w@f$.
       */
      template <class Vector>
      Math::SpatialVector<Real> getTransport(const Vector& w) const
      {
        return apply(m_averageCofactor, w, true);
      }

      /**
       * @brief Pulls back a gradient density of the old mesh.
       *
       * For @f$g=\nabla_{x^{n+1}}p@f$ this returns @f$r\,\nabla_{x^n}p@f$, whose
       * integral on the new mesh is that of the old gradient on the old mesh.
       * @param g Gradient on the new mesh.
       * @returns @f$\operatorname{cof}(G)\,g@f$.
       */
      template <class Vector>
      Math::SpatialVector<Real> getOldGradientDensity(const Vector& g) const
      {
        return apply(m_oldCofactor, g, false);
      }

    private:
      template <class Vector>
      static Math::SpatialVector<Real> apply(
        const Math::SpatialMatrix<Real>& A, const Vector& x, bool transpose)
      {
        const std::uint8_t dim = A.rows();
        Math::SpatialVector<Real> y(dim);
        y.setZero();
        for (std::uint8_t i = 0; i < dim; ++i)
        {
          for (std::uint8_t j = 0; j < dim; ++j)
            y(i) += (transpose ? A(j, i) : A(i, j)) * x(j);
        }
        return y;
      }

      static Math::SpatialMatrix<Real> getCofactor(const Math::SpatialMatrix<Real>& A)
      {
        const std::uint8_t dim = A.rows();
        Math::SpatialMatrix<Real> C(dim, dim);
        if (dim == 2)
        {
          C(0, 0) = A(1, 1);
          C(0, 1) = -A(1, 0);
          C(1, 0) = -A(0, 1);
          C(1, 1) = A(0, 0);
        }
        else
        {
          for (std::uint8_t i = 0; i < 3; ++i)
          {
            const std::uint8_t i1 = (i + 1) % 3;
            const std::uint8_t i2 = (i + 2) % 3;
            for (std::uint8_t j = 0; j < 3; ++j)
            {
              const std::uint8_t j1 = (j + 1) % 3;
              const std::uint8_t j2 = (j + 2) % 3;
              C(i, j) = A(i1, j1) * A(i2, j2) - A(i1, j2) * A(i2, j1);
            }
          }
        }
        return C;
      }

      Real m_volumeRatio;
      Math::SpatialMatrix<Real> m_oldCofactor;
      Math::SpatialMatrix<Real> m_averageCofactor;
  };
}

#endif

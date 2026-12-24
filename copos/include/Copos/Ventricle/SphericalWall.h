/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_VENTRICLE_SPHERICALWALL_H
#define COPOS_VENTRICLE_SPHERICALWALL_H

/**
 * @file SphericalWall.h
 * @brief Radial discretization of a thick spherical wall.
 */

#include <cmath>
#include <vector>

#include <Rodin/Types.h>

namespace Copos::Ventricle
{
  /**
   * @brief Uniform cells across a spherical wall, with radii at the nodes and
   * stresses at the centers.
   *
   * For the nominal stresses @f$P_{RR}@f$ and @f$P_{\theta\theta}@f$ and the
   * cavity pressure @f$p@f$, equilibrium reads, per unit solid angle,
   * @f[
   *   \int_{R_i}^{R_o} \left(P_{RR} v' + 2 P_{\theta\theta} \frac{v}{R}\right)
   *     R^2 \, dR = p \, r_i^2 \, v(R_i)
   *   \quad \text{for all } v .
   * @f]
   * The displacement is linear in each cell and the integral takes its center,
   * so the pressure is of second order in the width of the cells.
   */
  class SphericalWall
  {
    public:
      using Real = Rodin::Real;

      /// @brief Nominal stresses at the center of a cell.
      struct Stress
      {
        Real radial; ///< @f$P_{RR}@f$.
        Real hoop; ///< @f$P_{\theta\theta}@f$.
      };

      /// @brief Forces of a cell on its two nodes, per unit solid angle.
      struct Forces
      {
        Real inner; ///< On the node nearer to the cavity.
        Real outer; ///< On the other node.
      };

      /**
       * @brief Divides the wall into equal cells.
       * @param[in] inner Reference radius of the endocardium.
       * @param[in] outer Reference radius of the epicardium.
       * @param[in] cells Number of cells.
       */
      SphericalWall(Real inner, Real outer, int cells)
      {
        for (int i = 0; i <= cells; ++i)
          m_node.push_back(inner + (outer - inner) * i / cells);
        for (int c = 0; c < cells; ++c)
        {
          m_center.push_back(0.5 * (m_node[c] + m_node[c + 1]));
          m_volume.push_back((std::pow(m_node[c + 1], 3) - std::pow(m_node[c], 3)) / 3.0);
        }
      }

      /// @brief Number of cells.
      int cells() const
      {
        return static_cast<int>(m_center.size());
      }

      /// @brief Reference radius of node @p i.
      Real node(int i) const
      {
        return m_node[i];
      }

      /// @brief Reference radius of the center of cell @p c.
      Real center(int c) const
      {
        return m_center[c];
      }

      /// @brief Reference volume of cell @p c per unit solid angle.
      Real volume(int c) const
      {
        return m_volume[c];
      }

      /**
       * @brief Hoop stretch at the center of a cell.
       * @param[in] c Cell.
       * @param[in] a Current radius of its inner node.
       * @param[in] b Current radius of its outer node.
       */
      Real hoopStretch(int c, Real a, Real b) const
      {
        return 0.5 * (a + b) / m_center[c];
      }

      /// @brief Current over reference volume of cell @p c between radii @p a and @p b.
      Real volumeRatio(int c, Real a, Real b) const
      {
        return (std::pow(b, 3) - std::pow(a, 3)) / (3.0 * m_volume[c]);
      }

      /// @brief Forces of the stress @p p of cell @p c on its nodes.
      Forces forces(int c, const Stress& p) const
      {
        const Real radial = p.radial * m_center[c] * m_center[c];
        const Real hoop = p.hoop * m_center[c] * (m_node[c + 1] - m_node[c]);
        return {-radial + hoop, radial + hoop};
      }

      /**
       * @brief Pressure that holds an incompressible wall inflated.
       *
       * The volume of each cell gives the radii from the inner one outwards,
       * and equilibrium at the nodes gives the pressure in each cell from the
       * free epicardium inwards.
       *
       * @tparam Law Callable from the radial and hoop stretches to a Stress,
       * without the incompressibility multiplier.
       * @param[in] innerRadius Current radius of the endocardium.
       * @param[in] law Stress of the material.
       * @return Pressure in the cavity.
       */
      template <class Law>
      Real inflationPressure(Real innerRadius, const Law& law) const
      {
        std::vector<Real> r{innerRadius};
        for (const Real volume : m_volume)
          r.push_back(std::cbrt(std::pow(r.back(), 3) + 3.0 * volume));

        Real load = 0; // Force of the outer cells on the node being balanced.
        for (int c = cells() - 1; c >= 0; --c)
        {
          const Real hoop = hoopStretch(c, r[c], r[c + 1]);
          const Real radial = 1.0 / (hoop * hoop);
          const Forces material = forces(c, law(radial, hoop));
          // The multiplier acts through the derivatives of the volume ratio.
          const Forces unit = forces(c, {hoop * hoop, radial * hoop});
          const Real multiplier = -(material.outer + load) / unit.outer;
          load = material.inner + multiplier * unit.inner;
        }
        return load / (innerRadius * innerRadius);
      }

    private:
      std::vector<Real> m_node, m_center, m_volume;
  };
}

#endif

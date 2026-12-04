/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_CAVITY_H
#define RODIN_ATRIUMSHELL_CAVITY_H

#include <Rodin/PETSc.h>

#include "Solid/ProblemData.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /**
   * @brief Blood volume enclosed by the endocardium and its dependence on the
   * wall displacement.
   *
   * The inner triangle of every wedge (its vertices 0-2, oriented away from
   * the cavity) is a facet of the endocardium @f$ \Gamma @f$. The cavity is
   * closed by fixed caps on the pulmonary veins, whose rims do not move, and
   * by the cone from a fixed apex @f$ \mathbf c @f$ to the moving mitral rim.
   * With the origin at @f$ \mathbf c @f$ the cone carries no flux, so
   * @f[
   *   V(\mathbf u) = V_0 + \sum_{t\subset\Gamma}
   *     \big[\omega_t(\mathbf X + \mathbf u) - \omega_t(\mathbf X)\big],\qquad
   *   \omega_t(\mathbf x) = \tfrac16(\mathbf x_0 - \mathbf c)\cdot
   *     (\mathbf x_1 - \mathbf c)\times(\mathbf x_2 - \mathbf c),
   * @f]
   * which is exact for the displaced facets, and @f$ V_0 @f$ is the reference
   * volume with a cone cap on every opening.
   */
  class Cavity
  {
    public:
      /**
       * @brief Measures the reference cavity. Collective.
       * @param mesh Wedge mesh of the wall.
       * @param apex Fixed apex of the mitral cone, the centre of the mitral rim (mm).
       */
      Cavity(const Atrium::MeshType& mesh, const Atrium::Vec& apex);

      /// @returns Reference volume @f$ V_0 @f$ (mm^3).
      Real getReferenceVolume() const noexcept
      {
        return m_referenceVolume;
      }

      /**
       * @brief Volume of the displaced cavity. Collective.
       * @param displacement Wall displacement (mm).
       * @returns @f$ V(\mathbf u) @f$ (mm^3).
       */
      Real getVolume(const Atrium::VectorField& displacement) const;

      /**
       * @brief Assembles the two vectors that couple the wall to a uniform
       * cavity pressure. Collective.
       *
       * The gradient @f$ \partial V/\partial\mathbf u @f$ gives the change
       * of volume of a displacement increment. The load is the nodal force
       * of a unit pressure on the endocardium, @f$ \int_\Gamma\mathbf n
       * \cdot\mathbf w\,da @f$ with @f$ \mathbf n @f$ away from the cavity.
       * They coincide at the vertices interior to @f$ \Gamma @f$ and differ
       * on the mitral rim, where the gradient also holds the volume swept by
       * the cone.
       * @param displacement Wall displacement (mm).
       * @param offset Position of the displacement block in the vectors.
       * @param gradient Receives @f$ \partial V/\partial\mathbf u @f$; zeroed first.
       * @param load Receives the unit pressure load; zeroed first.
       */
      void linearize(const Atrium::VectorField& displacement, PetscInt offset,
        ::Vec gradient, ::Vec load) const;

    private:
      /// @returns @f$ \sum_t\omega_t @f$ over the owned facets, not reduced.
      Real getFacetSum(const Atrium::VectorField* displacement) const;

      const Atrium::MeshType& m_mesh;
      const Atrium::Vec m_apex;
      Real m_referenceFacetSum, m_referenceVolume;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodShear.h
 * @brief Shear stress on the wall and rheology of the blood of a step of the CPU
 *        program, from its fields at the vertices: what tells one law from another.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOODSHEAR_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOODSHEAR_H

#include <functional>
#include <vector>

#include "BloodElasticity.h"
#include "BloodMesh.h"
#include "Copos/Aneurysm/WallShear.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Shear stress of the wall, shear rate, viscosity and elastic stress of the
   *        blood after a step.
   *
   * The stress without the pressure is that of the law of the blood with the velocity
   * of the end of the step,
   * @f$ \sigma_d = 2 \mu(\dot\gamma) D(u) + G (c - I) @f$: the viscosity of the law at
   * the shear rate of each cell for the Newtonian and the Carreau-Yasuda bloods, and
   * the solvent with the elastic stress of the vertices after the corrector for the
   * viscoelastic one. The momentum equation of the step has the viscosity of the shear
   * rate of the start of the step and the predicted elastic stress with its two
   * stabilising terms, which is the same stress in a steady flow and differs from it
   * by one order of the time step otherwise.
   *
   * It only reads the fields: a run with it has the same numbers as one without it.
   */
  class BloodShear
  {
    public:
      using Real = BloodMesh::Real; ///< Real number.
      using Field = BloodMesh::Field; ///< Values at the vertices of the blood.
      using Vector3 = BloodMesh::Vector3; ///< Vector of space.
      using Matrix3 = BloodMesh::Matrix3; ///< Tensor of space.

      /// @brief Law of the blood, as its outputs need it.
      struct Law
      {
        /**
         * Viscosity of the law by the shear rate (Pa s): the constant one, that of
         * Carreau-Yasuda, or that of the steady shear of the viscoelastic model.
         */
        std::function<Real(Real)> viscosity;

        /**
         * Viscosity of the viscous part of the stress by the shear rate (Pa s): the
         * solvent of the viscoelastic blood. Empty takes that of the law.
         */
        std::function<Real(Real)> stressViscosity;

        /// Relaxation time by the shear rate (s); empty for a blood without one.
        std::function<Real(Real)> relaxation;

        Real lowShear = LowShearStress; ///< Threshold of the low shear (Pa).
      };

      /**
       * @brief Finds the cell of each triangle of the wall.
       * @param[in] law Law of the blood.
       * @param[in] mesh Mesh of the blood, which outlives this object; its positions
       *            change and its cells do not.
       * @param[in] surface Wall of the mesh, whose vertex `k` is `mesh.wall[k]`.
       */
      BloodShear(Law law, const BloodMesh& mesh, const LumenSurface& surface);

      /**
       * @brief Computes the shear and the rheology of the present fields.
       * @param[in] time Time of the fields (s).
       * @param[in] velocity Velocity of the blood, three per vertex (m/s).
       * @param[in] elasticity Elastic stress of the blood after its corrector, or null
       *            for a blood without it.
       */
      void update(Real time, const Field& velocity, const BloodElasticity* elasticity);

      /// @brief Law of the blood. @return The one given.
      const Law& getLaw() const
      {
        return m_law;
      }

      /// @brief What the last update leaves in the file of the steps. @return Record.
      const RheologyRecord& getRecord() const
      {
        return m_record;
      }

      /// @brief Shear stress of the wall of the last update. @return At its vertices.
      const WallShear& getWall() const
      {
        return m_wall;
      }

      /// @brief Sums over the cells of the last update. @return Sums.
      const BulkRheology& getBulk() const
      {
        return m_bulk;
      }

      /// @brief Positions of the vertices of the wall at the last update. @return m.
      const std::vector<Vector3>& getWallPoints() const
      {
        return m_points;
      }

      /**
       * @brief Shear rate at the vertices of the blood.
       * @return Mean of the cells of each vertex weighted by their volumes (1/s).
       */
      Field getShearRate() const;

      /// @brief Viscosity of the law at the vertices, the same mean. @return Pa s.
      Field getViscosity() const;

      /// @brief Norm of the elastic stress at the vertices. @return Pa; zeros without.
      Field getElasticStress() const;

      /**
       * @brief Density of the elastic energy at the vertices.
       * @return @f$ \frac{G}{2} (\mathrm{tr}\, c - 3) @f$ (J/m^3); zeros without.
       */
      Field getElasticEnergy() const;

      /**
       * @brief Weissenberg number at the vertices.
       * @return Relaxation time of the shear rate of each vertex times it; zeros
       *         without.
       */
      Field getWeissenberg() const;

    private:
      /**
       * @brief Mean of the cells of each vertex, weighted by their volumes.
       * @param[in] values Value of each cell.
       * @return Value of each vertex.
       */
      Field average(const std::vector<Real>& values) const;

      Law m_law; ///< Law of the blood.
      const BloodMesh& m_mesh; ///< Mesh of the blood.
      WallShear m_wall; ///< Shear stress at the vertices of the wall.
      std::vector<int> m_cells; ///< Cell of each triangle of the wall.
      WallShear::Input m_input; ///< What the wall takes of a step.
      std::vector<Vector3> m_points; ///< Positions of the vertices of the wall (m).
      std::vector<Real> m_volume; ///< Volume of each cell (m^3).
      std::vector<Real> m_shearRate; ///< Shear rate of each cell (1/s).
      std::vector<Real> m_viscosity; ///< Viscosity of the law of each cell (Pa s).
      std::vector<Matrix3> m_stress; ///< Elastic stress of each vertex, or empty (Pa).
      BulkRheology m_bulk; ///< Sums over the cells.
      RheologyRecord m_record; ///< Record of the step.
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Blood.h
 * @brief Blood of the artery with an aneurysm on a moving mesh, with the Robin
 *        condition of the wall, the pressure of the inlet and the outlets.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOOD_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOOD_H

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "BloodMesh.h"
#include "Copos/Aneurysm/LumenMesh.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Incompressible blood on the mesh that follows the wall.
   *
   * The velocity and the pressure have degree one with the orthogonal subscales of
   * Copos (SplitSubscales.h, OseenStep) and backward Euler on the moving mesh, as in
   * AtriumFSI_Theta_PETSc_MPI.cpp. With the outward normal @f$ n @f$, the velocity
   * @f$ w @f$ of the mesh and @f$ a = u^n - \hat w @f$,
   * @f[
   *   \sigma n = -p_{in} n - \kappa_t (u - w)_t \text{ on the inlet}, \qquad
   *   \sigma n = -(b_k + Z_k A_k (u - w) \cdot n) n \text{ on outlet } k,
   * @f]
   * @f[
   *   \sigma n + \alpha u = \alpha w - \lambda \text{ on the wall},
   * @f]
   * and @f$ \frac{\rho}{2} \max(-a \cdot n, 0) u @f$ is added on the openings, which
   * cancels the kinetic energy that a backflow brings in. The outlet term is the
   * resistance of Copos on the flux relative to the mesh (ArteryBlood.h). The mean of the
   * traction over the outlet is @f$ -(b_k + Z_k Q_k) @f$ and the power that it takes from
   * the blood is @f$ b_k Q_k + \beta_k Z_k Q_k^2 @f$, with the factor of the profile
   * @f$ \beta_k @f$ of OutletProfile.
   *
   * The mesh starts on the observed lumen. Its wall follows the wall and its caps slide
   * in their planes (CapLift.h).
   *
   * A law of the blood enters by the viscosity of the momentum equation, a function of
   * the shear rate, and by an extra viscosity and a stress given cell by cell, which
   * the elastic law uses.
   */
  class Blood
  {
    public:
      using Real = BloodMesh::Real; ///< Real number.
      using Field = BloodMesh::Field; ///< Values at the vertices of the mesh.

      /// @brief Data of the blood.
      struct Parameters
      {
        std::string mesh; ///< MEDIT file of the mesh.
        Real meshScale = 1.0e-3; ///< Factor of its coordinates.
        LumenLabels labels; ///< Labels of the faces.
        Real density = 1060.0; ///< Density (kg/m^3).
        Real dt = 1.0e-3; ///< Time step (s).
        Real robin = 0; ///< Robin coefficient @f$ \alpha @f$ (Pa s/m).

        /// Viscosity of the momentum equation by the squared shear rate (Pa s).
        std::function<Real(Real)> viscosity;

        /// Viscosity of the parameters of the stabilisation; empty takes the other.
        std::function<Real(Real)> stabilizationViscosity;

        /// Damping of the velocity along the inlet, relative to the mesh (Pa s/m).
        Real tangentialDamping = 1.0e3;

        Real meshStiffening = 0.75; ///< Stiffening of small cells, see CapLift.
      };

      /**
       * @brief Loads the mesh and prepares the weak form.
       * @param[in] parameters Data.
       * @param[in] faces Faces of the file of the mesh, which give the labels.
       * @param[in] lumen Wall of the file of the mesh.
       */
      Blood(const Parameters& parameters, const BoundaryFaces& faces, const Lumen& lumen);

      /// @brief Frees the solver.
      ~Blood();

      Blood(const Blood&) = delete;
      Blood& operator=(const Blood&) = delete;

      /// @brief Mesh with the present positions. @return Plain copy of the mesh.
      const BloodMesh& getMesh() const;

      /// @brief Positions at the start of the step. @return One per vertex (m).
      const std::vector<BloodMesh::Vector3>& getOldPoints() const;

      /// @brief Velocity of the last solve. @return Three per vertex (m/s).
      const Field& getVelocity() const;

      /// @brief Velocity at the start of the step. @return Three per vertex (m/s).
      const Field& getOldVelocity() const;

      /// @brief Pressure of the last solve. @return One per vertex (Pa).
      const Field& getPressure() const;

      /// @brief Velocity of the mesh in the step. @return Three per vertex (m/s).
      const Field& getMeshVelocity() const;

      /**
       * @brief Power that the stabilisation takes from the blood in the step.
       *
       * It is the sum of the three terms of the subscales with the solution as the test
       * function, from their coefficients and projections. The projections are those of
       * the step before, so a flow that slows down may give a negative value: the
       * stabilisation gives back a part of what it has taken.
       *
       * @return Power (W).
       */
      Real getStabilizationPower() const;

      /// @brief Data of the blood. @return Parameters.
      const Parameters& getParameters() const;

      /**
       * @brief Starts from a uniform state on the lumen of the wall.
       * @param[in] pressure Pressure (Pa).
       * @param[in] wallDisplacement Displacement of each vertex of the wall from the
       *            observed lumen, three components per vertex (m).
       * @param[in] velocity Velocity of the blood, at rest by default (m/s).
       */
      void start(Real pressure, const Eigen::VectorXd& wallDisplacement,
        const BloodMesh::Vector3& velocity = BloodMesh::Vector3::Zero());

      /**
       * @brief Takes the mesh to the wall, which gives the velocity of the mesh.
       * @param[in] wallDisplacement Displacement of each vertex of the wall from the
       *            observed lumen, three components per vertex (m).
       */
      void moveMesh(const Eigen::VectorXd& wallDisplacement);

      /**
       * @brief Sets the traction of the Robin condition.
       * @param[in] traction @f$ \lambda @f$ at each vertex of the wall, three components
       *            per vertex (Pa).
       */
      void setTraction(const Eigen::VectorXd& traction);

      /**
       * @brief Sets the data of an opening.
       * @param[in] label Label of its faces.
       * @param[in] pressure Pressure without flow (Pa).
       * @param[in] resistance Resistance of the flux relative to the mesh times the
       *            area, @f$ Z A @f$ (Pa s/m).
       */
      void setOpening(int label, Real pressure, Real resistance);

      /**
       * @brief Sets the part of the law that is given cell by cell.
       * @param[in] viscosity Viscosity added to that of the momentum (Pa s).
       * @param[in] stress Stress @f$ S @f$ of the load @f$ \int S : \nabla v @f$ (Pa).
       */
      void setCellLaw(const std::vector<Real>& viscosity,
        const std::vector<BloodMesh::Matrix3>& stress);

      /// @brief Solves the velocity and the pressure on the present mesh.
      void solve();

      /**
       * @brief Velocity of the blood at the vertices of the wall.
       * @param[out] velocity Three components per vertex of the wall (m/s).
       */
      void getWallVelocity(Eigen::VectorXd& velocity) const;

      /// @brief Ends the step: the new fields are the old ones of the next step.
      void commit();

      /// Name of the scalar field of the calls that give no name.
      static constexpr const char* DefaultScalar = "ConformationTrace";

      /**
       * @brief Opens the file of the fields.
       * @param[in] path Path without extension.
       * @param[in] scalars Names of the scalar fields that are written with the
       *            velocity, the pressure and the displacement of the mesh. Each one
       *            is zero until setScalar() gives it.
       */
      void openOutput(const std::string& path, const std::vector<std::string>& scalars);

      /**
       * @brief Opens the file of the fields.
       * @param[in] path Path without extension.
       * @param[in] hasScalar Whether the scalar of setScalar() is written too, with
       *            the name DefaultScalar.
       */
      void openOutput(const std::string& path, bool hasScalar);

      /**
       * @brief Sets a scalar field of the output.
       * @param[in] name One of the names given to openOutput().
       * @param[in] values One per vertex.
       */
      void setScalar(const std::string& name, const Field& values);

      /// @brief Sets the scalar DefaultScalar. @param[in] values One per vertex.
      void setScalar(const Field& values);

      /// @brief Writes the fields. @param[in] time Time (s).
      void write(Real time);

    private:
      struct Implementation;
      std::unique_ptr<Implementation> m_implementation; ///< Solver of the blood.
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodElasticity.h
 * @brief Elastic stress of the blood on a moving mesh: logarithm of the conformation
 *        at the vertices, transported along the characteristics of the velocity
 *        relative to the mesh.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOODELASTICITY_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOODELASTICITY_H

#include <memory>
#include <vector>

#include "BloodLaw.h"
#include "BloodMesh.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Elastic part of the viscoelastic blood.
   *
   * It is the scheme of the device program AtriumRheology (rheology/owens.inc and
   * rheology/transport.inc, whose local functions are compiled here as they are), on a
   * mesh that moves. The stress is @f$ G (c - I) @f$ and @f$ \psi = \log c @f$ is kept
   * at the vertices, so @f$ c @f$ is positive definite by construction. Each step,
   * from @f$ u^{n-1} @f$, @f$ u^n @f$ and @f$ \psi^n @f$:
   *
   * 1. @f$ L^n @f$, the gradient of @f$ u^n @f$ at the vertices: the mean of the
   *    gradients of the cells of each vertex weighted by their volumes, without its
   *    trace. At a vertex of the wall it is reduced to @f$ (\partial_n u)_t n^T @f$.
   * 2. Transport. The values of the vertices ride with the mesh, so the foot of the
   *    characteristic of vertex @f$ i @f$ on the new mesh is
   *    @f$ X = x_i^{n+1} - \Delta t (u^{n+1/2}_i - w_i) @f$, with the velocity
   *    @f$ w @f$ of the mesh and @f$ u^{n+1/2} = (3 u^n - u^{n-1}) / 2 @f$. It is
   *    found by walking through the cells and @f$ \psi^n @f$ is interpolated there.
   *    A foot beyond the inlet takes the conformation of the steady shear of the axial
   *    velocity; beyond an outlet or the wall, the value on that face. A vertex of the
   *    wall is not transported.
   * 3. Prediction with @f$ L^n @f$ by the exact solution of
   *    @f$ \dot c = L c + c L^T - (c - I) / \lambda @f$ over the step.
   * 4. The momentum equation takes the predicted stress and two terms that vanish for
   *    a resolved steady flow, with the symmetric gradients:
   *    @f$ \eta_a (\nabla u - L^n) @f$, DEVSS-G with @f$ \eta_a = \alpha G \lambda @f$,
   *    and @f$ \eta_d (\nabla u - \nabla u^n) @f$ with
   *    @f$ \eta_d = \beta G \lambda (1 - e^{-\Delta t / \lambda}) \lambda_{max}(c) @f$,
   *    the response of the stress to the change of the velocity within the step.
   * 5. Correction: step 3 again from the transported state with the gradient of
   *    @f$ (u^n + u^{n+1}) / 2 @f$.
   *
   * It is of order one in time and in space.
   */
  class BloodElasticity
  {
    public:
      using Real = BloodMesh::Real; ///< Real number.
      using Field = BloodMesh::Field; ///< Values at the vertices.
      using Vector3 = BloodMesh::Vector3; ///< Vector of space.
      using Matrix3 = BloodMesh::Matrix3; ///< Tensor of space.

      /// Components of a symmetric tensor at a vertex: xx, yy, zz, xy, xz, yz.
      static constexpr int Components = 6;

      /// @brief Data of the elastic part.
      struct Parameters
      {
        ElasticLaw law; ///< Model and its constants.
        CarreauYasudaLaw carreau; ///< Steady shear viscosity of Owens' model.
        Real dt = 1.0e-3; ///< Time step (s).
        int inlet = 1; ///< Label of the inlet, where developed blood enters.
        std::vector<int> outlets; ///< Labels of the outlets.
        std::vector<int> walls; ///< Labels of the wall.
        bool usesMeshVelocity = true; ///< False transports with u, a wrong control.
      };

      /**
       * @brief Builds the elastic part at rest, with @f$ c = I @f$.
       * @param[in] parameters Data.
       * @param[in] mesh Mesh of the blood; its cells and faces do not change.
       */
      BloodElasticity(const Parameters& parameters, const BloodMesh& mesh);

      /// @brief Frees the state.
      ~BloodElasticity();

      BloodElasticity(const BloodElasticity&) = delete;
      BloodElasticity& operator=(const BloodElasticity&) = delete;

      /**
       * @brief Steps 1 to 4: the stress that the momentum equation of the step takes.
       * @param[in] mesh Mesh with the positions of the end of the step.
       * @param[in] oldVelocity Velocity @f$ u^n @f$.
       * @param[in] meshVelocity Velocity of the mesh in the step.
       */
      void predict(
        const BloodMesh& mesh, const Field& oldVelocity, const Field& meshVelocity);

      /**
       * @brief Step 5, which ends the step.
       * @param[in] mesh Mesh with the positions of the end of the step.
       * @param[in] velocity New velocity @f$ u^{n+1} @f$.
       */
      void correct(const BloodMesh& mesh, const Field& velocity);

      /// @brief Viscosity added to the momentum of each cell. @return Values (Pa s).
      const std::vector<Real>& getCellViscosity() const;

      /// @brief Stress of the load of the momentum of each cell. @return Values (Pa).
      const std::vector<Matrix3>& getCellStress() const;

      /// @brief Logarithm of the conformation. @return Six per vertex.
      const Eigen::VectorXd& getLogConformation() const;

      /// @brief Sets the logarithm of the conformation. @param[in] psi Six per vertex.
      void setLogConformation(const Eigen::VectorXd& psi);

      /// @brief Conformation of a vertex. @param[in] vertex Vertex. @return @f$ c @f$.
      Matrix3 getConformation(int vertex) const;

      /// @brief Elastic stress of a vertex. @param[in] vertex Vertex. @return Pa.
      Matrix3 getStress(int vertex) const;

      /// @brief Gradient of the velocity of step 1 at a vertex. @return @f$ L @f$.
      Matrix3 getVertexGradient(int vertex) const;

      /// @brief Trace of the conformation. @return One per vertex.
      Field getTrace() const;

      /// @brief Largest trace of the conformation. @return Its value.
      Real getLargestTrace() const;

      /// @brief Smallest eigenvalue of the conformation. @return Its value.
      Real getSmallestEigenvalue() const;

      /// @brief Elastic modulus. @return @f$ G @f$ (Pa).
      Real getModulus() const;

      /// @brief Relaxation time. @param[in] shearRate Shear rate (1/s). @return s.
      Real getRelaxation(Real shearRate) const;

      /**
       * @brief Viscosity of the model in a steady simple shear.
       * @param[in] shearRate Shear rate (1/s).
       * @return @f$ \eta_s + G \lambda(\dot\gamma) / f @f$ with the factor @f$ f @f$
       *         of the linear PTT term, one without it (Pa s): that of Carreau-Yasuda
       *         for Owens' model, the sum of the two viscosities for Oldroyd-B.
       */
      Real getSteadyViscosity(Real shearRate) const;

      /// @brief Whether a vertex is on the wall. @param[in] vertex Vertex. @return It.
      bool isOnWall(int vertex) const;

      /**
       * @brief Whether a vertex is on an opening. @param[in] vertex Vertex.
       * @return Whether a face of an opening has it.
       */
      bool isOnOpening(int vertex) const;

    private:
      struct Implementation;
      std::unique_ptr<Implementation> m_implementation; ///< State and topology.
  };
}

#endif

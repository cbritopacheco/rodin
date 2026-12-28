/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArteryWall.h
 * @brief Layered wall of an artery that the heart moves: spaces, weak form and Newton.
 */
#ifndef COPOS_CORONARY_ARTERYWALL_H
#define COPOS_CORONARY_ARTERYWALL_H

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <petscsnes.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Harmonic.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/ReusedSolve.h"
#include "Copos/Solid/GradedYeoh.h"

namespace Copos::Coronary
{
  /**
   * @brief One step of the wall, with P1 displacements, a layered Yeoh law and Newmark.
   *
   * The displacement @f$ d @f$, its velocity @f$ \dot d @f$ and its acceleration
   * @f$ \ddot d @f$ at the end of the step satisfy, for all @f$ w @f$,
   * @f[
   *   (\rho_s \ddot d, w) + (P(\nabla d), \nabla w) + (\eta \nabla \dot d, \nabla w)
   *   + \int_{out} (a \, d + b \, \dot d) \cdot w
   *   + \int_{contact} K \left( (d - d_0) \cdot n + \chi \, y \right) w \cdot n
   *   = \text{load of the blood} .
   * @f]
   * The inlet is clamped and the outlets are held by springs and dampers. The patch in
   * contact with the ventricle follows its displacement @f$ y @f$ with the weight
   * @f$ \chi @f$, from the displacement @f$ d_0 @f$ of the prestress.
   *
   * Newton solves for the increment @f$ d - d^n @f$, so `equilibrium` has the tangent, in
   * the trial function `d`, and the residual, in `displacement`. Each program adds the
   * load of the blood to it and then calls prepare().
   *
   * @tparam MeshType Type of the mesh, of one process or of several.
   */
  template <class MeshType>
  class ArteryWall
  {
    public:
      using Real = Rodin::Real;
      using VectorSpace =
        Rodin::Variational::H1<1, Rodin::Math::SpatialVector<Real>, MeshType>;
      using ScalarSpace = Rodin::Variational::H1<1, Real, MeshType>;
      using VectorField = Rodin::PETSc::Variational::GridFunction<VectorSpace>;
      using ScalarField = Rodin::PETSc::Variational::GridFunction<ScalarSpace>;
      using Trial = Rodin::PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
      using Test = Rodin::PETSc::Variational::TestFunction<VectorSpace>;
      using Equilibrium =
        Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem, Trial, Test>;

      /**
       * @brief Prepares the wall at rest and its weak form.
       * @param[in] cfg Parameters. They must outlive this object.
       * @param[in] mesh Mesh of the wall. It stays in the reference position.
       * @param[in] newtonPrefix Prefix of the options of Newton's method.
       * @param[in] harmonicPrefix Prefix of the options of the two harmonic fields.
       */
      ArteryWall(const PoroelasticArtery& cfg, MeshType& mesh,
        const std::string& newtonPrefix, const std::string& harmonicPrefix)
        : m_cfg(cfg),
          m_newtonPrefix(newtonPrefix),
          m_harmonicPrefix(harmonicPrefix),
          m_vectors(std::integral_constant<std::size_t, 1>{}, mesh, 3),
          m_scalars(std::integral_constant<std::size_t, 1>{}, mesh),
          m_increment(m_vectors),
          m_start(m_vectors),
          d(m_vectors),
          w(m_vectors),
          displacement(m_vectors),
          oldDisplacement(m_vectors),
          contactWeight(m_scalars),
          depth(m_scalars),
          newmark(displacement, cfg.dt, cfg.newmark),
          equilibrium(d, w),
          // The factor of a layer multiplies the whole energy, so the tangent is exact.
          m_law(cfg.wallLaw, [this](const Rodin::Geometry::Point& x) {
            return m_cfg.layers(depth.getValue(x));
          })
      {
        using namespace Rodin::Variational;
        const auto n = BoundaryNormal(mesh);
        const VectorFunction zero(0.0, 0.0, 0.0);
        const auto& velocity = newmark.getVelocity();
        const auto& acceleration = newmark.getAcceleration();
        // Derivatives of the inertia and of the velocity with respect to d.
        const Real mass = cfg.solidDensity / (cfg.newmark.beta * cfg.dt * cfg.dt);
        const Real byVelocity = cfg.newmark.gamma / (cfg.newmark.beta * cfg.dt);
        const Real a = cfg.aViscCondition;
        const Real b = cfg.bViscCondition;
        const Real penalty = cfg.heartDisplacementPenalty;
        const RealFunction heart(
          [this](const Rodin::Geometry::Point&) { return -m_heartMotion; });
        const Rodin::FlatSet<Rodin::Geometry::Attribute> outlets(
          BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());

        equilibrium = mass * Integral(d, w) +
          Rodin::Solid::InternalVirtualWorkTangent(m_law, d, w, displacement) +
          cfg.solidDensity * Integral(acceleration, w) +
          Rodin::Solid::InternalVirtualWorkResidual(m_law, w, displacement) +
          cfg.solidViscosity * byVelocity * Integral(Jacobian(d), Jacobian(w)) +
          cfg.solidViscosity * Integral(Jacobian(velocity), Jacobian(w)) +
          DirichletBC(d, zero).on(BoundarySolid::Inlet) +
          DirichletBC(d, zero).on(BoundarySolid::FSIRing) +
          (a + b * byVelocity) * BoundaryIntegral(d, w).over(outlets) +
          a * BoundaryIntegral(displacement, w).over(outlets) +
          b * BoundaryIntegral(velocity, w).over(outlets) +
          penalty * BoundaryIntegral(Dot(d, n), Dot(w, n)).over(BoundarySolid::Contact) +
          penalty *
            BoundaryIntegral(Dot(displacement, n), Dot(w, n))
              .over(BoundarySolid::Contact) -
          penalty *
            BoundaryIntegral(Dot(m_start, n), Dot(w, n)).over(BoundarySolid::Contact) -
          penalty *
            BoundaryIntegral(heart * contactWeight, Dot(w, n))
              .over(BoundarySolid::Contact);
      }

      // The weak form refers to the fields of this object.
      ArteryWall(const ArteryWall&) = delete;
      ArteryWall& operator=(const ArteryWall&) = delete;

      /// @brief Builds the solver, once the weak form has the load of the blood, and
      ///        computes the two harmonic fields.
      void prepare()
      {
        equilibrium.assemble();
        m_solver.emplace(equilibrium);
        m_newton.emplace(*m_solver);
        Run::checkPETSc(
          SNESSetOptionsPrefix(m_newton->getHandle(), m_newtonPrefix.c_str()));
        m_newton->setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
        m_newton->setStateUpdate([this](const Rodin::PETSc::Math::Vector& increment) {
          m_increment.setData(increment, 0);
          displacement = oldDisplacement;
          displacement += m_increment;
          newmark.update(displacement);
        });
        m_reusedNewton.emplace(*m_newton, Run::ReusedNewton::Kept::Tangent);

        // The law reads the depth in every quadrature point. The first solves keep the
        // tangent of the assembly above, which does not have the layers yet: they reach
        // the same solution, up to their tolerance, with more iterations.
        setHarmonic(contactWeight, ContactWeights, m_harmonicPrefix);
        setHarmonic(depth, TransmuralCoordinates, m_harmonicPrefix);
        if (Run::isRoot())
          Rodin::Alert::Info() << "Layers of the wall: intima " << m_cfg.layers.intima
                               << ", media " << m_cfg.layers.media << ", adventitia "
                               << m_cfg.layers.adventitia << " (half-width "
                               << m_cfg.layers.halfWidth << ")" << Rodin::Alert::Raise;
      }

      /**
       * @brief Loads the wall at rest with a pressure in the lumen, up to equilibrium.
       * @param[in] pressure Pressure (Pa).
       */
      void prestress(Real pressure)
      {
        const std::size_t increments = prestressWall(m_law, pressure, m_cfg.load,
          m_cfg.getWallSupport(), displacement, m_newtonPrefix);
        if (Run::isRoot())
          Rodin::Alert::Info() << "Wall in equilibrium under " << pressure << " Pa after "
                               << increments << " increments" << Rodin::Alert::Raise;
        oldDisplacement.setData(displacement.getData());
        // The heart moves the wall from here. Without it, the penalty would pull the
        // patch in contact back to d.n = 0.
        if (m_cfg.subtractHeartHandoffOffset)
          m_start.setData(displacement.getData());
      }

      /**
       * @brief Starts a step.
       * @param[in] step Number of the step.
       * @param[in] heartMotion Displacement of the ventricle at the end of the step (m).
       */
      void start(std::size_t step, Real heartMotion)
      {
        m_step = step;
        m_solves = 0;
        m_heartMotion = heartMotion;
        newmark.predict(oldDisplacement);
      }

      /// @brief Solves for the displacement under the present load of the blood.
      void solve()
      {
        if (!m_reusedNewton)
          throw std::logic_error("The solver of the wall is not prepared.");
        ++m_solves;
        if (!m_reusedNewton->solve())
          throw std::runtime_error("The wall did not converge in step " +
            std::to_string(m_step) + ", solve " + std::to_string(m_solves) +
            " of the step.");
      }

      /**
       * @brief Solves with the tangent and the factors of the last solve().
       * @param[in] load Change of the load.
       * @param[out] change Change of the displacement.
       */
      void solveTangent(::Vec load, ::Vec change)
      {
        Run::solve(m_solver->getHandle(), load, change);
      }

      /// @brief Ends the step.
      void commit()
      {
        oldDisplacement.setData(displacement.getData());
      }

    private:
      const PoroelasticArtery& m_cfg;
      const std::string m_newtonPrefix, m_harmonicPrefix;
      VectorSpace m_vectors;
      ScalarSpace m_scalars;
      std::size_t m_step = 0, m_solves = 0; ///< Time step, and solves in it.
      Real m_heartMotion = 0.0;
      VectorField m_increment; ///< Unknown of Newton.
      VectorField m_start; ///< Displacement of the prestress, or zero.

    public:
      Trial d;
      Test w;
      VectorField displacement; ///< Displacement of the last solve (m).
      VectorField oldDisplacement; ///< Displacement at the start of the step (m).
      ScalarField contactWeight; ///< Part of the motion of the heart, in [0, 1].
      ScalarField depth; ///< Zero on the lumen and one on the outer face.
      Newmark<VectorField> newmark;
      Equilibrium equilibrium; ///< Weak form. The program adds the load of the blood.

    private:
      Rodin::Examples::Heart::GradedYeoh m_law;
      std::optional<Rodin::Solver::KSP> m_solver;
      std::optional<Rodin::Solver::SNES> m_newton;
      std::optional<Run::ReusedNewton> m_reusedNewton;
  };
}

#endif

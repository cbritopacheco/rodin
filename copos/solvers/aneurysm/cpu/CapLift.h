/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CapLift.h
 * @brief Motion of the mesh of the blood whose caps slide in their planes.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_CAPLIFT_H
#define COPOS_SOLVERS_ANEURYSM_CPU_CAPLIFT_H

#include <cmath>
#include <functional>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Mesh.h"
#include "Copos/Run/LinearSolve.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Extends the displacement of the wall to the mesh of the blood.
   *
   * It is Copos::Coronary::MeshLift with caps that are not fixed. The rims of the
   * openings expand with the wall, so the vertices of a cap have to move in its plane.
   * The displacement solves, in the reference position,
   * @f[
   *   \int_\Omega |K|^{-s/d} \nabla d : \nabla v
   *   + \kappa \int_{caps} (d \cdot n)(v \cdot n) = 0 ,
   * @f]
   * with the displacement of the wall on the wall. The second term is a penalty on the
   * motion along the axis of each opening: it leaves the two components in the plane
   * free, where the first term spreads the motion of the rim. The matrix does not
   * change, so it is factorized once.
   *
   * @tparam MeshType Type of the mesh.
   * @tparam Space Vector space of degree one on the mesh.
   */
  template <class MeshType, class Space>
  class CapLift
  {
    public:
      using Real = Rodin::Real; ///< Real number.
      using Field = Rodin::PETSc::Variational::GridFunction<Space>; ///< Vector field.
      using Trial = Rodin::PETSc::Variational::TrialFunction<Field, Space>; ///< Trial.
      using Test = Rodin::PETSc::Variational::TestFunction<Space>; ///< Test.
      using Labels = Rodin::FlatSet<Rodin::Geometry::Attribute>; ///< Labels of faces.

      /// Stiffness of the penalty of the caps over that of the cells next to them.
      static constexpr Real CapPenalty = 1.0e8;

      /**
       * @brief Prepares the extension. The mesh is in the reference position.
       * @tparam Wall Type of the displacement of the wall.
       * @param[in,out] mesh Mesh of the blood.
       * @param[in] space Space of the displacement.
       * @param[in] wall Displacement of the wall at the vertices of the wall.
       * @param[in] walls Labels of the wall.
       * @param[in] caps Labels of the openings.
       * @param[in] stiffening Exponent @f$ s @f$. With zero all the cells are equal.
       * @param[in] prefix Prefix of the options of the solver.
       */
      template <class Wall>
      CapLift(MeshType& mesh, const Space& space, const Wall& wall, const Labels& walls,
        const Labels& caps, Real stiffening, const std::string& prefix)
        : m_mesh(mesh),
          m_reference(Coronary::getVertices(mesh)),
          m_trial(space),
          m_test(space),
          m_problem(m_trial, m_test),
          m_solver(m_problem),
          m_previous(space),
          m_velocity(space)
      {
        using namespace Rodin::Variational;
        const size_t dimension = mesh.getSpaceDimension();
        const Real exponent = -stiffening / dimension;
        const RealFunction stiffness([exponent](const Rodin::Geometry::Point& x) {
          return std::pow(x.getPolytope().getMeasure(), exponent);
        });
        // The penalty in the units of the first term: a stiffness over a length.
        Real volume = 0;
        size_t count = 0;
        for (auto it = mesh.getCell(); it; ++it, ++count)
          volume += it->getMeasure();
        const Real mean = volume / count;
        const Real penalty =
          CapPenalty * std::pow(mean, exponent) / std::pow(mean, 1.0 / dimension);
        const auto normal = BoundaryNormal(mesh);
        m_problem = Integral(stiffness * Jacobian(m_trial), Jacobian(m_test)) +
          penalty *
            BoundaryIntegral(Dot(m_trial, normal), Dot(m_test, normal)).over(caps) +
          DirichletBC(m_trial, wall).on(walls);
        m_problem.assemble();
        m_solver.setPrefix(prefix);
      }

      /// @brief Puts the mesh at the present position of the wall, at rest.
      void start()
      {
        lift();
        commit();
        m_velocity = getDisplacement();
        m_velocity *= 0.0;
      }

      /**
       * @brief Moves the mesh to the present position of the wall.
       * @param[in] dt Time since the last committed position (s). It gives the velocity.
       */
      void move(Real dt)
      {
        lift();
        m_velocity = getDisplacement();
        m_velocity -= m_previous;
        m_velocity *= 1.0 / dt;
      }

      /// @brief Ends a step: the next velocity starts from the present position.
      void commit()
      {
        m_previous = getDisplacement();
      }

      /// @brief Displacement from the reference position. @return Field (m).
      Field& getDisplacement()
      {
        return m_trial.getSolution();
      }

      /// @brief Velocity of the mesh in the step. @return Field (m/s).
      Field& getVelocity()
      {
        return m_velocity;
      }

      /// @brief Positions of the reference. @return Vertices at rest (m).
      const std::vector<Rodin::Math::SpatialPoint>& getReference() const
      {
        return m_reference;
      }

    private:
      /// @brief Solves for the displacement and moves the vertices.
      void lift()
      {
        Coronary::setVertices(m_mesh.get(), m_reference);
        m_problem.assemble(Rodin::Variational::AssemblyTarget::RHS);
        Run::solve(m_solver);
        Coronary::displaceVertices(m_mesh.get(), m_reference, getDisplacement());
      }

      std::reference_wrapper<MeshType> m_mesh; ///< Mesh of the blood.
      std::vector<Rodin::Math::SpatialPoint> m_reference; ///< Vertices at rest.
      Trial m_trial; ///< Displacement.
      Test m_test; ///< Its test function.
      Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem, Trial, Test>
        m_problem; ///< Extension.
      Rodin::Solver::KSP m_solver; ///< Its solver, with the factors kept.
      Field m_previous; ///< Displacement at the end of the last step.
      Field m_velocity; ///< Velocity of the mesh in the step.
  };
}

#endif

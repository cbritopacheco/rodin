/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MeshLift.h
 * @brief Motion of the mesh of the fluid, which follows the wall.
 */
#ifndef COPOS_CORONARY_MESHLIFT_H
#define COPOS_CORONARY_MESHLIFT_H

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

namespace Copos::Coronary
{
  /**
   * @brief Extends the displacement of the wall to the mesh of the fluid.
   *
   * The displacement of the mesh solves, in the reference position,
   * @f[
   *   \int h^{-s} \nabla d : \nabla w \, dx = 0
   * @f]
   * with the displacement of the wall on the interface. Small cells, of size
   * @f$ h @f$, deform less than large ones. The matrix does not change, so it is
   * factorized once.
   *
   * @tparam MeshType Type of the mesh.
   * @tparam Space Vector space of degree one on the mesh.
   */
  template <class MeshType, class Space>
  class MeshLift
  {
    public:
      using Real = Rodin::Real;
      using Field = Rodin::PETSc::Variational::GridFunction<Space>;
      using Trial = Rodin::PETSc::Variational::TrialFunction<Field, Space>;
      using Test = Rodin::PETSc::Variational::TestFunction<Space>;

      /**
       * @brief Prepares the extension. The mesh is in the reference position.
       * @tparam Wall Type of the displacement of the wall.
       * @param[in,out] mesh Mesh of the fluid.
       * @param[in] space Space of the displacement.
       * @param[in] wall Displacement of the wall at the points of the interface.
       * @param[in] interface Label of the interface.
       * @param[in] fixed Labels of the faces that do not move.
       * @param[in] stiffening Exponent @f$ s @f$. With zero all the cells are equal.
       * @param[in] prefix Prefix of the options of the solver.
       */
      template <class Wall>
      MeshLift(MeshType& mesh, const Space& space, const Wall& wall,
        Rodin::Geometry::Attribute interface,
        const Rodin::FlatSet<Rodin::Geometry::Attribute>& fixed, Real stiffening,
        const std::string& prefix = "")
        : m_mesh(mesh),
          m_reference(getVertices(mesh)),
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
        const VectorFunction rest(dimension, [dimension](const Rodin::Geometry::Point&) {
          Rodin::Math::SpatialVector<Real> value(dimension);
          value.setZero();
          return value;
        });
        m_problem = Integral(stiffness * Jacobian(m_trial), Jacobian(m_test)) +
          DirichletBC(m_trial, wall).on(interface) + DirichletBC(m_trial, rest).on(fixed);
        m_problem.assemble();
        m_solver.setPrefix(prefix);
      }

      /// @brief Puts the mesh at the present position of the wall, at rest.
      void start()
      {
        lift();
        commit();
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

      /// @brief Returns the displacement from the reference position (m).
      Field& getDisplacement()
      {
        return m_trial.getSolution();
      }

      /// @brief Returns the velocity of the mesh in the step (m/s).
      Field& getVelocity()
      {
        return m_velocity;
      }

    private:
      /// @brief Solves for the displacement and moves the vertices.
      void lift()
      {
        setVertices(m_mesh.get(), m_reference);
        m_problem.assemble(Rodin::Variational::AssemblyTarget::RHS);
        Run::solve(m_solver);
        displaceVertices(m_mesh.get(), m_reference, getDisplacement());
      }

      std::reference_wrapper<MeshType> m_mesh;
      std::vector<Rodin::Math::SpatialPoint> m_reference; ///< Vertices at rest.
      Trial m_trial;
      Test m_test;
      Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem, Trial, Test>
        m_problem;
      Rodin::Solver::KSP m_solver;
      Field m_previous; ///< Displacement at the end of the last step.
      Field m_velocity;
  };
}

#endif

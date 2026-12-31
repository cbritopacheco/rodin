/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallCoupling.h
 * @brief Side of the wall of the Robin-Robin coupling with the blood, on the vertices
 *        that both share.
 */
#ifndef COPOS_ANEURYSM_WALLCOUPLING_H
#define COPOS_ANEURYSM_WALLCOUPLING_H

#include <Eigen/SparseCholesky>

#include "Copos/Aneurysm/ShellWall.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Data that the wall and the blood exchange, and the steps of the wall.
   *
   * The blood and the wall share the vertices of the lumen, so every datum is a value
   * per vertex of the wall, three components each, and nothing is interpolated. With
   * @f$ \lambda @f$ the traction of the blood on the wall per present area, @f$ u @f$
   * the velocity of the blood and @f$ w = (d - d^n) / \Delta t @f$ that of the wall,
   * @f[
   *   \text{wall: } P n + \alpha w = \alpha u + \lambda , \qquad
   *   \text{blood: } \sigma n + \alpha u = \alpha w - \lambda , \qquad
   *   \lambda \leftarrow \lambda + \alpha (u - w) .
   * @f]
   * The program of the blood owns its side: it reads @f$ w @f$, @f$ \lambda @f$ and the
   * displacement of the lumen here, and writes @f$ u @f$. The order of a step is that of
   * Copos::Coupling::ExplicitCoupling::advance.
   *
   * The mesh of the blood starts on the observed lumen, where the wall is under the
   * pressure of its preload, so the displacement that moves that mesh is the position
   * of the wall less the observed one.
   */
  class WallCoupling
  {
    public:
      /**
       * @brief Builds the coupling.
       * @param[in,out] wall Wall, with its state of the start already set.
       * @param[in] observed Position of each vertex of the lumen in the mesh of the
       *            blood at the start (m).
       * @param[in] alpha Robin coefficient @f$ \alpha @f$ (Pa s/m).
       */
      WallCoupling(ShellWall& wall, std::vector<Vector3> observed, Real alpha)
        : m_wall(wall),
          m_observed(std::move(observed)),
          m_alpha(alpha)
      {
        const int size = 3 * wall.getVertexCount();
        m_traction.setZero(size);
        m_velocity.setZero(size);
        m_datum.setZero(size);
      }

      /// @brief Robin coefficient. @return @f$ \alpha @f$ (Pa s/m).
      Real getCoefficient() const
      {
        return m_alpha;
      }

      /**
       * @brief Sets the traction of blood at rest under a uniform pressure.
       *
       * It is the field of vertices whose work on the faces is that of the pressure on
       * their normals, so a wall in equilibrium with the pressure stays in equilibrium
       * with this traction.
       *
       * @param[in] pressure Pressure of the blood (Pa).
       */
      void setPressure(Real pressure)
      {
        const auto& triangles = m_wall.getSurface().triangles;
        const int count = m_wall.getVertexCount();
        std::vector<Eigen::Triplet<Real>> entries;
        Eigen::MatrixXd load = Eigen::MatrixXd::Zero(count, 3);
        for (const auto& triangle : triangles)
        {
          FaceMatrix x;
          for (int a = 0; a < 3; ++a)
            x.row(a) = m_wall.getPosition(triangle[a]).transpose();
          const Vector3 area = getAreaVector(x);
          static constexpr Real Sixth = 1.0 / 6.0;
          for (int a = 0; a < 3; ++a)
          {
            load.row(triangle[a]) += pressure * Sixth * area.transpose();
            for (int b = 0; b < 3; ++b)
            {
              entries.emplace_back(
                triangle[a], triangle[b], getFaceMass(0.5 * area.norm(), a, b));
            }
          }
        }
        Eigen::SparseMatrix<Real> mass(count, count);
        mass.setFromTriplets(entries.begin(), entries.end());
        const Eigen::SimplicialLLT<Eigen::SparseMatrix<Real>> factors(mass);
        const Eigen::MatrixXd traction = factors.solve(load);
        for (int v = 0; v < count; ++v)
          m_traction.segment<3>(3 * v) = traction.row(v).transpose();
      }

      /// @brief Starts a time step of the wall. @param[in] dt Time step (s).
      void beginStep(Real dt)
      {
        m_dt = dt;
        m_wall.beginStep(dt);
        m_last = m_wall.getState();
      }

      /**
       * @brief Solves the wall with the traction and the velocity of the blood at hand.
       * @return Largest change of the displacement against the last coupling iteration,
       *         over the largest displacement of the step.
       */
      Real solveWall()
      {
        m_datum = m_alpha * m_velocity + m_traction;
        m_report = m_wall.solveStep(m_alpha, m_datum);
        if (!m_report.isConverged)
          throw std::runtime_error("The wall did not converge in a coupling iteration.");
        Real change = 0;
        Real step = 0;
        static constexpr int Unknowns = ShellWall::Unknowns;
        for (int v = 0; v < m_wall.getVertexCount(); ++v)
        {
          change = std::max(change,
            (m_wall.getState().segment<3>(Unknowns * v) - m_last.segment<3>(Unknowns * v))
              .norm());
          step = std::max(step, m_dt * m_wall.getMeshVelocity(v, m_dt).norm());
        }
        m_last = m_wall.getState();
        static constexpr Real Tiny = 1e-300;
        return change / std::max(step, Tiny);
      }

      /// @brief Adds @f$ \alpha (u - w) @f$ to the traction, with the velocities at hand.
      void updateTraction()
      {
        for (int v = 0; v < m_wall.getVertexCount(); ++v)
        {
          m_traction.segment<3>(3 * v) +=
            m_alpha * (m_velocity.segment<3>(3 * v) - m_wall.getMeshVelocity(v, m_dt));
        }
      }

      /// @brief Ends a time step of the wall.
      void endStep()
      {
        m_wall.endStep();
      }

      /**
       * @brief Velocity of the blood at the vertices of the wall, which the blood writes.
       * @return Three components per vertex (m/s).
       */
      Eigen::VectorXd& getBloodVelocity()
      {
        return m_velocity;
      }

      /// @brief Traction of the blood on the wall. @return Three per vertex (Pa).
      const Eigen::VectorXd& getTraction() const
      {
        return m_traction;
      }

      /// @brief Sets the traction. @param[in] traction Three per vertex (Pa).
      void setTraction(const Eigen::VectorXd& traction)
      {
        m_traction = traction;
      }

      /**
       * @brief Velocity of the wall at a vertex.
       * @return @f$ w @f$, which is zero before the first step (m/s).
       */
      Vector3 getWallVelocity(int vertex) const
      {
        if (!(m_dt > 0))
          return Vector3::Zero();
        return m_wall.getMeshVelocity(vertex, m_dt);
      }

      /**
       * @brief Displacement of a vertex of the mesh of the blood.
       * @return Position of the wall less the observed one (m).
       */
      Vector3 getMeshDisplacement(int vertex) const
      {
        return m_wall.getPosition(vertex) - m_observed[vertex];
      }

      /// @brief Report of the last solve of the wall. @return Iterations and so on.
      const SolveReport& getReport() const
      {
        return m_report;
      }

      /// @brief Power that the wall takes through the interface. @return Power (W).
      Real getWallPower() const
      {
        return m_wall.getInterfacePower(m_alpha, m_datum);
      }

      /// @brief Wall. @return The wall of the coupling.
      ShellWall& getWall()
      {
        return m_wall;
      }

    private:
      ShellWall& m_wall; ///< Wall.
      std::vector<Vector3> m_observed; ///< Lumen of the mesh of the blood at the start.
      Real m_alpha; ///< Robin coefficient (Pa s/m).
      Real m_dt = 0; ///< Time step (s).
      Eigen::VectorXd m_traction; ///< Traction of the blood on the wall (Pa).
      Eigen::VectorXd m_velocity; ///< Velocity of the blood on the wall (m/s).
      Eigen::VectorXd m_datum; ///< Datum of the last solve of the wall (Pa).
      Eigen::VectorXd m_last; ///< Unknowns of the wall of the last coupling iteration.
      SolveReport m_report; ///< Report of the last solve of the wall.
  };
}

#endif

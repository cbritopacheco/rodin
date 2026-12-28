/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallShear.h
 * @brief Wall shear stress, TAWSS and OSI of the lesion in space. The plane counterpart
 *        is Copos/Flow/PlanarWallShear.h.
 */
#ifndef COPOS_ARTERIALLESION3D_WALLSHEAR_H
#define COPOS_ARTERIALLESION3D_WALLSHEAR_H

#include <algorithm>
#include <array>
#include <cmath>
#include <string>

#include <Rodin/Solver.h>

#include "Copos/Flow/GradientRow.h"
#include "Copos/Flow/MassSolver.h"
#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Run/GhostedVector.h"
#include "Copos/Run/LinearSolve.h"

#include "Fields.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using AttributeSet = FlatSet<Attribute>;

  /// @brief The integrals of f phi_i over a part of the boundary, phi_i the P1 functions.
  template <class Function>
  void setNodalIntegral(const Function& f, const AttributeSet& part, ScalarField& values)
  {
    PETSc::Variational::TestFunction<ScalarSpace> test(values.getFiniteElementSpace());
    LinearForm<ScalarSpace, ::Vec> form(test);
    form = BoundaryIntegral(f, test).over(part);
    form.assemble();
    values.setData(form.getVector());
  }

  /// @brief The nodes of a part of the boundary, as seen from the cells of all processes.
  class BoundaryNodes
  {
    public:
      BoundaryNodes(const ScalarSpace& space, const AttributeSet& part)
        : m_area(space)
      {
        ScalarField one(space);
        one = Real(1);
        setNodalIntegral(one, part, m_area);
        // The value of a P1 field at a node keeps the rounding of the other nodes.
        constexpr Real Rounding = 1.0e-6;
        m_threshold = Rounding * m_area.max();
      }

      bool contains(const Point& p) const
      {
        return m_area.getValue(p) > m_threshold;
      }

    private:
      ScalarField m_area; ///< Area of the faces around each node, by phi_i.
      Real m_threshold = 0.0;
  };

  /**
   * @brief Shear stress at the nodes of the wall and its indices over a cycle.
   *
   * The gradient of a P1 velocity is constant in each cell. Its symmetric part is first
   * projected onto the nodes, and then the tangential part of the traction onto the wall.
   * With m the shear stress and T the length of the cycle,
   *
   *   TAWSS = (1/T) int |m| dt,   OSI = (1 - |int m dt| / int |m| dt)/2,
   *
   * node by node, so that OSI stays between 0 and 1/2. All of them are zero outside the
   * wall.
   */
  class WallShear
  {
    public:
      WallShear(const VectorSpace& vectors, const ScalarSpace& scalars,
        const AttributeSet& wall, const AttributeSet& lesion)
        : m_wall(wall),
          m_nodes(scalars, wall),
          m_lesion(scalars, lesion),
          m_recovery(vectors, "al_vproj_"),
          m_strain{{VectorField(vectors), VectorField(vectors), VectorField(vectors)}},
          m_trial(vectors),
          m_test(vectors),
          m_projection(m_trial, m_test),
          m_solver(m_projection),
          m_stress(vectors),
          m_magnitude(scalars),
          m_net(vectors),
          m_total(scalars),
          m_tawss(scalars),
          m_osi(scalars)
      {
        Copos::Flow::configureMassSolver(m_solver, "al_wss_");
      }

      /**
       * @brief Fixes the stress of the fluid, 2 eta_s eps(u) + sigma.
       * @param[in] viscosity Callable that gives eta_s at a shear rate.
       * @param[in] sigma Stress of the polymer at the current step.
       */
      template <class Viscosity>
      void setStress(
        const Viscosity& viscosity, const SymmetricTensor<VectorField>& sigma)
      {
        // gd^2 = 2 eps:eps = |2 eps|^2/2.
        const RealFunction etaS([this, viscosity](const Point& p) -> Real {
          Real square = 0.0;
          for (const VectorField& row : m_strain)
          {
            const auto value = row.getValue(p);
            square += Math::dot(value, value);
          }
          return viscosity(std::sqrt(0.5 * square));
        });
        const auto normal = BoundaryNormal(m_stress.getFiniteElementSpace().getMesh());
        const auto diagonal = [&](size_t c) { return Component(sigma[Block::D], c); };
        const auto off = [&](size_t c) { return Component(sigma[Block::O], c); };
        const auto getTraction = [&](const VectorField& strain, const auto& x,
                                   const auto& y, const auto& z) {
          return etaS * Dot(strain, normal) + x * Component(normal, 0) +
            y * Component(normal, 1) + z * Component(normal, 2);
        };
        const auto traction =
          VectorFunction(getTraction(m_strain[0], diagonal(0), off(0), off(1)),
            getTraction(m_strain[1], off(0), diagonal(1), off(2)),
            getTraction(m_strain[2], off(1), off(2), diagonal(2)));

        // Twice the degree of the recovered strain. The traction declares none, and the
        // load would take one point.
        auto load =
          BoundaryIntegral(Dot(traction - Dot(traction, normal) * normal, m_test));
        load.over(m_wall).setOrder(2);
        // Makes the matrix regular outside the wall.
        constexpr Real Regularization = 1.0e-3;
        m_projection = BoundaryIntegral(Dot(m_trial, m_test)).over(m_wall) +
          Regularization * Integral(Dot(m_trial, m_test)) - load;
        m_projection.assemble();
      }

      /// @brief Computes the shear stress of a step and adds it to the cycle.
      void advance(const VectorField& u, Real dt)
      {
        // One projection for the three rows, each solve starts from the row before.
        for (size_t row = 0; row < m_strain.size(); ++row)
          m_strain[row].setData(
            m_recovery.project(Copos::Flow::gradientRow(Jacobian(u), row, true))
              .get()
              .getData());
        m_projection.assemble(AssemblyTarget::RHS);
        Copos::Run::solve(m_projection, m_solver);

        // Outside the wall the projection leaves a tail that changes its sign from node
        // to node.
        m_stress.project(pointwiseVector([this](const Point& p) -> Eigen::Vector3d {
          if (!m_nodes.contains(p))
            return Eigen::Vector3d::Zero();
          return toEigen(m_trial.getSolution().getValue(p));
        }));
        m_magnitude.project(Sqrt(Dot(m_stress, m_stress)));
        Copos::Run::axpy(dt, m_stress.getData(), m_net.getData());
        Copos::Run::axpy(dt, m_magnitude.getData(), m_total.getData());
        m_time += dt;
      }

      /// @brief Computes TAWSS and OSI of the steps since the last call.
      void closeCycle()
      {
        m_tawss.project(RealFunction([this](const Point& p) -> Real {
          return m_nodes.contains(p) ? m_total.getValue(p) / m_time : 0.0;
        }));
        m_osi.project(RealFunction([this](const Point& p) -> Real {
          const Real total = m_nodes.contains(p) ? m_total.getValue(p) : 0.0;
          if (total <= 0.0)
            return 0.0;
          const auto net = m_net.getValue(p);
          return std::clamp<Real>(
            0.5 * (1.0 - std::sqrt(Math::dot(net, net)) / total), 0.0, 0.5);
        }));
        Copos::Run::setZero(m_net.getData());
        Copos::Run::setZero(m_total.getData());
        m_time = 0.0;
        m_largest = {m_tawss.max(), m_osi.max(), getLargestOnLesion(m_tawss),
          getLargestOnLesion(m_osi)};
      }

      /// @brief The largest indices of the last cycle. Those of the whole wall can be at
      ///        the inlet, where the imposed profile meets the discrete flow.
      struct Largest
      {
          Real tawss = 0.0;
          Real osi = 0.0;
          Real tawssLesion = 0.0;
          Real osiLesion = 0.0;
      };

      const Largest& getLargest() const
      {
        return m_largest;
      }

      const BoundaryNodes& getNodes() const
      {
        return m_nodes;
      }

      VectorField& getStress()
      {
        return m_stress;
      }

      ScalarField& getTAWSS()
      {
        return m_tawss;
      }

      ScalarField& getOSI()
      {
        return m_osi;
      }

    private:
      using VectorTrial = PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
      using VectorTest = PETSc::Variational::TestFunction<VectorSpace>;

      Real getLargestOnLesion(const ScalarField& index) const
      {
        ScalarField values(index.getFiniteElementSpace());
        values.project(RealFunction([&](const Point& p) -> Real {
          return m_lesion.contains(p) ? index.getValue(p) : 0.0;
        }));
        return values.max();
      }

      AttributeSet m_wall;
      BoundaryNodes m_nodes;
      BoundaryNodes m_lesion;
      Heart::OrthogonalProjection<VectorSpace> m_recovery;
      std::array<VectorField, 3> m_strain; ///< Rows of 2 eps(u).
      VectorTrial m_trial;
      VectorTest m_test;
      Problem<PETSc::Math::LinearSystem, VectorTrial, VectorTest> m_projection;
      Rodin::Solver::KSP m_solver;
      VectorField m_stress; ///< Shear stress of the last step.
      ScalarField m_magnitude; ///< Its modulus.
      VectorField m_net; ///< Integral of the stress over the open cycle.
      ScalarField m_total; ///< Integral of its modulus.
      ScalarField m_tawss;
      ScalarField m_osi;
      Real m_time = 0.0; ///< Length of the open cycle.
      Largest m_largest;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PlanarWallShear.h
 * @brief Wall shear stress of a plane or axisymmetric flow, and its indices over a
 *        cycle: TAWSS and OSI.
 */
#ifndef COPOS_FLOW_PLANARWALLSHEAR_H
#define COPOS_FLOW_PLANARWALLSHEAR_H

#include <algorithm>
#include <cmath>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/MassSolver.h"
#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Run/GhostedVector.h"

namespace Copos::Flow
{
  /**
   * @brief Wall shear stress, TAWSS and OSI at the nodes of the wall.
   *
   * The gradient of a velocity of degree one is constant in each cell. Its
   * symmetric part is first projected onto the nodes, and then the tangential part
   * of the traction is projected onto the wall. A node of the wall belongs to two
   * edges with different normals, and the projection averages them by their length.
   *
   * With m the shear stress vector and T the length of a cycle,
   * @f[
   *   \mathrm{TAWSS} = \frac{1}{T} \int |m| \, dt, \qquad
   *   \mathrm{OSI} = \frac12 \left(1 - \frac{|\int m \, dt|}{\int |m| \, dt}\right).
   * @f]
   * They are computed node by node from the same nodal values, so TAWSS is never
   * negative and OSI stays between 0 and 1/2. A projection of the quotients would
   * not keep these bounds. All the fields are zero outside the wall.
   */
  class PlanarWallShear
  {
    public:
      using Real = Rodin::Real;
      using Mesh = Rodin::Geometry::Mesh<Rodin::Context::MPI>;
      using Attributes = Rodin::FlatSet<Rodin::Geometry::Attribute>;
      using ScalarSpace = Rodin::Variational::H1<1, Real, Mesh>;
      using VectorSpace =
        Rodin::Variational::H1<1, Rodin::Math::SpatialVector<Real>, Mesh>;
      using ScalarField = Rodin::PETSc::Variational::GridFunction<ScalarSpace>;
      using VectorField = Rodin::PETSc::Variational::GridFunction<VectorSpace>;

      /**
       * @brief Prepares the projections.
       * @param[in] vectors Space of the velocity.
       * @param[in] scalars Space of the pressure.
       * @param[in] wall Attributes of the wall.
       * @param[in] prefix Prefix of the options of the program.
       */
      PlanarWallShear(const VectorSpace& vectors, const ScalarSpace& scalars,
        const Attributes& wall, const std::string& prefix)
        : m_wall(wall),
          m_recovery(vectors, prefix + "vproj_"),
          m_strain0(vectors),
          m_strain1(vectors),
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
        configureMassSolver(m_solver, prefix + "wss_");
      }

      /**
       * @brief Fixes the stress of a generalized Newtonian fluid.
       * @tparam Viscosity Type of the viscosity.
       * @param[in] viscosity Viscosity at the current velocity.
       */
      template <class Viscosity>
      void setStress(const Viscosity& viscosity)
      {
        using namespace Rodin::Variational;
        const auto normal = BoundaryNormal(m_stress.getFiniteElementSpace().getMesh());
        setTraction(VectorFunction(
          viscosity * Dot(m_strain0, normal), viscosity * Dot(m_strain1, normal)));
      }

      /**
       * @brief Fixes the stress of a fluid with a polymer.
       * @tparam Viscosity Type of the viscosity.
       * @param[in] viscosity Viscosity of the solvent at the current velocity.
       * @param[in] sigma Stress of the polymer, in the order (xx, xy, yy).
       */
      template <class Viscosity>
      void setStress(const Viscosity& viscosity, const VectorField& sigma)
      {
        using namespace Rodin::Variational;
        const auto normal = BoundaryNormal(m_stress.getFiniteElementSpace().getMesh());
        const auto nx = Component(normal, 0);
        const auto ny = Component(normal, 1);
        setTraction(VectorFunction(viscosity * Dot(m_strain0, normal) +
            Component(sigma, 0) * nx + Component(sigma, 1) * ny,
          viscosity * Dot(m_strain1, normal) + Component(sigma, 1) * nx +
            Component(sigma, 2) * ny));
      }

      /**
       * @brief Computes the shear stress of a step and adds it to the cycle.
       * @param[in] u Velocity at the end of the step.
       * @param[in] dt Length of the step.
       */
      void advance(const VectorField& u, Real dt)
      {
        using namespace Rodin::Variational;
        // Rows of grad u + (grad u)^T.
        const auto gradient = Jacobian(u);
        const auto shear = Component(gradient, 0, 1) + Component(gradient, 1, 0);
        const auto recover = [this](const auto& row, VectorField& strain) {
          strain.setData(m_recovery.project(row).get().getData());
        };
        recover(VectorFunction(2.0 * Component(gradient, 0, 0), shear), m_strain0);
        recover(VectorFunction(shear, 2.0 * Component(gradient, 1, 1)), m_strain1);

        // Outside the wall the projection leaves a small tail that changes its sign
        // from node to node. Only the nodes of the wall are taken.
        m_projection.assemble(AssemblyTarget::RHS);
        m_projection.solve(m_solver);
        m_stress.project(
          Rodin::Geometry::Region::Boundary, m_trial.getSolution(), m_wall);
        m_magnitude.project(Sqrt(Dot(m_stress, m_stress)));

        Run::axpy(dt, m_stress.getData(), m_net.getData());
        Run::axpy(dt, m_magnitude.getData(), m_total.getData());
        m_time += dt;
      }

      /// @brief Computes TAWSS and OSI of the steps since the last call.
      void closeCycle()
      {
        using Rodin::Geometry::Point;
        using Rodin::Geometry::Region;
        m_tawss.project(
          Region::Boundary,
          [this](const Point& p) -> Real { return m_total.getValue(p) / m_time; },
          m_wall);
        m_osi.project(
          Region::Boundary,
          [this](const Point& p) -> Real {
            const Real total = m_total.getValue(p);
            if (total <= 0.0)
              return 0.0;
            const auto net = m_net.getValue(p);
            const Real ratio = std::sqrt(Rodin::Math::dot(net, net)) / total;
            return std::clamp<Real>(0.5 * (1.0 - ratio), 0.0, 0.5);
          },
          m_wall);
        m_net = Real(0);
        m_total = Real(0);
        m_time = 0.0;
      }

      /// @return Shear stress vector of the last step.
      const VectorField& getStress() const
      {
        return m_stress;
      }

      /// @return Mean magnitude of the shear stress over the last closed cycle.
      const ScalarField& getTAWSS() const
      {
        return m_tawss;
      }

      /// @return Oscillatory index of the last closed cycle.
      const ScalarField& getOSI() const
      {
        return m_osi;
      }

    private:
      using VectorTrial =
        Rodin::PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
      using VectorTest = Rodin::PETSc::Variational::TestFunction<VectorSpace>;

      /**
       * @brief Defines the projection of the tangential part of a traction.
       * @tparam Traction Type of the traction.
       * @param[in] traction Traction on the wall, normal part included.
       */
      template <class Traction>
      void setTraction(const Traction& traction)
      {
        using namespace Rodin::Variational;
        const auto normal = BoundaryNormal(m_stress.getFiniteElementSpace().getMesh());
        // Twice the degree of the recovered strain. The traction declares no degree,
        // and the load would take one point per edge.
        auto load =
          BoundaryIntegral(Dot(traction - Dot(traction, normal) * normal, m_test));
        load.over(m_wall).setOrder(2);
        // Makes the matrix regular outside the wall. On the wall its weight is this
        // number times the size of a cell.
        constexpr Real Regularization = 1.0e-3;
        m_projection = BoundaryIntegral(Dot(m_trial, m_test)).over(m_wall) +
          Regularization * Integral(Dot(m_trial, m_test)) - load;
        m_projection.assemble();
      }

      Attributes m_wall;
      Rodin::Examples::Heart::OrthogonalProjection<VectorSpace> m_recovery;
      VectorField m_strain0; ///< First row of grad u + (grad u)^T.
      VectorField m_strain1; ///< Second row.
      VectorTrial m_trial;
      VectorTest m_test;
      Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem, VectorTrial,
        VectorTest>
        m_projection;
      Rodin::Solver::KSP m_solver;
      VectorField m_stress; ///< Shear stress of the last step.
      ScalarField m_magnitude; ///< Its modulus.
      VectorField m_net; ///< Integral of the stress over the open cycle.
      ScalarField m_total; ///< Integral of its modulus.
      ScalarField m_tawss;
      ScalarField m_osi;
      Real m_time = 0.0; ///< Length of the open cycle.
  };
}

#endif

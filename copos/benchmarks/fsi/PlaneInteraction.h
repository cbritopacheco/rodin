/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_FSI_PLANEINTERACTION_H
#define COPOS_BENCHMARKS_FSI_PLANEINTERACTION_H

/**
 * @file PlaneInteraction.h
 * @brief Plane flow coupled with an elastic wall, with the operators of the solvers.
 *
 * It is the step of the explicit coronary programs in two dimensions: the fluid of
 * @ref FixedMeshFlow on a mesh that follows the wall (MeshLift), a wall in plane strain
 * with the Newmark scheme, and the Robin conditions of ExplicitCoupling.
 */

#include <array>
#include <cmath>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Rodin/Solid.h>

#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Flow/MeshTransport.h"

#include "../PlaneMesh.h"
#include "../flow/ExactFlow.h"

namespace Copos::Benchmarks
{
  /// @brief Material of a wall of Saint Venant and Kirchhoff.
  struct WallMaterial
  {
    Real density; ///< Mass per unit of volume.
    Real shear;   ///< Shear modulus.
    Real poisson; ///< Poisson ratio.

    /// @brief Returns the law. In a plane mesh it is that of plane strain.
    Rodin::Solid::SaintVenantKirchhoff getLaw() const
    {
      return {2 * shear * poisson / (1 - 2 * poisson), shear};
    }
  };

  /// @brief Pairs of edges that coincide in two meshes, by the index in the first one.
  class EdgeTwins
  {
    public:
      /**
       * @brief Pairs the edges with a label. An edge without twin throws.
       * @param[in] from Mesh whose edges are the keys.
       * @param[in] to Mesh of the twins.
       * @param[in] label Label of the edges in both meshes.
       */
      EdgeTwins(const MeshType& from, const MeshType& to, Attribute label)
        : m_to(to)
      {
        constexpr Real Tolerance = 1e-8;
        const auto isNear = [](const auto& x, const auto& y) {
          return std::hypot(x[0] - y[0], x[1] - y[1]) < Tolerance;
        };
        const auto getStart = [](const MeshType& mesh, const Polytope& edge) {
          const auto x = mesh.getVertexCoordinates(edge.getVertices()[0]);
          return PlaneMesh::Position{x(0), x(1)};
        };
        for (auto a = from.getBoundary(); a; ++a)
        {
          if (a->getAttribute() != label)
            continue;
          for (auto b = to.getBoundary(); b; ++b)
          {
            if (b->getAttribute() == label &&
              isNear(PlaneMesh::getMiddle(from, *a), PlaneMesh::getMiddle(to, *b)))
            {
              const bool isReversed = !isNear(getStart(from, *a), getStart(to, *b));
              m_twins[a->getIndex()] = {b->getIndex(), isReversed};
            }
          }
          if (!m_twins.contains(a->getIndex()))
            throw std::runtime_error("An edge of the interface has no twin.");
        }
      }

      /// @brief Returns the same particle of the interface on the other mesh.
      Point operator()(const Point& x) const
      {
        const auto& [edge, isReversed] = m_twins.at(x.getPolytope().getIndex());
        const Real s = x.getReferenceCoordinates()(0);
        return Point(
          *m_to.get().getFace(edge), Math::SpatialPoint{{isReversed ? 1 - s : s}});
      }

    private:
      std::reference_wrapper<const MeshType> m_to;
      std::unordered_map<Index, std::pair<Index, bool>> m_twins;
  };

  /// @brief Labels of the edges of the two meshes.
  struct InteractionLabels
  {
    Attribute interface;        ///< Interface, in both meshes.
    Attribute clamp;            ///< Fixed side of the wall.
    FlatSet<Attribute> walls;   ///< Edges of the fluid with a given velocity.
    FlatSet<Attribute> open;    ///< Edges of the fluid with a given stress.
  };

  /// @brief A plane flow and the wall that it moves.
  class PlaneInteraction : public FixedMeshFlow<2>
  {
    public:
      /// @brief Degree of the wall. A thin wall of degree one is too stiff.
      static constexpr size_t WallDegree = 2;

      /// @brief Space of the displacement of the wall.
      using WallFES = H1<WallDegree, Vector, MeshType>;

      /// @brief Displacement of the wall.
      using Displacement = PETSc::Variational::GridFunction<WallFES>;

      /// @brief The vector zero, a function of the plane.
      static auto getZero()
      {
        return VectorFunction(
          size_t(2), [](const Point&) { return Vector(Vector::Zero(2)); });
      }

      /**
       * @brief Prepares a wall at rest in the flow of @ref FixedMeshFlow.
       * @param[in] flow Data of the flow. It must outlive this object.
       * @param[in] fluid Mesh of the fluid.
       * @param[in] solid Mesh of the wall, with the same edges on the interface.
       * @param[in] step Time step.
       * @param[in] material Material of the wall.
       * @param[in] labels Labels of the edges.
       * @param[in] coupling Data of the coupling. The coefficient is given.
       * @param[in] newmark Parameters of the time scheme of the wall.
       */
      PlaneInteraction(const ExactFlow<2>& flow, MeshType&& fluid, MeshType&& solid,
        Real step, const WallMaterial& material, const InteractionLabels& labels,
        const Coupling::Parameters& coupling, const Coronary::NewmarkParameters& newmark)
        : FixedMeshFlow<2>(flow, std::move(fluid), step),
          m_wallMesh(std::move(solid)),
          m_material(material),
          m_labels(labels),
          m_coupling(coupling, 1),
          m_parameters(newmark),
          m_toWall(mesh, m_wallMesh, labels.interface),
          m_toFluid(m_wallMesh, mesh, labels.interface),
          m_newmark(m_wall, step, newmark)
      {
        m_wall = m_wallOld = m_wallIterate = getZero();
        m_traction = getZero();
        for (auto edge = mesh.getFace(); edge; ++edge)
          m_lengths.push_back(edge->getMeasure());
      }

      /**
       * @brief Advances the fluid and the wall one step.
       *
       * The step of @ref FixedMeshFlow stays at hand: it moves the fluid with the wall
       * at rest, and starts a coupled flow from a steady one.
       *
       * @return Number of iterations and last change of the wall.
       */
      Coupling::ExplicitCoupling::Report interact()
      {
        const Real alpha = m_coupling.getCoefficient();
        const Real next = time + dt;
        const auto& w = m_lift.getVelocity();
        PETSc::Variational::TrialFunction du(vh);
        PETSc::Variational::TrialFunction dp(ph);
        PETSc::Variational::TestFunction v(vh);
        PETSc::Variational::TestFunction q(ph);
        du.getSolution() = u;

        const auto normal = BoundaryNormal(mesh);
        const auto transport = u - Flow::meshTransport(w, dt);
        // The last term cancels the flux of the convection through the interface.
        auto reaction = BoundaryIntegral(
          (alpha - 0.5 * exact.density * Dot(transport, normal)) * Dot(du, v));
        auto datum = BoundaryIntegral(alpha * w - m_traction, v);
        reaction.over(m_labels.interface).setOrder(3);
        datum.over(m_labels.interface).setOrder(2);
        auto stress =
          BoundaryIntegral(VectorFunction(size_t(2),
                             [&](const Point& x) {
                               return exact.getTraction(x, next, normal.getValue(x));
                             }),
            v);
        stress.over(m_labels.open).setOrder(DataOrder);
        const Heart::OseenStep terms(u, w, subscales);
        Problem flow(du, dp, v, q);
        flow = Heart::FlowBilinearIntegrator(terms, du, v) -
          Heart::FlowLinearIntegrator(terms, v) - Integral(dp, Div(v)) +
          Integral(Div(du), q) + reaction - datum - stress +
          DirichletBC(du, getVelocity(next)).on(m_labels.walls);
        Heart::addPressureStabilization(flow, subscales, dp, q);

        m_newmark.predict(m_wallOld);
        m_wallIterate = m_newmark.getDisplacementPredictor();
        const auto report = m_coupling.advance(
          [&] { return solveWall(du.getSolution()); }, [&] { m_lift.move(dt); },
          [&] {
            if (!updatesTraction)
              return;
            Velocity traction(vh);
            traction.project(Region::Faces, m_traction + alpha * (du.getSolution() - w),
              m_labels.interface);
            m_traction = traction;
          },
          [&] {
            subscales.setTransport(u, w);
            flow.assemble();
            Run::solve(flow, "");
          });

        subscales.advance(u, du.getSolution(), dp.getSolution(), w);
        u.setData(du.getSolution().getData());
        p.setData(dp.getSolution().getData());
        m_wallOld = m_wall;
        m_lift.commit();
        time = next;
        return report;
      }

      /// @brief Returns the displacement of the wall.
      const Displacement& getDisplacement() const
      {
        return m_wall;
      }

      bool updatesTraction = true; ///< False in a control.

      /// @brief Force on the wall per unit of mass (m/s^2). It may change between steps.
      std::array<Real, 2> push{0, 0};

    private:
      /// @brief Newton for the wall, with the last velocity and traction of the fluid.
      Real solveWall(const Velocity& fluid)
      {
        constexpr Real Tolerance = 1e-9;
        constexpr size_t MaximumIterations = 20;
        const Real alpha = m_coupling.getCoefficient();
        PETSc::Variational::TrialFunction d(m_wallSpace);
        PETSc::Variational::TestFunction v(m_wallSpace);
        // The traction acts on the edges of the fluid, that have moved.
        const RealFunction stretch([&](const Point& x) {
          const Point twin = m_toFluid(x);
          const Polytope& edge = twin.getPolytope();
          return edge.getMeasure() / m_lengths[edge.getIndex()];
        });
        const VectorFunction force(size_t(2), [&](const Point& x) {
          const Point twin = m_toFluid(x);
          const Vector velocity = (m_wall.getValue(x) - m_wallOld.getValue(x)) / dt;
          return Vector(
            alpha * (velocity - fluid.getValue(twin)) - m_traction.getValue(twin));
        });
        auto robin = BoundaryIntegral(stretch * Dot(d, v));
        auto load = BoundaryIntegral(stretch * force, v);
        robin.over(m_labels.interface).setOrder(2 * WallDegree);
        load.over(m_labels.interface).setOrder(2 * WallDegree);
        const auto law = m_material.getLaw();
        Problem wall(d, v);
        wall = m_material.density / (m_parameters.beta * dt * dt) * Integral(d, v) +
          Rodin::Solid::InternalVirtualWorkTangent(law, d, v, m_wall) +
          alpha / dt * robin +
          m_material.density *
            Integral(m_newmark.getAcceleration() - VectorFunction(push[0], push[1]), v) +
          Rodin::Solid::InternalVirtualWorkResidual(law, v, m_wall) + load +
          DirichletBC(d, getZero()).on(m_labels.clamp);

        for (size_t i = 0; i < MaximumIterations; ++i)
        {
          m_newmark.update(m_wall);
          wall.assemble();
          Run::solve(wall, "");
          m_wall += d.getSolution();
          if (d.getSolution().norm() <= Tolerance * m_wall.norm())
          {
            m_newmark.update(m_wall);
            m_wallIterate -= m_wall;
            const Real change = m_wallIterate.norm() / m_wall.norm();
            m_wallIterate = m_wall;
            return change;
          }
        }
        throw std::runtime_error("Newton of the wall did not converge.");
      }

      MeshType m_wallMesh;
      WallMaterial m_material;
      InteractionLabels m_labels;
      Coupling::ExplicitCoupling m_coupling;
      Coronary::NewmarkParameters m_parameters;
      EdgeTwins m_toWall, m_toFluid;
      WallFES m_wallSpace{std::integral_constant<size_t, WallDegree>{}, m_wallMesh, 2};
      Displacement m_wall{m_wallSpace}; ///< At the end of the step.
      Displacement m_wallOld{m_wallSpace}; ///< At the start of the step.
      Displacement m_wallIterate{m_wallSpace}; ///< In the last iteration.
      Coronary::Newmark<Displacement> m_newmark;
      Velocity m_traction{vh}; ///< Of the fluid on the wall, on the interface.
      std::vector<Real> m_lengths; ///< Of the edges of the fluid at rest.
      Coronary::MeshLift<MeshType, VelocityFES> m_lift{mesh, vh,
        VectorFunction(size_t(2),
          [this](const Point& x) { return Vector(m_wall.getValue(m_toWall(x))); }),
        m_labels.interface, getFixed(), Stiffening};

      /// @brief Exponent of the stiffening of the small cells of the mesh.
      static constexpr Real Stiffening = 2;

      /// @brief Labels of the edges of the fluid that do not move.
      FlatSet<Attribute> getFixed() const
      {
        FlatSet<Attribute> fixed = m_labels.walls;
        fixed.insert(m_labels.open.begin(), m_labels.open.end());
        return fixed;
      }
  };
}

#endif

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
 * @ref FixedMeshFlow on a mesh that follows the wall (MeshLift) and a wall in plane strain,
 * with the Robin conditions of ExplicitCoupling. The fluid, the mesh and the velocity of
 * the wall have the same backward differences (FlowHistory.h, BackwardWall.h), of order one
 * to three. The inertia of the wall may follow the Newmark scheme instead.
 *
 * Each step starts from the velocity and the traction extrapolated to the new time, and the
 * two sides are repeated until the wall stops changing, accelerated by
 * AcceleratedInterface.h. The solution is then that of the coupled system: the velocities
 * of both sides are equal and the traction is the reaction of the fluid at the new time.
 *
 * **The two velocities.** The wall is P2, and a fluid of degree one, or a mesh, only follows
 * its vertices. A difference @f$ e @f$ inside each edge, of size @f$ h^2 @f$, stays for any
 * number of iterations, and a plain Robin condition leaves the load @f$ \alpha e @f$ on a
 * wall that moves. To avoid it, the fluid receives the velocity of the wall in its own
 * space, and the wall receives in its space that of the fluid plus its own last
 * @f$ e @f$. The solution does not depend then on the coefficient @f$ \alpha @f$. In
 * P2/P1 @f$ e @f$ is zero.
 */

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Rodin/Solid.h>

#include "Copos/Coronary/BackwardWall.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coupling/AcceleratedInterface.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Flow/FlowIterations.h"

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

  /// @brief Choices of the step of @ref PlaneInteraction.
  struct InteractionOptions
  {
    /// Scheme of the inertia of the wall. Without it, it is that of the fluid.
    std::optional<Coronary::NewmarkParameters> newmark;
    bool accelerates = true; ///< False for plain iterations, as Scheme::Theta needs.
    bool updatesTraction = true; ///< False in a control.
    bool cancelsSlip = true; ///< False in a control, which leaves @f$ \alpha e @f$.
  };

  /**
   * @brief A plane flow and the wall that it moves.
   * @tparam Degree Degree of the velocity of the fluid.
   */
  template <size_t Degree = 1>
  class PlaneInteraction : public FixedMeshFlow<2, Degree>
  {
    public:
      /// @brief Parent class type.
      using Parent = FixedMeshFlow<2, Degree>;
      using typename Parent::MeshVelocityFES;
      using typename Parent::Vector;
      using typename Parent::Velocity;
      using Parent::dt;
      using Parent::exact;
      using Parent::history;
      using Parent::mesh;
      using Parent::p;
      using Parent::ph;
      using Parent::subscales;
      using Parent::time;
      using Parent::u;
      using Parent::vh;
      using Parent::wh;

      /// @brief Degree of the wall. A thin wall of degree one is too stiff.
      static constexpr size_t WallDegree = 2;

      /// @brief Space of the displacement of the wall.
      using WallFES = H1<WallDegree, Vector, MeshType>;

      /// @brief Displacement of the wall.
      using Displacement = PETSc::Variational::GridFunction<WallFES>;

      /**
       * @brief Prepares a wall at rest in the flow of @ref FixedMeshFlow.
       * @param[in] flow Data of the flow. It must outlive this object.
       * @param[in] fluid Mesh of the fluid.
       * @param[in] solid Mesh of the wall, with the same edges on the interface.
       * @param[in] step Time step.
       * @param[in] scheme Scheme of the fluid, with the order in time of both sides.
       * @param[in] material Material of the wall.
       * @param[in] labels Labels of the edges.
       * @param[in] coupling Data of the coupling. The coefficient is given.
       * @param[in] options Other choices. Newmark needs a scheme of order one.
       */
      PlaneInteraction(const ExactFlow<2>& flow, MeshType&& fluid, MeshType&& solid,
        Real step, const Scheme& scheme, const WallMaterial& material,
        const InteractionLabels& labels, const Coupling::Parameters& coupling,
        const InteractionOptions& options = {})
        : Parent(flow, std::move(fluid), step, scheme),
          m_wallMesh(std::move(solid)),
          m_material(material),
          m_labels(labels),
          m_coupling(coupling, 1),
          m_options(options),
          m_toWall(mesh, m_wallMesh, labels.interface),
          m_toFluid(m_wallMesh, mesh, labels.interface)
      {
        if (options.newmark)
        {
          if (scheme.order != 1)
            throw std::invalid_argument("Newmark needs a fluid of order one in time.");
          m_newmark.emplace(m_wall, step, *options.newmark);
        }
        if (options.accelerates && m_coupling.updatesBeforeFluid())
          throw std::invalid_argument("Scheme::Theta needs plain iterations.");
        if (scheme.iterations.isNewton ||
          scheme.form != Flow::ConvectionForm::SkewSymmetric)
          throw std::invalid_argument("The coupling needs Picard and the skew form.");
        m_tractions.assign(scheme.order, m_traction);
        for (auto edge = mesh.getFace(); edge; ++edge)
          m_lengths.push_back(edge->getMeasure());
        startFlow();
      }

      /**
       * @brief Takes the present velocity of the fluid as that of the last steps.
       *
       * The step of @ref FixedMeshFlow stays at hand: it moves the fluid with the wall at
       * rest. Call this function after it, to start a coupled flow from a steady one.
       */
      void startFlow()
      {
        history.emplace(this->scheme.order, u, m_lift.getVelocity());
      }

      /**
       * @brief Sets the velocity of the wall at the start.
       * @param[in] velocity Function of the points of the wall.
       */
      template <class Function>
      void startWall(const Function& velocity)
      {
        Displacement field(m_wallSpace);
        field = velocity;
        m_wallHistory.start(field);
        projectWallVelocity();
      }

      /// @brief Advances the fluid and the wall a number of steps.
      void interact(size_t steps = 1)
      {
        interact(steps, [](const auto&) {});
      }

      /**
       * @brief Advances the fluid and the wall.
       * @param[in] steps Number of steps.
       * @param[in] observe Receives, after each step and before the next one, the
       *            iterations of the step and the last change of the wall.
       */
      template <class Observer>
      void interact(size_t steps, const Observer& observe)
      {
        const Real alpha = m_coupling.getCoefficient();
        const auto& w = history->getMeshVelocity();
        const auto& extrapolated = history->getExtrapolated();
        PETSc::Variational::TrialFunction du(vh);
        PETSc::Variational::TrialFunction dp(ph);
        PETSc::Variational::TestFunction v(vh);
        PETSc::Variational::TestFunction q(ph);

        const auto normal = BoundaryNormal(mesh);
        const auto transport = extrapolated - Flow::MultistepTransport(*history);
        // The last term cancels the flux of the convection through the interface.
        auto reaction = BoundaryIntegral(
          (alpha - 0.5 * exact.density * Dot(transport, normal)) * Dot(du, v));
        auto datum = BoundaryIntegral(alpha * m_wallVelocity - m_traction, v);
        reaction.over(m_labels.interface).setOrder(3 * Degree);
        datum.over(m_labels.interface).setOrder(2 * Degree);
        const Real& start = time;
        const auto getInflow = [&](const Point& x) {
          return exact.velocity(x, start + dt);
        };
        auto stress = BoundaryIntegral(VectorFunction(size_t(2),
                                         [&](const Point& x) {
                                           return exact.getTraction(
                                             x, start + dt, normal.getValue(x));
                                         }),
          v);
        stress.over(m_labels.open).setOrder(DataOrder);
        const Heart::OseenStep terms(Flow::MultistepGalerkinStep(*history, exact.density,
                                       subscales.getParameters().viscosity),
          subscales);
        Problem flow(du, dp, v, q);
        flow = Heart::FlowBilinearIntegrator(terms, du, v) -
          Heart::FlowLinearIntegrator(terms, v) - Integral(dp, Div(v)) +
          Integral(Div(du), q) + reaction - datum - stress +
          DirichletBC(du, VectorFunction(size_t(2), getInflow)).on(m_labels.walls);
        if constexpr (Degree == 1)
          Heart::addPressureStabilization(flow, subscales, dp, q);
        Solver::KSP solver(flow);
        if constexpr (Degree > 1)
          solver.setPrefix(TaylorHoodPrefix);

        const auto& iterations = this->scheme.iterations;
        for (size_t i = 0; i < steps; ++i)
        {
          history->beginStep(dt);
          if (this->scheme.projections)
            subscales.beginStep(history->getScheme(), *this->scheme.projections);
          bool isFirst = true;
          m_wallHistory.beginStep(dt);
          if (m_newmark)
            m_newmark->predict(m_wallHistory.getOldDisplacement());
          m_wall = m_wallHistory.getDisplacementPredictor();
          m_wallIterate = m_wall;
          du.getSolution() = extrapolated;
          const auto weights = history->getScheme().getExtrapolation();
          m_traction *= weights[0];
          for (size_t k = 1; k < weights.size(); ++k)
            m_traction.axpy(weights[k], m_tractions[k]);
          m_received = getReceived(extrapolated);
          m_interface.beginStep(m_traction, m_received);

          const auto report = m_coupling.advance([&] { return solveWall(); },
            [&] {
              m_lift.move(dt);
              history->setMotion();
              projectWallVelocity();
            },
            [&] { updateTraction(du.getSolution()); },
            [&] {
              // The coupling repeats this solve, so the convection converges with it.
              if (iterations.maximum > 1 && !isFirst)
              {
                Flow::takeIterate(
                  iterations, *history, subscales, du.getSolution(), dp.getSolution());
              }
              isFirst = false;
              subscales.setTransport(extrapolated, w);
              flow.assemble();
              Run::solve(solver);
            });

          this->rate = history->getRate(du.getSolution());
          subscales.advance(extrapolated, du.getSolution(), dp.getSolution(), w);
          u.setData(du.getSolution().getData());
          p.setData(dp.getSolution().getData());
          time += dt;
          observe(report);
          history->advance(u);
          m_wallHistory.advance(m_wall);
          for (size_t k = m_tractions.size() - 1; k > 0; --k)
            m_tractions[k] = m_tractions[k - 1];
          m_tractions[0] = m_traction;
          m_lift.commit();
        }
      }

      /// @brief Returns the displacement of the wall.
      const Displacement& getDisplacement() const
      {
        return m_wall;
      }

      /// @brief Returns the time scheme of the wall.
      const Coronary::BackwardWall<Displacement>& getWallHistory() const
      {
        return m_wallHistory;
      }

      /// @brief Force on the wall per unit of mass (m/s^2). It may change between steps.
      std::array<Real, 2> push{0, 0};

    private:
      /// @brief Puts the velocity of the wall in the space of the fluid.
      void projectWallVelocity()
      {
        m_wallVelocity.project(Region::Faces,
          VectorFunction(size_t(2),
            [this](const Point& x) {
              return Vector(m_wallHistory.getVelocity().getValue(m_toWall(x)));
            }),
          m_labels.interface);
      }

      /// @brief Puts a velocity of the fluid in the space of the wall, plus the part of
      ///        the velocity of the wall that the fluid does not follow.
      Displacement getReceived(const Velocity& velocity) const
      {
        Displacement received(m_wallSpace);
        received.project(Region::Faces,
          VectorFunction(size_t(2),
            [&](const Point& x) {
              const Point twin = m_toFluid(x);
              Vector value = velocity.getValue(twin);
              if (m_options.cancelsSlip)
                value +=
                  m_wallHistory.getVelocity().getValue(x) - m_wallVelocity.getValue(twin);
              return value;
            }),
          m_labels.interface);
        return received;
      }

      /// @brief Computes the traction and the velocity that the wall receives next.
      void updateTraction(const Velocity& velocity)
      {
        const Real alpha = m_options.updatesTraction ? m_coupling.getCoefficient() : 0;
        Velocity traction(vh);
        traction.project(Region::Faces, m_traction + alpha * (velocity - m_wallVelocity),
          m_labels.interface);
        const Displacement received = getReceived(velocity);
        if (m_options.accelerates)
          m_interface.advance(traction, received, m_traction, m_received);
        else
        {
          m_traction = traction;
          m_received = received;
        }
      }

      /// @brief Newton for the wall, with the last velocity and traction of the fluid.
      Real solveWall()
      {
        constexpr Real Tolerance = 1e-9;
        constexpr size_t MaximumIterations = 20;
        const Real alpha = m_coupling.getCoefficient();
        const Real massStep = m_wallHistory.getMassStep();
        const Real squaredStep =
          m_newmark ? m_options.newmark->beta * dt * dt : massStep * massStep;
        const auto& acceleration =
          m_newmark ? m_newmark->getAcceleration() : m_wallHistory.getAcceleration();
        const auto update = [this] {
          m_wallHistory.update(m_wall);
          if (m_newmark)
            m_newmark->update(m_wall);
        };
        PETSc::Variational::TrialFunction d(m_wallSpace);
        PETSc::Variational::TestFunction v(m_wallSpace);
        // The traction acts on the edges of the fluid, that have moved.
        const RealFunction stretch([&](const Point& x) {
          const Point twin = m_toFluid(x);
          const Polytope& edge = twin.getPolytope();
          return edge.getMeasure() / m_lengths[edge.getIndex()];
        });
        const VectorFunction force(size_t(2), [&](const Point& x) {
          return Vector(
            alpha * (m_wallHistory.getVelocity().getValue(x) - m_received.getValue(x)) -
            m_traction.getValue(m_toFluid(x)));
        });
        auto robin = BoundaryIntegral(stretch * Dot(d, v));
        auto load = BoundaryIntegral(stretch * force, v);
        robin.over(m_labels.interface).setOrder(2 * WallDegree);
        load.over(m_labels.interface).setOrder(2 * WallDegree);
        const auto law = m_material.getLaw();
        Problem wall(d, v);
        wall = m_material.density / squaredStep * Integral(d, v) +
          Rodin::Solid::InternalVirtualWorkTangent(law, d, v, m_wall) +
          alpha / massStep * robin + m_material.density * Integral(acceleration, v) -
          m_material.density * Integral(VectorFunction(push[0], push[1]), v) +
          Rodin::Solid::InternalVirtualWorkResidual(law, v, m_wall) + load +
          DirichletBC(d, getZero()).on(m_labels.clamp);

        for (size_t i = 0; i < MaximumIterations; ++i)
        {
          update();
          wall.assemble();
          Run::solve(wall, "");
          m_wall += d.getSolution();
          if (d.getSolution().norm() <= Tolerance * m_wall.norm())
          {
            update();
            m_wallIterate -= m_wall;
            const Real size = m_wall.norm();
            const Real change = size > 0 ? m_wallIterate.norm() / size : 0;
            m_wallIterate = m_wall;
            return change;
          }
        }
        throw std::runtime_error("Newton of the wall did not converge.");
      }

      /// @brief The vector zero, a function of the plane.
      static auto getZero()
      {
        return VectorFunction(
          size_t(2), [](const Point&) { return Vector(Vector::Zero(2)); });
      }

      /// @brief Field that is zero.
      template <class Field, class Space>
      static Field makeZero(const Space& space)
      {
        Field field(space);
        field = getZero();
        return field;
      }

      /// @brief Labels of the edges of the fluid that do not move.
      FlatSet<Attribute> getFixed() const
      {
        FlatSet<Attribute> fixed = m_labels.walls;
        fixed.insert(m_labels.open.begin(), m_labels.open.end());
        return fixed;
      }

      /// @brief Exponent of the stiffening of the small cells of the mesh.
      static constexpr Real Stiffening = 2;

      MeshType m_wallMesh;
      WallMaterial m_material;
      InteractionLabels m_labels;
      Coupling::ExplicitCoupling m_coupling;
      InteractionOptions m_options;
      EdgeTwins m_toWall, m_toFluid;
      WallFES m_wallSpace{std::integral_constant<size_t, WallDegree>{}, m_wallMesh, 2};
      Displacement m_wall = makeZero<Displacement>(m_wallSpace); ///< Of the new time.
      Displacement m_wallIterate{m_wall}; ///< In the last iteration.
      Displacement m_received{m_wall}; ///< Velocity of the fluid that the wall receives.
      Coronary::BackwardWall<Displacement> m_wallHistory{this->scheme.order, m_wall};
      std::optional<Coronary::Newmark<Displacement>> m_newmark;
      Velocity m_traction = makeZero<Velocity>(vh); ///< Of the fluid on the interface.
      Velocity m_wallVelocity{m_traction}; ///< The last one, in the space of the fluid.
      Coupling::AcceleratedInterface<Velocity, Displacement> m_interface{
        m_traction, m_received, m_labels.interface, m_coupling.getCoefficient()};
      std::vector<Velocity> m_tractions; ///< Of the last steps, the newest first.
      std::vector<Real> m_lengths; ///< Of the edges of the fluid at rest.
      Coronary::MeshLift<MeshType, MeshVelocityFES> m_lift{mesh, wh,
        VectorFunction(size_t(2),
          [this](const Point& x) { return Vector(m_wall.getValue(m_toWall(x))); }),
        m_labels.interface, getFixed(), Stiffening};
  };
}

#endif

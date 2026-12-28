/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_FSI_MULTISTEPINTERACTION_H
#define COPOS_BENCHMARKS_FSI_MULTISTEPINTERACTION_H

/**
 * @file MultistepInteraction.h
 * @brief Plane flow and elastic wall of any order, solved together in each step.
 *
 * It is the problem of PlaneInteraction.h with the same backward differences in the fluid
 * (FlowHistory.h), in the mesh and in the wall (BackwardWall.h). The Robin conditions of
 * ExplicitCoupling start from the velocity and the traction extrapolated to the new time
 * and are repeated until the wall stops changing, with the traction and the velocity of the
 * fluid accelerated by AcceleratedInterface.h. The solution of a step is then that of
 * the coupled system: the velocities of both sides are equal and the traction is the
 * reaction of the fluid at the new time, all of the order of the scheme.
 *
 * The mesh of the fluid follows the vertices of the wall, which is P2, so its velocity is
 * not that of the wall inside an edge. The fluid receives the velocity of the wall in its
 * own space. In P2 it is the same trace, and the solution does not depend on the Robin
 * coefficient alpha. With the velocity of the mesh, or in P1, the difference @f$ e @f$
 * inside each edge stays, and the wall feels a load @f$ \alpha e @f$, of size
 * @f$ \alpha h^2 @f$.
 */

#include <stdexcept>
#include <utility>
#include <vector>

#include "Copos/Coronary/BackwardWall.h"
#include "Copos/Coupling/AcceleratedInterface.h"

#include "PlaneInteraction.h"

namespace Copos::Benchmarks
{
  /// @brief A plane flow and the wall that it moves, with backward differences.
  template <size_t Degree>
  class MultistepInteraction : public FixedMeshFlow<2, Degree>
  {
    public:
      /// @brief Parent class type.
      using Parent = FixedMeshFlow<2, Degree>;
      using typename Parent::MeshVelocity;
      using typename Parent::MeshVelocityFES;
      using typename Parent::Pressure;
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
      using WallFES = H1<WallDegree, Math::SpatialVector<Real>, MeshType>;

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
       */
      MultistepInteraction(const ExactFlow<2>& flow, MeshType&& fluid, MeshType&& solid,
        Real step, const Scheme& scheme, const WallMaterial& material,
        const InteractionLabels& labels, const Coupling::Parameters& coupling)
        : Parent(flow, std::move(fluid), step, scheme),
          m_wallMesh(std::move(solid)),
          m_material(material),
          m_labels(labels),
          m_coupling(coupling, 1),
          m_toWall(mesh, m_wallMesh, labels.interface),
          m_toFluid(m_wallMesh, mesh, labels.interface)
      {
        if (scheme.iterations.isNewton ||
          scheme.form != Flow::ConvectionForm::SkewSymmetric)
          throw std::invalid_argument("The coupling needs Picard and the skew form.");
        history.emplace(scheme.order, u, m_lift.getVelocity());
        m_tractions.assign(scheme.order, m_traction);
        for (auto edge = mesh.getFace(); edge; ++edge)
          m_lengths.push_back(edge->getMeasure());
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

        const VectorFunction wallVelocity(size_t(2), [this](const Point& x) {
          return Vector(m_wallHistory.getVelocity().getValue(m_toWall(x)));
        });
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
          m_wall = m_wallHistory.getDisplacementPredictor();
          m_wallIterate = m_wall;
          du.getSolution() = extrapolated;
          const auto weights = history->getScheme().getExtrapolation();
          m_traction *= weights[0];
          for (size_t k = 1; k < weights.size(); ++k)
            m_traction.axpy(weights[k], m_tractions[k]);
          m_fluid = extrapolated;
          m_interface.beginStep(m_traction, m_fluid);

          const auto report = m_coupling.advance([&] { return solveWall(); },
            [&] {
              m_lift.move(dt);
              history->setMotion();
              m_wallVelocity.project(Region::Faces, wallVelocity, m_labels.interface);
            },
            [&] {
              Velocity traction(vh);
              traction.project(Region::Faces,
                m_traction + alpha * (du.getSolution() - m_wallVelocity),
                m_labels.interface);
              m_interface.advance(traction, du.getSolution(), m_traction, m_fluid);
            },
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

    private:
      using Vector = Math::SpatialVector<Real>;

      /// @brief Newton for the wall, with the last velocity and traction of the fluid.
      Real solveWall()
      {
        constexpr Real Tolerance = 1e-9;
        constexpr size_t MaximumIterations = 20;
        const Real alpha = m_coupling.getCoefficient();
        const Real massStep = m_wallHistory.getMassStep();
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
          return Vector(
            alpha * (m_wallHistory.getVelocity().getValue(x) - m_fluid.getValue(twin)) -
            m_traction.getValue(twin));
        });
        auto robin = BoundaryIntegral(stretch * Dot(d, v));
        auto load = BoundaryIntegral(stretch * force, v);
        robin.over(m_labels.interface).setOrder(2 * WallDegree);
        load.over(m_labels.interface).setOrder(2 * WallDegree);
        const auto law = m_material.getLaw();
        Problem wall(d, v);
        wall = m_material.density / (massStep * massStep) * Integral(d, v) +
          Rodin::Solid::InternalVirtualWorkTangent(law, d, v, m_wall) +
          alpha / massStep * robin +
          m_material.density * Integral(m_wallHistory.getAcceleration(), v) +
          Rodin::Solid::InternalVirtualWorkResidual(law, v, m_wall) + load +
          DirichletBC(d, PlaneInteraction::getZero()).on(m_labels.clamp);

        for (size_t i = 0; i < MaximumIterations; ++i)
        {
          m_wallHistory.update(m_wall);
          wall.assemble();
          Run::solve(wall, "");
          m_wall += d.getSolution();
          if (d.getSolution().norm() <= Tolerance * m_wall.norm())
          {
            m_wallHistory.update(m_wall);
            m_wallIterate -= m_wall;
            const Real size = m_wall.norm();
            const Real change = size > 0 ? m_wallIterate.norm() / size : 0;
            m_wallIterate = m_wall;
            return change;
          }
        }
        throw std::runtime_error("Newton of the wall did not converge.");
      }

      /// @brief Field that is zero.
      template <class Field, class Space>
      static Field makeZero(const Space& space)
      {
        Field field(space);
        field = PlaneInteraction::getZero();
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
      EdgeTwins m_toWall, m_toFluid;
      WallFES m_wallSpace{std::integral_constant<size_t, WallDegree>{}, m_wallMesh, 2};
      Displacement m_wall = makeZero<Displacement>(m_wallSpace); ///< Of the new time.
      Displacement m_wallIterate{m_wall}; ///< In the last iteration.
      Coronary::BackwardWall<Displacement> m_wallHistory{this->scheme.order, m_wall};
      Velocity m_traction = makeZero<Velocity>(vh); ///< Of the fluid on the interface.
      Velocity m_wallVelocity{m_traction}; ///< Of the wall, in the space of the fluid.
      Velocity m_fluid{m_traction}; ///< Velocity of the fluid that the wall receives.
      Coupling::AcceleratedInterface<Velocity> m_interface{
        m_traction, m_labels.interface, m_coupling.getCoefficient()};
      std::vector<Velocity> m_tractions; ///< Of the last steps, the newest first.
      std::vector<Real> m_lengths; ///< Of the edges of the fluid at rest.
      Coronary::MeshLift<MeshType, MeshVelocityFES> m_lift{mesh, wh,
        VectorFunction(size_t(2),
          [this](const Point& x) { return Vector(m_wall.getValue(m_toWall(x))); }),
        m_labels.interface, getFixed(), Stiffening};
  };
}

#endif

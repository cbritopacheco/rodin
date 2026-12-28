/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_FLOW_EXACTFLOW_H
#define COPOS_BENCHMARKS_FLOW_EXACTFLOW_H

/**
 * @file ExactFlow.h
 * @brief Stabilized Oseen step of the solvers driven by a flow in closed form.
 */

#include <cmath>
#include <functional>
#include <optional>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/FlowHistory.h"
#include "Copos/Flow/FlowIterations.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

#include "../Box.h"

namespace Copos::Benchmarks
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  namespace Heart = Rodin::Examples::Heart;

  /// @brief Degree used for the data and the errors.
  constexpr size_t DataOrder = 5;

  /// @brief Prefix of the solver of a pair without a block of the pressure. Its matrix
  /// needs pivots.
  constexpr const char* TaylorHoodPrefix = "taylor_hood_";

  /// @brief Dynamic viscosity as a function of the squared shear rate.
  using ViscosityLaw = std::function<Real(Real)>;

  /// @brief The scheme by default; each control breaks one of its terms.
  struct Scheme
  {
    Real inertia = 1;                ///< Factor of rho (u - u^n) / dt.
    bool pressureProjection = true;  ///< Subtracts Pi(sqrt(tau) grad p).
    ViscosityLaw viscosity;          ///< Law used instead of the exact one.
    size_t order = 1;                ///< Order in time. Above one, FlowHistory.
    Real convection = 1;             ///< Factor of the convective subscale.
    Real divergence = 1;             ///< Factor of the subscale of the pressure.

    /// @brief Projections of the subscales with FlowHistory. Without a value the
    /// subscales are those of backward Euler in every step.
    std::optional<Heart::ProjectionStart> projections = {};

    /// @brief Form of the convection of a step with FlowHistory.
    Flow::ConvectionForm form = Flow::ConvectionForm::SkewSymmetric;

    /// @brief Solves of a step with FlowHistory.
    Flow::FlowIterations iterations = {};

    /// @brief Tells whether the step is that of FlowHistory.
    bool isMultistep() const
    {
      return order > 1 || projections || iterations.maximum > 1 ||
        iterations.isNewton || form != Flow::ConvectionForm::SkewSymmetric;
    }
  };

  /// @brief A flow in closed form. Without a load it solves the equations alone.
  template <int D>
  struct ExactFlow
  {
    using Vector = Math::SpatialVector<Real>;
    using Matrix = Math::SpatialMatrix<Real>;

    Real density;
    ViscosityLaw viscosity;
    std::function<Vector(const Point&, Real)> velocity;
    std::function<Matrix(const Point&, Real)> gradient;
    std::function<Real(const Point&, Real)> pressure;
    std::function<Vector(const Point&, Real)> load = [](const Point&, Real) {
      return Vector(Vector::Zero(D));
    };

    /// @brief Stress on a face, (-p I + mu (grad u + grad u^T)) n.
    Vector getTraction(const Point& p, Real t, const Vector& n) const
    {
      const Matrix g = gradient(p, t);
      const Real normal = pressure(p, t);
      const Real mu = viscosity(Heart::getSquaredShearRate(g, D));
      Vector value(D);
      for (int i = 0; i < D; ++i)
      {
        value(i) = -normal * n(i);
        for (int j = 0; j < D; ++j)
          value(i) += mu * (g(i, j) + g(j, i)) * n(j);
      }
      return value;
    }
  };

  /// @brief Coefficients of a step with rho (u - u^n) / dt times a factor.
  template <class Step>
  struct ScaledInertia
  {
    Step step;
    Real inertia;  ///< rho / dt.
    Real factor;

    size_t getOrder(const Polytope& cell) const
    {
      return step.getOrder(cell);
    }

    template <int D>
    auto getCoefficients(const IntegrationPoint& ip) const
    {
      auto k = step.template getCoefficients<D>(ip);
      k.mass += (factor - 1) * inertia;
      k.source *= factor;
      return k;
    }
  };

  /**
   * @brief The scheme on a fixed mesh, started from the exact flow.
   * @tparam D Dimension.
   * @tparam Degree Degree of the velocity. The pressure is P1, and above degree one it
   *         needs no stabilization (Taylor and Hood).
   */
  template <int D, size_t Degree = 1>
  struct FixedMeshFlow
  {
    using VelocityFES = H1<Degree, Math::SpatialVector<Real>, MeshType>;
    using MeshVelocityFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using PressureFES = H1<1, Real, MeshType>;
    using Velocity = PETSc::Variational::GridFunction<VelocityFES>;
    using MeshVelocity = PETSc::Variational::GridFunction<MeshVelocityFES>;
    using Pressure = PETSc::Variational::GridFunction<PressureFES>;
    using Vector = Math::SpatialVector<Real>;

    const ExactFlow<D>& exact;
    Real dt;
    Scheme scheme;
    MeshType mesh;
    Real time = 0;
    VelocityFES vh{std::integral_constant<size_t, Degree>{}, mesh, D};
    MeshVelocityFES wh{std::integral_constant<size_t, 1>{}, mesh, D};
    PressureFES ph{std::integral_constant<size_t, 1>{}, mesh};
    Velocity u{vh};
    Velocity rate{vh}; ///< Time derivative of the velocity in the last step.
    MeshVelocity rest{wh};
    Pressure p{ph};
    Heart::SplitSubscales<Velocity, Pressure, MeshVelocity> subscales{
      getParameters(), ph, wh};
    std::optional<Flow::FlowHistory<Velocity, MeshVelocity>> history;
    Flow::FlowReport report; ///< Of the last step with FlowHistory.

    FixedMeshFlow(
      const ExactFlow<D>& flow, MeshType&& box, Real step, const Scheme& s = {})
      : exact(flow),
        dt(step),
        scheme(s),
        mesh(std::move(box))
    {
      u = getVelocity(0);
      rest =
        VectorFunction(size_t(D), [](const Point&) { return Vector(Vector::Zero(D)); });
      p = [this](const Point& x) { return exact.pressure(x, 0); };
      // The projections of the initial state; its subscale fades in a few steps.
      subscales.setTransport(u, rest);
      subscales.advance(u, u, p, rest);
      history.emplace(scheme.order, u, rest);
    }

    auto getParameters() const
    {
      Heart::SplitSubscalesParameters parameters;
      parameters.density = exact.density;
      parameters.timeStep = dt;
      parameters.convectionScale = scheme.convection;
      parameters.divergenceScale = scheme.divergence;
      parameters.pressureScale = Degree == 1 ? 1 : 0;
      parameters.viscosity = scheme.viscosity ? scheme.viscosity : exact.viscosity;
      return parameters;
    }

    auto getVelocity(Real t) const
    {
      return VectorFunction(
        size_t(D), [this, t](const Point& x) { return exact.velocity(x, t); });
    }

    /**
     * @brief Advances the flow one step.
     * @param[in] walls Faces where the exact velocity is imposed.
     * @param[in] open Faces where the exact stress is imposed.
     */
    void step(const FlatSet<Attribute>& walls, const FlatSet<Attribute>& open)
    {
      if (!scheme.isMultistep())
      {
        // The parameters are those of the present velocity, as in the solvers.
        subscales.setTransport(u, rest);
        rate = u;
        step(ScaledInertia{Heart::OseenStep(u, rest, subscales), exact.density / dt,
               scheme.inertia},
          u, walls, open);
        rate -= u;
        rate *= -1 / dt;
        return;
      }
      history->beginStep(dt);
      if (scheme.projections)
        subscales.beginStep(history->getScheme(), *scheme.projections);
      const auto& convecting = history->getExtrapolated();
      const Heart::OseenStep oseen(Flow::MultistepGalerkinStep(*history, exact.density,
                                     subscales.getParameters().viscosity, scheme.form),
        subscales);
      if (scheme.iterations.isNewton &&
        scheme.form != Flow::ConvectionForm::SkewSymmetric)
        throw std::invalid_argument("Newton needs the skew-symmetric form.");
      if (scheme.iterations.isNewton)
      {
        step(Heart::NewtonStep(oseen, convecting, convecting, exact.density),
          convecting, walls, open);
      }
      else
        step(oseen, convecting, walls, open);
      rate = history->getRate(u);
      history->advance(u);
    }

    /**
     * @brief Solves a step with given coefficients.
     * @param[in] terms Coefficients of the velocity block.
     * @param[in] convecting Velocity that convects in the coefficients.
     * @param[in] walls Faces where the exact velocity is imposed.
     * @param[in] open Faces where the exact stress is imposed.
     */
    template <class Step>
    void step(const Step& terms, const Velocity& convecting,
      const FlatSet<Attribute>& walls, const FlatSet<Attribute>& open)
    {
      const Real next = time + dt;
      PETSc::Variational::TrialFunction du(vh), dp(ph);
      PETSc::Variational::TestFunction v(vh), q(ph);
      const BoundaryNormal normal(mesh);
      auto load =
        Integral(VectorFunction(size_t(D),
                   [this, next](const Point& x) { return exact.load(x, next); }),
          v);
      load.setOrder(DataOrder);
      auto traction =
        BoundaryIntegral(VectorFunction(size_t(D),
                           [this, next, &normal](const Point& x) {
                             return exact.getTraction(x, next, normal.getValue(x));
                           }),
          v);
      traction.over(open).setOrder(DataOrder);

      Problem flow(du, dp, v, q);
      flow = Heart::FlowBilinearIntegrator(terms, du, v) -
        Heart::FlowLinearIntegrator(terms, v) - Integral(dp, Div(v)) +
        Integral(Div(du), q) - load - traction +
        DirichletBC(du, getVelocity(next)).on(walls);
      if constexpr (Degree == 1)
        Heart::addPressureStabilization(flow, subscales, dp, q);
      if (!scheme.pressureProjection)
      {
        const RealFunction weight([this](const Point& x) {
          return subscales.getSqrtPressureParameter(x.getPolytope().getIndex());
        });
        flow += Integral(weight * subscales.getPressureGradient(), Grad(q));
      }
      Solver::KSP solver(flow);
      if constexpr (Degree > 1)
        solver.setPrefix(TaylorHoodPrefix);
      if (scheme.isMultistep())
      {
        report = Flow::iterateFlow(scheme.iterations, *history, subscales,
          du.getSolution(), dp.getSolution(), [&] {
            flow.assemble();
            solver.solve();
          });
      }
      else
        solver.solve();

      subscales.advance(convecting, du.getSolution(), dp.getSolution(), rest);
      u.setData(du.getSolution().getData());
      p.setData(dp.getSolution().getData());
      time = next;
    }

    /// @brief Returns the velocity of the nodes of the mesh, zero on a fixed mesh.
    const MeshVelocity& getMeshVelocity() const
    {
      return history->getMeshVelocity();
    }

    /// @brief Error of the velocity in L2 over the square root of the volume.
    Real getVelocityError() const
    {
      return getMeanSquareRoot([&](const IntegrationPoint& ip) {
        const Vector difference = u.getValue(ip) - exact.velocity(ip.getPoint(), time);
        return Math::dot(difference, difference);
      });
    }

    /// @brief Error of the pressure in L2 over the square root of the volume.
    Real getPressureError() const
    {
      return getMeanSquareRoot([&](const IntegrationPoint& ip) {
        return std::pow(p.getValue(ip) - exact.pressure(ip.getPoint(), time), 2);
      });
    }

    /// @brief Square root of the mean of a function over the mesh.
    template <class Integrand>
    Real getMeanSquareRoot(const Integrand& f) const
    {
      return std::sqrt(
        integrate(mesh, DataOrder, f) / mesh.getMeasure(mesh.getDimension()));
    }
  };

  /**
   * @brief Mesh of a channel of height one.
   *
   * The velocity does not change along the channel, so a few cells of length
   * measure it on any mesh. The pressure does: its error in space needs a channel
   * of fixed length, because the pressure itself shrinks with the length.
   *
   * @param[in] n Cells across the channel.
   * @param[in] length Cells along the channel.
   * @return The mesh.
   */
  inline MeshType makeChannelMesh(size_t n, size_t length = 4)
  {
    return makeBox<2>({length, n}, Real(1) / n);
  }

  /**
   * @brief Advances the flow of a channel between two walls at rest.
   * @param[in,out] flow Flow along the first axis, driven by the stress at the ends.
   * @param[in] steps Number of steps.
   */
  template <size_t Degree>
  void advanceChannel(FixedMeshFlow<2, Degree>& flow, size_t steps)
  {
    for (size_t i = 0; i < steps; ++i)
    {
      flow.step(
        {getFace(1, false), getFace(1, true)}, {getFace(0, false), getFace(0, true)});
    }
  }

  /**
   * @brief Main function of a benchmark that solves flows.
   * @param[in] argc Number of arguments.
   * @param[in] argv Arguments, passed to GoogleTest and to PETSc.
   * @return Zero when every test passes.
   */
  inline int runFlowTests(int argc, char** argv)
  {
    ::testing::InitGoogleTest(&argc, argv);
    return Copos::Run::program(argc, argv, [] {
      // The symmetric part of the matrix is positive, so LU needs no pivots.
      Copos::Run::setDefaultOption("-ksp_type", "preonly");
      Copos::Run::setDefaultOption("-pc_type", "lu");
      Copos::Run::setDirectSolver(TaylorHoodPrefix);
      return RUN_ALL_TESTS();
    });
  }
}

#endif

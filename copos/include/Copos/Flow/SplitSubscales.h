/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_HEART_SPLITSUBSCALES_H
#define RODIN_EXAMPLES_HEART_SPLITSUBSCALES_H

/**
 * @file SplitSubscales.h
 * @brief Term-by-term orthogonal subscales on a moving mesh, and the Oseen step.
 *
 * With @f$a=u^n-w@f$ and @f$w@f$ the mesh velocity the stabilization is
 *
 * @f[
 *   \sum_K\int_K \tau_s\rho^2\Bigl[(\nabla u^{n+1})a-\xi^n
 *   -\tfrac1{\Delta t}\tilde u^n_K\Bigr]\cdot(\nabla v)a
 *   +\bigl(\sqrt{\tau_c}\,\nabla\cdot u^{n+1}-\pi^n\bigr)
 *     \sqrt{\tau_c}\,\nabla\cdot v
 *   +\bigl(\sqrt{\tau_p}\,\nabla p^{n+1}-\zeta^n\bigr)\cdot
 *     \sqrt{\tau_p}\,\nabla q\,dx ,
 * @f]
 *
 * where @f$\Pi@f$ is the @f$L^2@f$ projection onto continuous P1 functions and
 *
 * @f[
 *   \xi^n=\Pi[(\nabla u^n)(u^n-w^n)],\quad
 *   \pi^n=\Pi[\sqrt{\tau_c^n}\,\nabla\cdot u^n],\quad
 *   \zeta^n=\Pi[\sqrt{\tau_p^n}\,\nabla p^n] .
 * @f]
 *
 * The lagged projections keep the system local. The symmetric weights make the
 * last two terms telescope: with @f$X=\sqrt\tau\,\nabla\cdot u@f$,
 * @f$(X^{n+1}-\Pi X^n,X^{n+1})\ge\frac12\|X^{n+1}\|^2-\frac12\|X^n\|^2@f$. This
 * needs the projection of @f$X^n@f$ with the parameters of step @f$n@f$. The
 * convective subscale is dynamic,
 *
 * @f[
 *   \tilde u^{n+1}=\tau_s\rho\Bigl[\tfrac1{\Delta t}\tilde u^n
 *   -(\nabla u^{n+1})a+\xi^n\Bigr],
 * @f]
 *
 * and stored as its mean on each cell. A subscale is orthogonal to the finite
 * element space, so a projection onto that space would discard it.
 *
 * On a distributed mesh every process holds the cells of its shard, and the
 * projections are solved over the degrees of freedom that it owns.
 *
 * **Order in time.** A projection of the last step leaves an error of order one,
 * and with it BDF2 has order one. SplitSubscales::beginStep gives two cures.
 *
 * - @ref ProjectionStart::Extrapolated takes @f$\sum_k e_k\Pi X^{n-k}@f$. It costs
 *   nothing and has the order of the scheme, but nothing dissipates what it adds:
 *   no extrapolation of order two or more keeps
 *   @f$\sum_n(X^{n+1}-\sum_k e_kX^{n-k},X^{n+1})\ge0@f$. For a signal of frequency
 *   @f$\theta@f$ per step the sum has the sign of the real part of
 *   @f$P(z)=1-\sum_k e_kz^{k+1}@f$ at @f$z=e^{-i\theta}@f$. If that were never
 *   negative, @f$\mathrm{Re}\,P@f$ would be positive inside the circle and zero at
 *   @f$z=1@f$, and there its radial derivative @f$P'(1)@f$ could not vanish (lemma of
 *   Hopf). Order two is @f$P'(1)=0@f$.
 * - SplitSubscales::iterate takes the projection of an iterate of the step. When the
 *   iterations converge the term is @f$(X-\Pi X,X)=\|X-\Pi X\|^2\ge0@f$. That is a
 *   proof for the terms of the divergence and of the pressure. For the convection the
 *   parameter @f$\tau_s@f$ is outside of the projection and the subscale is dynamic,
 *   so the sign is measured (StabilizedFlowEnergyTest).
 *
 * Both advance the subscale with the backward differences of the flow.
 *
 * The parameters are constant on a cell, with the viscosity and the speed at
 * the centroid and @f$h=|K|^{1/d}@f$ for velocities of degree @f$k@f$:
 *
 * @f[
 *   \tau_1=\Bigl(\frac{4k^4\mu}{\rho h^2}+\frac{2k|a|}{h}\Bigr)^{-1},\quad
 *   \tau_s=\frac{s_s}{\rho/\Delta t+\rho/\tau_1},\quad
 *   \tau_c=\frac{s_c\rho h^2}{4k^4\tau_1},\quad
 *   \tau_p=\frac{s_p}{\rho/\Delta t+\rho/\tau_1} .
 * @f]
 *
 * The inertia in @f$\tau_p@f$ bounds the lag of @f$\zeta^n@f$. A pressure gradient
 * that changes in time leaves a mass defect
 * @f$\tau_p\,\Delta t\,\partial_t\nabla p@f$, and the pressure pays it back over
 * @f$\Delta t@f$: without the inertia its error does not decay with order one.
 */

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

#include <petscksp.h>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "PETSc/PDEs/MeshStepGeometry.h"
#include "Copos/Flow/ConvectiveSubscale.h"
#include "Copos/Flow/FlowIntegrator.h"
#include "Copos/Run/BackwardDifferences.h"
#include "Copos/Run/LinearSolve.h"

namespace Rodin::Examples::Heart
{
  /// @brief Physical data and multipliers of the stabilization.
  struct SplitSubscalesParameters
  {
    /// @brief Fluid density.
    Real density = 1;

    /// @brief Time step size.
    Real timeStep = 1;

    /// @brief Convective multiplier @f$s_s@f$.
    Real convectionScale = 1;

    /// @brief Divergence multiplier @f$s_c@f$.
    Real divergenceScale = 1;

    /// @brief Pressure gradient multiplier @f$s_p@f$; zero for inf-sup stable pairs.
    Real pressureScale = 0;

    /// @brief Viscosity as a function of the squared shear rate @f$2\varepsilon:\varepsilon@f$.
    std::function<Real(Real)> viscosity;
  };

  /// @brief Projections that a step of SplitSubscales takes before any iteration.
  enum class ProjectionStart
  {
    Last, ///< Those of the last step, of order one. They only dissipate.
    Extrapolated ///< Those of the last steps extrapolated to the new time.
  };

  /// @brief Returns the squared shear rate @f$2\varepsilon:\varepsilon@f$.
  template <class Matrix>
  Real getSquaredShearRate(const Matrix& gradient, size_t dim)
  {
    Real sum = 0;
    for (std::uint8_t i = 0; i < dim; ++i)
    {
      for (std::uint8_t j = 0; j < dim; ++j)
      {
        const Real rate = gradient(i, j) + gradient(j, i);
        sum += Real(0.5) * rate * rate;
      }
    }
    return sum;
  }

  /**
   * @brief State of the split subscales.
   *
   * Call @ref setTransport after every mesh motion and before the flow is
   * assembled, and @ref advance once after the last flow solve of the step.
   *
   * @tparam Velocity Velocity grid function.
   * @tparam Pressure Continuous P1 pressure grid function.
   * @tparam MeshVelocity Continuous P1 mesh velocity grid function.
   */
  template <class Velocity, class Pressure, class MeshVelocity>
  class SplitSubscales
  {
    public:
      /// @brief Finite element space of the vector projections.
      using VectorFES = typename FormLanguage::Traits<MeshVelocity>::FESType;

      /// @brief Finite element space of the scalar projections.
      using ScalarFES = typename FormLanguage::Traits<Pressure>::FESType;

      /**
       * @brief Constructs subscales of a fluid at rest.
       * @param parameters Physical data and multipliers.
       * @param scalar Continuous P1 space.
       * @param vector Vector P1 space on the same mesh.
       */
      SplitSubscales(const SplitSubscalesParameters& parameters, const ScalarFES& scalar,
        const VectorFES& vector)
        : m_parameters(parameters),
          m_scalar(scalar),
          m_trial(scalar),
          m_test(scalar),
          m_vectorTest(vector),
          m_projection(m_trial, m_test),
          m_convection(vector),
          m_divergence(scalar),
          m_pressureGradient(vector),
          m_subscale(scalar.getMesh()),
          m_massStep(parameters.timeStep)
      {
        const auto& mesh = scalar.getMesh();
        const size_t dim = mesh.getSpaceDimension();
        PetscInt begin = 0, end = 0;
        Copos::Run::checkPETSc(
          VecGetOwnershipRange(m_divergence.getData(), &begin, &end));
        m_components.assign(dim, std::vector<PetscInt>(end - begin));
        for (auto vertex = mesh.getVertex(); vertex; ++vertex)
        {
          const Index index = vertex->getIndex();
          const PetscInt row = scalar.getGlobalIndex({0, index}, 0);
          if (row < begin || row >= end)
            continue;
          for (size_t c = 0; c < dim; ++c)
            m_components[c][row - begin] = vector.getGlobalIndex({0, index}, c);
        }
        // The polytope count of a distributed mesh is the global one.
        size_t cells = 0;
        for (auto cell = mesh.getCell(); cell; ++cell)
          ++cells;
        m_cells.resize(cells);
        m_projection = Variational::Integral(m_trial, m_test);
      }

      /**
       * @brief Prepares a step of a scheme of any order.
       *
       * Without this call each step is that of backward Euler. With it the subscale
       * follows the scheme, and the inertia of the parameters takes
       * @f$\Delta t_m@f$. Call it before every step, and before @ref setTransport.
       *
       * @param scheme Coefficients of the step.
       * @param start Projections that the step takes.
       */
      void beginStep(const Copos::Run::BackwardDifferences& scheme, ProjectionStart start)
      {
        m_massStep = scheme.getMassStep();
        m_subscale.beginStep(scheme.getHistory());
        const auto weights = scheme.getExtrapolation();
        if (m_isAccepted)
        {
          m_past.insert(
            m_past.begin(), Projections{m_convection, m_divergence, m_pressureGradient});
          m_isAccepted = false;
        }
        while (m_past.size() > weights.size())
          m_past.pop_back();
        const bool isLast = start == ProjectionStart::Last;
        const auto combine = [&](auto& field, const auto& member) {
          field = m_past.front().*member;
          if (isLast)
            return;
          field *= weights[0];
          // The values before the start are the first one.
          for (size_t k = 1; k < weights.size(); ++k)
            field.axpy(weights[k], m_past[std::min(k, m_past.size() - 1)].*member);
        };
        combine(m_convection, &Projections::convection);
        combine(m_divergence, &Projections::divergence);
        combine(m_pressureGradient, &Projections::pressureGradient);
      }

      /**
       * @brief Takes the projections of an iterate of the step.
       * @param u Velocity of the iterate. The parameters are those of the last call to
       *          @ref setTransport, that of the iterate.
       * @param p Its pressure.
       * @param w Mesh velocity.
       */
      void iterate(const Velocity& u, const Pressure& p, const MeshVelocity& w)
      {
        project(u, p, w);
      }

      /**
       * @brief Evaluates the parameters on the current mesh.
       * @param u Lagged velocity @f$u^n@f$.
       * @param w Mesh velocity.
       */
      void setTransport(const Velocity& u, const MeshVelocity& w)
      {
        const auto& mesh = m_scalar.get().getMesh();
        const size_t dim = mesh.getDimension();
        const auto& data = m_parameters;
        const auto gradient = Variational::Jacobian(u);
        for (auto it = mesh.getCell(); it; ++it)
        {
          const auto& qf = QF::QuadratureFormula::get(1, it->getGeometry());
          const Variational::IntegrationPoint center(it->getQuadrature(qf), 0);
          const auto velocity = u.getValue(center);
          const auto meshVelocity = w.getValue(center);
          Real speed = 0;
          for (std::uint8_t c = 0; c < dim; ++c)
            speed += std::pow(velocity(c) - meshVelocity(c), 2);
          speed = std::sqrt(speed);
          const Real mu =
            data.viscosity(getSquaredShearRate(gradient.getValue(center), dim));
          const Real h = std::pow(it->getMeasure(), Real(1) / dim);
          const Real k = getDegree(u, *it);
          const Real k4 = k * k * k * k;
          const Real rate = 4 * k4 * mu / (data.density * h * h) + 2 * k * speed / h;
          auto& cell = m_cells[it->getIndex()];
          const Real response = 1 / (data.density / m_massStep + data.density * rate);
          cell.convection = data.convectionScale * response;
          cell.sqrtDivergence =
            std::sqrt(data.divergenceScale * data.density * h * h * rate / (4 * k4));
          cell.sqrtPressure = std::sqrt(data.pressureScale * response);
        }
      }

      /**
       * @brief Advances the subscale and the projections to the new time level.
       *
       * The projections take the parameters of the step just solved, so that the
       * next one receives at most the energy that this one stored. Updating the
       * parameters first gives back more than was stored when they grow.
       *
       * @param uOld Velocity @f$u^n@f$ used in the transport.
       * @param u New velocity @f$u^{n+1}@f$.
       * @param p New pressure.
       * @param w Mesh velocity of the step.
       */
      void advance(
        const Velocity& uOld, const Velocity& u, const Pressure& p, const MeshVelocity& w)
      {
        m_subscale.advance(
          m_scalar.get().getMesh(),
          Variational::Mult(Variational::Jacobian(u), uOld - w) - m_convection,
          [this](Index cell) { return m_parameters.density * m_cells[cell].convection; },
          m_massStep);
        project(u, p, w);
        m_isAccepted = true;
      }

      /// @brief Returns the step of the inertia, @f$\Delta t@f$ or @f$\Delta t_m@f$.
      Real getMassStep() const
      {
        return m_massStep;
      }

      /// @brief Returns the convective parameter @f$\tau_s@f$ of a cell.
      Real getConvectionParameter(Index cell) const
      {
        return m_cells[cell].convection;
      }

      /// @brief Returns @f$\sqrt{\tau_c}@f$ of a cell.
      Real getSqrtDivergenceParameter(Index cell) const
      {
        return m_cells[cell].sqrtDivergence;
      }

      /// @brief Returns @f$\sqrt{\tau_p}@f$ of a cell.
      Real getSqrtPressureParameter(Index cell) const
      {
        return m_cells[cell].sqrtPressure;
      }

      /**
       * @brief Returns the mean velocity subscale of a cell.
       *
       * After @ref beginStep and until @ref advance it is @f$\sum_kh_k\tilde u^{n-k}@f$.
       */
      const std::array<Real, 3>& getSubscale(Index cell) const
      {
        return m_subscale[cell];
      }

      /// @brief Returns the projected convection @f$\xi^n@f$, or that of the step.
      const MeshVelocity& getConvection() const
      {
        return m_convection;
      }

      /// @brief Returns the projected divergence @f$\pi^n@f$.
      const Pressure& getDivergence() const
      {
        return m_divergence;
      }

      /// @brief Returns the projected pressure gradient @f$\zeta^n@f$.
      const MeshVelocity& getPressureGradient() const
      {
        return m_pressureGradient;
      }

      /// @brief Returns the parameters.
      const SplitSubscalesParameters& getParameters() const
      {
        return m_parameters;
      }

    private:
      struct Cell
      {
        Real convection = 0;
        Real sqrtDivergence = 0;
        Real sqrtPressure = 0;
      };

      /// @brief The three projections of a step.
      struct Projections
      {
        MeshVelocity convection;
        Pressure divergence;
        MeshVelocity pressureGradient;
      };

      static size_t getDegree(const Velocity& u, const Geometry::Polytope& cell)
      {
        const auto degree = u.getOrder(cell);
        assert(degree);
        return *degree;
      }

      void project(const Velocity& u, const Pressure& p, const MeshVelocity& w)
      {
        const auto& data = m_parameters;
        if (data.convectionScale == 0 && data.divergenceScale == 0 &&
          data.pressureScale == 0)
          return;
        // One scalar mass matrix serves every component on this mesh.
        m_projection.assemble();
        Solver::KSP solver(m_projection);
        solver.setPrefix("split_subscales_");
        solver.setType(KSPCG);
        solver.setTolerances(1e-10, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
        ::PC pc = PETSC_NULLPTR;
        Copos::Run::checkPETSc(KSPGetPC(solver.getHandle(), &pc));
        Copos::Run::checkPETSc(PCSetType(pc, PCJACOBI));

        // Exact for affine cells: the degrees are 2k - 1, k - 1 and 0 plus one.
        const auto getOrder = [&u](const Geometry::Polytope& cell) {
          return 2 * getDegree(u, cell);
        };
        if (data.convectionScale > 0)
        {
          Variational::LinearForm<VectorFES, ::Vec> load(m_vectorTest);
          auto integral = Variational::Integral(
            Variational::Mult(Variational::Jacobian(u), u - w), m_vectorTest);
          integral.setOrder(getOrder);
          load = integral;
          solveComponents(load, solver, m_convection);
        }
        if (data.divergenceScale > 0)
        {
          Variational::LinearForm<ScalarFES, ::Vec> load(m_test);
          const Variational::RealFunction weight([this](const Geometry::Point& x) {
            return getSqrtDivergenceParameter(x.getPolytope().getIndex());
          });
          auto integral = Variational::Integral(weight * Variational::Div(u), m_test);
          integral.setOrder(getOrder);
          load = integral;
          load.assemble();
          Copos::Run::checkPETSc(
            VecCopy(load.getVector(), m_projection.getLinearSystem().getVector()));
          Copos::Run::checkPETSc(
            VecZeroEntries(m_projection.getLinearSystem().getSolution()));
          Copos::Run::solve(solver);
          m_divergence.setData(m_trial.getSolution().getData());
        }
        if (data.pressureScale > 0)
        {
          Variational::LinearForm<VectorFES, ::Vec> load(m_vectorTest);
          const Variational::RealFunction weight([this](const Geometry::Point& x) {
            return getSqrtPressureParameter(x.getPolytope().getIndex());
          });
          auto integral =
            Variational::Integral(weight * Variational::Grad(p), m_vectorTest);
          integral.setOrder(getOrder);
          load = integral;
          solveComponents(load, solver, m_pressureGradient);
        }
      }

      /// @brief Solves one scalar system per component of a vector load.
      template <class Load, class KSP>
      void solveComponents(Load& load, KSP& solver, MeshVelocity& result)
      {
        load.assemble();
        const auto& solution = m_trial.getSolution().getData();
        result.sync();
        for (const auto& component : m_components)
        {
          ::IS entries = PETSC_NULLPTR;
          Copos::Run::checkPETSc(ISCreateGeneral(PetscObjectComm((PetscObject)solution),
            static_cast<PetscInt>(component.size()), component.data(), PETSC_USE_POINTER,
            &entries));
          Copos::Run::checkPETSc(VecISCopy(load.getVector(), entries, SCATTER_REVERSE,
            m_projection.getLinearSystem().getVector()));
          // The solution of another component is no starting guess: where this
          // load is far smaller, KSP stops with KSP_DIVERGED_DTOL and keeps it.
          Copos::Run::checkPETSc(
            VecZeroEntries(m_projection.getLinearSystem().getSolution()));
          Copos::Run::solve(solver);
          Copos::Run::checkPETSc(
            VecISCopy(result.getData(), entries, SCATTER_FORWARD, solution));
          Copos::Run::checkPETSc(ISDestroy(&entries));
        }
        // Only a distributed vector has ghosts; the call ignores the others.
        Copos::Run::checkPETSc(
          VecGhostUpdateBegin(result.getData(), INSERT_VALUES, SCATTER_FORWARD));
        Copos::Run::checkPETSc(
          VecGhostUpdateEnd(result.getData(), INSERT_VALUES, SCATTER_FORWARD));
      }

      using ScalarTrial =
        decltype(PETSc::Variational::TrialFunction(std::declval<const ScalarFES&>()));
      using ScalarTest = PETSc::Variational::TestFunction<ScalarFES>;
      using VectorTest = PETSc::Variational::TestFunction<VectorFES>;
      using Projection = decltype(Variational::Problem(
        std::declval<ScalarTrial&>(), std::declval<ScalarTest&>()));

      SplitSubscalesParameters m_parameters;
      std::reference_wrapper<const ScalarFES> m_scalar;
      ScalarTrial m_trial;
      ScalarTest m_test;
      VectorTest m_vectorTest;
      Projection m_projection;
      MeshVelocity m_convection;
      Pressure m_divergence;
      MeshVelocity m_pressureGradient;
      Copos::Flow::ConvectiveSubscale m_subscale;
      std::vector<Cell> m_cells;
      Real m_massStep;
      std::vector<Projections> m_past; ///< Of the last steps, the newest first.
      bool m_isAccepted = true; ///< Whether the projections are those of a last step.

      /// @brief Vector index of each owned scalar index, for every component.
      std::vector<std::vector<PetscInt>> m_components;
  };

  /**
   * @brief Galerkin coefficients of one backward Euler step on a moving mesh.
   *
   * All terms live on @f$\Omega^{n+1}@f$. The inertia of @f$u^n@f$ is pulled from
   * @f$\Omega^n@f$ with the volume ratio of the step, so the discrete geometric
   * conservation law holds exactly.
   *
   * @tparam Velocity Velocity field type.
   * @tparam MeshVelocity Mesh velocity field type.
   */
  template <class Velocity, class MeshVelocity>
  class GalerkinStep
  {
    public:
      /// @brief Dynamic viscosity as a function of the squared shear rate.
      using Viscosity = std::function<Real(Real)>;

      /**
       * @brief Binds the borrowed state.
       * @param u Velocity @f$u^n@f$, carried by the mesh.
       * @param w Mesh velocity of the step, a P1 field.
       * @param density Fluid density.
       * @param timeStep Step size.
       * @param viscosity Viscosity law.
       */
      GalerkinStep(const Velocity& u, const MeshVelocity& w, Real density, Real timeStep,
        Viscosity viscosity)
        : m_velocity(u),
          m_meshVelocity(w),
          m_density(density),
          m_timeStep(timeStep),
          m_viscosity(std::move(viscosity))
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Geometry::Polytope& cell) const
      {
        const auto degree = m_velocity.get().getOrder(cell);
        assert(degree && *degree > 0);
        return 3 * *degree - 1;
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      FlowCoefficients<D> getCoefficients(const Variational::IntegrationPoint& ip) const
      {
        const auto u = m_velocity.get().getValue(ip);
        const auto w = m_meshVelocity.get().getValue(ip);
        const auto gradU = Variational::Jacobian(m_velocity.get()).getValue(ip);
        const ALE::MeshStepGeometry step(
          Variational::Jacobian(m_meshVelocity.get()).getValue(ip), m_timeStep);
        const auto transport = step.getTransport(w);

        FlowCoefficients<D> k;
        const Real inertia = m_density * step.getVolumeRatio() / m_timeStep;
        k.mass = inertia;
        k.viscosity = m_viscosity(getSquaredShearRate(gradU, D));
        for (int i = 0; i < D; ++i)
        {
          k.mass += Real(0.5) * m_density * gradU(i, i);
          k.convection(i) = m_density * (u(i) - transport(i));
          k.streamline(i) = u(i) - w(i);
          k.source(i) = inertia * u(i);
        }
        return k;
      }

    private:
      std::reference_wrapper<const Velocity> m_velocity;
      std::reference_wrapper<const MeshVelocity> m_meshVelocity;
      Real m_density;
      Real m_timeStep;
      Viscosity m_viscosity;
  };

  /**
   * @brief Coefficients of one Oseen step on a moving mesh.
   *
   * The time derivative and the mesh transport use the exact geometric
   * conservation law of @ref ALE::MeshStepGeometry, so no matrix or vector is
   * assembled on the old mesh. The convection carries half the divergence of
   * the lagged velocity.
   *
   * @tparam Galerkin Coefficients without subscales: @ref GalerkinStep, of backward
   * Euler, or Copos::Flow::MultistepGalerkinStep.
   * @tparam Subscales Type of the stabilization.
   */
  template <class Galerkin, class Subscales>
  class OseenStep
  {
    public:
      /**
       * @brief Adds the subscales to a step, which must convect with the velocity that
       * SplitSubscales::setTransport received.
       * @param galerkin Coefficients of the step.
       * @param subscales Stabilization with parameters for the current mesh.
       */
      OseenStep(Galerkin galerkin, const Subscales& subscales)
        : m_galerkin(std::move(galerkin)),
          m_subscales(subscales)
      {}

      /**
       * @brief Binds the borrowed state of a backward Euler step.
       * @param u Velocity @f$u^n@f$, carried by the mesh.
       * @param w Mesh velocity of the step, a P1 field.
       * @param subscales Stabilization with parameters for the current mesh.
       */
      template <class Velocity, class MeshVelocity>
      OseenStep(const Velocity& u, const MeshVelocity& w, const Subscales& subscales)
        : m_galerkin(u, w, subscales.getParameters().density,
            subscales.getParameters().timeStep, subscales.getParameters().viscosity),
          m_subscales(subscales)
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Geometry::Polytope& cell) const
      {
        return m_galerkin.getOrder(cell);
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      FlowCoefficients<D> getCoefficients(const Variational::IntegrationPoint& ip) const
      {
        const auto& subscales = m_subscales.get();
        const auto& data = subscales.getParameters();
        const Index index = ip.getPoint().getPolytope().getIndex();
        const auto xi = subscales.getConvection().getValue(ip);
        const auto& subscale = subscales.getSubscale(index);
        const Real sqrtDivergence = subscales.getSqrtDivergenceParameter(index);

        FlowCoefficients<D> k = m_galerkin.template getCoefficients<D>(ip);
        k.streamlineWeight =
          subscales.getConvectionParameter(index) * data.density * data.density;
        k.divergenceWeight = sqrtDivergence * sqrtDivergence;
        k.divergenceSource = sqrtDivergence * subscales.getDivergence().getValue(ip);
        for (int i = 0; i < D; ++i)
        {
          k.streamlineSource(i) =
            k.streamlineWeight * (xi(i) + subscale[i] / subscales.getMassStep());
        }
        return k;
      }

    private:
      Galerkin m_galerkin;
      std::reference_wrapper<const Subscales> m_subscales;
  };

  /// @brief The step with a velocity and a mesh velocity is backward Euler.
  template <class Velocity, class MeshVelocity, class Subscales>
  OseenStep(const Velocity&, const MeshVelocity&,
    const Subscales&) -> OseenStep<GalerkinStep<Velocity, MeshVelocity>, Subscales>;

  /**
   * @brief Newton linearisation of the convection of a step about an iterate.
   *
   * The step has @f$\rho\,(a\cdot\nabla)u+\frac{\rho}{2}(\nabla\cdot a)u@f$ with the
   * convecting velocity @f$a=u^n@f$. Here it is moved to the iterate @f$u^k@f$, and the
   * derivative with respect to it is added,
   * @f[
   *   \rho\,(u\cdot\nabla)u^k+\frac{\rho}{2}(\nabla\cdot u)u^k,
   * @f]
   * together with its value at @f$u^k@f$ in the load. A fixed point of the iterations
   * solves the step with both velocities at @f$t^{n+1}@f$. The stabilization keeps
   * @f$u^n@f$.
   *
   * @tparam Step Step with the convecting velocity @f$u^n@f$, as @ref OseenStep.
   * @tparam Velocity Velocity field type.
   */
  template <class Step, class Velocity>
  class NewtonStep
  {
    public:
      /**
       * @brief Binds the borrowed state.
       * @param step Step to linearise.
       * @param u Velocity @f$u^n@f$ of the step.
       * @param iterate Velocity @f$u^k@f$.
       * @param density Fluid density.
       */
      NewtonStep(Step step, const Velocity& u, const Velocity& iterate, Real density)
        : m_step(std::move(step)),
          m_velocity(u),
          m_iterate(iterate),
          m_density(density)
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Geometry::Polytope& cell) const
      {
        return m_step.getOrder(cell);
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      NewtonCoefficients<D> getCoefficients(const Variational::IntegrationPoint& ip) const
      {
        const auto old = m_velocity.get().getValue(ip);
        const auto oldGradient = Variational::Jacobian(m_velocity.get()).getValue(ip);
        const auto u = m_iterate.get().getValue(ip);
        const auto gradient = Variational::Jacobian(m_iterate.get()).getValue(ip);
        Real oldDivergence = 0, divergence = 0;
        for (int i = 0; i < D; ++i)
        {
          oldDivergence += oldGradient(i, i);
          divergence += gradient(i, i);
        }

        const Real half = Real(0.5) * m_density;
        NewtonCoefficients<D> k{m_step.template getCoefficients<D>(ip)};
        k.mass += half * (divergence - oldDivergence);
        for (int i = 0; i < D; ++i)
        {
          k.convection(i) += m_density * (u(i) - old(i));
          k.divergenceMass(i) = half * u(i);
          k.source(i) += half * divergence * u(i);
          for (int j = 0; j < D; ++j)
          {
            k.reaction(i, j) = m_density * gradient(i, j);
            k.source(i) += k.reaction(i, j) * u(j);
          }
        }
        return k;
      }

    private:
      Step m_step;
      std::reference_wrapper<const Velocity> m_velocity;
      std::reference_wrapper<const Velocity> m_iterate;
      Real m_density;
  };

  /**
   * @brief Adds the orthogonal pressure gradient term to a flow problem.
   *
   * @f[
   *   \sum_K\int_K\bigl(\sqrt{\tau_p}\,\nabla p^{n+1}-\zeta^n\bigr)\cdot
   *     \sqrt{\tau_p}\,\nabla q\,dx
   * @f]
   *
   * Velocity and pressure of degree one need it. An inf-sup stable pair does
   * not: leave it out there instead of assembling it with a zero multiplier.
   *
   * @param[in,out] problem Flow problem with its other terms.
   * @param[in] subscales Stabilization; the problem keeps a reference to it.
   * @param[in] p Trial pressure of degree one.
   * @param[in] q Test pressure of degree one.
   */
  template <class Problem, class Subscales, class Trial, class Test>
  void addPressureStabilization(
    Problem& problem, const Subscales& subscales, const Trial& p, const Test& q)
  {
    using namespace Variational;
    const RealFunction weight([&subscales](const Geometry::Point& x) {
      return subscales.getSqrtPressureParameter(x.getPolytope().getIndex());
    });
    // The weight is constant on a cell but declares no degree. The gradients
    // have degree zero and the projection degree one.
    auto gradient = Integral(weight * weight * Grad(p), Grad(q));
    gradient.setOrder(0);
    auto projection = Integral(weight * subscales.getPressureGradient(), Grad(q));
    projection.setOrder(1);
    problem += gradient;
    problem -= projection;
  }
}

#endif

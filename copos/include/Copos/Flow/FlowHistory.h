/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FlowHistory.h
 * @brief Flow step with backward differences of order one to three on a moving mesh.
 *
 * All the integrals are taken on the new mesh @f$ \Omega^{n+1} @f$. Let @f$ s_k @f$ be the
 * displacement of the mesh from @f$ \Omega^{n-k} @f$ to @f$ \Omega^{n+1} @f$, a P1 field,
 * and @f$ r_k @f$ and @f$ \hat s_k @f$ the ratio of volumes and the transport that
 * MeshStepGeometry gives for that motion, so that @f$ \nabla\cdot\hat s_k = 1 - r_k @f$.
 * With the coefficients @f$ h_k, e_k, \Delta t_m @f$ of BackwardDifferences the step is
 * @f[
 *   \int \frac{\rho}{\Delta t_m} \sum_k h_k r_k (u - u^{n-k}) \cdot v
 *     + \rho \, \nabla u \, (u^* - \hat w) \cdot v
 *     + \frac{\rho}{2} (\nabla \cdot u^*) \, u \cdot v , \qquad
 *   u^* = \sum_k e_k u^{n-k}, \quad
 *   \hat w = \frac{1}{\Delta t_m} \sum_k h_k \hat s_k .
 * @f]
 * As @f$ \sum_k h_k = 1 @f$, the transport satisfies
 * @f$ \nabla \cdot \hat w = (1 - \sum_k h_k r_k) / \Delta t_m @f$, which is the geometric
 * conservation law of the scheme. With it the step equals the conservative one, where each
 * old momentum is integrated on its own mesh, and a uniform flow is exact for any motion.
 * With the transport of backward Euler, that of the last step only, the energy balance
 * below has a defect of first order in the step.
 *
 * **Energy.** Without viscosity nor boundary, the step tested with its solution gives
 * @f$ \rho / (2 \Delta t_m) @f$ times
 * @f$ |u|^2_{n+1} + \sum_k h_k (|u - u^{n-k}|^2 - |u^{n-k}|^2)_{n-k} @f$, with each norm on
 * its own mesh. For BDF2 with a constant step on a fixed mesh this is the growth of
 * @f[
 *   G^{n+1} = |u^{n+1}|^2 - \tfrac13 |u^n|^2 + \tfrac23 |u^{n+1} - u^n|^2
 * @f]
 * plus @f$ \tfrac13 |u^{n+1} - 2 u^n + u^{n-1}|^2 @f$, so @f$ G @f$ never grows, whatever
 * the extrapolated velocity @f$ u^* @f$ is. On a moving mesh a term without sign is left,
 * @f$ \tfrac23 \int (r_0 - r_1) |u^{n+1} - u^n|^2 @f$ on the positive side, which only
 * helps where the cells grew in the step before. BDF3 has no such law.
 */
#ifndef COPOS_FLOW_FLOWHISTORY_H
#define COPOS_FLOW_FLOWHISTORY_H

#include <array>
#include <cassert>
#include <cstddef>
#include <functional>
#include <span>
#include <utility>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/Math.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/BackwardDifferences.h"
#include "PETSc/PDEs/MeshStepGeometry.h"

namespace Copos::Flow
{
  /**
   * @brief Last velocities of the fluid and positions of its mesh.
   *
   * A step calls @ref beginStep, @ref setMotion each time that the mesh moves, and
   * @ref advance at the end. The first steps have the order that the known values allow.
   *
   * @tparam Velocity Velocity grid function.
   * @tparam MeshVelocity Vector P1 grid function.
   */
  template <class Velocity, class MeshVelocity>
  class FlowHistory
  {
    public:
      using Real = Rodin::Real;

      /// @brief Motion of the mesh at a point, seen by the scheme.
      struct Motion
      {
        /// @brief @f$ r_k @f$, the old volumes per unit of new volume.
        std::array<Real, Run::BackwardDifferences::MaximumOrder> ratios;

        /// @brief @f$ \hat w @f$, the velocity that transports the fluid.
        Rodin::Math::SpatialVector<Real> transport;
      };

      /**
       * @brief Starts from one velocity on a mesh at rest.
       * @param[in] order Order of the scheme, from one to three.
       * @param[in] u Velocity at the start.
       * @param[in] w Nodal velocity of the mesh over each step, @f$ s_0 / \Delta t @f$.
       *            It is borrowed.
       */
      FlowHistory(size_t order, const Velocity& u, const MeshVelocity& w)
        : m_scheme(order),
          m_step(w),
          m_velocities(order, u),
          m_extrapolated(u),
          m_displacements(order - 1, w),
          m_meshVelocity(w)
      {
        for (auto& displacement : m_displacements)
          displacement *= 0;
      }

      /**
       * @brief Starts from a flow that has not changed for as long as the scheme remembers.
       *
       * The first step has then the order of the scheme and the coefficients of the others.
       *
       * @param[in] dt Length of the steps before the start.
       */
      void rest(Real dt)
      {
        for (size_t k = 0; k < m_velocities.size(); ++k)
        {
          m_scheme.setStep(dt);
          m_scheme.advance();
        }
      }

      /**
       * @brief Prepares a step with the present motion of the mesh.
       * @param[in] dt Length of the step.
       */
      void beginStep(Real dt)
      {
        m_scheme.setStep(dt);
        m_dt = dt;
        combine(m_extrapolated, m_scheme.getExtrapolation(), m_velocities);
        setMotion();
      }

      /// @brief Takes the new velocity of the mesh.
      void setMotion()
      {
        m_meshVelocity = m_step.get();
        m_meshVelocity *= m_dt / m_scheme.getMassStep();
        const auto weights = m_scheme.getHistory();
        for (size_t k = 1; k < weights.size(); ++k)
        {
          m_meshVelocity.axpy(
            weights[k] / m_scheme.getMassStep(), m_displacements[k - 1]);
        }
      }

      /**
       * @brief Ends a step.
       * @param[in] u New velocity.
       */
      void advance(const Velocity& u)
      {
        for (size_t k = m_velocities.size() - 1; k > 0; --k)
        {
          m_velocities[k] = m_velocities[k - 1];
          if (k > 1)
            m_displacements[k - 1] = m_displacements[k - 2];
          else
            m_displacements[0] *= 0;
          m_displacements[k - 1].axpy(m_dt, m_step.get());
        }
        m_velocities[0] = u;
        m_scheme.advance();
      }

      /**
       * @brief Convects with an iterate of the step, in place of the extrapolation.
       *
       * The coefficients of MultistepGalerkinStep, and any form that refers to
       * @ref getExtrapolated, then take the iterate until the next step. The bound of
       * the energy of the step does not depend on that velocity. See FlowIterations.h.
       *
       * @param[in] u Velocity of the iterate.
       */
      void setIterate(const Velocity& u)
      {
        m_extrapolated = u;
      }

      /// @brief Returns the coefficients of the step.
      const Run::BackwardDifferences& getScheme() const
      {
        return m_scheme;
      }

      /// @brief Returns @f$ u^{n-k} @f$.
      const Velocity& getVelocity(size_t k) const
      {
        return m_velocities[k];
      }

      /// @brief Returns @f$ u^* @f$, the velocity that convects: the last ones
      /// extrapolated to the new time, or that of @ref setIterate.
      const Velocity& getExtrapolated() const
      {
        return m_extrapolated;
      }

      /**
       * @brief Computes the time derivative that follows the mesh.
       * @param[in] u Velocity at the end of the step, before @ref advance.
       * @return @f$ (u - \sum_k h_k u^{n-k}) / \Delta t_m @f$.
       */
      Velocity getRate(const Velocity& u) const
      {
        Velocity rate(u);
        const auto weights = m_scheme.getHistory();
        for (size_t k = 0; k < weights.size(); ++k)
          rate.axpy(-weights[k], m_velocities[k]);
        rate *= 1 / m_scheme.getMassStep();
        return rate;
      }

      /**
       * @brief Returns the velocity of the nodes of the mesh at the new time.
       *
       * It is @f$ \sum_k h_k s_k / \Delta t_m @f$, of the order of the scheme: the
       * velocity of a wall that moves the mesh.
       */
      const MeshVelocity& getMeshVelocity() const
      {
        return m_meshVelocity;
      }

      /**
       * @brief Evaluates the motion of the mesh.
       * @tparam Point Point or integration point.
       * @param[in] x Point of the new mesh, also on its boundary.
       */
      template <class Point>
      Motion getMotion(const Point& x) const
      {
        const auto weights = m_scheme.getHistory();
        Motion motion{};
        Rodin::Math::SpatialVector<Real> displacement = m_step.get().getValue(x);
        Rodin::Math::SpatialMatrix<Real> gradient =
          Rodin::Variational::Jacobian(m_step.get()).getValue(x);
        displacement *= m_dt;
        gradient *= m_dt;
        motion.transport = Rodin::Math::SpatialVector<Real>::Zero(displacement.size());
        const auto last = displacement;
        const auto lastGradient = gradient;
        for (size_t k = 0; k < weights.size(); ++k)
        {
          if (k > 0)
          {
            const auto& past = m_displacements[k - 1];
            displacement = last + past.getValue(x);
            gradient = lastGradient + Rodin::Variational::Jacobian(past).getValue(x);
          }
          // A motion of unit duration: its velocity is the displacement.
          const Rodin::Examples::ALE::MeshStepGeometry geometry(gradient, 1);
          motion.ratios[k] = geometry.getVolumeRatio();
          motion.transport +=
            weights[k] / m_scheme.getMassStep() * geometry.getTransport(displacement);
        }
        return motion;
      }

    private:
      /// @brief Sets a field to a combination of the newest fields of a list.
      static void combine(Velocity& result, std::span<const Real> weights,
        const std::vector<Velocity>& fields)
      {
        result = fields[0];
        result *= weights[0];
        for (size_t k = 1; k < weights.size(); ++k)
          result.axpy(weights[k], fields[k]);
      }

      Run::BackwardDifferences m_scheme;
      std::reference_wrapper<const MeshVelocity> m_step;
      std::vector<Velocity> m_velocities; ///< The newest first.
      Velocity m_extrapolated;

      /// @brief Motion from @f$ \Omega^{n-k} @f$ to @f$ \Omega^n @f$, from k = 1 on.
      std::vector<MeshVelocity> m_displacements;
      MeshVelocity m_meshVelocity;
      Real m_dt = 0;
  };

  /**
   * @brief Forms of the convection of a step.
   *
   * The velocity of P2/P1 is solenoidal only against the pressures. The skew-symmetric
   * form keeps the energy then, but it is a source of momentum,
   * @f$ \frac{\rho}{2} \int (\nabla \cdot u^*)\, u @f$. A perturbation @f$ e @f$ of a
   * uniform flow @f$ U @f$ has the energy
   * @f$ \frac{\rho}{2} \|u\|^2 - \rho\, U \cdot \int u + \frac{\rho}{2} \|U\|^2 @f$, and
   * that source feeds it with
   * @f$ -\frac{\rho}{2} \int (\nabla \cdot e)(U \cdot e) @f$. Where the cells are too large
   * for the viscosity it can grow, and with an extrapolated @f$ u^* @f$ it does (Taylor-
   * Hood, CFD3 on an unstructured mesh). An iterate of FlowIterations.h in the place of
   * @f$ u^* @f$ stops it at a moderate Reynolds number of the cells. From a few hundreds on
   * the form itself is unstable, for any step, and needs the subscale of the divergence
   * too (ExactFlowTest).
   */
  enum class ConvectionForm
  {
    SkewSymmetric, ///< With half the divergence of @f$ u^* @f$. It gives no energy.
    Convective ///< Without it. Nothing bounds the energy of a large perturbation.
  };

  /**
   * @brief Galerkin coefficients of a step of @ref FlowHistory, for FlowIntegrator.h.
   *
   * With order one it is Rodin::Examples::Heart::GalerkinStep. OseenStep adds the
   * subscales to either of them.
   */
  template <class Velocity, class MeshVelocity>
  class MultistepGalerkinStep
  {
    public:
      using Real = Rodin::Real;

      /// @brief Dynamic viscosity as a function of the squared shear rate.
      using Viscosity = std::function<Real(Real)>;

      /**
       * @brief Binds the history, which is borrowed.
       * @param[in] history Last values of the flow.
       * @param[in] density Density.
       * @param[in] viscosity Viscosity law, taken at the extrapolated velocity.
       * @param[in] form Form of the convection.
       */
      MultistepGalerkinStep(const FlowHistory<Velocity, MeshVelocity>& history,
        Real density, Viscosity viscosity,
        ConvectionForm form = ConvectionForm::SkewSymmetric)
        : m_history(history),
          m_density(density),
          m_viscosity(std::move(viscosity)),
          m_form(form)
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Rodin::Geometry::Polytope& cell) const
      {
        const auto degree = m_history.get().getExtrapolated().getOrder(cell);
        assert(degree && *degree > 0);
        return 3 * *degree - 1;
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      Rodin::Examples::Heart::FlowCoefficients<D> getCoefficients(
        const Rodin::Variational::IntegrationPoint& ip) const
      {
        const auto& history = m_history.get();
        const auto& extrapolated = history.getExtrapolated();
        const auto u = extrapolated.getValue(ip);
        const auto gradient = Rodin::Variational::Jacobian(extrapolated).getValue(ip);
        const auto w = history.getMeshVelocity().getValue(ip);
        const auto motion = history.getMotion(ip);
        const auto weights = history.getScheme().getHistory();
        const Real inertia = m_density / history.getScheme().getMassStep();

        Rodin::Examples::Heart::FlowCoefficients<D> k;
        for (size_t i = 0; i < weights.size(); ++i)
        {
          const Real mass = inertia * weights[i] * motion.ratios[i];
          const auto old = history.getVelocity(i).getValue(ip);
          k.mass += mass;
          for (int c = 0; c < D; ++c)
            k.source(c) += mass * old(c);
        }
        k.viscosity =
          m_viscosity(Rodin::Examples::Heart::getSquaredShearRate(gradient, D));
        for (int c = 0; c < D; ++c)
        {
          if (m_form == ConvectionForm::SkewSymmetric)
            k.mass += Real(0.5) * m_density * gradient(c, c);
          k.convection(c) = m_density * (u(c) - motion.transport(c));
          k.streamline(c) = u(c) - w(c);
        }
        return k;
      }

    private:
      std::reference_wrapper<const FlowHistory<Velocity, MeshVelocity>> m_history;
      Real m_density;
      Viscosity m_viscosity;
      ConvectionForm m_form;
  };

  /**
   * @brief Transport @f$ \hat w @f$ of the mesh as a function, for the boundary terms.
   *
   * It plays the part of @ref meshTransport in a step of @ref FlowHistory, and also
   * reports the order of the mesh velocity.
   */
  template <class Velocity, class MeshVelocity>
  class MultistepTransport final
    : public Rodin::Variational::VectorFunctionBase<Rodin::Real,
        MultistepTransport<Velocity, MeshVelocity>>
  {
    public:
      /// @brief Parent class type.
      using Parent = Rodin::Variational::VectorFunctionBase<Rodin::Real,
        MultistepTransport<Velocity, MeshVelocity>>;

      /// @brief Binds the history, which is borrowed.
      explicit MultistepTransport(const FlowHistory<Velocity, MeshVelocity>& history)
        : m_history(history)
      {}

      /// @brief Copy constructor.
      MultistepTransport(const MultistepTransport& other)
        : Parent(other),
          m_history(other.m_history)
      {}

      /// @brief Move constructor.
      MultistepTransport(MultistepTransport&& other)
        : Parent(std::move(other)),
          m_history(other.m_history)
      {}

      /// @brief Evaluates the transport at a point of the new mesh.
      Rodin::Math::SpatialVector<Rodin::Real> getValue(
        const Rodin::Geometry::Point& x) const
      {
        return m_history.get().getMotion(x).transport;
      }

      /// @brief Returns the dimension of the space.
      size_t getDimension() const
      {
        return m_history.get()
          .getMeshVelocity()
          .getFiniteElementSpace()
          .getMesh()
          .getSpaceDimension();
      }

      /// @brief Returns the order of the mesh velocity.
      Rodin::Optional<size_t> getOrder(
        const Rodin::Geometry::Polytope& polytope) const noexcept
      {
        return m_history.get().getMeshVelocity().getOrder(polytope);
      }

      /// @brief Polymorphic copy.
      MultistepTransport* copy() const noexcept override
      {
        return new MultistepTransport(*this);
      }

    private:
      std::reference_wrapper<const FlowHistory<Velocity, MeshVelocity>> m_history;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ImplicitStep.h
 * @brief Steps of a generalized Newtonian fluid on a fixed mesh, for the integrators of
 *        FlowIntegrator.h.
 *
 * Both classes hold the volume terms of the momentum equation, so a program cannot
 * write a residual and a tangent that do not match. The pressure of the unknown, the
 * continuity equation and the boundary terms stay in the program.
 */
#ifndef COPOS_FLOW_IMPLICITSTEP_H
#define COPOS_FLOW_IMPLICITSTEP_H

#include <cassert>
#include <cstddef>
#include <functional>

#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/CarreauYasuda.h"
#include "Copos/Flow/FlowIntegrator.h"
#include "Copos/Flow/SplitSubscales.h"

namespace Copos::Flow
{
  /**
   * @brief Newton step of backward Euler with convection and viscosity at the new time.
   *
   * The unknown is the correction @f$\delta u@f$ of the iterate @f$(u,p)@f$. With
   * @f$D=\tfrac12(\nabla u+\nabla u^T)@f$, the matrix is the derivative of the residual
   * @f[
   *   \int\rho\Bigl(\frac{u-u^n}{\Delta t}+(\nabla u)u+\tfrac12(\nabla\cdot u)u\Bigr)
   *     \cdot v+2\mu(\dot\gamma)\,D:\nabla v-p\,\nabla\cdot v\,dx
   * @f]
   * with respect to the velocity, and the load is the residual with the opposite sign.
   * The shear rate is @f$\dot\gamma=\sqrt{\dot\gamma_0^2+2D:D}@f$.
   *
   * @tparam Velocity Velocity field type.
   * @tparam Pressure Pressure field type.
   * @tparam Law Law for @ref getCarreauYasuda.
   */
  template <class Velocity, class Pressure, class Law>
  class ImplicitStep
  {
    public:
      /**
       * @brief Binds the borrowed state.
       * @param[in] u Iterate of the velocity.
       * @param[in] p Iterate of the pressure.
       * @param[in] old Velocity @f$u^n@f$.
       * @param[in] density Density.
       * @param[in] timeStep Step size.
       * @param[in] law Viscosity law.
       */
      ImplicitStep(const Velocity& u, const Pressure& p, const Velocity& old,
        Rodin::Real density, Rodin::Real timeStep, const Law& law)
        : m_velocity(u),
          m_pressure(p),
          m_old(old),
          m_density(density),
          m_timeStep(timeStep),
          m_law(law)
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Rodin::Geometry::Polytope& cell) const
      {
        const auto degree = m_velocity.get().getOrder(cell);
        assert(degree && *degree > 0);
        return 3 * *degree - 1;
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      Rodin::Examples::Heart::NewtonCoefficients<D> getCoefficients(
        const Rodin::Variational::IntegrationPoint& ip) const
      {
        using Rodin::Real;
        const auto u = m_velocity.get().getValue(ip);
        const auto old = m_old.get().getValue(ip);
        const auto gradient = Rodin::Variational::Jacobian(m_velocity.get()).getValue(ip);
        const Viscosity viscosity = getCarreauYasuda(
          m_law, Rodin::Examples::Heart::getSquaredShearRate(gradient, D));
        Real divergence = 0;
        for (int i = 0; i < D; ++i)
          divergence += gradient(i, i);

        Rodin::Examples::Heart::NewtonCoefficients<D> k;
        const Real inertia = m_density / m_timeStep;
        const Real half = Real(0.5) * m_density;
        k.mass = inertia + half * divergence;
        k.viscosity = viscosity.value;
        k.strainWeight = 8 * viscosity.derivative;
        k.divergenceSource = m_pressure.get().getValue(ip);
        for (int i = 0; i < D; ++i)
        {
          k.convection(i) = m_density * u(i);
          k.divergenceMass(i) = half * u(i);
          k.source(i) = inertia * (old(i) - u(i)) - half * divergence * u(i);
          for (int j = 0; j < D; ++j)
          {
            k.reaction(i, j) = m_density * gradient(i, j);
            k.source(i) -= k.reaction(i, j) * u(j);
            k.strain(i, j) = Real(0.5) * (gradient(i, j) + gradient(j, i));
            k.stress(i, j) = -2 * viscosity.value * k.strain(i, j);
          }
        }
        return k;
      }

    private:
      std::reference_wrapper<const Velocity> m_velocity;
      std::reference_wrapper<const Pressure> m_pressure;
      std::reference_wrapper<const Velocity> m_old;
      Rodin::Real m_density;
      Rodin::Real m_timeStep;
      Law m_law;
  };

  /**
   * @brief Backward Euler step with the convecting velocity and the viscosity of the last
   *        step.
   *
   * The unknown is the new velocity, and the momentum equation is linear in it.
   *
   * @tparam Velocity Velocity field type.
   * @tparam Law Law for @ref getCarreauYasuda.
   */
  template <class Velocity, class Law>
  class LaggedStep
  {
    public:
      /**
       * @brief Binds the borrowed state.
       * @param[in] old Velocity @f$u^n@f$.
       * @param[in] density Density.
       * @param[in] timeStep Step size.
       * @param[in] law Viscosity law.
       */
      LaggedStep(
        const Velocity& old, Rodin::Real density, Rodin::Real timeStep, const Law& law)
        : m_old(old),
          m_density(density),
          m_timeStep(timeStep),
          m_law(law)
      {}

      /// @brief Returns an order exact for the inertial terms on affine cells.
      size_t getOrder(const Rodin::Geometry::Polytope& cell) const
      {
        const auto degree = m_old.get().getOrder(cell);
        assert(degree && *degree > 0);
        return 3 * *degree - 1;
      }

      /// @brief Evaluates the coefficients at an integration point.
      template <int D>
      Rodin::Examples::Heart::FlowCoefficients<D> getCoefficients(
        const Rodin::Variational::IntegrationPoint& ip) const
      {
        using Rodin::Real;
        const auto u = m_old.get().getValue(ip);
        const auto gradient = Rodin::Variational::Jacobian(m_old.get()).getValue(ip);

        Rodin::Examples::Heart::FlowCoefficients<D> k;
        const Real inertia = m_density / m_timeStep;
        k.mass = inertia;
        k.viscosity = getCarreauYasuda(
          m_law, Rodin::Examples::Heart::getSquaredShearRate(gradient, D))
                        .value;
        for (int i = 0; i < D; ++i)
        {
          k.mass += Real(0.5) * m_density * gradient(i, i);
          k.convection(i) = m_density * u(i);
          k.source(i) = inertia * u(i);
        }
        return k;
      }

    private:
      std::reference_wrapper<const Velocity> m_old;
      Rodin::Real m_density;
      Rodin::Real m_timeStep;
      Law m_law;
  };
}

#endif

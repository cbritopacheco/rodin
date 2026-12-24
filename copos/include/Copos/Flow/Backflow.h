/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_FLOW_BACKFLOW_H
#define COPOS_FLOW_BACKFLOW_H

/**
 * @file Backflow.h
 * @brief The entering part of a flux, which stabilizes open boundaries.
 */

#include <memory>
#include <utility>

#include <Rodin/Variational.h>

namespace Copos::Flow
{
  /**
   * @brief Speed at which a fluid enters the domain, @f$\max(-c\cdot n, 0)@f$.
   *
   * The convective form with the Temam term,
   * @f[
   *   \rho\,((c\cdot\nabla)u, v) + \tfrac{\rho}{2}\,((\nabla\cdot c)\,u, v),
   * @f]
   * leaves for @f$v = u@f$ the flux
   * @f$\frac{\rho}{2}\int_\Gamma (c\cdot n)\,|u|^2@f$. It takes energy out where
   * the fluid leaves and brings it in, without a bound, where it enters. Adding
   * @f$\frac{\rho}{2}\int_\Gamma \max(-c\cdot n, 0)\,u\cdot v@f$ cancels exactly
   * the second part. The rule depends on the sign of the flux alone, so it is
   * the same on every boundary under a prescribed pressure: the inlets as much
   * as the outlets.
   *
   * The cancellation is exact only if the quadrature is. The function reports
   * the polynomial order of @f$c\cdot n@f$, which it equals on a face where the
   * fluid enters, so that the integral takes the order of the whole product:
   * @f$3K@f$ for velocities of degree @f$K@f$. A maximum reports no order, and
   * the integral would then take @f$2K@f$, with which some modes of a face with
   * a non-uniform profile keep part of the energy that they bring in.
   *
   * @tparam NormalFlux Type of @f$c\cdot n@f$.
   */
  template <class NormalFlux>
  class EnteringSpeed final
    : public Rodin::Variational::RealFunctionBase<EnteringSpeed<NormalFlux>>
  {
    public:
      /// @brief Parent class type.
      using Parent = Rodin::Variational::RealFunctionBase<EnteringSpeed<NormalFlux>>;

      /// @brief The maximum that gives the value.
      using MaxType =
        decltype(Rodin::Variational::Max(-std::declval<const NormalFlux&>(), 0.0));

      /**
       * @brief Builds the entering speed of a flux.
       * @param[in] flux Normal component of the velocity, outwards.
       */
      explicit EnteringSpeed(const NormalFlux& flux)
        : m_flux(flux.copy()),
          m_max(-flux, 0.0)
      {}

      /**
       * @brief Copy constructor.
       * @param[in] other Entering speed to copy.
       */
      EnteringSpeed(const EnteringSpeed& other)
        : Parent(other),
          m_flux(other.m_flux->copy()),
          m_max(other.m_max)
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Entering speed to move from.
       */
      EnteringSpeed(EnteringSpeed&& other)
        : Parent(std::move(other)),
          m_flux(std::move(other.m_flux)),
          m_max(std::move(other.m_max))
      {}

      /**
       * @brief Evaluates the entering speed.
       * @tparam Point Type of the point, geometric or of a quadrature.
       * @param[in] p Point of the boundary.
       * @return @f$\max(-c\cdot n, 0)@f$ at the point.
       */
      template <class Point>
      Rodin::Real getValue(const Point& p) const
      {
        return m_max.getValue(p);
      }

      /**
       * @brief Order of the flux, which the speed equals where the fluid enters.
       * @param[in] polytope Face of the boundary.
       * @return Polynomial order, empty when the one of the flux is unknown.
       */
      Rodin::Optional<size_t> getOrder(
        const Rodin::Geometry::Polytope& polytope) const noexcept
      {
        return m_flux->getOrder(polytope);
      }

      /**
       * @brief Gets the maximum that gives the value.
       * @return The expression, which a device can evaluate.
       */
      const MaxType& getMax() const
      {
        return m_max;
      }

      /**
       * @brief Polymorphic copy.
       * @return Pointer to a copy of this function.
       */
      EnteringSpeed* copy() const noexcept override
      {
        return new EnteringSpeed(*this);
      }

    private:
      std::unique_ptr<NormalFlux> m_flux;
      MaxType m_max;
  };

  /**
   * @brief Builds the speed at which a fluid enters the domain.
   *
   * @tparam Velocity Type of the convecting velocity.
   * @tparam Normal Type of the normal.
   * @param[in] c Convecting velocity, relative to the mesh when it moves.
   * @param[in] n Outward unit normal.
   * @return The entering speed as a function on the boundary.
   */
  template <class Velocity, class Normal>
  auto entering(const Velocity& c, const Normal& n)
  {
    return EnteringSpeed(Rodin::Variational::Dot(c, n));
  }

  /**
   * @brief Builds the indicator of the points where a fluid enters: one where
   *        @f$u\cdot n<0@f$ and zero elsewhere.
   *
   * It is an expression and not a callable, so a device can evaluate it.
   *
   * @tparam Velocity Type of the velocity.
   * @tparam Normal Type of the normal.
   * @param[in] u Velocity.
   * @param[in] n Outward unit normal.
   * @return The indicator as a function on the boundary.
   */
  template <class Velocity, class Normal>
  auto enters(const Velocity& u, const Normal& n)
  {
    using namespace Rodin::Variational;
    // Square of a speed far below rounding, so that a fluid at rest gives zero.
    constexpr Rodin::Real Tiny = 1e-30;
    const auto flux = Dot(u, n);
    return Max(-flux, 0.0) / Sqrt(flux * flux + Tiny);
  }

  /**
   * @brief Derivative of the damped velocity @f$\max(-u\cdot n,0)\,u@f$.
   *
   * A Newton step convects with its own unknown @f$u@f$, so the damping has to
   * use that velocity too: with the one of the last step, an inflow that
   * accelerates brings in energy. In the direction @f$\delta u@f$ the
   * derivative is @f$\max(-u\cdot n,0)\,\delta u-(\delta u\cdot n)\,u@f$ where
   * the fluid enters and zero elsewhere.
   *
   * It declares no order: an integral that contains it needs the one of the
   * residual, @f$3K@f$.
   *
   * @tparam Velocity Type of the velocity.
   * @tparam Increment Type of the trial function.
   * @tparam Normal Type of the normal.
   * @param[in] u Velocity at the current iterate.
   * @param[in] du Trial function of the Newton correction.
   * @param[in] n Outward normal.
   * @return The derivative, a vector-valued function of the trial function.
   */
  template <class Velocity, class Increment, class Normal>
  auto enteringTangent(const Velocity& u, const Increment& du, const Normal& n)
  {
    using namespace Rodin::Variational;
    return entering(u, n) * du - enters(u, n) * Dot(du, n) * u;
  }
}

#endif

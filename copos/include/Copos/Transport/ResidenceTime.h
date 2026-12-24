/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_TRANSPORT_RESIDENCETIME_H
#define COPOS_TRANSPORT_RESIDENCETIME_H

/**
 * @file ResidenceTime.h
 * @brief One step of the age of the blood, d_t a + u . grad a = 1.
 */

#include <cstddef>

#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

namespace Copos::Transport
{
  /**
   * @brief Degree of the product of two P1 functions.
   *
   * The coefficients below are callables, which declare no degree, so each
   * integral states this one: the mass of a and that of its history must use
   * the same points. With a single point on the history a constant age still
   * cancels, but a gradient leaves a diffusion of size h^2/dt.
   */
  inline constexpr std::size_t ResidenceOrder = 2;

  /// @brief The integral with the rule of the residence time.
  template <class Integral>
  Integral withResidenceOrder(Integral integral)
  {
    integral.setOrder(ResidenceOrder);
    return integral;
  }

  /**
   * @brief (a - history)/dt + u . grad a = 1 with SUPG, dt = massStep().
   *
   * The history is a^n, or the combination of BDF2. Everything is read when the
   * form is assembled, so the form is built once; the fields have to outlive
   * it.
   *
   * Where fluid enters through an outlet, it carries an age given there; the
   * upwind pair of that condition takes the same rule, withResidenceOrder.
   *
   * @param[in] a Trial function.
   * @param[in] b Test function.
   * @param[in] massStep Returns the denominator of the mass term.
   * @param[in] tau Stabilisation time at a point.
   */
  template <class Trial, class Test, class Velocity, class History, class MassStep,
    class Tau>
  auto residenceTime(const Trial& a, const Test& b, const Velocity& u,
    const History& history, const MassStep& massStep, const Tau& tau)
  {
    using namespace Rodin::Variational;
    using Rodin::Geometry::Point;
    const RealFunction rate([massStep](const Point&) { return 1.0 / massStep(); });
    const RealFunction known([massStep, &history](const Point& p) {
      return 1.0 + history.getValue(p) / massStep();
    });
    const RealFunction weight([tau](const Point& p) { return tau(p); });
    const auto transport = rate * a + Dot(u, Grad(a));
    const auto stream = weight * Dot(u, Grad(b));
    return withResidenceOrder(Integral(transport, b)) +
      withResidenceOrder(Integral(transport, stream)) -
      withResidenceOrder(Integral(known, b)) -
      withResidenceOrder(Integral(known, stream));
  }
}

#endif

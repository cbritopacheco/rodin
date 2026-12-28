/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FlowIterations.h
 * @brief Iterations of the convection and of the subscales in a step of FlowHistory.
 *
 * A step of FlowHistory is linear: it convects with the velocity extrapolated to the new
 * time. That is of the order of the scheme, and the energy is bounded for any step, but
 * the error is that of @f$ \Delta t^2 \partial_{tt} u @f$ in the convecting velocity. In
 * a wake with a step of a few hundredths of the period it changes the rhythm of the
 * vortices. Two cures:
 *
 * - **Picard**: the step is solved again with the last iterate as the convecting
 *   velocity. The convection stays skew-symmetric in each solve.
 * - **Newton** (Rodin::Examples::Heart::NewtonStep): the convection is linearised about
 *   the convecting velocity. The first solve, about the extrapolated velocity, leaves an
 *   error in the square of the extrapolation, @f$ O(\Delta t^4) @f$, for the price of the
 *   linear step. In return its new term @f$ (u \cdot \nabla u^k, u) @f$ has no sign, and
 *   only the converged step has the bound of the energy. With one solve P2/P1 blew up from
 *   a Courant number of six on (StabilizedFlowEnergyTest).
 *
 * The same loop can refresh the projections of the subscales, see SplitSubscales.h.
 */
#ifndef COPOS_FLOW_FLOWITERATIONS_H
#define COPOS_FLOW_FLOWITERATIONS_H

#include <cstddef>

#include <Rodin/Types.h>

namespace Copos::Flow
{
  /// @brief How a step repeats its solve. By default it is the linear step.
  struct FlowIterations
  {
    /// @brief Largest number of solves in a step.
    std::size_t maximum = 1;

    /// @brief Relative change of the coefficients of the velocity that ends them.
    Rodin::Real tolerance = 1e-6;

    /// @brief Linearises the convection as Newton. It is Picard otherwise.
    bool isNewton = false;

    /// @brief Takes the projections of the subscales from the iterate too.
    bool updatesProjections = false;
  };

  /// @brief What the iterations of a step did.
  struct FlowReport
  {
    std::size_t iterations = 0; ///< Number of solves.
    Rodin::Real change = 0;     ///< Last relative change of the velocity.
  };

  /**
   * @brief Prepares another solve of a step about its last iterate.
   *
   * A coupling that solves the flow several times in a step calls it before each solve but
   * the first, and SplitSubscales::setTransport after it. The convection is then as
   * converged as the coupling, without more solves.
   *
   * @tparam History Type of FlowHistory.
   * @tparam Subscales Type of SplitSubscales.
   * @tparam Velocity Type of the velocity.
   * @tparam Pressure Type of the pressure.
   * @param[in] iterations Tells whether the projections change.
   * @param[in,out] history Last values of the flow. It receives the iterate.
   * @param[in,out] subscales Stabilization, with the parameters of the last solve.
   * @param[in] u Velocity of the last solve.
   * @param[in] p Pressure of the last solve.
   */
  template <class History, class Subscales, class Velocity, class Pressure>
  void takeIterate(const FlowIterations& iterations, History& history,
    Subscales& subscales, const Velocity& u, const Pressure& p)
  {
    if (iterations.updatesProjections)
      subscales.iterate(u, p, history.getMeshVelocity());
    history.setIterate(u);
  }

  /**
   * @brief Solves a step until the velocity that convects is the one it returns.
   *
   * On return the parameters of the subscales, their projections and
   * FlowHistory::getExtrapolated are those of the last solve, as SplitSubscales::advance
   * needs.
   *
   * @tparam History Type of FlowHistory, after its `beginStep`.
   * @tparam Subscales Type of SplitSubscales.
   * @tparam Velocity Type of the velocity.
   * @tparam Pressure Type of the pressure.
   * @tparam Solve Type of a callable without arguments.
   * @param[in] iterations Largest number of solves and tolerance.
   * @param[in,out] history Last values of the flow. It receives the iterates.
   * @param[in,out] subscales Stabilization.
   * @param[in] u Velocity that a solve gives.
   * @param[in] p Pressure that a solve gives.
   * @param[in] solve Assembles and solves the linear step, with coefficients that refer
   *            to @p history and @p subscales.
   * @return Number of solves and last change.
   */
  template <class History, class Subscales, class Velocity, class Pressure, class Solve>
  FlowReport iterateFlow(const FlowIterations& iterations, History& history,
    Subscales& subscales, const Velocity& u, const Pressure& p, const Solve& solve)
  {
    FlowReport report;
    while (true)
    {
      subscales.setTransport(history.getExtrapolated(), history.getMeshVelocity());
      solve();
      ++report.iterations;
      if (iterations.maximum <= 1)
        return report;
      Velocity difference(u);
      difference -= history.getExtrapolated();
      const Rodin::Real size = u.norm();
      report.change = size > 0 ? difference.norm() / size : 0;
      if (report.iterations >= iterations.maximum || report.change < iterations.tolerance)
      {
        return report;
      }
      takeIterate(iterations, history, subscales, u, p);
    }
  }
}

#endif

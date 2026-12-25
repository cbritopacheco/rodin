/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Windkessel.h
 * @brief Small vessels after an outlet: two tubes and a compliance between them.
 */
#ifndef COPOS_CORONARY_WINDKESSEL_H
#define COPOS_CORONARY_WINDKESSEL_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <utility>

#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/Math/RootFinding/NewtonRaphson.h>
#include <Rodin/Types.h>

#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Windkessel of an outlet, with blood that is not Newtonian.
   *
   * The proximal tube joins the outlet and the compliance @f$ C @f$. The distal tube
   * drains the compliance against the pressure of the muscle around it,
   * @f$ p_{im} = \alpha p_v @f$, with the pressure @f$ p_v @f$ of the ventricle:
   * @f[
   *   C (\dot p_c - \dot p_{im}) = Q - q_d(\max(p_c - p_{im}, 0)), \qquad
   *   p_{out} = p_c + \Delta p(Q) .
   * @f]
   * The pressure drop and the flow of a tube follow the Carreau-Yasuda law of the
   * blood.
   */
  struct Windkessel
  {
    using Real = Rodin::Real;

    Real Rp = 0.0;       ///< Radius of the proximal tube (m).
    Real Lp = 0.0;       ///< Length of the proximal tube (m).
    Real Rd = 0.0;       ///< Radius of the distal tube (m).
    Real Ld = 0.0;       ///< Length of the distal tube (m).
    Real C = 5.0e-11;    ///< Compliance (m^3/Pa).
    Real pc = 10500.0;   ///< Pressure of the compliance (Pa).
    Real pout = 11000.0; ///< Pressure of the outlet (Pa).

    /// @brief Part of the pressure of the ventricle that the muscle transmits.
    static constexpr Real Transmission = 0.7;

    /**
     * @brief Advances one time step with the implicit Euler scheme.
     *
     * A pressure whose equation has no solution keeps its value and gives a warning.
     *
     * @param[in] blood Law of the blood.
     * @param[in] pv Pressure of the ventricle at the end of the step (Pa).
     * @param[in] pvOld Pressure of the ventricle at the start of the step (Pa).
     * @param[in] Q Flow of the outlet (m^3/s).
     * @param[in] dt Time step (s).
     */
    void advance(const Rodin::Examples::Heart::BloodRheology& blood, Real pv,
      Real pvOld, Real Q, Real dt)
    {
      const Real cap = C / dt;
      const Real pcOld = pc;
      const Real pim = Transmission * pv;
      const Real qim = C * (Transmission * (pv - pvOld) / dt);

      const auto residual = [&](Real x) -> std::pair<Real, Real> {
        const auto [qd, dqd] = flow(blood, std::max(x - pim, Real(0.0)), Ld, Rd);
        return {cap * (x - pcOld) - qim + qd - Q, cap + (x > pim ? dqd : Real(0.0))};
      };

      Real span = std::abs(Q) / cap + BracketPad;
      Real lo = std::min(pcOld, pv) - span;
      Real hi = std::max(pcOld, pv) + span;
      for (int k = 0;
           k < MaxBracketIterations && residual(lo).first * residual(hi).first > 0.0;
           ++k)
      {
        span *= 2.0;
        lo = std::min(pcOld, pv) - span;
        hi = std::max(pcOld, pv) + span;
      }
      if (residual(lo).first * residual(hi).first > 0.0)
        std::cerr << "Warning: no interval holds the pressure of a compliance.\n";
      else if (const auto root = makeNewton().solve(residual, pcOld, lo, hi))
        pc = *root;
      else
        std::cerr << "Warning: the pressure of a compliance did not converge.\n";

      pout = pc + pressureDrop(blood, Q, pout - pc);
    }

    /**
     * @brief Returns the resistance of the proximal tube after a step.
     * @param[in] blood Law of the blood.
     * @param[in] Q Flow of the outlet in the step (m^3/s).
     * @return Pressure drop over the flow (Pa s/m^3). Almost without flow, the
     *         resistance of the blood at rest.
     */
    Real getResistance(const Rodin::Examples::Heart::BloodRheology& blood, Real Q) const
    {
      constexpr Real SmallFlow = 1.0e-10;
      return std::abs(Q) > SmallFlow ? std::abs((pout - pc) / Q)
                                     : getResistanceAtRest(blood, Lp, Rp);
    }

    private:
      /// @brief Largest number of times that a search interval grows.
      static constexpr int MaxBracketIterations = 100;

      /// @brief First margin of the interval of the pressure of the compliance (Pa).
      static constexpr Real BracketPad = 1000.0;

      /// @brief Smallest first bound of a pressure drop (Pa).
      static constexpr Real SmallestDrop = 1.0;

      /// @brief Flow without pressure drop (m^3/s).
      static constexpr Real ZeroFlow = 1.0e-16;

      /// @brief Returns the solver of the scalar equations.
      static Rodin::Math::RootFinding::NewtonRaphson<Real> makeNewton()
      {
        constexpr Real AbsoluteTolerance = 1.0e-10;
        constexpr Real RelativeTolerance = 1.0e-9;
        constexpr Real StepTolerance = 1.0e-12;
        constexpr int MaxIterations = 50;
        return {AbsoluteTolerance, RelativeTolerance, StepTolerance, MaxIterations};
      }

      /**
       * @brief Returns the resistance of a tube to a very slow flow (Poiseuille).
       * @param[in] blood Law of the blood.
       * @param[in] length Length of the tube (m).
       * @param[in] radius Radius of the tube (m).
       * @return Resistance (Pa s/m^3).
       */
      static Real getResistanceAtRest(
        const Rodin::Examples::Heart::BloodRheology& blood, Real length, Real radius)
      {
        return 8.0 * blood.mu0 * length /
          (std::numbers::pi_v<Real> * std::pow(radius, 4.0));
      }

      /**
       * @brief Evaluates the flow in a tube.
       * @param[in] blood Law of the blood.
       * @param[in] drop Pressure drop (Pa).
       * @param[in] length Length of the tube (m).
       * @param[in] radius Radius of the tube (m).
       * @return Flow and its derivative with respect to the pressure drop.
       */
      static std::pair<Real, Real> flow(
        const Rodin::Examples::Heart::BloodRheology& blood, Real drop, Real length,
        Real radius)
      {
        const struct
        {
          Real mu_0, mu_Inf, lambda, n, yasuda;
        } law{blood.mu0, blood.muInf, blood.lambda, blood.n, blood.yasuda};
        return Rodin::Heart::CCMLC2014::Physics::Rheology::CarreauYasuda::flowLaw(
          drop, length, radius, getResistanceAtRest(blood, length, radius), law);
      }

      /**
       * @brief Finds the pressure drop of the proximal tube for a flow.
       * @param[in] blood Law of the blood.
       * @param[in] Q Flow (m^3/s).
       * @param[in] guess Pressure drop to start with (Pa).
       * @return Pressure drop, with the sign of the flow (Pa).
       */
      Real pressureDrop(
        const Rodin::Examples::Heart::BloodRheology& blood, Real Q, Real guess) const
      {
        if (std::abs(Q) < ZeroFlow)
          return 0.0;
        const Real sign = (Q >= 0.0) ? 1.0 : -1.0;
        const auto residual = [&](Real x) -> std::pair<Real, Real> {
          const auto [q, dq] = flow(blood, sign * x, Lp, Rp);
          return {sign * q - std::abs(Q), dq};
        };
        Real hi = std::max<Real>(std::abs(guess), SmallestDrop);
        for (int k = 0; k < MaxBracketIterations && residual(hi).first < 0.0; ++k)
          hi *= 2.0;
        const auto root =
          makeNewton().solve(residual, std::min(std::abs(guess), hi), 0.0, hi);
        if (!root)
        {
          std::cerr << "Warning: the pressure drop of the flow " << Q
                    << " did not converge.\n";
          return sign * hi;
        }
        return sign * *root;
      }
  };
}

#endif

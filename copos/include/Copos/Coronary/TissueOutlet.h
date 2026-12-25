/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TissueOutlet.h
 * @brief Small vessels after an outlet, inside the poroelastic tissue.
 */
#ifndef COPOS_CORONARY_TISSUEOUTLET_H
#define COPOS_CORONARY_TISSUEOUTLET_H

#include <algorithm>
#include <cmath>
#include <iostream>

#include <Rodin/Types.h>

#include "Copos/Coronary/TubeViscosity.h"

namespace Copos::Coronary
{
  /**
   * @brief Compartment of the small vessels after an outlet.
   *
   * The arterioles bring the flow @f$ Q @f$ of the outlet to a compartment of
   * compliance @f$ C @f$ and the venules drain it into the tissue of pressure
   * @f$ p_f @f$. The transmural pressure @f$ p_{tm} = p_c - p_f @f$ obeys
   * @f[
   *   C \dot p_{tm} = Q - q_v, \qquad
   *   q_v = \max(p_{tm}, 0) / (R_v \Phi_v) .
   * @f]
   * Without transmural pressure the venules collapse (Starling). The factors
   * @f$ \Phi = \mu_{ap} / \mu_N @f$ correct the resistances, given at the viscosity
   * @f$ \mu_N @f$, for the shear rate of each limb.
   */
  struct TissueOutlet
  {
    using Real = Rodin::Real;

    Real ptm = 0.0;    ///< Transmural pressure, the unknown (Pa).
    Real pc = 0.0;     ///< Pressure of the compartment, the datum of the outlet (Pa).
    Real qv = 0.0;     ///< Flow of the venules into the tissue (m^3/s).
    Real Ra = 0.0;     ///< Resistance of the arterioles (Pa s/m^3).
    Real Rv = 0.0;     ///< Resistance of the venules (Pa s/m^3).
    Real C = 0.0;      ///< Compliance (m^3/Pa).
    Real area = 0.0;   ///< Area of the outlet (m^2).
    Real q0 = 0.0;     ///< Flow at rest (m^3/s).
    Real gammaA = 0.0; ///< Shear rate at rest in the arterioles (1/s).
    Real gammaV = 0.0; ///< Shear rate at rest in the venules (1/s).
    Real phiA = 1.0;   ///< Viscosity factor of the arterioles.
    Real phiV = 1.0;   ///< Viscosity factor of the venules.
    Real vol = 0.0;    ///< Stored volume (m^3).

    /**
     * @brief Advances one time step with the implicit Euler scheme.
     *
     * Newton solves for the transmural pressure, with the viscosity factor of the
     * iteration before.
     *
     * @param[in] viscosity Apparent viscosity of the blood in a tube.
     * @param[in] muN Viscosity of the resistances (Pa s).
     * @param[in] pf Pressure of the tissue at the end of the step (Pa).
     * @param[in] Q Flow of the outlet (m^3/s).
     * @param[in] dt Time step (s).
     */
    void advance(const TubeViscosity& viscosity, Real muN, Real pf, Real Q, Real dt)
    {
      constexpr Real StepTolerance = 1.0e-9;
      constexpr int MaxIterations = 50;
      constexpr Real ZeroFlow = 1.0e-16;

      const auto factor = [&](Real q, Real shearAtRest) -> Real {
        const Real shear =
          (std::abs(q) < ZeroFlow) ? ZeroFlow : shearAtRest * std::abs(q) / q0;
        return viscosity(shear) / muN;
      };

      const Real old = ptm;
      bool converged = false;
      for (int it = 0; it < MaxIterations && !converged; ++it)
      {
        const Real conductance = 1.0 / (Rv * factor(qv, gammaV));
        const bool open = ptm > 0.0;
        qv = open ? ptm * conductance : 0.0;
        const Real residual = C * (ptm - old) / dt - Q + qv;
        const Real step = -residual / (C / dt + (open ? conductance : 0.0));
        ptm += step;
        converged = std::abs(step) < StepTolerance * (1.0 + std::abs(ptm));
      }
      if (!converged || !std::isfinite(ptm))
      {
        std::cerr
          << "Warning: the pressure of an outlet did not converge. It keeps the "
             "value of the step before.\n";
        ptm = old;
      }

      phiA = factor(Q, gammaA);
      phiV = factor(qv, gammaV);
      qv = (ptm > 0.0) ? ptm / (Rv * phiV) : 0.0;
      pc = ptm + pf;
      vol = C * std::max<Real>(ptm, 0.0);
    }
  };
}

#endif

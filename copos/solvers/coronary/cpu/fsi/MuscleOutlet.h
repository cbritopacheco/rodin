/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MuscleOutlet.h
 * @brief Small vessels after the outlets of a coronary tree, inside the muscle of the
 *        heart.
 */
#ifndef COPOS_CORONARY_CPU_FSI_MUSCLEOUTLET_H
#define COPOS_CORONARY_CPU_FSI_MUSCLEOUTLET_H

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

#include "ExplicitArtery.h"

#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Coronary/Ventricle.h"

namespace Copos::Coronary
{
  /// @brief Data of the small vessels of the whole tree, in SI units.
  struct MuscleVessels
  {
    using Real = Rodin::Real;

    Real viscosity = 0.0035; ///< Viscosity of the resistances (Pa s).
    Real compliance = 4e-10; ///< Compliance of all the outlets (m^3/Pa).
    Real venularPressureFraction = 0.13; ///< Part of the pressure drop in the venules.

    /// Part of the pressure of the ventricle that the muscle has.
    Real intramyocardialFraction = 0.7;
    Real rightAtrialPressure = 1800.0; ///< Pressure after the venules (Pa).
    Real arteriolarRadius = 25.0e-6; ///< Radius of the arterioles (m).
    Real arteriolarVelocity = 5.0e-3; ///< Velocity at rest in the arterioles (m/s).
    Real venularRadius = 30.0e-6; ///< Radius of the venules (m).
    Real venularVelocity = 3.0e-3; ///< Velocity at rest in the venules (m/s).

    /// Time that the blood needs to cross each limb (s). It only checks the data above.
    Real referenceTransitTime = 1.5;

    /**
     * @brief Warns when the time that the blood needs to cross a limb is not usual.
     *
     * The drop, the radius and the velocity of a limb give its length, and this gives the
     * time.
     *
     * @param[in] limb Name of the limb.
     * @param[in] drop Pressure drop (Pa).
     * @param[in] radius Radius of the vessels (m).
     * @param[in] velocity Velocity at rest (m/s).
     */
    void checkTransit(
      const std::string& limb, Real drop, Real radius, Real velocity) const
    {
      const Real shearRate = 4.0 * velocity / radius;
      const Real length = radius * drop / (2.0 * viscosity * shearRate);
      const Real time = length / velocity;
      Rodin::Alert::Info() << "The blood crosses the " << limb << " in " << time << " s"
                           << Rodin::Alert::Raise;
      if (time < 0.5 * referenceTransitTime || time > 2.0 * referenceTransitTime)
      {
        Rodin::Alert::Warning()
          << "This time is far from " << referenceTransitTime
          << " s. The radius, the velocity and the pressure drop of the " << limb
          << " do not fit together." << Rodin::Alert::Raise;
      }
    }
  };

  /**
   * @brief Small vessels after an outlet, inside the muscle of the heart.
   *
   * The arterioles bring the flow @f$ Q @f$ to a compartment of compliance @f$ C @f$ and
   * the venules drain it to the right atrium. The muscle has the pressure
   * @f$ p_{im} @f$. The transmural pressure @f$ p_{tm} = p_c - p_{im} @f$ obeys
   * @f[
   *   C \dot p_{tm} = Q - q_v, \qquad
   *   q_v = (p_c - \max(p_{im}, p_{RA})) / (R_v \Phi_v) .
   * @f]
   * When the muscle has more pressure than the atrium, the venules without transmural
   * pressure collapse and @f$ q_v = 0 @f$ (Starling). The factors
   * @f$ \Phi = \mu_{ap} / \mu_N @f$ correct the resistances, given at the viscosity
   * @f$ \mu_N @f$, for the shear rate of each limb.
   */
  struct MuscleOutlet
  {
    using Real = Rodin::Real;

    Real ptm = 0.0; ///< Transmural pressure, the unknown (Pa).
    Real pc = 0.0; ///< Pressure of the compartment, the datum of the outlet (Pa).
    Real qv = 0.0; ///< Flow of the venules (m^3/s).
    Real Ra = 0.0; ///< Resistance of the arterioles (Pa s/m^3).
    Real Rv = 0.0; ///< Resistance of the venules (Pa s/m^3).
    Real C = 0.0; ///< Compliance (m^3/Pa).
    Real q0 = 0.0; ///< Flow at rest (m^3/s).
    Real gammaA = 0.0; ///< Shear rate at rest in the arterioles (1/s).
    Real gammaV = 0.0; ///< Shear rate at rest in the venules (1/s).
    Real phiA = 1.0; ///< Viscosity factor of the arterioles.
    Real phiV = 1.0; ///< Viscosity factor of the venules.

    /**
     * @brief Advances one time step with the implicit Euler scheme.
     *
     * Newton solves for the transmural pressure, with the viscosity factor of the
     * iteration before.
     *
     * @param[in] viscosity Apparent viscosity of the blood in a tube.
     * @param[in] data Viscosity of the resistances and pressure of the atrium.
     * @param[in] ventricle Pressure of the ventricle at the end of the step (Pa).
     * @param[in] Q Flow of the outlet (m^3/s).
     * @param[in] dt Time step (s).
     */
    void advance(const TubeViscosity& viscosity, const MuscleVessels& data,
      Real ventricle, Real Q, Real dt)
    {
      constexpr Real StepTolerance = 1.0e-9;
      constexpr int MaxIterations = 50;
      constexpr Real ZeroFlow = 1.0e-16;

      const auto factor = [&](Real q, Real shearAtRest) -> Real {
        const Real shear =
          (std::abs(q) < ZeroFlow) ? ZeroFlow : shearAtRest * std::abs(q) / q0;
        return viscosity(shear) / data.viscosity;
      };

      const Real pim = data.intramyocardialFraction * ventricle;
      const Real drain = std::max(pim, data.rightAtrialPressure);
      const auto isOpen = [&] { return pim <= data.rightAtrialPressure || ptm > 0.0; };

      const Real old = ptm;
      bool converged = false;
      for (int it = 0; it < MaxIterations && !converged; ++it)
      {
        const Real conductance = isOpen() ? 1.0 / (Rv * factor(qv, gammaV)) : 0.0;
        qv = conductance * (ptm + pim - drain);
        const Real residual = C * (ptm - old) / dt - Q + qv;
        const Real step = -residual / (C / dt + conductance);
        ptm += step;
        converged = std::abs(step) < StepTolerance * (1.0 + std::abs(ptm));
      }
      if (!converged)
        throw std::runtime_error("The pressure of an outlet did not converge.");

      pc = ptm + pim;
      phiA = factor(Q, gammaA);
      phiV = factor(qv, gammaV);
      qv = isOpen() ? (pc - drain) / (Rv * phiV) : 0.0;
    }
  };

  /**
   * @brief Prepares the outlets at rest.
   *
   * The pressure drop from the aorta to the right atrium divides between the arterioles
   * and the venules. The flow of an outlet grows with the cube of its radius (Murray).
   *
   * @param[in] data Data of the small vessels.
   * @param[in] flow Flow of the whole tree (m^3/s).
   * @param[in] viscosity Apparent viscosity of the blood in a tube.
   * @param[in] state Ventricle at the start.
   * @param[in] areas Area of each outlet (m^2).
   * @return Outlets in the steady state of their flow at rest.
   */
  inline std::map<Rodin::Geometry::Attribute, MuscleOutlet> makeOutlets(
    const MuscleVessels& data, Rodin::Real flow, const TubeViscosity& viscosity,
    const Ventricle::State& state,
    const std::map<Rodin::Geometry::Attribute, Rodin::Real>& areas)
  {
    using Rodin::Real;
    const Real drop = std::max<Real>(state.par - data.rightAtrialPressure, 1.0);
    const Real dropV = data.venularPressureFraction * drop;
    const Real dropA = (1.0 - data.venularPressureFraction) * drop;
    data.checkTransit(
      "arterioles", dropA, data.arteriolarRadius, data.arteriolarVelocity);
    data.checkTransit("venules", dropV, data.venularRadius, data.venularVelocity);

    const Real gammaA = 4.0 * data.arteriolarVelocity / data.arteriolarRadius;
    const Real gammaV = 4.0 * data.venularVelocity / data.venularRadius;
    const Real phiA = viscosity(gammaA) / data.viscosity;
    const Real phiV = viscosity(gammaV) / data.viscosity;
    const Real pim = data.intramyocardialFraction * state.pv;
    const Real ptm = data.rightAtrialPressure + dropV * phiV - pim;

    std::map<Rodin::Geometry::Attribute, MuscleOutlet> outlets;
    for (const auto& [label, share] : getMurrayShares(areas))
    {
      const Real q0 = flow * share;
      const MuscleOutlet& outlet = outlets[label] = {.ptm = ptm,
        .pc = ptm + pim,
        .qv = q0,
        .Ra = dropA / q0,
        .Rv = dropV / q0,
        .C = data.compliance * share,
        .q0 = q0,
        .gammaA = gammaA,
        .gammaV = gammaV,
        .phiA = phiA};
      Rodin::Alert::Info() << "Outlet " << label << ": area " << areas.at(label)
                           << " m^2, flow " << q0 << " m^3/s, resistances " << outlet.Ra
                           << " and " << outlet.Rv << " Pa s/m^3, compliance " << outlet.C
                           << " m^3/Pa, pressure " << outlet.pc << " Pa"
                           << Rodin::Alert::Raise;
    }
    return outlets;
  }

  /**
   * @brief Prepares the outlets with fixed resistances and the same flow in all of them.
   * @param[in] data Data of the small vessels.
   * @param[in] flow Flow of the whole tree (m^3/s).
   * @param[in] areas Area of each outlet (m^2).
   * @return Outlets with a transmural pressure of 1400 Pa.
   */
  inline std::map<Rodin::Geometry::Attribute, MuscleOutlet> makeEqualOutlets(
    const MuscleVessels& data, Rodin::Real flow,
    const std::map<Rodin::Geometry::Attribute, Rodin::Real>& areas)
  {
    const Rodin::Real count = static_cast<Rodin::Real>(areas.size());
    std::map<Rodin::Geometry::Attribute, MuscleOutlet> outlets;
    for (const auto& [label, area] : areas)
    {
      outlets[label] = {.ptm = 1400.0,
        .pc = 1400.0,
        .qv = flow / count,
        .Ra = 4.5e9,
        .Rv = 6.8e8,
        .C = data.compliance / count,
        .q0 = flow / count,
        .gammaA = 4.0 * data.arteriolarVelocity / data.arteriolarRadius,
        .gammaV = 4.0 * data.venularVelocity / data.venularRadius};
    }
    return outlets;
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WindkesselTest.cpp
 * @brief Checks the outlet of two tubes and a compliance against its exact solution.
 *
 * With Newtonian blood the tubes have the resistance of Poiseuille and the equation of
 * the compliance is linear, so a step of the implicit Euler scheme is known. The control
 * leaves out the pressure of the muscle around the vessels.
 */
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "Copos/Coronary/Windkessel.h"

using namespace Copos::Coronary;
using Rodin::Real;

namespace
{
  constexpr Real Viscosity = 4e-3;
  constexpr Real Flow = 5e-7;
  constexpr Real Step = 1e-2;
  constexpr Real VentricleOld = 2000;
  constexpr Real Ventricle = 6000;

  const Rodin::Examples::Heart::BloodRheology Newtonian{
    .mu0 = Viscosity, .muInf = Viscosity};

  Windkessel makeOutlet()
  {
    return {.Rp = 6e-4, .Lp = 2e-3, .Rd = 3e-4, .Ld = 2.5e-3, .C = 5e-11};
  }

  /// Resistance of a tube (Poiseuille).
  Real getResistance(Real length, Real radius)
  {
    return 8 * Viscosity * length / (std::numbers::pi_v<Real> * std::pow(radius, 4));
  }

  TEST(Windkessel, MakesTheExactStep)
  {
    Windkessel outlet = makeOutlet();
    const Real storage = outlet.C / Step;
    const Real drain = 1 / getResistance(outlet.Ld, outlet.Rd);
    const Real muscle = Windkessel::Transmission * Ventricle;
    const Real muscleOld = Windkessel::Transmission * VentricleOld;
    // C (pc - pim - pcOld + pimOld) / dt = Q - (pc - pim) / Rd
    const Real transmural =
      (storage * (outlet.pc - muscleOld) + Flow) / (storage + drain);

    outlet.advance(Newtonian, Ventricle, VentricleOld, Flow, Step);
    const Real pressure = muscle + transmural;
    EXPECT_NEAR(outlet.pc, pressure, 1e-6 * pressure);
    EXPECT_NEAR(outlet.pout, pressure + getResistance(outlet.Lp, outlet.Rp) * Flow,
      1e-6 * pressure);
    EXPECT_GT(std::abs(outlet.pc - transmural), 0.1 * pressure);
  }

  TEST(Windkessel, GivesTheResistanceOfPoiseuille)
  {
    Windkessel outlet = makeOutlet();
    const Real exact = getResistance(outlet.Lp, outlet.Rp);
    for (const Real flow : {Flow, -Flow, Real(0)})
    {
      outlet.advance(Newtonian, Ventricle, Ventricle, flow, Step);
      EXPECT_NEAR(outlet.getResistance(Newtonian, flow), exact, 1e-6 * exact);
    }
  }

  TEST(Windkessel, StopsWithoutSolution)
  {
    Windkessel outlet = makeOutlet();
    const Real nothing = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_THROW(outlet.advance(Newtonian, Ventricle, VentricleOld, nothing, Step),
      std::runtime_error);
  }
}

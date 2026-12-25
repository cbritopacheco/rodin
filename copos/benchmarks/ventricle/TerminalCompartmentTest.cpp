/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Terminal compartment of the 0D coronary bed.
 *
 * A Newtonian fluid with twice the reference viscosity doubles both resistances. The
 * pressure p of the compartment then solves, for a drop d,
 *
 *   C p' = (d - p) / (2 Ra) - max(p, 0) / (2 Rv),
 *
 * whose steps of backward Euler have a closed form. The control forgets the viscosity.
 */

#include <algorithm>
#include <cmath>

#include <gtest/gtest.h>

#include "Copos/Ventricle/PoroelasticLV0D.h"

using Copos::Coronary::TubeViscosity;
using Rodin::Real;
using Rodin::Examples::Heart::BloodRheology;
using Rodin::Examples::Heart::ZeroD::Compartment;

namespace
{
  /// @brief Relative error of the table of the viscosity.
  constexpr Real Tolerance = 1e-8;

  /// @brief Resistances of the artery and of the vein, and capacity.
  constexpr Real Ra = 3, Rv = 2, C = 0.5;

  /**
   * @brief Pressure after a step of backward Euler.
   * @param[in] p Pressure before the step.
   * @param[in] drop Pressure of the artery above that of the tissue.
   * @param[in] dt Time step.
   * @param[in] viscosity Viscosity divided by the reference one.
   * @return Pressure of the compartment above that of the tissue.
   */
  Real step(Real p, Real drop, Real dt, Real viscosity)
  {
    const Real source = C / dt * p + drop / (viscosity * Ra);
    const Real inflow = C / dt + 1 / (viscosity * Ra);
    return source / (source > 0 ? inflow + 1 / (viscosity * Rv) : inflow);
  }

  TEST(Copos_TerminalCompartment, StepsOfBackwardEuler)
  {
    constexpr Real External = 5, TimeStep = 0.4;
    Compartment bed{.Ra = Ra, .Rv = Rv, .C = C, .q0 = 1, .gammaA = 1, .gammaV = 1};
    BloodRheology thick;
    thick.mu0 = thick.muInf = 2 * bed.muN;
    const TubeViscosity table(thick);
    Real p = 0;
    // The last drop empties the compartment, and nothing leaves it: no blood comes
    // back from the vein.
    for (const Real drop : {12.0, 7.0, -60.0})
    {
      bed.update(table, drop + External, External, TimeStep);
      EXPECT_GT(std::abs(bed.ptm / step(p, drop, TimeStep, 1) - 1), 0.1);
      p = step(p, drop, TimeStep, 2);
      EXPECT_NEAR(bed.ptm, p, Tolerance);
      EXPECT_NEAR(bed.Q, (drop - p) / (2 * Ra), Tolerance);
      EXPECT_NEAR(bed.qv, std::max<Real>(p, 0) / (2 * Rv), Tolerance);
    }
    EXPECT_LT(p, 0);
    // A long step gives the steady flow through the two resistances in series.
    bed.update(table, 12 + External, External, 1e12);
    EXPECT_NEAR(bed.Q, 12 / (2 * (Ra + Rv)), Tolerance);
    EXPECT_NEAR(bed.qv, bed.Q, Tolerance);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Tube viscosity and terminal compartment of the 0D coronary bed.
 *
 * Viscosity. The apparent viscosity of a tube at the nominal shear rate G of its
 * flow is that of the fluid for a Newtonian one. For mu(g) = m g^(n - 1) it is
 *
 *   mu_ap(G) = m ((3 n + 1) / (4 n))^n G^(n - 1).
 *
 * The Carreau-Yasuda law is this one, with m = mu0 lambda^(n - 1), at rates far
 * above 1/lambda. The control changes the exponent by one percent.
 *
 * Compartment. A Newtonian fluid with twice the reference viscosity doubles both
 * resistances. The pressure p of the compartment then solves, for a drop d,
 *
 *   C p' = (d - p) / (2 Ra) - max(p, 0) / (2 Rv),
 *
 * whose steps of backward Euler have a closed form.
 */

#include <algorithm>
#include <cmath>

#include <gtest/gtest.h>

#include "Copos/Ventricle/PoroelasticLV0D.h"

using Rodin::Real;
using Rodin::Examples::Heart::BloodRheology;
using Rodin::Examples::Heart::ZeroD::Compartment;
using Rodin::Examples::Heart::ZeroD::WRMSTable;

namespace
{
  /// @brief Relative error of the quadrature and of the inversion of the table.
  constexpr Real Tolerance = 1e-8;

  /// @brief Law of a Newtonian fluid.
  BloodRheology newtonian(Real viscosity)
  {
    BloodRheology law;
    law.mu0 = law.muInf = viscosity;
    return law;
  }

  TEST(Copos_TerminalCompartment, ViscosityOfANewtonianFluid)
  {
    constexpr Real Viscosity = 0.004;
    const WRMSTable table(newtonian(Viscosity));
    for (const Real rate : {0.1, 37.0, 5000.0})
      EXPECT_NEAR(table(rate) / Viscosity, 1, Tolerance);
  }

  TEST(Copos_TerminalCompartment, ViscosityOfAPowerLaw)
  {
    BloodRheology law;
    law.n = 0.5;
    law.lambda = 1e8;
    law.mu0 = 1e4;
    law.muInf = 1e-12;
    const auto exact = [&](Real n, Real rate) {
      return law.mu0 * std::pow(law.lambda, law.n - 1) *
        std::pow((3 * n + 1) / (4 * n), n) * std::pow(rate, n - 1);
    };
    const WRMSTable table(law);
    for (const Real rate : {5.0, 50.0, 500.0})
    {
      EXPECT_NEAR(table(rate) / exact(law.n, rate), 1, Tolerance);
      EXPECT_GT(std::abs(table(rate) / exact(1.01 * law.n, rate) - 1), 1e-3);
    }
  }

  TEST(Copos_TerminalCompartment, StepsOfBackwardEuler)
  {
    constexpr Real Ra = 3, Rv = 2, C = 0.5, External = 5;
    Compartment bed{.Ra = Ra, .Rv = Rv, .C = C, .q0 = 1, .gammaA = 1, .gammaV = 1};
    const WRMSTable table(newtonian(2 * bed.muN));
    Real p = 0;
    // The last drop empties the compartment, and nothing leaves it: no blood comes
    // back from the vein.
    for (const Real drop : {12.0, 7.0, -60.0})
    {
      constexpr Real TimeStep = 0.4;
      bed.update(table, drop + External, External, TimeStep);
      const Real source = C / TimeStep * p + drop / (2 * Ra);
      const Real inflow = C / TimeStep + 1 / (2 * Ra);
      p = source / (source > 0 ? inflow + 1 / (2 * Rv) : inflow);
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

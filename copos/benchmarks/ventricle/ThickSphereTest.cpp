/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Inflation of a thick, incompressible neo-Hookean sphere.
 *
 * With W = mu/2 (I1 - 3) and the hoop stretches s_i and s_o of the inner and
 * outer surfaces, the pressure in the cavity is
 *
 *   p = mu (f(s_o) - f(s_i)),   f(s) = 2/s + 1/(2 s^4).
 *
 * The radial wall of PoroelasticWall_Radial must reach it with order 2 in the
 * number of cells. The control measures the stretch s_i at the mid surface, of
 * radius R0, as if the wall were thin: the error then stays, however fine the
 * cells. The wall has the thickness of a ventricle, 0.6 of its mid radius.
 */

#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include "Copos/Ventricle/SphericalWall.h"

using Rodin::Real;
using Copos::Ventricle::SphericalWall;

namespace
{
  constexpr Real Mu = 1.7;
  constexpr Real MidRadius = 1.0;
  constexpr Real Inner = MidRadius - 0.3;
  constexpr Real Outer = MidRadius + 0.3;

  /// @brief Stretches of the inner surface in the benchmark of the driver.
  constexpr std::array Stretches = {1.05, 1.15, 1.25};

  /// @brief Primitive of the difference of the principal stresses over mu.
  Real primitive(Real s)
  {
    return 2 / s + 1 / (2 * std::pow(s, 4));
  }

  /// @brief Exact pressure once the inner surface is at the given radius.
  Real exactPressure(Real innerRadius)
  {
    const Real outerRadius =
      std::cbrt(std::pow(innerRadius, 3) + std::pow(Outer, 3) - std::pow(Inner, 3));
    return Mu * (primitive(outerRadius / Outer) - primitive(innerRadius / Inner));
  }

  Real pressure(int cells, Real innerRadius)
  {
    return SphericalWall(Inner, Outer, cells)
      .inflationPressure(innerRadius, [](Real radial, Real hoop) {
        return SphericalWall::Stress{Mu * radial, Mu * hoop};
      });
  }

  TEST(Copos_ThickSphere, PressureIsOfSecondOrderInTheCells)
  {
    for (const Real stretch : Stretches)
    {
      const Real exact = exactPressure(stretch * Inner);
      Real coarse = std::abs(pressure(16, stretch * Inner) - exact);
      for (int cells = 32; cells <= 512; cells *= 2)
      {
        const Real fine = std::abs(pressure(cells, stretch * Inner) - exact);
        EXPECT_NEAR(std::log2(coarse / fine), 2, 0.02) << "stretch " << stretch;
        coarse = fine;
      }
      EXPECT_LT(coarse, 1e-5 * exact);
    }
  }

  TEST(Copos_ThickSphere, VolumeRatioOfAScaledWall)
  {
    const SphericalWall wall(Inner, Outer, 4);
    for (int c = 0; c < wall.cells(); ++c)
      EXPECT_NEAR(wall.volumeRatio(c, 2 * wall.node(c), 2 * wall.node(c + 1)), 8, 1e-13);
  }

  TEST(Copos_ThickSphere, StretchOfTheMidSurfaceDoesNotConverge)
  {
    for (const Real stretch : Stretches)
    {
      const Real exact = exactPressure(stretch * Inner);
      // The mid surface moves to stretch * R0, and the inner one with it.
      const Real innerRadius = std::cbrt(
        std::pow(stretch * MidRadius, 3) - std::pow(MidRadius, 3) + std::pow(Inner, 3));
      const Real coarse = std::abs(pressure(16, innerRadius) - exact);
      const Real fine = std::abs(pressure(512, innerRadius) - exact);
      EXPECT_GT(fine, 0.1 * exact) << "stretch " << stretch;
      EXPECT_NEAR(fine, coarse, 0.1 * coarse) << "stretch " << stretch;
    }
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

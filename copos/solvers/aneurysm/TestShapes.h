/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TestShapes.h
 * @brief Surfaces with exact solutions for the checks of the wall, and those solutions.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_TESTSHAPES_H
#define COPOS_SOLVERS_ANEURYSM_TESTSHAPES_H

#include <map>
#include <numbers>

#include "Copos/Aneurysm/ShellWall.h"

namespace Copos::Aneurysm::Test
{
  /**
   * @brief Half a sphere, open at its equator.
   *
   * It is the upper half of an octahedron whose triangles are cut in four a number of
   * times, with the new vertices on the sphere. The equator is the rim of an opening of
   * axis z, so the supports of the wall are the symmetry of a whole sphere.
   *
   * @param[in] radius Radius (m).
   * @param[in] level Times that the triangles are cut.
   * @param[in] region Region of every triangle.
   * @return Surface.
   */
  inline LumenSurface makeHemisphere(Real radius, int level, Region region)
  {
    LumenSurface s;
    s.points = {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, 1}};
    s.triangles = {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
    for (int l = 0; l < level; ++l)
    {
      std::map<std::pair<int, int>, int> middle;
      const auto getMiddle = [&](int a, int b) {
        const auto key = std::minmax(a, b);
        const auto found = middle.find(key);
        if (found != middle.end())
          return found->second;
        s.points.push_back((s.points[a] + s.points[b]).normalized());
        return middle[key] = static_cast<int>(s.points.size()) - 1;
      };
      std::vector<std::array<int, 3>> cut;
      for (const auto& [a, b, c] : s.triangles)
      {
        const int ab = getMiddle(a, b);
        const int bc = getMiddle(b, c);
        const int ca = getMiddle(c, a);
        cut.push_back({a, ab, ca});
        cut.push_back({ab, b, bc});
        cut.push_back({ca, bc, c});
        cut.push_back({ab, bc, ca});
      }
      s.triangles = std::move(cut);
    }
    static constexpr Real OnEquator = 1e-12;
    for (auto& point : s.points)
    {
      s.opening.push_back(std::abs(point(2)) < OnEquator ? 0 : -1);
      point *= radius;
    }
    s.region.assign(s.triangles.size(), region);
    s.axes = {Vector3(0, 0, -1)};
    return s;
  }

  /**
   * @brief A straight tube along z, open at both ends.
   * @param[in] radius Radius (m).
   * @param[in] length Length (m).
   * @param[in] around Vertices around the tube.
   * @param[in] along Rings of triangles along it.
   * @param[in] sacFrom Share of the length from which the triangles are sac, or more
   *            than one for none.
   * @return Surface.
   */
  inline LumenSurface makeTube(
    Real radius, Real length, int around, int along, Real sacFrom = 2.0)
  {
    LumenSurface s;
    for (int k = 0; k <= along; ++k)
    {
      for (int i = 0; i < around; ++i)
      {
        // Every other ring is turned half a step, so that the triangles are regular.
        const Real angle = 2 * std::numbers::pi * (i + 0.5 * (k % 2)) / around;
        s.points.emplace_back(
          radius * std::cos(angle), radius * std::sin(angle), length * k / along);
        s.opening.push_back(k == 0 ? 0 : (k == along ? 1 : -1));
      }
    }
    for (int k = 0; k < along; ++k)
    {
      for (int i = 0; i < around; ++i)
      {
        const int a = k * around + i;
        const int b = k * around + (i + 1) % around;
        const int c = a + around;
        const int d = b + around;
        if (k % 2 == 0)
        {
          s.triangles.push_back({a, b, c});
          s.triangles.push_back({b, d, c});
        }
        else
        {
          s.triangles.push_back({a, b, d});
          s.triangles.push_back({a, d, c});
        }
        const Region region = (k + 0.5) / along > sacFrom ? Region::Sac : Region::Artery;
        s.region.push_back(region);
        s.region.push_back(region);
      }
    }
    s.axes = {Vector3(0, 0, -1), Vector3(0, 0, 1)};
    return s;
  }

  /**
   * @brief Derivative of the energy of an incompressible wall in the stretch of a
   *        sphere, @f$ (\lambda^{-2}, \lambda, \lambda) @f$, or of a tube that keeps its
   *        length, @f$ (\lambda^{-1}, \lambda, 1) @f$.
   * @param[in] m Material.
   * @param[in] stretch Stretch @f$ \lambda @f$ of the circumference.
   * @param[in] isSphere Whether it is the sphere.
   * @return @f$ d \hat W / d \lambda @f$ (Pa).
   */
  inline Real getEnergySlope(const WallMaterial& m, Real stretch, bool isSphere)
  {
    const Real s2 = stretch * stretch;
    Real i1;
    Real i2;
    Real d1;
    Real d2;
    if (isSphere)
    {
      i1 = 1 / (s2 * s2) + 2 * s2;
      i2 = s2 * s2 + 2 / s2;
      d1 = -4 / (s2 * s2 * stretch) + 4 * stretch;
      d2 = 4 * s2 * stretch - 4 / (s2 * stretch);
    }
    else
    {
      i1 = i2 = 1 / s2 + s2 + 1;
      d1 = d2 = 2 * stretch - 2 / (s2 * stretch);
    }
    return (m.c10 + m.c11 * (i2 - 3)) * d1 + (m.c01 + m.c11 * (i1 - 3)) * d2;
  }

  /**
   * @brief Pressure that inflates an incompressible thick sphere or tube to an inner
   *        radius: @f$ p = \int_{\lambda_b}^{\lambda_a} \hat W' / (\lambda^n - 1) @f$
   *        with n = 3 for the sphere and 2 for the tube.
   * @param[in] m Material.
   * @param[in] inner Inner radius at rest (m).
   * @param[in] outer Outer radius at rest (m).
   * @param[in] inflated Inner radius once inflated (m).
   * @param[in] isSphere Whether it is the sphere.
   * @return Pressure (Pa).
   */
  inline Real getInflationPressure(
    const WallMaterial& m, Real inner, Real outer, Real inflated, bool isSphere)
  {
    const int n = isSphere ? 3 : 2;
    const Real outside =
      std::pow(std::pow(outer, n) - std::pow(inner, n) + std::pow(inflated, n), 1.0 / n);
    const Real from = outside / outer;
    const Real to = inflated / inner;
    static constexpr int Intervals = 2000; // of Simpson's rule
    const auto f = [&](Real s) {
      return getEnergySlope(m, s, isSphere) / (std::pow(s, n) - 1);
    };
    Real sum = f(from) + f(to);
    for (int k = 1; k < Intervals; ++k)
      sum += (k % 2 ? 4 : 2) * f(from + (to - from) * k / Intervals);
    return sum * (to - from) / (3 * Intervals);
  }

  /**
   * @brief Inner radius of an incompressible thick sphere or tube under a pressure.
   * @return Radius (m), by bisection of @ref getInflationPressure.
   */
  inline Real getInflatedRadius(
    const WallMaterial& m, Real inner, Real outer, Real pressure, bool isSphere)
  {
    Real low = inner * (1 + 1e-9);
    Real high = 3 * inner;
    static constexpr int Bisections = 80;
    for (int k = 0; k < Bisections; ++k)
    {
      const Real middle = 0.5 * (low + high);
      (getInflationPressure(m, inner, outer, middle, isSphere) < pressure ? low : high) =
        middle;
    }
    return 0.5 * (low + high);
  }
}

#endif

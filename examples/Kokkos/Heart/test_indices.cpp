/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// The wall indices and the sums of the cycle of AtriumThrombosis.cpp
// (rheology/indices.inc): OSI, ECAP and RRT of known stress histories, the
// area statistics and the flow of a made-up cycle.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

using Real = double;
#include "rheology/indices.inc"

static int failures = 0;

static void check(bool ok, const char* what, double got = 0, double want = 0)
{
  if (!ok)
  {
    ++failures;
    std::printf("  FAIL %-58s got %.6g want %.6g\n", what, got, want);
  }
  else
    std::printf("  ok   %-58s %.6g\n", what, got);
}

static bool near(Real a, Real b, Real tol = 1e-12)
{
  return std::fabs(a - b) <= tol * std::max(Real(1), std::fabs(b));
}

/// Means of tau_w(t) = f(t) over one period, as accumulateTawss() forms them.
template <class F>
static WallIndex history(F&& f, Real& tawss)
{
  const int n = 20000;
  Real net[3] = {0, 0, 0}, gross = 0;
  for (int k = 0; k < n; ++k)
  {
    Real t[3];
    f((k + 0.5) / n, t);
    for (int a = 0; a < 3; ++a)
      net[a] += t[a] / n;
    gross += std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]) / n;
  }
  tawss = gross;
  return wallIndex(net, gross, gross);
}

int main()
{
  const Real pi = std::acos(-1.0);
  Real tawss = 0;

  std::printf("Wall indices\n");
  // A steady stress does not oscillate.
  WallIndex w = history([](Real, Real t[3]) { t[0] = 0.3; t[1] = -0.4; t[2] = 0; }, tawss);
  check(near(w.osi, 0), "steady stress: OSI = 0", w.osi, 0);
  check(near(tawss, 0.5), "steady stress: TAWSS = |tau_w|", tawss, 0.5);
  check(near(w.rrt, 2), "steady stress: RRT = 1/TAWSS", w.rrt, 2);
  check(near(w.ecap, 0), "steady stress: ECAP = 0", w.ecap, 0);

  // A stress that reverses with zero mean oscillates fully.
  w = history([&](Real s, Real t[3]) { t[0] = 0.2 * std::sin(2 * pi * s); t[1] = t[2] = 0; },
    tawss);
  check(near(w.osi, 0.5, 1e-9), "reversing stress: OSI = 1/2", w.osi, 0.5);
  check(near(tawss, 0.4 / pi, 1e-6), "reversing stress: TAWSS = 2A/pi", tawss, 0.4 / pi);
  check(near(w.ecap, 0.5 * pi / 0.4, 1e-6), "reversing stress: ECAP = OSI/TAWSS", w.ecap,
    0.5 * pi / 0.4);
  check(w.rrt > 1e8, "reversing stress: RRT at its ceiling", w.rrt, 1e9);

  // A stress that turns around the normal has no net direction either.
  w = history(
    [&](Real s, Real t[3]) {
      t[0] = 0.1 * std::cos(2 * pi * s);
      t[1] = 0.1 * std::sin(2 * pi * s);
      t[2] = 0;
    },
    tawss);
  check(near(w.osi, 0.5, 1e-9), "rotating stress: OSI = 1/2", w.osi, 0.5);

  // Forward three quarters of the cycle, backward one: OSI = (1 - 1/2)/2.
  w = history([](Real s, Real t[3]) { t[0] = s < 0.75 ? 1.0 : -1.0; t[1] = t[2] = 0; }, tawss);
  check(near(w.osi, 0.25, 1e-9), "3/4 forward, 1/4 backward: OSI = 1/4", w.osi, 0.25);
  check(near(w.rrt, 2, 1e-9), "and RRT = 1/((1 - 2 OSI) TAWSS)", w.rrt, 2);

  // A wall that saw no stress.
  const Real none[3] = {0, 0, 0};
  w = wallIndex(none, 0, 0);
  check(w.osi == 0 && std::isfinite(w.ecap) && std::isfinite(w.rrt),
    "no stress: OSI = 0, ECAP and RRT finite", w.osi, 0);

  std::printf("Area statistics\n");
  // Values 1, 2, 3, 4 with areas 1, 1, 1, 7: mean 3.4, median and p90 at 4.
  auto s = areaStatistics({{3, 1}, {1, 1}, {4, 7}, {2, 1}});
  check(near(s[0], 3.4), "area mean", s[0], 3.4);
  check(near(s[1], 4), "area median", s[1], 4);
  check(near(s[2], 4), "90th percentile", s[2], 4);
  s = areaStatistics({{1, 5}, {2, 3}, {3, 2}});
  check(near(s[1], 1), "median at the half of the area", s[1], 1);
  check(near(s[2], 3), "90th percentile in the last tenth", s[2], 3);
  s = areaStatistics({});
  check(std::isnan(s[0]), "no samples: not a number");

  std::printf("Cycle\n");
  // 0.3 s closed, then 0.5 s open at 100 mL/s with the ventricle at 800 Pa.
  CycleSummary c;
  const Real dt = 1e-3;
  for (int k = 0; k < 800; ++k)
  {
    const bool open = k >= 300;
    c.add(dt, open, open ? 1e-4 : 0, 1200, 1000, open ? 800 : 12000, 2e-3);
  }
  check(near(c.time, 0.8, 1e-9), "time recorded", c.time, 0.8);
  check(near(c.outflow, 500 * 1e-4 * dt, 1e-9), "stroke volume (mL)", 1e6 * c.outflow, 50);
  check(near(c.open, 0.5, 1e-9), "time with the valve open", c.open, 0.5);
  check(near(c.ventricle / c.open, 800, 1e-9),
    "mean pressure of the ventricle while it fills", c.ventricle / c.open, 800);
  check(near(c.venous / c.time, 1200, 1e-9), "mean pressure of the veins", c.venous / c.time,
    1200);
  check(near(c.peak, 1e-4), "peak flow", c.peak, 1e-4);

  std::printf("%s (%d failures)\n", failures ? "FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

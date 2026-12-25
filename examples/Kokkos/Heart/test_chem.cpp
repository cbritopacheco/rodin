/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Behaviour of the volume reaction step of AtriumThrombosis.cpp in a well-mixed
// volume (ptagx/chemistry.inc, Kokkos stubbed out): positivity, the bistable
// threshold, the quasi-steady Xa route, the critical dose and the window.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
}
#include "ptagx/chemistry.inc"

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

/// 0D run of the reaction alone, with a fixed Xa source. out: P, T, G,
/// G_0 - G (what left the fibrinogen: M + F) and the peak of T.
static void run(const Chemistry& c, Real T0, Real dt, Real tEnd, Real source, Real out[5])
{
  Real s[NS] = {c.prothrombin0, T0, c.fibrinogen0, 0, 0};
  Real f = 0, conv = 0;
  const long n = std::lround(tEnd / dt);
  Real peak = 0;
  for (long k = 0; k < n; ++k)
  {
    c.react(s, f, conv, dt, source);
    if (s[1] > peak)
      peak = s[1];
  }
  out[0] = s[0];
  out[1] = s[1];
  out[2] = s[2];
  out[3] = s[4] + f;
  out[4] = peak;
}

int main()
{
  Chemistry c;
  const Real lambda = c.inhibition * c.antithrombin0;
  Real o[5];

  std::printf("PTAGX-c reaction step\n");
  std::printf("  k_a/(k_on A_0) = %.3f, T_th = %.2f nM\n",
    c.amplification / lambda, 1e6 * c.ignitionThreshold());

  // 1. Positivity and conservation for an absurd time step.
  run(c, 1e-3, 100.0, 1000.0, 1e-6, o);
  check(o[0] >= 0 && o[1] >= 0 && o[2] >= 0 && o[3] >= 0, "positive at dt = 100 s", o[1]);
  check(std::fabs(o[2] + o[3] - c.fibrinogen0) < 1e-15 * c.fibrinogen0,
    "G + M + F conserved at dt = 100 s", o[2] + o[3], c.fibrinogen0);

  // 2. The bistable threshold of the volume loop, with no Xa.
  const Real Tth = c.ignitionThreshold();
  run(c, 0.8 * Tth, 0.1, 600.0, 0, o);
  check(o[1] < 0.8 * Tth, "T below T_th decays", 1e6 * o[1]);
  run(c, 1.3 * Tth, 0.1, 600.0, 0, o);
  check(o[1] > c.burst, "T above T_th ignites", 1e6 * o[1]);

  // 3. A low Xa gives the quasi-steady T = kappa eps X/(k_on A_0) with
  //    X = source/k_dX, as long as it stays below the threshold.
  {
    // Only for T << K_A, where theta_X is still eps: at T ~ K_A the cofactor
    // has already multiplied the Xa route and the naive formula underestimates.
    const Real source = 1e-11;
    const Real X = source / c.xaDecay;
    const Real expected = c.xaRate * c.xaFloor * X / lambda;
    run(c, 0, 0.1, 2000.0, source, o);
    check(std::fabs(o[1] - expected) < 0.1 * expected,
      "T* = kappa eps X/(k_on A_0) for T << K_A", 1e6 * o[1], 1e6 * expected);
  }

  // 3b. The dose that ignites, by bisection. The naive condition
  //     kappa eps X/lambda > T_th overestimates it, because theta_X grows with
  //     T: this is the number that says what j_X has to reach.
  {
    Real low = 1e-12, high = 1e-8;
    for (int it = 0; it < 40; ++it)
    {
      const Real mid = std::sqrt(low * high);
      Real r[5];
      run(c, 0, 0.1, 3000.0, mid, r);
      (r[4] > c.burst ? high : low) = mid;
    }
    const Real Xc = high / c.xaDecay;
    const Real naive = Tth * lambda / (c.xaRate * c.xaFloor);
    std::printf("  critical source  %.3g mol m^-3 s^-1  (X_c = %.3g nM)\n", high,
      1e6 * Xc);
    std::printf("  naive X_c        %.3g nM  -> the cofactor lowers it %.1f times\n",
      1e6 * naive, naive / Xc);
    check(Xc < naive, "the cofactor lowers the critical dose", 1e6 * Xc, 1e6 * naive);
  }

  // 4. A dose whose quasi-steady T is above the threshold does ignite, and the
  //    answer is reached within a few 1/lambda: this is what sets the window.
  {
    // The critical dose of 3b, to the nearest decade below.
    const Real critical = 1.24e-10;
    run(c, 0, 0.1, 300.0, 10 * critical, o);
    check(o[1] > c.burst, "10 x the critical dose ignites within 300 s", 1e6 * o[1]);
    // How the time to ignite depends on the dose: it diverges at the critical
    // dose (critical slowing down), so a window is only enough away from it.
    std::printf("  time to reach 100 nM against the dose:\n");
    const Real multiple[] = {1.1, 1.5, 2, 3, 5, 10, 30, 100};
    for (Real f : multiple)
    {
      Real s[NS] = {c.prothrombin0, 0, c.fibrinogen0, 0, 0};
      Real fib = 0, conv = 0, t = -1;
      for (long k = 0; k < 60000; ++k)
      {
        c.react(s, fib, conv, 0.1, f * critical);
        if (s[1] >= c.burst)
        {
          t = 0.1 * (k + 1);
          break;
        }
      }
      std::printf("    %5.1f x critical -> %s\n", f,
        t > 0 ? (std::to_string(t) + " s").c_str() : "no ignition in 6000 s");
    }
  }

  // 5. The time step does not change the verdict: 0.1 s against 0.01 s.
  {
    const Real source = 3e-10;
    Real fine[5];
    run(c, 0, 0.01, 600.0, source, fine);
    run(c, 0, 0.10, 600.0, source, o);
    const Real error = std::fabs(o[1] - fine[1]) / (fine[1] + 1e-30);
    check(error < 0.05, "dt = 0.1 s within 5 % of dt = 0.01 s", error);
    Real coarse[5];
    run(c, 0, 1.00, 600.0, source, coarse);
    std::printf("       (dt = 1 s: %.3g nM)\n", 1e6 * coarse[1]);
  }

  // 6. The closure keeps the antithrombin in range.
  {
    Real s[NS] = {c.prothrombin0, 0, c.fibrinogen0, 0, 0};
    Real f = 0, conv = 0;
    Real minA = 1e30, maxA = -1e30;
    for (long k = 0; k < 6000; ++k)
    {
      c.react(s, f, conv, 0.1, 5e-9);
      const Real A = c.antithrombin0 - c.prothrombin0 + s[0] + s[1];
      if (A < minA)
        minA = A;
      if (A > maxA)
        maxA = A;
    }
    check(minA >= 0 && maxA <= c.antithrombin0 + 1e-12, "0 <= A <= A_0 along the run",
      minA, 0);
    check(s[0] + s[1] <= c.prothrombin0 + 1e-12, "P + T <= P_0 (no thrombin from nowhere)",
      s[0] + s[1], c.prothrombin0);
  }

  // 7. The Va cofactor: with eps = 1 the Xa route is ten times stronger.
  {
    Chemistry noCofactor = c;
    noCofactor.xaFloor = 1.0;
    const Real source = 1e-11; // low enough that neither ignites
    run(c, 0, 0.1, 2000.0, source, o);
    Real full[5];
    run(noCofactor, 0, 0.1, 2000.0, source, full);
    const Real ratio = full[1] / o[1];
    check(ratio > 8 && ratio < 13, "eps = 1 gives about 10 x the thrombin", ratio, 10);
  }

  std::printf("%s (%d failures)\n", failures ? "FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

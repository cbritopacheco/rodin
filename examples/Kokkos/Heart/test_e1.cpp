/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// E1 of the validation battery: the calibrated automated thrombogram (CAT),
// the reaction step of AtriumThrombosis.cpp (ptagx/chemistry.inc) in a
// well-mixed volume with no transport and no wall (chi = 0, phi_APC = 1).
//
// Tissue factor enters as a volume source of Xa, s_X = kappa_TF [TF], with
// kappa_TF = 0.5 1/s, a constant of the assay. The thrombogram gives the lag
// (thrombin at 1/6 of its peak, the convention of the Thrombinoscope), the
// peak and the ETP (int T dt) over 60 min.
//
//   E1a  5 pM: lag 1.4-3.7 min, peak 256-479 nM, ETP 1414-2658 nM min
//        (ELSA-Brasil 2022). Calibration of the lag, prediction of the rest.
//        Reported, not enforced: it is the finding of the battery.
//   E1b  1 pM: longer lag and lower peak than 5 pM. Enforced.
//   E1c  the same along the axis k_a + g(1 - eps) = 0.035 of eq. (28).
#include <cmath>
#include <cstdio>
#include <initializer_list>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x)
  {
    return std::sqrt(x);
  }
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

/// Turnover of TF-VIIa on FX in the assay, kappa_TF (1/s).
constexpr Real tissueFactorTurnover = 0.5;

struct Thrombogram
{
  Real lag = -1;  ///< min
  Real peak = 0;  ///< nM
  Real etp = 0;   ///< nM min
};

/// @param tf Tissue factor (mol/m^3). @param dt Time step (s).
static Thrombogram thrombogram(const Chemistry& c, Real tf, Real dt = 0.05)
{
  constexpr Real duration = 3600;
  const long steps = std::lround(duration / dt);
  Real s[NS] = {c.plasmaProthrombin(), 0, c.fibrinogen0, 0, 0};
  Real f = 0, conv = 0;
  Thrombogram g;
  // Two passes: the peak first, then the lag at a sixth of it.
  Real peak = 0;
  for (long k = 0; k < steps; ++k)
  {
    c.react(s, f, conv, dt, tissueFactorTurnover * tf);
    peak = std::fmax(peak, s[1]);
  }
  Real t[NS] = {c.plasmaProthrombin(), 0, c.fibrinogen0, 0, 0};
  f = conv = 0;
  for (long k = 0; k < steps; ++k)
  {
    c.react(t, f, conv, dt, tissueFactorTurnover * tf);
    if (g.lag < 0 && t[1] >= peak / 6)
      g.lag = (k + 1) * dt / 60;
    g.etp += 1e6 * t[1] * dt / 60;
  }
  g.peak = 1e6 * peak;
  return g;
}

/// Prints a thrombogram; with @p judge, against the ranges of E1a.
static void report(const char* label, const Thrombogram& g, bool judge = true)
{
  if (!judge)
  {
    std::printf("       %-10s lag %6.2f min      peak %7.1f nM      ETP %7.0f nM min\n",
      label, g.lag, g.peak, g.etp);
    return;
  }
  const bool lag = g.lag >= 1.4 && g.lag <= 3.7;
  const bool peak = g.peak >= 256 && g.peak <= 479;
  const bool etp = g.etp >= 1414 && g.etp <= 2658;
  std::printf(
    "       %-10s lag %6.2f min %-3s  peak %7.1f nM %-3s  ETP %7.0f nM min %s\n", label,
    g.lag, lag ? "in" : "OUT", g.peak, peak ? "in" : "OUT", g.etp, etp ? "in" : "OUT");
}

int main()
{
  constexpr Real picomolar = 1e-9; // mol/m^3
  std::printf("E1, calibrated automated thrombogram (0D)\n");

  Chemistry c;
  c.proteinC = false;
  const Thrombogram five = thrombogram(c, 5 * picomolar);
  const Thrombogram one = thrombogram(c, 1 * picomolar);
  std::printf(
    "  E1a, against ELSA-Brasil 2022 (lag 1.4-3.7, peak 256-479, ETP 1414-2658):\n");
  report("5 pM", five);
  report("1 pM", one, false);

  check(one.lag > five.lag, "E1b: the lag at 1 pM is longer than at 5 pM (min)", one.lag,
    five.lag);
  check(one.peak < five.peak, "E1b: the peak at 1 pM is lower than at 5 pM (nM)",
    one.peak, five.peak);
  const Thrombogram fine = thrombogram(c, 5 * picomolar, 0.005);
  check(std::fabs(fine.peak - five.peak) < 0.02 * fine.peak,
    "the thrombogram does not depend on dt (peak, dt = 0.05 vs 0.005)", five.peak,
    fine.peak);

  std::printf("  E1c, along the axis of eq. (28), 5 pM:\n");
  for (Real f : {0.0, 0.25, 0.5, 0.75, 0.9})
  {
    Chemistry a = c;
    a.setGain(0.035, f);
    char label[16];
    std::snprintf(label, sizeof(label), "f = %.2f", f);
    report(label, thrombogram(a, 5 * picomolar));
  }

  std::printf("%s (%d failures)\n", failures ? "FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

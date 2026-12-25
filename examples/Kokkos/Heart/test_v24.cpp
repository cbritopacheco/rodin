/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// What version 2.4 adds to the reaction step of ptagx/chemistry.inc, checked
// against the numbers of the v2.4 document (Kokkos stubbed out):
//   1. the finite anti-IIa binding: the table of section 06 (I = 34 nM,
//      K = 10 nM) and its bounds 0 <= B <= min(e, I);
//   2. the bench of section 20: closed reactor, fresh plasma, f = w = 0, a
//      constant Xa source of 0.0024957779 nM/s; crossings of C = G_0/2 and
//      F = G_0/2, max T, max d and F(120 s) of the control, the finite anti-IIa
//      (I/K = 3.4) and the anti-Xa (C_X/K_app = 2.5), against the Radau
//      reference of the document, and the order one in dt of section 21;
//   3. G + M + F = G_0 and A = A_0 - P_0 + P + T to rounding, at every step;
//   4. M1: with q_X = 0 (ideal anti-Xa) the thrombin can only fall;
//   5. k_p only moves the deposit: the conversion does not see it (section 20),
//      and precursor = false gives F = C (version 2.3).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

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
    std::printf("  FAIL %-60s got %.8g want %.8g\n", what, got, want);
  }
  else
    std::printf("  ok   %-60s %.8g\n", what, got);
}

constexpr Real nM = 1e-6; // mol/m^3

struct Bench
{
    Real tC = -1, tF = -1, maxT = 0, maxD = 0, F120 = 0, balance = 0, closure = 0;
};

/// The reactor of section 20 with the step dt, to 600 s.
static Bench reactor(const Chemistry& k, Real dt)
{
  const Real source = 0.0024957779257633671 * nM;
  Real c[NS] = {k.plasmaProthrombin(), 0, k.fibrinogen0, 0, 0};
  Real F = 0, C = 0, t = 0;
  Bench b;
  const Real half = k.fibrinogen0 / 2;
  const long n = std::lround(600 / dt);
  for (long s = 0; s < n; ++s)
  {
    const Real C0 = C, F0 = F;
    k.react(c, F, C, dt, source);
    t += dt;
    // Crossings, linear between steps as in section 21.
    if (b.tC < 0 && C >= half)
      b.tC = t - dt + dt * (half - C0) / (C - C0);
    if (b.tF < 0 && F >= half)
      b.tF = t - dt + dt * (half - F0) / (F - F0);
    b.maxT = std::max(b.maxT, c[1]);
    b.maxD = std::max(b.maxD, k.activeThrombin(c[1]));
    if (std::fabs(t - 120) < dt / 2)
      b.F120 = F;
    b.balance = std::max(b.balance, std::fabs(c[2] + c[4] + F - k.fibrinogen0));
    // The closure is built in; P + T <= P_0 is what it rests on.
    b.closure = std::max(b.closure, c[0] + c[1] - k.plasmaProthrombin());
  }
  return b;
}

int main()
{
  std::printf("1. Finite anti-IIa binding, I = 34 nM, K = 10 nM (section 06)\n");
  {
    Chemistry k;
    k.iiaTotal = 34 * nM;
    k.iiaKd = 10 * nM;
    const Real e[4] = {1, 10, 100, 292}, d[4] = {0.23, 2.72, 70.24, 259.26};
    for (int i = 0; i < 4; ++i)
    {
      char what[80];
      std::snprintf(what, sizeof what, "d(T = %g nM) (nM)", e[i]);
      const Real got = k.activeThrombin(e[i] * nM) / nM;
      check(std::fabs(got - d[i]) < 0.006, what, got, d[i]);
    }
    check(std::fabs(k.activeFraction(0) - 10.0 / 44) < 1e-15, "q(0) = K/(I + K)",
      k.activeFraction(0), 10.0 / 44);
    Real worst = 0;
    for (int i = 0; i <= 4000; ++i)
    {
      const Real T = std::pow(10.0, -12 + 10.0 * i / 4000); // 1e-12 to 1e-2 mol/m^3
      const Real dd = k.activeThrombin(T), B = T - dd;
      // Bounds of section 06 and the defining equation K B = (e - B)(I - B).
      if (B < -1e-30 || B > std::min(T, k.iiaTotal) * (1 + 1e-12) || dd < 0)
        worst = 1;
      worst = std::max(worst, std::fabs(k.iiaKd * B - dd * (k.iiaTotal - B)) /
        (k.iiaKd * std::max(B, 1e-30) + 1e-40));
    }
    check(worst < 1e-9, "0 <= B <= min(e, I) and K B = d (I - B), 1e-12..1e-2", worst);
    Chemistry none;
    check(none.activeThrombin(3e-4) == 3e-4, "no anti-IIa: d = T exactly");
  }

  std::printf("\n2. Reactor bench of section 20, step 0.001 s against Radau\n");
  {
    struct Case
    {
        const char* name;
        Real I, cx, tC, tF, maxT, maxD, F120;
    } cases[3] = {
      {"control", 0, 0, 59.30, 61.41, 311.77, 311.77, 7325.12},
      {"anti-IIa finite", 34, 0, 98.86, 101.47, 333.90, 300.99, 6474.41},
      {"anti-Xa", 0, 2.5, 109.07, 112.27, 40.17, 40.17, 4443.59},
    };
    for (const auto& cs : cases)
    {
      Chemistry k;
      k.setGain(0.035, 0);
      k.iiaTotal = cs.I * nM;
      k.iiaKd = 10 * nM;
      k.xaOccupancy = cs.cx;
      const Bench b = reactor(k, 1e-3);
      char what[96];
      std::snprintf(what, sizeof what, "%s: t at C = G_0/2 (s)", cs.name);
      check(std::fabs(b.tC - cs.tC) < 0.02, what, b.tC, cs.tC);
      std::snprintf(what, sizeof what, "%s: t at F = G_0/2 (s)", cs.name);
      check(std::fabs(b.tF - cs.tF) < 0.02, what, b.tF, cs.tF);
      std::snprintf(what, sizeof what, "%s: max T (nM)", cs.name);
      check(std::fabs(b.maxT / nM - cs.maxT) < 0.05, what, b.maxT / nM, cs.maxT);
      std::snprintf(what, sizeof what, "%s: max d (nM)", cs.name);
      check(std::fabs(b.maxD / nM - cs.maxD) < 0.05, what, b.maxD / nM, cs.maxD);
      std::snprintf(what, sizeof what, "%s: F(120 s) (nM)", cs.name);
      check(std::fabs(b.F120 / nM - cs.F120) < 0.5, what, b.F120 / nM, cs.F120);
      std::snprintf(what, sizeof what, "%s: max |G + M + F - G_0| (nM)", cs.name);
      check(b.balance / nM < 1e-9, what, b.balance / nM);
      std::snprintf(what, sizeof what, "%s: P + T <= P_0", cs.name);
      check(b.closure <= 1e-18, what, b.closure / nM);
    }
  }

  std::printf("\n3. Order one in dt, finite anti-IIa (section 21: Radau 101.47121 s)\n");
  {
    Chemistry k;
    k.iiaTotal = 34 * nM;
    k.iiaKd = 10 * nM;
    Real previous = 0;
    for (Real dt : {0.4, 0.2, 0.1, 0.05})
    {
      const Real err = std::fabs(reactor(k, dt).tF - 101.47121);
      std::printf("       dt = %-5g  error of t at F = G_0/2: %.5f s\n", dt, err);
      if (previous > 0)
      {
        char what[80];
        std::snprintf(what, sizeof what, "error halves with dt (dt = %g)", dt);
        check(err / previous > 0.4 && err / previous < 0.6, what, err / previous, 0.5);
      }
      previous = err;
    }
  }

  std::printf("\n4. M1: an ideal anti-Xa (q_X -> 0) leaves dT/dt = -R_I <= 0\n");
  {
    Chemistry k;
    k.xaOccupancy = 1e12;
    Real c[NS] = {k.prothrombin0, 50 * nM, k.fibrinogen0, 5 * nM, 0}, F = 0, C = 0;
    bool falls = true;
    for (int s = 0; s < 2000; ++s)
    {
      const Real T = c[1];
      k.react(c, F, C, 0.1, 1e-9);
      falls = falls && c[1] <= T;
    }
    check(falls, "T never grows, whatever the seed and the Xa", c[1] / nM);
  }

  std::printf("\n5. k_p moves the deposit and not the conversion (section 20)\n");
  {
    Real tC[3], tF[3];
    const Real kp[3] = {1e2, 1e3, 1e4}, want[3] = {106.86, 101.47, 99.69};
    for (int i = 0; i < 3; ++i)
    {
      Chemistry k;
      k.iiaTotal = 34 * nM;
      k.iiaKd = 10 * nM;
      k.deposition = kp[i];
      const Bench b = reactor(k, 1e-3);
      tC[i] = b.tC;
      tF[i] = b.tF;
      char what[80];
      std::snprintf(what, sizeof what, "k_p = %g nM^-1 s^-1: t at F = G_0/2 (s)", kp[i] * nM);
      check(std::fabs(tF[i] - want[i]) < 0.02, what, tF[i], want[i]);
    }
    check(std::fabs(tC[0] - tC[2]) < 1e-9, "and t at C = G_0/2 is the same (s)", tC[2], tC[0]);
    Chemistry k;
    k.precursor = false;
    Real c[NS] = {k.prothrombin0, 0, k.fibrinogen0, 0, 0}, F = 0, C = 0;
    Real worst = 0;
    for (int s = 0; s < 6000; ++s)
    {
      k.react(c, F, C, 0.1, 2.5e-12);
      worst = std::max(worst, std::fabs(F - C) + std::fabs(c[4]));
    }
    check(worst == 0 && F > 0, "precursor = false: F = C and M = 0 (v2.3)",
      F / nM);
  }

  std::printf(failures ? "\n%d FAILURES\n" : "\nall checks passed (0 failures)\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}

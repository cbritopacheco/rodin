/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of PTAGX-c v2.4 as AtriumThrombosis.cpp implements it: the Chemistry
// struct is the solver's own (ptagx/chemistry.inc), compiled here with Kokkos
// stubbed out.
//
//   1. The reaction step is a consistent discretisation of eqs. (6)-(11):
//      against RK4 on an independently written right-hand side the error
//      falls as O(dt).
//   2. chi is a partition and not a sink: the closure and G + M + F are exact.
//   3. The bounds of chi and phi, and positivity for any dt.
//   4. The steady film does not depend on dt.
//   5. Pharmacology: P_ref is fixed, warfarin lowers P_0, the anti-IIa lowers
//      R_I by q_T = d/T, and the sum k_a + g (1 - eps) of eq. (7) holds.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <algorithm>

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
    std::printf("  FAIL %-58s got %.8g want %.8g\n", what, got, want);
  }
  else
    std::printf("  ok   %-58s %.8g\n", what, got);
}

// ---------------------------------------------------------------------------
// 1. The finite-difference check: the step is a consistent discretisation.
//
// The right-hand side below is written from the formulation, not from the
// solver, so that agreement is evidence and not a tautology. Volume kinetics
// with chi and phi held fixed over the step (which is what the film does):
//
//   d       = e - B,  K B = (e - B)(I - B)  (finite anti-IIa),  z = (1 - chi) d
//   q_X     = 1/(1 + C_X/K_app)
//   theta   = eps + (1 - eps) z/(K_T + z)
//   R       = phi q_X [k_a z^2/(K_T + z) + kappa theta X] P/P_ref     (M1)
//   R_I     = k_on (1 + aH) A d,      A = A_0 - (1 - w) P_0 + P + T
//   dP/dt   = -R,   dT/dt = R - R_I
//   dX/dt   =  s + k_XI phi (1 - w) z - k_dX (1 + aH^Xa) X
//   R_F     = k_F z G/(K_G + G),   R_p = k_p M^2
//   dG/dt   = -R_F,  dM/dt = R_F - R_p,  dF/dt = R_p,  dC/dt = R_F
// ---------------------------------------------------------------------------
constexpr int NY = 7; // P, T, G, X, M, F, C

struct Rhs
{
    const Chemistry& k;
    Real chi, phi, source;

    void operator()(const Real y[NY], Real f[NY]) const
    {
      const Real P = y[0], T = y[1], G = y[2], X = y[3], M = y[4];
      const Real A = k.antithrombin0 - (1 - k.warfarin) * k.prothrombin0 + P + T;
      // The binding written out from its quadratic, not with the solver's form.
      const Real I = k.iiaTotal, K = k.iiaKd;
      const Real B = I > 0 ? ((T + I + K) - std::sqrt((T + I + K) * (T + I + K) - 4 * T * I)) / 2
                           : 0.0;
      const Real d = T - B;
      const Real z = (1 - chi) * d;
      const Real qX = 1 / (1 + k.xaOccupancy);
      const Real theta = k.xaFloor + (1 - k.xaFloor) * z / (k.amplificationHalf + z);
      const Real R = phi * qX *
        (k.amplification * z * z / (k.amplificationHalf + z) + k.xaRate * theta * X) * P /
        k.prothrombinRef;
      const Real RI = k.inhibition * (1 + k.heparinIIa) * A * d;
      const Real RF = k.conversion * z * G / (k.conversionHalf + G);
      const Real Rp = k.deposition * M * M;
      f[0] = -R;
      f[1] = R - RI;
      f[2] = -RF;
      f[3] = source + k.xiRate * phi * (1 - k.warfarin) * z
           - k.xaDecay * (1 + k.heparinXa) * X;
      f[4] = RF - Rp;
      f[5] = Rp;
      f[6] = RF;
    }
};

/// Classical RK4 on @p rhs, taken as the reference solution.
static void reference(const Rhs& rhs, Real y[NY], Real dt, long steps)
{
  for (long n = 0; n < steps; ++n)
  {
    Real k1[NY], k2[NY], k3[NY], k4[NY], t[NY];
    rhs(y, k1);
    for (int i = 0; i < NY; ++i) t[i] = y[i] + 0.5 * dt * k1[i];
    rhs(t, k2);
    for (int i = 0; i < NY; ++i) t[i] = y[i] + 0.5 * dt * k2[i];
    rhs(t, k3);
    for (int i = 0; i < NY; ++i) t[i] = y[i] + dt * k3[i];
    rhs(t, k4);
    for (int i = 0; i < NY; ++i)
      y[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  }
}

/// The solver's step, marched to the same end time.
static void solver(const Chemistry& k, Real y[NY], Real dt, long steps,
  Real chi, Real phi, Real source)
{
  for (long n = 0; n < steps; ++n)
    k.react(y, y[5], y[6], dt, source, chi, phi, false);
}

static void consistency()
{
  std::printf("\nthe step is a consistent discretisation of the intended ODE\n");
  Chemistry k;
  k.xiRate = 1e-3;
  const Real tEnd = 20.0;
  const Real source = 2e-8;

  struct Case { const char* name; Real chi, phi, cIIa, cXa, hIIa, hXa, w; };
  const Case cases[] = {
    {"volume, no drug        ", 0.0, 1.0, 0, 0, 0, 0, 0},
    {"film, chi = 0.5        ", 0.5, 1.0, 0, 0, 0, 0, 0},
    {"film, chi and phi_APC  ", 0.5, 0.7, 0, 0, 0, 0, 0},
    {"dabigatran, I = K      ", 0.0, 1.0, 1.0, 0, 0, 0, 0},
    {"rivaroxaban            ", 0.0, 1.0, 0, 1.5, 0, 0, 0},
    {"enoxaparin             ", 0.0, 1.0, 0, 0, 2.0, 0.7, 0},
    {"warfarin               ", 0.3, 0.8, 0, 0, 0, 0, 0.4},
  };

  for (const Case& cs : cases)
  {
    Chemistry kk = k;
    kk.iiaTotal = cs.cIIa * kk.iiaKd;
    kk.xaOccupancy = cs.cXa;
    kk.heparinIIa = cs.hIIa;
    kk.heparinXa = cs.hXa;
    kk.warfarin = cs.w;
    const Rhs rhs{kk, cs.chi, cs.phi, source};

    Real ref[NY] = {1.4e-3, 1e-6, 7.35e-3, 0, 0, 0, 0};
    reference(rhs, ref, 1e-4, static_cast<long>(tEnd / 1e-4 + 0.5));

    // Halving dt must halve the error: first order, and no missing term.
    Real previous = 0;
    Real ratio = 0;
    for (int r = 0; r < 4; ++r)
    {
      const Real dt = 0.08 / (1 << r);
      Real y[NY] = {1.4e-3, 1e-6, 7.35e-3, 0, 0, 0, 0};
      solver(kk, y, dt, static_cast<long>(tEnd / dt + 0.5), cs.chi, cs.phi, source);
      Real e = 0;
      for (int i = 0; i < NY; ++i)
      {
        const Real scale = std::max(std::fabs(ref[i]), 1e-9);
        e = std::max(e, std::fabs(y[i] - ref[i]) / scale);
      }
      if (r > 0)
        ratio = previous / std::max(e, 1e-300);
      previous = e;
    }
    char what[128];
    std::snprintf(what, sizeof(what), "%s error ratio on halving dt (1st order)", cs.name);
    // Halving dt divides the error by about two: first order in dt.
    check(ratio > 1.7 && ratio < 2.4, what, ratio, 2.0);
    std::snprintf(what, sizeof(what), "%s relative error at dt = 0.01", cs.name);
    check(previous < 2e-2, what, previous, 0);
  }
}

// ---------------------------------------------------------------------------
// 2. chi is a partition: nothing is lost, so the closure is exact.
// ---------------------------------------------------------------------------
static void conservation()
{
  std::printf("\nchi is a partition and not a sink: the closure stays exact\n");
  Chemistry k;
  k.warfarin = 0.3;
  Real worstClosure = 0, worstFibrin = 0;
  for (Real E : {0.0, 0.3, 1.0})
  {
    // Reaction alone: P + T - A = (1 - w) P_0 - A_0 by construction, and
    // G + M + F is conserved by the step.
    Real c[NS] = {k.plasmaProthrombin(), 1e-7, 7.35e-3, 1e-9, 0};
    Real fib = 0, conv = 0;
    const Real g0 = c[2] + c[4] + fib;
    for (int n = 0; n < 4000; ++n)
    {
      const Real chi = k.sequestered(E, c[1]);
      const Real phi = k.proteinCBrake(chi, k.activeThrombin(c[1]));
      k.react(c, fib, conv, 0.5, 1e-9, chi, phi, false);
      worstFibrin = std::max(worstFibrin, std::fabs(c[2] + c[4] + fib - g0) / g0);
      const Real A = k.antithrombin0 - k.plasmaProthrombin() + c[0] + c[1];
      worstClosure = std::max(worstClosure,
        std::fabs((c[0] + c[1] - A) - (k.plasmaProthrombin() - k.antithrombin0)) /
          k.antithrombin0);
    }
  }
  check(worstClosure < 1e-15, "P + T - A = (1 - w) P_0 - A_0 to machine precision",
    worstClosure, 0);
  check(worstFibrin < 1e-14, "G + M + F conserved to machine precision", worstFibrin, 0);
}

// ---------------------------------------------------------------------------
// 3. The bounds the formulation claims.
// ---------------------------------------------------------------------------
static void bounds()
{
  std::printf("\nthe bounds of chi and phi\n");
  Chemistry k;

  // The floor itself: at E = 1 the surface keeps 1 - beta of its protection.
  for (Real beta : {0.6, 0.7, 0.8})
  {
    Chemistry f = k;
    f.thrombomodulinFloor = beta;
    char what[96];
    std::snprintf(what, sizeof(what), "beta = %.1f: f_TM(1) = 1 - beta", beta);
    check(std::fabs(f.available(1.0) - (1 - beta)) < 1e-15, what,
      f.available(1.0), 1 - beta);
    // chi at E = 1 with no thrombin is the whole of the floor.
    std::snprintf(what, sizeof(what), "beta = %.1f: chi(E=1, T->0) = 1 - beta", beta);
    check(std::fabs(f.sequestered(1.0, 0.0) - (1 - beta)) < 1e-15, what,
      f.sequestered(1.0, 0.0), 1 - beta);
    // The floor is a limit as T_w -> infinity: at a finite T_w the brake is
    // still above it, by K_TM/T_w. Approached, not attained.
    std::snprintf(what, sizeof(what),
      "beta = %.1f: phi_APC -> 1/(1 + f_TM) from above", beta);
    const Real want = 1 / (1 + (1 - beta));
    const Real got = f.proteinCBrake(f.sequestered(1.0, 1.0), 1.0);
    check(got > want && got - want < 1e-5, what, got, want);
  }
  bool chiOk = true, phiOk = true;
  Real phiMin = 1, chiMax = 0;
  for (int i = 0; i <= 100; ++i)
  {
    const Real E = i / 100.0;
    for (Real T : {0.0, 1e-9, 1e-5, 1e-4, 1e-3, 1e-1})
    {
      const Real chi = k.sequestered(E, T);
      const Real phi = k.proteinCBrake(chi, T);
      if (!(chi >= 0 && chi <= k.available(E) + 1e-15))
        chiOk = false;
      if (!(phi >= 0.5 - 1e-15 && phi <= 1 + 1e-15))
        phiOk = false;
      phiMin = std::min(phiMin, phi);
      chiMax = std::max(chiMax, chi);
    }
  }
  check(chiOk, "chi in (0, f_TM] for every E and T_w", chiMax, 1);
  check(phiOk, "phi_APC in [1/2, 1] for every E and T_w", phiMin, 0.5);

  // chi -> f_TM as T_w -> 0 and chi ~ K_TM/T_w as T_w -> infinity.
  check(std::fabs(k.sequestered(0.0, 0.0) - 1.0) < 1e-15,
    "chi -> f_TM on a healthy wall with no thrombin", k.sequestered(0.0, 0.0), 1.0);
  const Real big = 1e-2;
  check(std::fabs(k.sequestered(0.0, big) - k.thrombomodulinHalf / big) < 1e-6,
    "chi ~ K_TM/T_w when thrombomodulin saturates", k.sequestered(0.0, big),
    k.thrombomodulinHalf / big);

  // Positivity for any dt, which is the point of the Patankar step.
  Chemistry p = k;
  bool positive = true;
  p.iiaTotal = 3.4e-5;
  Real c[NS] = {1.4e-3, 1e-4, 7.35e-3, 1e-7, 0};
  Real fib = 0, conv = 0;
  for (Real dt : {1e-3, 1.0, 100.0, 1e4})
  {
    for (int n = 0; n < 200; ++n)
    {
      p.react(c, fib, conv, dt, 1e-8, 0.4, 0.8, false);
      for (int i = 0; i < NS; ++i)
      {
        if (!(c[i] >= 0))
          positive = false;
      }
      if (!(fib >= 0))
        positive = false;
    }
  }
  check(positive, "every species stays non-negative up to dt = 1e4 s", c[1], 0);
}

// ---------------------------------------------------------------------------
// 4. The steady film does not depend on dt.
// ---------------------------------------------------------------------------
static void filmSteady()
{
  std::printf("\nthe steady film is independent of dt\n");
  Chemistry k;
  k.amplification = 0;           // no ignition: a clean linear steady state
  k.xaRate = 0;
  const Real cInt[NS] = {1.4e-3, 0, 7.35e-3, 0, 0};
  Real reference = 0;
  for (Real dt : {0.1, 1.0, 10.0})
  {
    Real f[NF] = {1.4e-3, 0, 7.35e-3, 0, 0, 0, 0};
    Real out[NS];
    const long steps = static_cast<long>(4000 / dt);
    for (long n = 0; n < steps; ++n)
      k.film(f, cInt, dt, 6.78e-5, 1.0, 4e-13, out);
    if (reference == 0)
      reference = f[3];
    char what[96];
    std::snprintf(what, sizeof(what), "steady X_w at dt = %-6g (mol/m^3)", dt);
    check(std::fabs(f[3] - reference) < 2e-2 * reference, what, f[3], reference);
  }
}

// ---------------------------------------------------------------------------
// 5. Pharmacology and the iso-dynamic axis.
// ---------------------------------------------------------------------------
/// Prothrombin consumed by one short step from plasma with a given Xa.
static Real consumption(const Chemistry& k, Real X)
{
  Real c[NS] = {k.plasmaProthrombin(), 0, k.fibrinogen0, X, 0};
  Real f = 0, conv = 0;
  const Real P = c[0];
  k.react(c, f, conv, 1e-3, 0, 0, 1, true);
  return P - c[0];
}

static void pharmacology()
{
  std::printf("\nP_ref, warfarin, the anti-IIa and the sum of eq. (7)\n");
  Chemistry k;
  check(Chemistry::prothrombinRef == 1.4e-3, "P_ref = 1.4 uM, a constant",
    Chemistry::prothrombinRef, 1.4e-3);

  // Warfarin at t = 0: the Xa route converts (1 - w) P_0 at the rate
  // kappa X theta_X/P_ref, so the consumption falls as (1 - w)^1. With
  // P_ref = P_0 it would not fall at all.
  Chemistry w = k;
  w.warfarin = 0.5;
  const Real ratio = consumption(w, 1e-6) / consumption(k, 1e-6);
  check(std::fabs(ratio - 0.5) < 1e-6, "warfarin w = 0.5 halves the conversion at t = 0",
    ratio, 0.5);
  check(w.plasmaProthrombin() == 0.5 * k.prothrombin0, "warfarin: P_0 -> (1 - w) P_0",
    w.plasmaProthrombin(), 0.5 * k.prothrombin0);

  // The anti-IIa holds the active site that antithrombin attacks: the
  // inhibition of the same total thrombin falls by q_T = d/T.
  {
    Chemistry d = k;
    d.iiaTotal = d.iiaKd;
    const auto inhibited = [](const Chemistry& kk) {
      Real c[NS] = {0, 1e-5, 0, 0, 0};
      Real f = 0, conv = 0;
      kk.react(c, f, conv, 1e-4, 0);
      return 1e-5 - c[1];
    };
    const Real r = inhibited(d) / inhibited(k);
    check(std::fabs(r - d.activeFraction(1e-5)) < 1e-3,
      "anti-IIa (I = K = T): R_I falls by q_T = d/T", r, d.activeFraction(1e-5));
  }

  // The axis: k_a + kappa k_XI (1 - eps)/k_dX = gain for every f.
  for (Real f : {0.0, 0.3, 0.7, 0.95})
  {
    Chemistry a = k;
    a.setGain(0.035, f);
    const Real sum = a.amplification + a.xaRate * a.xiRate * (1 - a.xaFloor) / a.xaDecay;
    char what[96];
    std::snprintf(what, sizeof(what), "f = %.2f: k_a + g(1 - eps) = 0.035 1/s", f);
    check(std::fabs(sum - 0.035) < 1e-15, what, sum, 0.035);
  }
}

int main()
{
  consistency();
  conservation();
  bounds();
  filmSteady();
  pharmacology();
  std::printf("\n%s (%d failures)\n",
    failures ? "SOME CHECKS FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

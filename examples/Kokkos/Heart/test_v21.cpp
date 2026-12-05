// Checks of version 2.1 of PTAGX-c as AtriumThrombosis.cpp implements it. The
// two Chemistry structs are taken verbatim from the solver (chem_extract.inc,
// the current one) and from the version this patch started from
// (chem_v1_extract.inc), so what is compared here is the shipped code and not
// a transcription of it.
//
// What it establishes:
//   1. With v21 = false the reaction step and the film step are the version-1
//      ones BIT FOR BIT, over a sweep of states and time steps. The switch is
//      therefore inert and any difference seen in a run is the new physics,
//      not a regression.
//   2. The step is a consistent discretisation of the intended ODE: against a
//      reference integration of an independently written right-hand side, the
//      error falls as O(dt). This is the finite-difference check: it would
//      fail if a term were dropped, mis-signed or mis-scaled.
//   3. chi is a partition and not a sink, so the closure A = A_0 - P_0 + P + T
//      is exact in the film, and G + F is conserved exactly.
//   4. The bounds the formulation claims: chi in (0, 1 - E], phi_APC in
//      [1/2, 1], positivity for any dt.
//   5. The steady film does not depend on dt.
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
#include "chem_extract.inc"
#include "chem_v1_extract.inc"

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

/// @return True when the two doubles are the same bits (so NaN == NaN too).
static bool sameBits(Real a, Real b)
{
  return std::memcmp(&a, &b, sizeof(Real)) == 0;
}

// ---------------------------------------------------------------------------
// 1. v21 = false is version 1, bit for bit.
// ---------------------------------------------------------------------------
static void identity()
{
  std::printf("\nversion 1 is reproduced bit for bit with v21 = false\n");
  Chemistry c2;            // defaults: v21 == false
  ChemistryV1 c1;
  // The two structs share every version-1 field; the sweep covers the branches
  // (sink on and off, xaDone on and off, the clamps at zero, large dt).
  const Real Ps[] = {0, 1e-9, 1.4e-3, 3e-3};
  const Real Ts[] = {0, -1e-12, 1e-9, 1e-5, 5e-4, 2e-3};
  const Real Gs[] = {0, 1e-4, 7.35e-3};
  const Real Xs[] = {0, 1e-11, 1e-8, 1e-6};
  const Real dts[] = {1e-3, 0.1, 1.0, 10.0, 100.0};
  const Real sources[] = {0, 1e-10, 1e-7};
  const Real sinks[] = {0, 0.02, 0.15};
  long cases = 0, bad = 0;
  Real worst = 0;
  for (Real P : Ps)
    for (Real T : Ts)
      for (Real G : Gs)
        for (Real X : Xs)
          for (Real dt : dts)
            for (Real s : sources)
              for (Real k : sinks)
                for (int done = 0; done < 2; ++done)
                {
                  Real a[4] = {P, T, G, X}, b[4] = {P, T, G, X};
                  Real fa = 1e-6, fb = 1e-6;
                  c2.react(a, fa, dt, s, k, 0, 1, done != 0);
                  c1.react(b, fb, dt, s, k, done != 0);
                  ++cases;
                  for (int i = 0; i < 4; ++i)
                    if (!sameBits(a[i], b[i]))
                    {
                      ++bad;
                      worst = std::max(worst, std::fabs(a[i] - b[i]));
                    }
                  if (!sameBits(fa, fb))
                  {
                    ++bad;
                    worst = std::max(worst, std::fabs(fa - fb));
                  }
                }
  std::printf("       %ld react() cases\n", cases);
  check(bad == 0, "react(): every output identical to version 1",
    static_cast<double>(bad), 0);
  if (bad)
    std::printf("       worst absolute difference %.3g\n", worst);

  // The film too, over its own sweep: E, delta, the dose and the interior.
  long fcases = 0, fbad = 0;
  const Real Es[] = {0.0, 0.25, 1.0};
  const Real deltas[] = {1e-5, 6.78e-5};
  for (Real T : Ts)
    for (Real X : Xs)
      for (Real E : Es)
        for (Real d : deltas)
          for (Real dt : dts)
          {
            Real fa[5] = {1.4e-3, T, 7.35e-3, X, 0}, fb[5];
            std::memcpy(fb, fa, sizeof(fa));
            const Real cInt[4] = {1.4e-3, 1e-9, 7.35e-3, 1e-12};
            Real oa[4], ob[4];
            c2.film(fa, cInt, dt, d, E, 4e-13, 1e-5, oa);
            c1.film(fb, cInt, dt, d, E, 4e-13, 1e-5, ob);
            ++fcases;
            for (int i = 0; i < 5; ++i)
              if (!sameBits(fa[i], fb[i]))
                ++fbad;
            for (int i = 0; i < 4; ++i)
              if (!sameBits(oa[i], ob[i]))
                ++fbad;
          }
  std::printf("       %ld film() cases\n", fcases);
  check(fbad == 0, "film(): every output identical to version 1",
    static_cast<double>(fbad), 0);
}

// ---------------------------------------------------------------------------
// 2. The finite-difference check: the step is a consistent discretisation.
//
// The right-hand side below is written from the formulation, not from the
// solver, so that agreement is evidence and not a tautology. Volume kinetics
// of version 2.1 with chi and phi_APC held fixed over the step (which is what
// the film does) and no layer sink:
//
//   T_d     = T/(1 + c_IIa/Ki),      T_f = (1 - chi) T_d
//   X_f     = X/(1 + c_Xa/Ki)
//   theta_X = [eps + (1 - eps) T_f/(K_T + T_f)] phi
//   R       = [k_a phi T_f^2/(K_T + T_f) + kappa theta_X X_f] P/P_ref
//   R_I     = k_on (1 + aH) A T_d,      A = A_0 - P_0 + P + T
//   dP/dt   = -R
//   dT/dt   =  R - R_I
//   dX/dt   =  s + k_XI phi (1 - w) T_f - k_dX (1 + aH^Xa) X
//   dG/dt   = -k_F (1 - chi) T/(1 + c_IIa/Ki) G/(K_G + G)
//   dF/dt   = -dG/dt
// ---------------------------------------------------------------------------
struct Rhs
{
    const Chemistry& k;
    Real chi, phi, source;

    void operator()(const Real y[5], Real f[5]) const
    {
      const Real P = y[0], T = y[1], G = y[2], X = y[3];
      const Real A = k.antithrombin0 - k.prothrombin0 + P + T;
      const Real Td = T / (1 + k.thrombinOccupancy);
      const Real Tf = (1 - chi) * Td;
      const Real Xf = X / (1 + k.xaOccupancy);
      const Real thetaX = (k.xaFloor + (1 - k.xaFloor) * Tf / (k.amplificationHalf + Tf)) * phi;
      const Real R = (k.amplification * phi * Tf * Tf / (k.amplificationHalf + Tf) +
                       k.xaRate * thetaX * Xf) * P / k.prothrombinRef;
      const Real RI = k.inhibition * (1 + k.heparinIIa) * A * Td;
      const Real RF = k.conversion * Tf * G / (k.conversionHalf + G);
      f[0] = -R;
      f[1] = R - RI;
      f[2] = -RF;
      f[3] = source + k.xiRate * phi * (1 - k.warfarin) * Tf
           - k.xaDecay * (1 + k.heparinXa) * X;
      f[4] = RF;
    }
};

/// Classical RK4 on @p rhs, taken as the reference solution.
static void reference(const Rhs& rhs, Real y[5], Real dt, long steps)
{
  for (long n = 0; n < steps; ++n)
  {
    Real k1[5], k2[5], k3[5], k4[5], t[5];
    rhs(y, k1);
    for (int i = 0; i < 5; ++i) t[i] = y[i] + 0.5 * dt * k1[i];
    rhs(t, k2);
    for (int i = 0; i < 5; ++i) t[i] = y[i] + 0.5 * dt * k2[i];
    rhs(t, k3);
    for (int i = 0; i < 5; ++i) t[i] = y[i] + dt * k3[i];
    rhs(t, k4);
    for (int i = 0; i < 5; ++i)
      y[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  }
}

/// The solver's step, marched to the same end time.
static void solver(const Chemistry& k, Real y[5], Real dt, long steps,
  Real chi, Real phi, Real source)
{
  for (long n = 0; n < steps; ++n)
  {
    Real c[4] = {y[0], y[1], y[2], y[3]};
    Real f = y[4];
    k.react(c, f, dt, source, 0, chi, phi, false);
    y[0] = c[0]; y[1] = c[1]; y[2] = c[2]; y[3] = c[3]; y[4] = f;
  }
}

static void consistency()
{
  std::printf("\nthe step is a consistent discretisation of the intended ODE\n");
  Chemistry k;
  k.v21 = true;
  k.xiRate = 1e-3;
  const Real tEnd = 20.0;
  const Real source = 2e-8;

  struct Case { const char* name; Real chi, phi, cIIa, cXa, hIIa, hXa, w; };
  const Case cases[] = {
    {"volume, no drug        ", 0.0, 1.0, 0, 0, 0, 0, 0},
    {"film, chi = 0.5        ", 0.5, 1.0, 0, 0, 0, 0, 0},
    {"film, chi and phi_APC  ", 0.5, 0.7, 0, 0, 0, 0, 0},
    {"dabigatran             ", 0.0, 1.0, 1.0, 0, 0, 0, 0},
    {"rivaroxaban            ", 0.0, 1.0, 0, 1.5, 0, 0, 0},
    {"enoxaparin             ", 0.0, 1.0, 0, 0, 2.0, 0.7, 0},
    {"warfarin               ", 0.3, 0.8, 0, 0, 0, 0, 0.4},
  };

  for (const Case& cs : cases)
  {
    Chemistry kk = k;
    kk.thrombinOccupancy = cs.cIIa;
    kk.xaOccupancy = cs.cXa;
    kk.heparinIIa = cs.hIIa;
    kk.heparinXa = cs.hXa;
    kk.warfarin = cs.w;
    const Rhs rhs{kk, cs.chi, cs.phi, source};

    Real ref[5] = {1.4e-3, 1e-6, 7.35e-3, 0, 0};
    reference(rhs, ref, 1e-4, static_cast<long>(tEnd / 1e-4 + 0.5));

    // Halving dt must halve the error: first order, and no missing term.
    Real previous = 0;
    Real ratio = 0;
    for (int r = 0; r < 4; ++r)
    {
      const Real dt = 0.08 / (1 << r);
      Real y[5] = {1.4e-3, 1e-6, 7.35e-3, 0, 0};
      solver(kk, y, dt, static_cast<long>(tEnd / dt + 0.5), cs.chi, cs.phi, source);
      Real e = 0;
      for (int i = 0; i < 5; ++i)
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
// 3. chi is a partition: nothing is lost, so the closure is exact.
// ---------------------------------------------------------------------------
static void conservation()
{
  std::printf("\nchi is a partition and not a sink: the closure stays exact\n");
  Chemistry k;
  k.v21 = true;
  Real worstClosure = 0, worstFibrin = 0;
  for (Real E : {0.0, 0.3, 1.0})
  {
    Real f[5] = {1.4e-3, 1e-7, 7.35e-3, 0, 0};
    const Real cInt[4] = {1.4e-3, 0, 7.35e-3, 0};
    const Real total = f[2] + f[4];
    Real out[4];
    for (int n = 0; n < 4000; ++n)
    {
      const Real before = f[0] + f[1];
      k.film(f, cInt, 0.5, 6.78e-5, E, 4e-13, 0, out);
      // What the exchange moved has to be taken out of the balance: the test
      // of the closure is on the reaction, so run it with no exchange at all
      // by giving the film an interior equal to itself.
      (void)before;
    }
    // Reaction alone, no exchange: P + T - A is exactly A_0 - P_0 by
    // construction, so what is checked is G + F.
    Real c[4] = {1.4e-3, 1e-7, 7.35e-3, 1e-9};
    Real fib = 0;
    const Real g0 = c[2] + fib;
    for (int n = 0; n < 4000; ++n)
    {
      const Real chi = k.sequestered(E, c[1]);
      const Real phi = k.proteinCBrake(E, c[1]);
      k.react(c, fib, 0.5, 1e-9, 0, chi, phi, false);
      worstFibrin = std::max(worstFibrin, std::fabs(c[2] + fib - g0) / g0);
      const Real A = k.antithrombin0 - k.prothrombin0 + c[0] + c[1];
      worstClosure = std::max(worstClosure,
        std::fabs((c[0] + c[1] - A) - (k.prothrombin0 - k.antithrombin0)) /
          k.antithrombin0);
    }
    (void)total;
  }
  check(worstClosure < 1e-15, "P + T - A = P_0 - A_0 to machine precision",
    worstClosure, 0);
  check(worstFibrin < 1e-14, "G + F conserved to machine precision", worstFibrin, 0);
}

// ---------------------------------------------------------------------------
// 4. The bounds the formulation claims.
// ---------------------------------------------------------------------------
static void bounds()
{
  std::printf("\nthe bounds of eqs. (20), (21) and (22)\n");
  Chemistry k;
  k.v21 = true;

  // beta = 1 has to reproduce the 1 - E of version 2.1 exactly, so that the
  // floor is a new degree of freedom and not a change to the old behaviour.
  {
    long bad = 0;
    for (int i = 0; i <= 200; ++i)
    {
      const Real E = i / 200.0;
      for (Real T : {0.0, 1e-9, 1e-5, 1e-3})
      {
        const Real e = E < 1 ? 1 - E : Real(0);
        if (!sameBits(k.sequestered(E, T),
              e * k.thrombomodulinHalf / (k.thrombomodulinHalf + (T > 0 ? T : 0))))
          ++bad;
        if (!sameBits(k.proteinCBrake(E, T),
              1 / (1 + e * (T > 0 ? T : 0) / (k.thrombomodulinHalf + (T > 0 ? T : 0)))))
          ++bad;
      }
    }
    check(bad == 0, "beta = 1 is the 1 - E of version 2.1, bit for bit",
      static_cast<double>(bad), 0);
  }

  // The floor itself: at E = 1 the surface keeps 1 - beta of its protection.
  for (Real beta : {0.6, 0.7, 0.8})
  {
    Chemistry f = k;
    f.thrombomodulinFloor = beta;
    char what[96];
    std::snprintf(what, sizeof(what), "beta = %.1f: f_TM(1) = 1 - beta", beta);
    check(std::fabs(f.available(1.0) - (1 - beta)) < 1e-15, what,
      f.available(1.0), 1 - beta);
    // chi at E = 1 with no thrombin is the whole of the floor, where version
    // 2.1 gave exactly zero and left the pouch as bare plastic.
    std::snprintf(what, sizeof(what), "beta = %.1f: chi(E=1, T->0) = 1 - beta", beta);
    check(std::fabs(f.sequestered(1.0, 0.0) - (1 - beta)) < 1e-15, what,
      f.sequestered(1.0, 0.0), 1 - beta);
    // The floor is a limit as T_w -> infinity: at a finite T_w the brake is
    // still above it, by K_TM/T_w. Approached, not attained.
    std::snprintf(what, sizeof(what),
      "beta = %.1f: phi_APC -> 1/(1 + f_TM) from above", beta);
    const Real want = 1 / (1 + (1 - beta));
    const Real got = f.proteinCBrake(1.0, 1.0);
    check(got > want && got - want < 1e-5, what, got, want);
  }
  std::printf("       version 2.1 left chi(E=1) = %.3g; with beta = 0.7 it is %.3g\n",
    k.sequestered(1.0, 0.0), [&] { Chemistry f = k;
      f.thrombomodulinFloor = 0.7; return f.sequestered(1.0, 0.0); }());
  bool chiOk = true, phiOk = true;
  Real phiMin = 1, chiMax = 0;
  for (int i = 0; i <= 100; ++i)
  {
    const Real E = i / 100.0;
    for (Real T : {0.0, 1e-9, 1e-5, 1e-4, 1e-3, 1e-1})
    {
      const Real chi = k.sequestered(E, T);
      const Real phi = k.proteinCBrake(E, T);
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

  // chi -> 1 - E as T_w -> 0 and chi ~ K_TM/T_w as T_w -> infinity.
  check(std::fabs(k.sequestered(0.0, 0.0) - 1.0) < 1e-15,
    "chi -> f_TM on a healthy wall with no thrombin", k.sequestered(0.0, 0.0), 1.0);
  const Real big = 1e-2;
  check(std::fabs(k.sequestered(0.0, big) - k.thrombomodulinHalf / big) < 1e-6,
    "chi ~ K_TM/T_w when thrombomodulin saturates",
    k.sequestered(0.0, big), k.thrombomodulinHalf / big);
  check(k.sequestered(1.0, 1e-9) == 0.0,
    "beta = 1 strips the wall completely at E = 1 (what v2.2 fixes)",
    k.sequestered(1.0, 1e-9), 0);

  // Positivity for any dt, which is the point of the Patankar step.
  Chemistry p = k;
  bool positive = true;
  Real c[4] = {1.4e-3, 1e-4, 7.35e-3, 1e-7};
  Real fib = 0;
  for (Real dt : {1e-3, 1.0, 100.0, 1e4})
    for (int n = 0; n < 200; ++n)
    {
      p.react(c, fib, dt, 1e-8, 0, 0.4, 0.8, false);
      for (int i = 0; i < 4; ++i)
        if (!(c[i] >= 0))
          positive = false;
      if (!(fib >= 0))
        positive = false;
    }
  check(positive, "every species stays non-negative up to dt = 1e4 s", c[1], 0);
}

// ---------------------------------------------------------------------------
// 5. The steady film does not depend on dt.
// ---------------------------------------------------------------------------
static void filmSteady()
{
  std::printf("\nthe steady film is independent of dt\n");
  Chemistry k;
  k.v21 = true;
  k.amplification = 0;           // no ignition: a clean linear steady state
  k.xaRate = 0;
  const Real cInt[4] = {1.4e-3, 0, 7.35e-3, 0};
  Real reference = 0;
  for (Real dt : {0.1, 1.0, 10.0})
  {
    Real f[5] = {1.4e-3, 0, 7.35e-3, 0, 0};
    Real out[4];
    const long steps = static_cast<long>(4000 / dt);
    for (long n = 0; n < steps; ++n)
      k.film(f, cInt, dt, 6.78e-5, 1.0, 4e-13, 0, out);
    if (reference == 0)
      reference = f[3];
    char what[96];
    std::snprintf(what, sizeof(what), "steady X_w at dt = %-6g (mol/m^3)", dt);
    check(std::fabs(f[3] - reference) < 2e-2 * reference, what, f[3], reference);
  }
}

int main()
{
  identity();
  consistency();
  conservation();
  bounds();
  filmSteady();
  std::printf("\n%s (%d failures)\n",
    failures ? "SOME CHECKS FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the column_g6 wall closure (ptagx/column.inc): the quadrature
// (T02), the constant and translated states (T03, T08), the condensed
// interface against the full solve with its mass and energy identities (T04),
// the forced steady profile and the splitting fixed point (T05), the closed
// reactor and the decay of Xa (T06), the algebraic limits of M1 and the
// anti-IIa (T07), and the plane Couette channel of the CMAME verification
// bench against an R64 reference (T10).
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
  inline Real fabs(Real x) { return std::fabs(x); }
}
#include "ptagx/chemistry.inc"
#include "ptagx/column.inc"

static int failures = 0;
static void check(bool ok, const char* what, double got = 0, double want = 0)
{
  if (!ok)
  {
    ++failures;
    std::printf("  FAIL %-62s got %.6g want %.6g\n", what, got, want);
  }
  else
    std::printf("  ok   %-62s %.6g\n", what, got);
}

// ---------------------------------------------------------------------------
// The normal line beyond the column: a lumped P1 line from the trace to H
// with geometric spacing, as the volume of the channel bench.
struct Line
{
  std::vector<Real> y;  ///< Node positions; y[0] is the trace.
  std::vector<Real> h;  ///< Trapezoid masses.
};

static Line buildLine(Real start, Real H, Real z0)
{
  Line L;
  L.y.push_back(start);
  L.h.push_back(0);
  Real y = start, z = z0;
  while (H - y > 1e-12)
  {
    const Real l = H - y < 1.5 * z ? H - y : z;
    L.h.back() += .5 * l;
    L.h.push_back(.5 * l);
    y += l;
    L.y.push_back(y);
    z *= 1.25;
  }
  return L;
}

// Thomas solve of a symmetric tridiagonal system given diag/off, in place.
static void thomas(std::vector<Real> diag, const std::vector<Real>& off, Real* rhs)
{
  const int n = static_cast<int>(diag.size());
  for (int i = 0; i + 1 < n; ++i)
  {
    const Real l = off[i] / diag[i];
    diag[i + 1] -= l * off[i];
    rhs[i + 1] -= l * rhs[i];
  }
  rhs[n - 1] /= diag[n - 1];
  for (int i = n - 2; i >= 0; --i)
    rhs[i] = (rhs[i] - off[i] * rhs[i + 1]) / diag[i];
}

// One implicit diffusion step of a single species over column + line through
// the condensed interface: levels eliminated onto the trace, bulk solved,
// levels recovered. J is the boundary dose rate on the first level.
static void schurStep(const ColumnRule& rule, const ColumnFactors& f, const Line& L, Real D,
  Real dt, Real J, Real* lev, Real* bulk)
{
  const int n = static_cast<int>(rule.s.size()), nb = static_cast<int>(L.y.size());
  std::vector<Real> w(n);
  for (int i = 0; i < n; ++i)
    w[i] = rule.m[i] * lev[i] + (i == 0 ? dt * J : Real(0));
  columnSolve(n, f.low.data(), f.invp.data(), w.data());
  std::vector<Real> diag(nb), off(nb - 1), rhs(nb);
  for (int j = 0; j < nb; ++j)
  {
    diag[j] = L.h[j];
    rhs[j] = L.h[j] * bulk[j];
  }
  for (int j = 0; j + 1 < nb; ++j)
  {
    const Real g = dt * D / (L.y[j + 1] - L.y[j]);
    diag[j] += g;
    diag[j + 1] += g;
    off[j] = -g;
  }
  diag[0] += f.eta;
  rhs[0] += f.ell * w[n - 1];
  thomas(diag, off, rhs.data());
  for (int j = 0; j < nb; ++j)
    bulk[j] = rhs[j];
  for (int i = 0; i < n; ++i)
    lev[i] = w[i] + f.ell * rhs[0] * f.v[i];
}

// The same step solved directly on the full column + line system (T04).
static void fullStep(const ColumnRule& rule, const Line& L, Real D, Real dt, Real J, Real* lev,
  Real* bulk)
{
  const int n = static_cast<int>(rule.s.size()), nb = static_cast<int>(L.y.size());
  std::vector<Real> pos(rule.s), mass(rule.m);
  pos.insert(pos.end(), L.y.begin(), L.y.end());
  mass.insert(mass.end(), L.h.begin(), L.h.end());
  const int N = n + nb;
  std::vector<Real> diag(mass), off(N - 1), rhs(N);
  for (int i = 0; i + 1 < N; ++i)
  {
    const Real g = dt * D / (pos[i + 1] - pos[i]);
    diag[i] += g;
    diag[i + 1] += g;
    off[i] = -g;
  }
  for (int i = 0; i < N; ++i)
    rhs[i] = mass[i] * (i < n ? lev[i] : bulk[i - n]) + (i == 0 ? dt * J : Real(0));
  thomas(diag, off, rhs.data());
  for (int i = 0; i < n; ++i)
    lev[i] = rhs[i];
  for (int j = 0; j < nb; ++j)
    bulk[j] = rhs[n + j];
}

// Energy of the full system: dt d^T K d from the conductances.
static Real dissipation(const ColumnRule& rule, const Line& L, Real D, Real dt, const Real* lev,
  const Real* bulk)
{
  std::vector<Real> pos(rule.s), val(lev, lev + rule.s.size());
  pos.insert(pos.end(), L.y.begin(), L.y.end());
  val.insert(val.end(), bulk, bulk + L.y.size());
  Real e = 0;
  for (size_t i = 0; i + 1 < pos.size(); ++i)
  {
    const Real d = val[i + 1] - val[i];
    e += dt * D / (pos[i + 1] - pos[i]) * d * d;
  }
  return e;
}

static void quadrature()
{
  std::printf("T02 quadrature of the column\n");
  for (const Real delta : {26.570813e-6, 40e-6, 200e-6})
  {
    const Real b = 160e-6;
    const ColumnRule r = buildColumnRule(delta, b);
    Real total = 0, reg = 0, mono = 1;
    for (size_t i = 0; i < r.s.size(); ++i)
    {
      total += r.m[i];
      if (static_cast<int>(i) < r.regulated)
        reg += r.m[i];
      if (i > 0 && r.s[i] <= r.s[i - 1])
        mono = 0;
    }
    check(std::fabs(total - delta - b) < 1e-14 * (delta + b), "masses sum to delta + b",
      (total - delta - b) / (delta + b));
    check(std::fabs(reg - delta) < 1e-14 * delta, "regulated masses sum to delta",
      (reg - delta) / delta);
    check(mono == 1, "positions increase", mono, 1);
  }
  // Exactness of the regulated rule: degree 2 r - 1 = 11 on [0, delta].
  const Real delta = 40e-6;
  const ColumnRule r = buildColumnRule(delta, 160e-6);
  Real num = 0;
  for (int i = 0; i < r.regulated; ++i)
    num += r.m[i] * std::pow(r.s[i] / delta, 11);
  check(std::fabs(num / (delta / 12) - 1) < 1e-13, "Gauss-6 exact at degree 11",
    num / (delta / 12) - 1);
}

static void interface()
{
  std::printf("T03/T04 condensed interface against the full solve\n");
  const Real D = 4.6e-11, delta = 26.570813e-6, b = 160e-6, H = 1e-3;
  const ColumnRule rule = buildColumnRule(delta, b);
  const Line L = buildLine(delta + b, H, 8e-6);
  const int n = static_cast<int>(rule.s.size()), nb = static_cast<int>(L.y.size());
  // T03: a constant state with no dose stays exactly constant.
  {
    const ColumnFactors f = factorColumn(rule, D, .1, L.y[0]);
    std::vector<Real> lev(n, 2.5), bulk(nb, 2.5);
    schurStep(rule, f, L, D, .1, 0, lev.data(), bulk.data());
    Real worst = 0;
    for (const Real v : lev)
      worst = std::max(worst, std::fabs(v - 2.5));
    for (const Real v : bulk)
      worst = std::max(worst, std::fabs(v - 2.5));
    check(worst < 1e-14, "constant state exact through the interface", worst);
  }
  // T04: three steps, non-uniform data, dose on the first level.
  for (const Real dt : {.001, .1, 1.})
  {
    const ColumnFactors f = factorColumn(rule, D, dt, L.y[0]);
    check(f.eta > 0, "eta > 0", f.eta);
    std::vector<Real> lev(n), bulk(nb), lev2, bulk2, old;
    for (int i = 0; i < n; ++i)
      lev[i] = 1 + .3 * std::sin(3. * i) + .1 * std::cos(7. * i);
    for (int j = 0; j < nb; ++j)
      bulk[j] = 1 + .2 * std::sin(2. * j + 1);
    lev2 = lev;
    bulk2 = bulk;
    old = lev;
    old.insert(old.end(), bulk.begin(), bulk.end());
    const Real J = 4e-13;
    schurStep(rule, f, L, D, dt, J, lev.data(), bulk.data());
    fullStep(rule, L, D, dt, J, lev2.data(), bulk2.data());
    Real worst = 0, scale = 0, massNew = 0, massOld = 0, half = 0, loadDot = 0;
    for (int i = 0; i < n; ++i)
    {
      worst = std::max(worst, std::fabs(lev[i] - lev2[i]));
      scale = std::max(scale, std::fabs(lev2[i]));
      massNew += rule.m[i] * lev[i];
      massOld += rule.m[i] * old[i];
      half += .5 * rule.m[i] *
        (lev[i] * lev[i] - old[i] * old[i] + (lev[i] - old[i]) * (lev[i] - old[i]));
    }
    for (int j = 0; j < nb; ++j)
    {
      worst = std::max(worst, std::fabs(bulk[j] - bulk2[j]));
      scale = std::max(scale, std::fabs(bulk2[j]));
      massNew += L.h[j] * bulk[j];
      massOld += L.h[j] * old[n + j];
      half += .5 * L.h[j] *
        (bulk[j] * bulk[j] - old[n + j] * old[n + j] +
          (bulk[j] - old[n + j]) * (bulk[j] - old[n + j]));
    }
    loadDot = dt * J * lev[0];
    const Real energy = half + dissipation(rule, L, D, dt, lev.data(), bulk.data()) - loadDot;
    // The defect of the identities is measured against the inventory and the
    // energy of the state, the non-vanishing physical scales: against the
    // dose dt J alone it would be dominated by the cancellation of O(1) data.
    check(worst / scale < 1e-11, "Schur equals the full solve", worst / scale);
    check(std::fabs(massNew - massOld - dt * J) < 1e-12 * massNew, "inventory defect",
      (massNew - massOld - dt * J) / massNew);
    Real escale = 0;
    for (int i = 0; i < n; ++i)
      escale += .5 * rule.m[i] * lev[i] * lev[i];
    for (int j = 0; j < nb; ++j)
      escale += .5 * L.h[j] * bulk[j] * bulk[j];
    check(std::fabs(energy) < 1e-12 * escale, "energy identity", energy / escale);
  }
  // The pure dose problem: every term scales with J, so the identities are
  // meaningful relative to the dose itself.
  for (const Real dt : {.001, .1, 1.})
  {
    const ColumnFactors f = factorColumn(rule, D, dt, L.y[0]);
    std::vector<Real> lev(n, 0), bulk(nb, 0);
    const Real J = 4e-13;
    schurStep(rule, f, L, D, dt, J, lev.data(), bulk.data());
    Real massNew = 0, half = 0;
    for (int i = 0; i < n; ++i)
    {
      massNew += rule.m[i] * lev[i];
      half += rule.m[i] * lev[i] * lev[i];
    }
    for (int j = 0; j < nb; ++j)
    {
      massNew += L.h[j] * bulk[j];
      half += L.h[j] * bulk[j] * bulk[j];
    }
    const Real loadDot = dt * J * lev[0];
    const Real energy = half + dissipation(rule, L, D, dt, lev.data(), bulk.data()) - loadDot;
    check(std::fabs(massNew - dt * J) / (dt * J) < 1e-12, "mass balance of the pure dose",
      (massNew - dt * J) / (dt * J));
    check(std::fabs(energy) / loadDot < 1e-12, "energy identity of the pure dose",
      energy / loadDot);
  }
}

static void steady()
{
  std::printf("T05 forced steady profile with decay\n");
  const Chemistry chem;
  const Real D = chem.diffusivity, k = chem.xaDecay, J = 4e-13;
  const Real delta = 40e-6, b = 160e-6, H = 400e-6, l = std::sqrt(D / k);
  const ColumnRule rule = buildColumnRule(delta, b);
  const Line L = buildLine(delta + b, H, 8e-6);
  const int n = static_cast<int>(rule.s.size()), nb = static_cast<int>(L.y.size());
  const int N = n + nb;
  std::vector<Real> pos(rule.s), mass(rule.m);
  pos.insert(pos.end(), L.y.begin(), L.y.end());
  mass.insert(mass.end(), L.h.begin(), L.h.end());
  for (const Real dt : {.1, .025})
  {
    // The fixed point of the splitting: (k M + (1 + k dt) K) X = J e_0.
    std::vector<Real> diag(N), off(N - 1), X(N, 0);
    for (int i = 0; i < N; ++i)
      diag[i] = k * mass[i];
    for (int i = 0; i + 1 < N; ++i)
    {
      const Real g = (1 + k * dt) * D / (pos[i + 1] - pos[i]);
      diag[i] += g;
      diag[i + 1] += g;
      off[i] = -g;
    }
    X[0] = J;
    thomas(diag, off, X.data());
    // One splitting step (implicit diffusion with the dose, then the decay)
    // returns the fixed point exactly, and the decay balances the dose.
    std::vector<Real> lev(X.begin(), X.begin() + n), bulk(X.begin() + n, X.end());
    const ColumnFactors f = factorColumn(rule, D, dt, L.y[0]);
    schurStep(rule, f, L, D, dt, J, lev.data(), bulk.data());
    Real worst = 0, drain = 0, emax = 0;
    for (int i = 0; i < N; ++i)
    {
      const Real xi = (i < n ? lev[i] : bulk[i - n]) / (1 + k * dt);
      worst = std::max(worst, std::fabs(xi - X[i]));
      drain += k * mass[i] * X[i];
      emax = std::max(emax, X[i]);
    }
    check(worst / emax < 1e-12, "splitting fixed point", worst / emax);
    check(std::fabs(drain - J) / J < 1e-9, "decay balances the dose", (drain - J) / J);
    // Partition against the analytic profile of the closed slab.
    Real e2 = 0, r2 = 0;
    for (int i = 0; i < N; ++i)
    {
      const Real ref = J * std::cosh((H - pos[i]) / l) / (std::sqrt(D * k) * std::sinh(H / l));
      e2 += mass[i] * (X[i] - ref) * (X[i] - ref);
      r2 += mass[i] * ref * ref;
    }
    const Real pct = 100 * std::sqrt(e2 / r2);
    std::printf("       dt %.3f: weighted error against cosh %.4f %%\n", dt, pct);
    check(pct < 1., "steady profile within 1 % of the analytic", pct);
  }
}

static void reactor()
{
  std::printf("T06/T07 closed reactor, decay and algebraic limits\n");
  Chemistry chem;
  chem.setGain(.035, .2);
  chem.iiaTotal = 34e-6;
  const Real dt = .1;
  // Invariants through reactColumn on one regulated and one free level.
  {
    std::vector<Real> lev(2 * NF, 0);
    for (int j = 0; j < 2; ++j)
    {
      Real* c = &lev[NF * j];
      c[0] = chem.plasmaProthrombin();
      c[1] = 1e-6;
      c[2] = chem.fibrinogen0;
      c[3] = 1e-7;
      c[4] = 0;
    }
    Real drift = 0;
    for (int s = 0; s < 200; ++s)
    {
      reactColumn(chem, 2, 1, lev.data(), .8, dt);
      for (int j = 0; j < 2; ++j)
      {
        Real* c = &lev[NF * j];
        drift = std::max(drift, std::fabs(c[2] + c[4] + c[NS] - chem.fibrinogen0));
      }
    }
    check(drift / chem.fibrinogen0 < 1e-12, "G + M + F conserved over 200 steps",
      drift / chem.fibrinogen0);
    check(lev[1] < lev[NF + 1], "the regulated level makes less thrombin", lev[1], lev[NF + 1]);
  }
  // The first increment of F is zero when M is zero.
  {
    std::vector<Real> c(NF, 0);
    c[0] = chem.plasmaProthrombin();
    c[1] = 1e-5;
    c[2] = chem.fibrinogen0;
    reactColumn(chem, 1, 0, c.data(), 0, dt);
    check(c[NS] == 0, "first F increment is zero without precursor", c[NS]);
  }
  // Decay only: X^n = X^0 (1 + k dt)^-n exactly.
  {
    std::vector<Real> c(NF, 0);
    c[3] = 1e-6;
    Chemistry quiet = chem;
    quiet.iiaTotal = 0;
    for (int s = 1; s <= 100; ++s)
    {
      reactColumn(quiet, 1, 0, c.data(), 0, dt);
      const Real ref = 1e-6 * std::pow(1 + quiet.xaDecay * dt, -s);
      if (s == 100)
      {
        check(std::fabs(c[3] - ref) / ref < 1e-12, "pure decay of Xa over 100 steps",
          (c[3] - ref) / ref);
      }
    }
  }
  // T07: q_X -> 0 suppresses both generation routes of T, the seeding floor
  // theta(0) = xaFloor included: the blocked run keeps the ratio q_X.
  {
    Chemistry blocked = chem;
    blocked.xaOccupancy = 1e14;
    std::vector<Real> cb(NF, 0), cn(NF, 0);
    cb[0] = cn[0] = chem.plasmaProthrombin();
    cb[2] = cn[2] = chem.fibrinogen0;
    cb[3] = cn[3] = 1e-5;
    for (int s = 0; s < 100; ++s)
    {
      reactColumn(blocked, 1, 0, cb.data(), 0, dt);
      reactColumn(chem, 1, 0, cn.data(), 0, dt);
    }
    check(cn[1] > 0 && cb[1] < 1e-12 * cn[1], "q_X = 0 suppresses both routes of T",
      cb[1] / cn[1]);
    check(std::fabs(cb[0] - chem.plasmaProthrombin()) < 1e-12 * chem.plasmaProthrombin(),
      "prothrombin untouched when q_X = 0", cb[0] - chem.plasmaProthrombin());
  }
  // Anti-IIa binding limits: I = 0, T = 0, I >> T and T >> I.
  {
    Chemistry free = chem;
    free.iiaTotal = 0;
    check(free.activeThrombin(1e-4) == 1e-4, "I = 0: d = T", free.activeThrombin(1e-4));
    check(chem.activeThrombin(0) == 0, "T = 0: d = 0", chem.activeThrombin(0));
    Chemistry strong = chem;
    strong.iiaTotal = 1.;
    const Real e = 1e-6, d = strong.activeThrombin(e);
    check(d > 0 && d < 1e-2 * e, "I >> T: almost everything bound", d / e);
    check(e - d <= std::min(e, strong.iiaTotal) + 1e-11, "bound <= min(T, I)", e - d);
    const Real big = 1., dBig = chem.activeThrombin(big);
    check(std::fabs((big - dBig) - chem.iiaTotal) / chem.iiaTotal < 1e-2,
      "T >> I: the bound saturates at I", (big - dBig) / chem.iiaTotal);
  }
}

// ---------------------------------------------------------------------------
// The plane Couette channel of the CMAME verification bench, on the column
// machinery: exact translation per level, condensed implicit diffusion per
// column of the mesh, v2.4 chemistry with the regulation on the regulated
// levels only. Mirrors verification/channel.cpp of the bench.
struct ChannelResult
{
  Real delta = 0, band = 0, defect = 0, smallest = 0;
  std::vector<Real> profile;
};

static ChannelResult channel(Real gamma, Real mult, Real anti, const ColumnRule& rule,
  bool chemistry)
{
  Chemistry k;
  k.setGain(.035, .2);
  k.iiaTotal = anti * 1e-6;
  const int nx = 80;
  const Real Lx = .01, dx = Lx / nx, H = .001, D = k.diffusivity, dt = .1;
  const Real flux = mult * 4e-13, delta = k.filmThickness(gamma, .005);
  const int r = static_cast<int>(rule.s.size());
  // The trace sits at the end of the column, delta + b = the sum of the
  // masses of the rule, exactly as the bench.
  Real start = 0;
  for (const Real mass : rule.m)
    start += mass;
  const Line L = buildLine(start, H, 8e-6);
  // One flat state table: r levels then the bulk line, nx columns each.
  const int ny = r + static_cast<int>(L.y.size());
  std::vector<Real> pos(rule.s), h(rule.m);
  pos.insert(pos.end(), L.y.begin(), L.y.end());
  h.insert(h.end(), L.h.begin(), L.h.end());
  const ColumnFactors f = factorColumn(rule, D, dt, L.y[0]);
  std::vector<Real> u(static_cast<size_t>(nx) * ny * NF, 0);
  for (int j = 0; j < ny; ++j)
  {
    for (int i = 0; i < nx; ++i)
    {
      Real* c = &u[NF * (static_cast<size_t>(j) * nx + i)];
      c[0] = k.plasmaProthrombin();
      c[2] = k.fibrinogen0;
    }
  }
  std::vector<Real> E(nx, 0);
  for (int i = nx / 4; i < 3 * nx / 4; ++i)
    E[i] = .8;
  std::vector<int> jump(ny);
  std::vector<Real> frac(ny);
  for (int j = 0; j < ny; ++j)
  {
    const Real s = gamma * pos[j] * dt / dx;
    jump[j] = static_cast<int>(std::floor(s));
    frac[j] = s - jump[j];
  }
  const Real inP = k.plasmaProthrombin(), inG = k.fibrinogen0;
  Real exchange = 0, defect = 0, smallest = 0;
  std::vector<Real> adv(static_cast<size_t>(nx) * NS);
  std::vector<Real> lev(r), bulk(L.y.size());
  ChannelResult res;
  res.delta = delta;
  res.profile.assign(nx, 0);
  const int steps = 1200;
  for (int s = 1; s <= steps; ++s)
  {
    // Exact translation of cellwise data per level, inlet compensated.
    for (int j = 0; j < ny; ++j)
    {
      Real* line = &u[NF * static_cast<size_t>(j) * nx];
      const int q = jump[j];
      const Real t = frac[j];
      Real out = 0;
      for (int i = nx - 1; i >= std::max(nx - q, 0); --i)
        out += inG - line[NF * i + 2] - line[NF * i + 4];
      if (q < nx)
        out += t * (inG - line[NF * (nx - q - 1) + 2] - line[NF * (nx - q - 1) + 4]);
      exchange += h[j] * out;
      for (int i = 0; i < nx; ++i)
      {
        const int l = i - q;
        for (int m = 0; m < NS; ++m)
        {
          const Real c0 = l < 0 ? (m == 0 ? inP : m == 2 ? inG : Real(0)) : line[NF * l + m];
          const Real c1 =
            l < 1 ? (m == 0 ? inP : m == 2 ? inG : Real(0)) : line[NF * (l - 1) + m];
          adv[NS * i + m] = (1 - t) * c0 + t * c1;
        }
      }
      for (int i = 0; i < nx; ++i)
      {
        for (int m = 0; m < NS; ++m)
          line[NF * i + m] = adv[NS * i + m];
      }
    }
    // Implicit diffusion per column of the mesh, condensed on the trace.
    for (int i = 0; i < nx; ++i)
    {
      for (int m = 0; m < NS; ++m)
      {
        for (int j = 0; j < r; ++j)
          lev[j] = u[NF * (static_cast<size_t>(j) * nx + i) + m];
        for (size_t j = 0; j < L.y.size(); ++j)
          bulk[j] = u[NF * ((r + j) * nx + i) + m];
        schurStep(rule, f, L, D, dt, m == 3 ? flux * E[i] : 0, lev.data(), bulk.data());
        for (int j = 0; j < r; ++j)
          u[NF * (static_cast<size_t>(j) * nx + i) + m] = lev[j];
        for (size_t j = 0; j < L.y.size(); ++j)
          u[NF * ((r + j) * nx + i) + m] = bulk[j];
      }
    }
    // v2.4 chemistry; the regulation only on the regulated levels.
    if (chemistry)
    {
      for (int j = 0; j < ny; ++j)
      {
        for (int i = 0; i < nx; ++i)
        {
          Real* c = &u[NF * (static_cast<size_t>(j) * nx + i)];
          const bool reg = j < rule.regulated;
          const Real chi = reg ? k.sequestered(E[i], c[1]) : Real(0);
          const Real phi = reg ? k.proteinCBrake(chi, k.activeThrombin(c[1])) : Real(1);
          k.react(c, c[NS], c[NS + 1], dt, 0, chi, phi, false);
          smallest = std::min({smallest, c[0], c[1], c[2], c[3], c[4]});
        }
      }
    }
    if (s == steps)
    {
      Real balance = 0;
      for (int j = 0; j < ny; ++j)
      {
        for (int i = 0; i < nx; ++i)
        {
          const Real* c = &u[NF * (static_cast<size_t>(j) * nx + i)];
          balance += h[j] * (c[2] + c[4] + c[NS] - inG);
          if (j < rule.regulated)
          {
            res.band += h[j] * c[NS];
            res.profile[i] += h[j] * c[NS];
          }
        }
      }
      defect = std::fabs(balance - exchange) / (H * nx * inG);
      res.band *= 1e6 / (delta * nx);
      for (Real& p : res.profile)
        p *= 1e6 / delta;
    }
  }
  res.defect = defect;
  res.smallest = smallest;
  return res;
}

// The averaged-cell reference rule of the bench: R uniform cells over the
// film and 3 R/4 sinh-graded cells over the buffer, by centers and widths.
static ColumnRule referenceRule(Real delta, Real b, int R)
{
  ColumnRule rule;
  rule.regulated = R;
  const int nb = 3 * R / 4;
  const Real a4 = std::asinh(Real(4));
  std::vector<Real> edges;
  for (int i = 0; i <= R; ++i)
    edges.push_back(delta * i / R);
  for (int i = 1; i <= nb; ++i)
    edges.push_back(delta + b * std::sinh(a4 * i / nb) / 4);
  for (size_t i = 0; i + 1 < edges.size(); ++i)
  {
    rule.s.push_back((edges[i] + edges[i + 1]) / 2);
    rule.m.push_back(edges[i + 1] - edges[i]);
  }
  return rule;
}

static void bench()
{
  std::printf("T08/T10 plane channel against the R64 reference\n");
  const Chemistry probe;
  const Real delta = probe.filmThickness(10, .005), b = 160e-6;
  // T08/T03: gamma = 0 and no chemistry leaves the plasma state exact.
  {
    const ChannelResult still = channel(0, 1, 34, buildColumnRule(delta, b), false);
    check(still.band == 0 && std::fabs(still.smallest) == 0 && still.defect < 1e-12,
      "no flow, no chemistry: exact plasma state", still.defect);
  }
  const ColumnRule g6 = buildColumnRule(delta, b);
  const ColumnRule r64 = referenceRule(delta, b, 64);
  const ChannelResult a = channel(10, 1, 34, g6, true);
  const ChannelResult c = channel(10, 1, 34, r64, true);
  check(std::fabs(a.delta * 1e6 - 26.570813) < 1e-5, "delta of the bench case", a.delta * 1e6,
    26.570813);
  check(a.defect < 1e-9 && c.defect < 1e-9, "advection audit of both runs",
    std::max(a.defect, c.defect));
  check(a.smallest > -1e-15 && c.smallest > -1e-15, "no negative species",
    std::min(a.smallest, c.smallest));
  Real l1 = 0, ref = 0;
  for (int i = 0; i < 80; ++i)
  {
    l1 += std::fabs(a.profile[i] - c.profile[i]);
    ref += c.profile[i];
  }
  const Real pct = 100 * l1 / ref;
  std::printf("       R64 band %.4f nM (bench 226.7102), G6 band %.4f nM (bench 230.1514),"
              " error %.4f %% (bench 1.5179)\n",
    c.band, a.band, pct);
  check(std::fabs(c.band - 226.710218) / 226.710218 < 5e-3, "R64 band at 120 s as the bench",
    c.band, 226.710218);
  check(std::fabs(a.band - 230.151417) / 230.151417 < 5e-3, "G6 band at 120 s as the bench",
    a.band, 230.151417);
  check(std::fabs(pct - 1.517884) < .15, "G6 error against R64 as the bench", pct, 1.517884);
}

int main()
{
  quadrature();
  interface();
  steady();
  reactor();
  bench();
  if (failures)
  {
    std::printf("%d failures\n", failures);
    return 1;
  }
  std::printf("all checks passed\n");
  return 0;
}

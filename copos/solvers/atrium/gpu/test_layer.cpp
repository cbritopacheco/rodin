/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the resolved wall layer that AtriumThrombosis runs by default
// (ptagx/column.inc, columnStep): the quadrature of a wall column (L01), the
// reduction of one level to the lumped film of chemistry.inc (L02), the
// balance of the diffusion stage (L03), the exact linear profile of a wall
// flux (L04), the regulation confined to [0, delta] (L05), G + M + F over the
// quadrature (L06) and positivity at a step far beyond any stability limit
// (L07); then the two pieces that advect the layer along the wall
// (ptagx/foot.inc): the weights of a triangle (L08) and the walk over the
// triangulation (L09).
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x)
  {
    return std::sqrt(x);
  }
  inline Real fabs(Real x)
  {
    return std::fabs(x);
  }
}
#include "ptagx/chemistry.inc"
#include "ptagx/column.inc"
#include "ptagx/foot.inc"

/// @brief A plain array that stands in for a Kokkos view in the walk.
struct Plain
{
  const Real* p;
  Real operator()(long i) const
  {
    return p[i];
  }
};

/// @brief The same for the tables of integers.
struct PlainInt
{
  const int* p;
  int operator()(long i) const
  {
    return p[i];
  }
};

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

/// @brief The three classes of factors of one column, laid out as columnStep
///        reads them.
struct Factors
{
  std::vector<Real> low, invp;
  std::vector<Real> ell = std::vector<Real>(3, 0);

  Factors(const ColumnRule& rule, const Chemistry& chem, Real dt, Real trace)
  {
    const Real D[3] = {
      chem.diffusivity, chem.diffusivityFibrinogen, chem.diffusivityXa};
    for (int c = 0; c < 3; ++c)
    {
      const ColumnFactors f = factorColumn(rule, D[c], dt, trace);
      low.insert(low.end(), f.low.begin(), f.low.end());
      invp.insert(invp.end(), f.invp.begin(), f.invp.end());
      ell[c] = f.ell;
    }
  }
};

/// @brief A chemistry whose reaction leaves P, G and X alone, so that the
///        transport of one column can be read on its own.
static Chemistry inert()
{
  Chemistry c;
  c.setGain(0, 0);
  c.xaRate = 0;
  c.xaDecay = 0;
  c.inhibition = 0;
  c.conversion = 0;
  c.deposition = 0;
  return c;
}

int main()
{
  const Chemistry chem;
  const Real delta = 4e-5, trace = 2.4e-4, length = 3 * delta;

  // L01. The quadrature: the masses add up to the length of the column, the
  // levels are inside it and in order, and the regulated ones are those of
  // [0, delta] unless delta covers the whole column.
  {
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    Real sum = 0;
    bool ordered = rule.s.front() > 0, inside = rule.s.back() < length;
    for (size_t j = 0; j < rule.s.size(); ++j)
    {
      sum += rule.m[j];
      if (j > 0 && rule.s[j] <= rule.s[j - 1])
        ordered = false;
    }
    check(std::fabs(sum - length) < 1e-18,
      "L01 sum of the masses is the length of the column", sum, length);
    check(ordered && inside, "L01 the levels are inside the column and in order", 1, 1);
    check(rule.regulated == 6, "L01 six regulated levels", rule.regulated, 6);
    bool split = true;
    for (int j = 0; j < 6; ++j)
      split = split && rule.s[j] < delta;
    for (size_t j = 6; j < rule.s.size(); ++j)
      split = split && rule.s[j] > delta;
    check(split, "L01 the regulated levels are those of [0, delta]", 1, 1);
    const ColumnRule covered = buildWallColumn(2 * length, length, 6, 4);
    check(covered.regulated == 14, "L01 delta over the column regulates every level",
      covered.regulated, 14);
    Real total = 0;
    for (Real m : covered.m)
      total += m;
    check(std::fabs(total - length) < 1e-18, "L01 and still adds up to the length", total,
      length);
  }

  // L02. One level at delta/2 with the trace at delta is the lumped film:
  // the exchange 2 D/delta of the formulation, to the last digit.
  {
    const Chemistry kin = inert();
    const Real dt = 0.1;
    ColumnRule one;
    one.regulated = 1;
    one.s = {delta / 2};
    one.m = {delta};
    const Factors f(one, kin, dt, delta);
    check(std::fabs(f.ell[0] - 2 * kin.diffusivity * dt / delta) < 1e-24,
      "L02 the contact of one level is l = 2 D dt/delta", f.ell[0],
      2 * kin.diffusivity * dt / delta);
    Real levels[NF] = {1.4e-3, 0, 7.35e-3, 0, 0, 0, 0};
    Real film[NF] = {1.4e-3, 0, 7.35e-3, 0, 0, 0, 0};
    const Real cInt[NS] = {1.1e-3, 0, 6.0e-3, 0, 0};
    Real out[NS], outFilm[NS];
    columnStep(kin, 1, 1, levels, one.m.data(), f.low.data(), f.invp.data(), f.ell.data(),
      cInt, dt, 0, 0, out);
    kin.film(film, cInt, dt, delta, 0, 0, outFilm);
    check(std::fabs(levels[0] - film[0]) < 1e-15 * film[0],
      "L02 the prothrombin of the film", levels[0], film[0]);
    check(std::fabs(levels[2] - film[2]) < 1e-15 * film[2],
      "L02 the fibrinogen of the film", levels[2], film[2]);
    check(std::fabs(out[0] - outFilm[0]) < 1e-14 * std::fabs(outFilm[0]),
      "L02 and the moles it hands the fluid", out[0], outFilm[0]);
  }

  // L03. The balance of the diffusion stage, m^T (c - c^n) = l (c_int - c_L)
  // + dose, read on the fibrinogen, which the inert reaction leaves alone.
  {
    const Chemistry kin = inert();
    const Real dt = 0.1;
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    const Factors f(rule, kin, dt, trace);
    const int n = static_cast<int>(rule.s.size());
    std::vector<Real> levels(NF * n, 0);
    for (int j = 0; j < n; ++j)
    {
      levels[NF * j] = 1.4e-3;
      levels[NF * j + 2] = 7.35e-3;
    }
    const Real cInt[NS] = {1.4e-3, 0, 3.0e-3, 0, 0};
    Real before = 0;
    for (int j = 0; j < n; ++j)
      before += rule.m[j] * levels[NF * j + 2];
    Real out[NS];
    columnStep(kin, n, rule.regulated, levels.data(), rule.m.data(), f.low.data(),
      f.invp.data(), f.ell.data(), cInt, dt, 0, 0, out);
    Real after = 0;
    for (int j = 0; j < n; ++j)
      after += rule.m[j] * levels[NF * j + 2];
    check(std::fabs(after - before + out[2]) < 1e-20 * (1 + std::fabs(out[2])),
      "L03 the fibrinogen the column loses is what it hands the fluid", after - before,
      -out[2]);
    check(out[2] > 0, "L03 and it flows towards the poorer fluid", out[2], 1);
  }

  // L04. The steady state of a wall flux is the exact linear profile
  // c(s) = c_int + (j/D)(trace - s), which the conductances reproduce.
  {
    const Chemistry kin = inert();
    const Real dt = 1, j = 4e-13;
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    const Factors f(rule, kin, dt, trace);
    const int n = static_cast<int>(rule.s.size());
    std::vector<Real> levels(NF * n, 0);
    const Real cInt[NS] = {0, 0, 0, 0, 0};
    Real out[NS];
    for (int step = 0; step < 20000; ++step)
    {
      columnStep(kin, n, rule.regulated, levels.data(), rule.m.data(), f.low.data(),
        f.invp.data(), f.ell.data(), cInt, dt, dt * j, 0, out);
    }
    Real worst = 0;
    for (int l = 0; l < n; ++l)
    {
      const Real want = j / kin.diffusivityXa * (trace - rule.s[l]);
      worst = std::max(worst, std::fabs(levels[NF * l + 3] - want) / want);
    }
    check(worst < 1e-9, "L04 the steady profile of a wall flux is linear and exact",
      worst, 0);
    check(std::fabs(out[3] - j) < 1e-9 * j, "L04 and it all leaves through the trace",
      out[3], j);
  }

  // L05. The regulation lives in [0, delta]: a buffer level reacts exactly as
  // a vertex of the volume does, a regulated one does not.
  {
    const Real dt = 0.1, E = 0.8;
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    const int n = static_cast<int>(rule.s.size());
    std::vector<Real> levels(NF * n, 0);
    for (int j = 0; j < n; ++j)
    {
      levels[NF * j] = chem.plasmaProthrombin();
      levels[NF * j + 1] = 2e-5;
      levels[NF * j + 2] = chem.fibrinogen0;
    }
    std::vector<Real> copy = levels;
    reactColumn(chem, n, rule.regulated, levels.data(), E, dt);
    Real volume[NS] = {copy[0], copy[1], copy[2], copy[3], copy[4]};
    Real F = 0, C = 0;
    chem.react(volume, F, C, dt, 0);
    const int buffer = rule.regulated;
    check(std::fabs(levels[NF * buffer + 1] - volume[1]) < 1e-20,
      "L05 a buffer level reacts as the volume", levels[NF * buffer + 1], volume[1]);
    // The wall law is a brake: chi takes thrombin out of the procoagulant
    // reactions but not out of the reach of antithrombin, so a regulated
    // level makes less thrombin than a vertex of the volume would.
    check(levels[1] < volume[1],
      "L05 a regulated level makes less thrombin than the volume", levels[1], volume[1]);
    check(chem.sequestered(E, copy[1]) > 0, "L05 and its chi is the wall law",
      chem.sequestered(E, copy[1]), 1);
  }

  // L06. G + M + F over the quadrature is conserved by the reaction of the
  // levels, as it is at a vertex.
  {
    const Real dt = 0.5, E = 1;
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    const int n = static_cast<int>(rule.s.size());
    std::vector<Real> levels(NF * n, 0);
    for (int j = 0; j < n; ++j)
    {
      levels[NF * j] = chem.plasmaProthrombin();
      levels[NF * j + 1] = 1e-4;
      levels[NF * j + 2] = chem.fibrinogen0;
      levels[NF * j + 4] = 1e-5;
    }
    Real before = 0, after = 0;
    for (int j = 0; j < n; ++j)
      before +=
        rule.m[j] * (levels[NF * j + 2] + levels[NF * j + 4] + levels[NF * j + NS]);
    for (int step = 0; step < 40; ++step)
      reactColumn(chem, n, rule.regulated, levels.data(), E, dt);
    for (int j = 0; j < n; ++j)
      after +=
        rule.m[j] * (levels[NF * j + 2] + levels[NF * j + 4] + levels[NF * j + NS]);
    check(std::fabs(after - before) < 1e-14 * before,
      "L06 G + M + F of the column is kept", after / before, 1);
  }

  // L07. A step far beyond any explicit limit leaves every level positive and
  // under the bounds of the formulation.
  {
    const Real dt = 100, E = 1, j = 4e-11;
    const ColumnRule rule = buildWallColumn(delta, length, 6, 4);
    const Factors f(rule, chem, dt, trace);
    const int n = static_cast<int>(rule.s.size());
    std::vector<Real> levels(NF * n, 0);
    for (int l = 0; l < n; ++l)
    {
      levels[NF * l] = chem.plasmaProthrombin();
      levels[NF * l + 2] = chem.fibrinogen0;
    }
    const Real cInt[NS] = {chem.plasmaProthrombin(), 0, chem.fibrinogen0, 0, 0};
    Real out[NS];
    bool positive = true, bounded = true, growing = true;
    for (int step = 0; step < 200; ++step)
    {
      columnStep(chem, n, rule.regulated, levels.data(), rule.m.data(), f.low.data(),
        f.invp.data(), f.ell.data(), cInt, dt, dt * j, E, out);
      for (int l = 0; l < n; ++l)
      {
        for (int k = 0; k < NF; ++k)
          positive = positive && levels[NF * l + k] >= -1e-30;
        // P + T is bounded by the plasma it is fed with; G + M + F is not,
        // because the deposit keeps what the fluid brings in.
        const Real pair = levels[NF * l] + levels[NF * l + 1];
        bounded = bounded && pair <= chem.plasmaProthrombin() * (1 + 1e-12);
        growing = growing && levels[NF * l + NS] >= 0;
      }
    }
    check(positive, "L07 every level stays positive at dt = 100 s", 1, 1);
    check(bounded, "L07 and keeps P + T <= P_0", 1, 1);
    check(growing, "L07 and never undoes the deposit", 1, 1);
    check(levels[1] > 0, "L07 the wall level did ignite", 1e6 * levels[1], 1);
  }

  // L08. The weights of a triangle: exact at a vertex, exact at the centroid,
  //      and the orthogonal projection for a point off the plane, which is
  //      what makes the advection of a layer that does not move the identity.
  {
    const Real P0[3] = {0, 0, 0}, P1[3] = {1, 0, 0}, P2[3] = {0, 2, 0};
    Real b[3];
    triangleWeights(P0, P0, P1, P2, b);
    check(std::fabs(b[0] - 1) + std::fabs(b[1]) + std::fabs(b[2]) < 1e-15,
      "L08 a vertex of the triangle weighs one", b[0], 1);
    const Real c[3] = {1.0 / 3, 2.0 / 3, 0};
    triangleWeights(c, P0, P1, P2, b);
    check(
      std::fabs(b[0] - 1.0 / 3) + std::fabs(b[1] - 1.0 / 3) + std::fabs(b[2] - 1.0 / 3) <
        1e-15,
      "L08 the centroid weighs a third each", b[1], 1.0 / 3);
    const Real above[3] = {0, 0, 0.3};
    triangleWeights(above, P0, P1, P2, b);
    check(std::fabs(b[0] - 1) + std::fabs(b[1]) + std::fabs(b[2]) < 1e-15,
      "L08 a point over a vertex projects on it", b[0], 1);
  }

  // L09. The walk over the triangulation: two triangles of a square, a target
  //      in each of them and one beyond the rim, which has to stop there with
  //      weights that are still an average.
  {
    const Real x[12] = {0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0};
    const int tri[6] = {0, 1, 2, 0, 2, 3};
    // The edge opposite vertex a is (a + 1, a + 2): the diagonal 0-2 is the
    // edge opposite vertex 1 of the first triangle and vertex 2 of the second.
    const int nb[6] = {-1, 1, -1, -1, -1, 0};
    const Plain xs{x};
    const PlainInt ts{tri}, ns{nb};
    Real b[3];
    int t = 0;
    const Real near0[3] = {0.8, 0.1, 0};
    check(walkSurface(near0, t, b, ts, ns, xs, 4) && t == 0,
      "L09 a point of the first triangle is found there", t, 0);
    t = 0;
    const Real near3[3] = {0.1, 0.8, 0};
    const bool found = walkSurface(near3, t, b, ts, ns, xs, 4);
    check(found && t == 1, "L09 the walk crosses the diagonal", t, 1);
    t = 0;
    const Real out[3] = {2.0, -1.0, 0};
    const bool inside = walkSurface(out, t, b, ts, ns, xs, 4);
    Real sum = 0, least = 1;
    for (int a = 0; a < 3; ++a)
    {
      sum += b[a];
      least = std::min(least, b[a]);
    }
    check(!inside && std::fabs(sum - 1) < 1e-14 && least >= 0,
      "L09 a target beyond the rim stops there as an average", sum, 1);
  }

  std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
  return failures ? 1 : 0;
}

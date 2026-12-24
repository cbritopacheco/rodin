/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the distal-localisation index I_dist of eq. (29) as
// AtriumThrombosis.cpp computes it. measureFilm() and volumeProthrombinFloor()
// are the solver's own (ptagx/film_measure.inc), with Kokkos stubbed by a
// serial loop.
//
// I_dist = <tau_R>_F / <tau_R>_LAA, the fibrin-weighted mean of the residence
// time over the wall of the appendage divided by its area-weighted mean. Since
// tau_R grows monotonically towards the apex, I_dist > 1 says the fibrin is
// distal and I_dist < 1 says it is proximal. The point of the index is that it
// needs no geometric partition of the appendage, so there is nothing arbitrary
// to tune -- and nothing to hide a mistake in either.
//
// Every case below has an answer that can be written down in closed form, so
// the check is against arithmetic and not against a previous run.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <memory>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
#define KOKKOS_LAMBDA [=]

template <class T>
struct View
{
    std::shared_ptr<std::vector<T>> p;
    View() = default;
    explicit View(size_t n) : p(std::make_shared<std::vector<T>>(n, T())) {}
    T& operator()(long i) const { return (*p)[static_cast<size_t>(i)]; }
    size_t extent(int) const { return p ? p->size() : 0; }
};
using RealView = View<Real>;
using IntView = View<int>;

struct Exec {};
namespace Kokkos
{
  template <class E>
  struct RangePolicy
  {
      int first, last;
      RangePolicy(int a, int b) : first(a), last(b) {}
  };
  // The reducers initialise the result to their identity, as Kokkos does: a
  // Min left at the caller's zero would silently return zero.
  template <class T>
  struct Max
  {
      T& v;
      explicit Max(T& r) : v(r) { v = -std::numeric_limits<T>::max(); }
  };
  template <class T>
  struct Min
  {
      T& v;
      explicit Min(T& r) : v(r) { v = std::numeric_limits<T>::max(); }
  };
  // A plain scalar starts at the Sum identity; Max and Min already set theirs
  // in their constructor. This has to happen ONCE, before the loop: resetting
  // inside it makes every reduction return its last element, which is exactly
  // the bug the first version of this file had.
  template <class T> void init(T& x) { x = T(); }
  template <class T> void init(Max<T>&) {}
  template <class T> void init(Min<T>&) {}
  template <class T> T& bare(T& x) { return x; }
  template <class T> T& bare(Max<T>& x) { return x.v; }
  template <class T> T& bare(Min<T>& x) { return x.v; }
  template <class P, class F, class... R>
  void parallel_reduce(const char*, P p, F f, R&&... r)
  {
    (void)std::initializer_list<int>{(init(r), 0)...};
    for (int i = p.first; i < p.last; ++i)
      f(i, bare(r)...);
  }
  inline Real sqrt(Real x) { return std::sqrt(x); }
}
#include "ptagx/chemistry.inc"

struct Nodal
{
    int nodes = 0;
    IntView region;
    RealView species, film, filmDelta, filmArea, residence;
};

#include "ptagx/film_measure.inc"

static int failures = 0;
static void check(bool ok, const char* what, double got = 0, double want = 0)
{
  if (!ok)
  {
    ++failures;
    std::printf("  FAIL %-54s got %.8g want %.8g\n", what, got, want);
  }
  else
    std::printf("  ok   %-54s %.8g\n", what, got);
}

// A strip of n wall vertices standing for the appendage, with tau_R rising
// linearly from the ostium to the apex. Everything is set per vertex so that
// each case has a closed-form answer.
struct Strip
{
    Nodal d;
    int n;
    std::vector<Real> tau;

    Strip(int n, Real tau0, Real tau1, Real area = 1.0, Real delta = 1.0) : n(n)
    {
      d.nodes = n;
      d.region = IntView(n);
      d.species = RealView(NS * n);
      d.film = RealView(NF * n);
      d.filmDelta = RealView(n);
      d.filmArea = RealView(n);
      d.residence = RealView(n);
      tau.resize(n);
      for (int i = 0; i < n; ++i)
      {
        d.region(i) = 1;
        d.filmDelta(i) = delta;
        d.filmArea(i) = area;
        tau[i] = tau0 + (tau1 - tau0) * i / (n - 1);
        d.residence(i) = tau[i];
        d.species(NS * i) = 1.4e-3;
        d.film(i) = 1.4e-3;
      }
    }

    void fibrin(int i, Real F) { d.film(i + NS * n) = F; }
    Real meanTau() const
    {
      Real s = 0;
      for (Real t : tau)
        s += t;
      return s / n;
    }
};

int main()
{
  const Chemistry chem;
  std::printf("the distal index I_dist of eq. (29)\n");

  // 1. Fibrin spread uniformly weighs every vertex the same, so the two means
  //    coincide and the index is exactly one, whatever tau_R does.
  {
    Strip s(41, 10, 300);
    for (int i = 0; i < s.n; ++i)
      s.fibrin(i, 3e-6);
    const auto m = measureFilm(s.d, chem);
    check(std::fabs(m.distalIndex - 1) < 1e-14,
      "uniform fibrin gives exactly one", m.distalIndex, 1.0);
    check(std::fabs(m.residenceRegion - s.meanTau()) < 1e-12,
      "<tau_R>_LAA is the area-weighted mean", m.residenceRegion, s.meanTau());
  }

  // 2. All the fibrin on the apex: the index is tau_max over the mean. All of
  //    it on the ostium: tau_min over the mean, which is below one.
  {
    Strip s(41, 10, 300);
    s.fibrin(s.n - 1, 1.0);
    auto m = measureFilm(s.d, chem);
    check(std::fabs(m.distalIndex - 300 / s.meanTau()) < 1e-12,
      "all the fibrin at the apex: tau_max/<tau_R>",
      m.distalIndex, 300 / s.meanTau());
    check(m.distalIndex > 1, "and it is above one", m.distalIndex, 1.0);

    Strip t(41, 10, 300);
    t.fibrin(0, 1.0);
    m = measureFilm(t.d, chem);
    check(std::fabs(m.distalIndex - 10 / t.meanTau()) < 1e-12,
      "all the fibrin at the ostium: tau_min/<tau_R>",
      m.distalIndex, 10 / t.meanTau());
    check(m.distalIndex < 1, "and it is below one", m.distalIndex, 1.0);
  }

  // 3. The index is blind to how much fibrin there is, only to where: scaling
  //    the whole field must not move it. This is what makes it comparable
  //    across doses, which is the entire point of the dose sweep.
  {
    Strip a(41, 10, 300), b(41, 10, 300);
    for (int i = 0; i < a.n; ++i)
    {
      const Real shape = std::exp(-(a.n - 1 - i) / 6.0);
      a.fibrin(i, shape);
      b.fibrin(i, 1e7 * shape);
    }
    const Real ia = measureFilm(a.d, chem).distalIndex;
    const Real ib = measureFilm(b.d, chem).distalIndex;
    check(std::fabs(ia - ib) < 1e-12 * ia,
      "invariant under scaling the fibrin by 1e7", ib, ia);
    check(ia > 1, "a tip-weighted profile reads distal", ia, 1.0);
  }

  // 4. The mid-appendage front the solver actually produced: fibrin peaked at
  //    the middle reads below one even though some of it is distal.
  {
    Strip s(41, 10, 300);
    for (int i = 0; i < s.n; ++i)
      s.fibrin(i, std::exp(-std::pow((i - 14) / 5.0, 2)));
    const auto m = measureFilm(s.d, chem);
    check(m.distalIndex < 1, "a mid-appendage front reads proximal",
      m.distalIndex, 1.0);
    std::printf("       mid-appendage front: I_dist = %.4g\n", m.distalIndex);
  }

  // 5. Area weighting: eq. (29) integrates over the surface, so vertices with
  //    a bigger patch must count more. Give the apex half of the area and the
  //    area-weighted mean has to move towards it by the amount arithmetic says.
  {
    Strip s(3, 0, 100);
    s.d.filmArea(0) = 1;
    s.d.filmArea(1) = 1;
    s.d.filmArea(2) = 2;   // tau = 0, 50, 100 with areas 1, 1, 2
    for (int i = 0; i < 3; ++i)
      s.fibrin(i, 1.0);
    const auto m = measureFilm(s.d, chem);
    const Real want = (1 * 0 + 1 * 50 + 2 * 100) / 4.0;
    check(std::fabs(m.residenceRegion - want) < 1e-12,
      "<tau_R>_LAA weights by the area of the patch", m.residenceRegion, want);
  }

  // 6. Degenerate cases must give zero and not a NaN: no fibrin anywhere, and
  //    no residence field at all. Both happen in a real run, the first at the
  //    very first step and the second whenever tau_R is not solved.
  {
    Strip s(11, 10, 300);
    auto m = measureFilm(s.d, chem);
    check(m.distalIndex == 0 && m.residenceFibrin == 0,
      "no fibrin yet: zero, not NaN", m.distalIndex, 0);

    Strip t(11, 10, 300);
    for (int i = 0; i < t.n; ++i)
      t.fibrin(i, 1.0);
    t.d.residence = RealView();          // not solved
    m = measureFilm(t.d, chem);
    check(m.distalIndex == 0, "tau_R not solved: zero, not NaN", m.distalIndex, 0);
    check(m.fibrin > 0, "and the fibrin is still measured", m.fibrin, 11.0);
  }

  // 7. The two prothrombin floors, over the film and over the volume. Both are
  //    minima restricted to the appendage, so a low value outside it must not
  //    be picked up: that is what tells a sub-threshold run from a burnt one.
  {
    Strip s(11, 10, 300);
    for (int i = 0; i < s.n; ++i)
      s.fibrin(i, 1.0);
    s.d.film(4) = 2.5e-5;                // the apex of the film runs low
    s.d.species(NS * 7) = 9e-5;            // and so does the volume behind it
    s.d.region(9) = 0;                   // this one is outside the appendage
    s.d.film(9) = 1e-12;
    s.d.species(NS * 9) = 1e-12;
    const auto m = measureFilm(s.d, chem);
    check(std::fabs(m.minProthrombinRegion - 2.5e-5) < 1e-18,
      "min P over the film, inside the appendage only",
      m.minProthrombinRegion, 2.5e-5);
    check(std::fabs(volumeProthrombinFloor(s.d) - 9e-5) < 1e-18,
      "min P over the volume, inside the appendage only",
      volumeProthrombinFloor(s.d), 9e-5);
  }

  std::printf("\n%s (%d failures)\n",
    failures ? "SOME CHECKS FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

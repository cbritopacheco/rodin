/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the residence time tau_R of AtriumThrombosis.cpp. The two kernels
// (advectResidence and wallResidence, ptagx/residence.inc) and the walk that
// finds the foot of a characteristic (ptagx/foot.inc) are the solver's own,
// with Kokkos stubbed out by a serial loop and views backed by std::vector.
//
// What it establishes:
//   1. In a uniform flow the exact steady solution of
//          d tau_R/dt + u . grad tau_R = 1,  tau_R = 0 at the inlet
//      is tau_R = x/U. The scheme reproduces its GRADIENT to machine
//      precision (a P1 interpolation of a linear field is exact) and its
//      offset to within one time step, which is the inlet layer of a
//      first-order-in-time semi-Lagrangian step.
//   2. That offset halves when dt halves: first order, nothing worse hiding.
//   3. In quiescent fluid tau_R grows by exactly dt per step and stops at the
//      ceiling.
//   4. At a no-slip vertex the value is taken from the fluid above and not
//      from the characteristic that does not move. Without this the wall
//      would read n dt everywhere and the modulator would be blind.
//   5. Feet stored once per phase (FootTableT, as FootCache keeps them) give
//      the same tau_R, bit for bit, as feet traced at every step.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
#define KOKKOS_LAMBDA [=]

/// std::vector with the interface of a Kokkos view: a copy aliases, so that
/// a lambda capturing it by value writes to the same storage.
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
  inline Real fabs(Real x) { return std::fabs(x); }
  template <class E>
  struct RangePolicy
  {
      int first, last;
      RangePolicy(int a, int b) : first(a), last(b) {}
  };
  template <class P, class F>
  void parallel_for(const char*, P p, F f)
  {
    for (int i = p.first; i < p.last; ++i)
      f(i);
  }
  /// Four scalar reducers, the signature measureResidence() uses.
  template <class P, class F, class... R>
  void parallel_reduce(const char*, P p, F f, R&... r)
  {
    for (int i = p.first; i < p.last; ++i)
      f(i, r...);
  }
}

/// The members of the solver's Nodal that the two kernels touch.
struct Nodal
{
    int nodes = 0;
    IntView cellVertices, cellNeighbours, nodeOffsets, nodeCells, interior, region;
    RealView coordinates, volume, veinNormal, residence, residenceAdvected, wallArea;
};

#include "ptagx/foot.inc"
#include "ptagx/residence.inc"
#include "ptagx/residence_measure.inc"

static int failures = 0;
static void check(bool ok, const char* what, double got = 0, double want = 0)
{
  if (!ok)
  {
    ++failures;
    std::printf("  FAIL %-56s got %.8g want %.8g\n", what, got, want);
  }
  else
    std::printf("  ok   %-56s %.8g\n", what, got);
}

// ---------------------------------------------------------------------------
// A box of nx x ny x nz cells, each cut into six tetrahedra, with the faces at
// x = 0 and x = Lx open (the inlet carrying a vein normal) and the rest wall.
// ---------------------------------------------------------------------------
struct Box
{
    int nx, ny, nz, nodes, cells;
    Real Lx, Ly, Lz;
    Nodal d;
    std::vector<Real> xs;        // host copy of the coordinates
    std::vector<char> onWall;    // y = 0 or y = Ly
};

static Box box(int nx, int ny, int nz, Real Lx, Real Ly, Real Lz, bool wallsInY)
{
  Box m{nx, ny, nz, 0, 0, Lx, Ly, Lz, {}, {}, {}};
  const int sx = nx + 1, sy = ny + 1, sz = nz + 1;
  m.nodes = sx * sy * sz;
  const auto id = [&](int i, int j, int k) { return (k * sy + j) * sx + i; };

  std::vector<Real> x(3 * m.nodes);
  for (int k = 0; k < sz; ++k)
    for (int j = 0; j < sy; ++j)
      for (int i = 0; i < sx; ++i)
      {
        const int v = id(i, j, k);
        x[v] = Lx * i / nx;
        x[v + m.nodes] = Ly * j / ny;
        x[v + 2 * m.nodes] = Lz * k / nz;
      }

  static const int kuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7},
    {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}};
  std::vector<int> cv;
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
      {
        const int c[8] = {id(i, j, k), id(i + 1, j, k), id(i, j + 1, k),
          id(i + 1, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1),
          id(i, j + 1, k + 1), id(i + 1, j + 1, k + 1)};
        for (auto& t : kuhn)
          for (int a = 0; a < 4; ++a)
            cv.push_back(c[t[a]]);
      }
  m.cells = static_cast<int>(cv.size()) / 4;

  // Neighbour across the face opposite to each vertex.
  std::vector<int> nb(4 * m.cells, -1);
  std::map<std::array<int, 3>, std::pair<int, int>> faces;
  for (int c = 0; c < m.cells; ++c)
    for (int a = 0; a < 4; ++a)
    {
      int f[3], n = 0;
      for (int b = 0; b < 4; ++b)
        if (b != a)
          f[n++] = cv[4 * c + b];
      std::sort(f, f + 3);
      const std::array<int, 3> key{f[0], f[1], f[2]};
      auto it = faces.find(key);
      if (it == faces.end())
        faces.emplace(key, std::make_pair(c, a));
      else
      {
        nb[4 * c + a] = it->second.first;
        nb[4 * it->second.first + it->second.second] = c;
      }
    }
  // The remaining faces are boundary: open at x = 0 and x = Lx, wall elsewhere
  // (or open in y too when there are no walls in y).
  const Real tol = 1e-12 * Lx;
  for (int c = 0; c < m.cells; ++c)
    for (int a = 0; a < 4; ++a)
    {
      if (nb[4 * c + a] != -1)
        continue;
      bool atInlet = true, atOutlet = true, inY = true;
      for (int b = 0; b < 4; ++b)
      {
        if (b == a)
          continue;
        const int v = cv[4 * c + b];
        atInlet &= x[v] < tol;
        atOutlet &= x[v] > Lx - tol;
        inY &= x[v + m.nodes] < tol || x[v + m.nodes] > Ly - tol;
      }
      if (atInlet || atOutlet || (!wallsInY && inY))
        nb[4 * c + a] = -2;
    }

  std::vector<int> offsets(m.nodes + 1, 0), incident;
  for (int c = 0; c < m.cells; ++c)
    for (int a = 0; a < 4; ++a)
      ++offsets[cv[4 * c + a] + 1];
  for (int i = 0; i < m.nodes; ++i)
    offsets[i + 1] += offsets[i];
  incident.resize(offsets[m.nodes]);
  {
    std::vector<int> at(offsets.begin(), offsets.end() - 1);
    for (int c = 0; c < m.cells; ++c)
      for (int a = 0; a < 4; ++a)
        incident[at[cv[4 * c + a]]++] = c;
  }

  // Lumped volume: a quarter of each incident tetrahedron.
  std::vector<Real> volume(m.nodes, 0.0);
  for (int c = 0; c < m.cells; ++c)
  {
    Real e[3][3];
    for (int a = 0; a < 3; ++a)
      for (int k = 0; k < 3; ++k)
        e[a][k] = x[cv[4 * c + a + 1] + k * m.nodes] - x[cv[4 * c] + k * m.nodes];
    const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
      e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
      e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
    const Real v = std::fabs(det) / 6;
    for (int a = 0; a < 4; ++a)
      volume[cv[4 * c + a]] += v / 4;
  }

  std::vector<Real> vein(3 * m.nodes, 0.0);
  std::vector<int> interior(m.nodes, 1);
  m.onWall.assign(m.nodes, 0);
  for (int i = 0; i < m.nodes; ++i)
  {
    if (x[i] < tol)
      vein[i] = -1; // the inlet carries a vein normal: fresh blood
    if (wallsInY && (x[i + m.nodes] < tol || x[i + m.nodes] > Ly - tol))
    {
      interior[i] = 0;
      m.onWall[i] = 1;
    }
  }

  const auto up = [](const auto& v) {
    View<typename std::decay<decltype(v[0])>::type> w(v.size());
    for (size_t i = 0; i < v.size(); ++i)
      w(static_cast<long>(i)) = v[i];
    return w;
  };
  m.d.nodes = m.nodes;
  m.d.cellVertices = up(cv);
  m.d.cellNeighbours = up(nb);
  m.d.nodeOffsets = up(offsets);
  m.d.nodeCells = up(incident);
  m.d.interior = up(interior);
  m.d.coordinates = up(x);
  m.d.volume = up(volume);
  m.d.veinNormal = up(vein);
  m.d.residence = RealView(m.nodes);
  m.d.residenceAdvected = RealView(m.nodes);
  // The downstream half plays the part of the appendage, with a unit area on
  // every wall vertex, so that measureResidence() has both groups to average.
  std::vector<int> inside(m.nodes, 0);
  std::vector<Real> wallArea(m.nodes, 0.0);
  for (int i = 0; i < m.nodes; ++i)
  {
    inside[i] = x[i] > 0.5 * Lx ? 1 : 0;
    if (interior[i] == 0)
      wallArea[i] = 1.0;
  }
  m.d.region = up(inside);
  m.d.wallArea = up(wallArea);
  m.xs = x;
  return m;
}

/// One stored snapshot of a prescribed velocity field.
static RealView replayOf(const Box& m, Real U, bool poiseuille)
{
  RealView r(3 * m.nodes);
  for (int i = 0; i < m.nodes; ++i)
  {
    Real u = U;
    if (poiseuille)
    {
      const Real y = m.xs[i + m.nodes] / m.Ly; // 0 at one wall, 1 at the other
      u = 4 * U * y * (1 - y);
    }
    r(i) = u;
    r(i + m.nodes) = 0;
    r(i + 2 * m.nodes) = 0;
  }
  return r;
}

// ---------------------------------------------------------------------------
// 1 and 2. Uniform flow: the exact solution and the order.
//
// The Courant number U dt/h is kept away from an integer on purpose. When it
// is an exact integer the foot of every vertex lands on another vertex, the
// interpolation never mixes them, and the lattice splits into as many
// independent families as the integer: each keeps its own inlet offset, the
// field is still a staircase of exact slope piecewise but its offset jumps
// between families. That is a true property of a semi-Lagrangian step, it is
// harmless (the set of integer Courant numbers has measure zero on a real
// mesh, and the solver sub-steps), and it is recorded here so that a future
// reader does not mistake it for a bug. A first version of this test used
// U dt = 2 h and measured exactly that split.
//
// The slope is measured on the downstream half of the box, for a reason worth
// recording. With U dt = 1.2 h the foot of node i falls between i - 2 and
// i - 1 with weights 0.2 and 0.8, so the steady profile obeys
//     tau_i = 0.8 tau_{i-1} + 0.2 tau_{i-2} + dt,
// whose characteristic roots are r = 1 (the free offset, fixed by the inlet)
// and r = -0.2 (a spatial transient). The particular solution has slope
// dt/1.2 per node = h/U exactly, which is the right answer. The r = -0.2 mode
// is injected by the inlet and dies as 0.2^i: at the fourth node it is still
// 1.6e-3 of its amplitude, which is where an earlier version of this test
// measured 4e-4 s and called it a failure. It is not: by the twentieth node
// it is below 1e-14. Measuring downstream is therefore not hiding anything,
// it is staying away from a boundary layer that is part of the scheme.
// ---------------------------------------------------------------------------
static Real uniform(Real dt, int substeps, bool report)
{
  const Real Lx = 0.1, U = 0.01;        // 10 s of transit, h = 2.5 mm
  Box m = box(40, 4, 4, Lx, 0.01, 0.01, false);
  const RealView replay = replayOf(m, U, false);
  const Real cap = 1e6;
  const Real dtSub = dt / substeps;
  const long steps = static_cast<long>(60 / dt);  // six transits: steady
  for (long n = 0; n < steps; ++n)
  {
    advectResidence(m.d, replay, 1, 0, substeps, dtSub, dt, cap);
    wallResidence(m.d);
  }

  // The gradient: compare against x/U on the vertices safely downstream of the
  // inlet layer, after removing the common offset.
  const Real far = 0.5 * Lx;
  Real offset = 0, worstSlope = 0, worstValue = 0;
  int reference = -1;
  for (int i = 0; i < m.nodes && reference < 0; ++i)
    if (m.xs[i] > far)
    {
      reference = i;
      offset = m.d.residence(i) - m.xs[i] / U;
    }
  for (int i = 0; i < m.nodes; ++i)
  {
    const Real x = m.xs[i];
    const Real t = m.d.residence(i);
    worstValue = std::max(worstValue, std::fabs(t - x / U));
    if (x > far)
      worstSlope = std::max(worstSlope, std::fabs(t - x / U - offset));
  }
  if (report)
  {
    check(worstSlope < 1e-11, "uniform flow: d tau_R/dx = 1/U to machine precision",
      worstSlope, 0);
    check(worstValue <= dt * (1 + 1e-9),
      "uniform flow: tau_R within one step of x/U everywhere", worstValue, dt);
    std::printf("       offset at dt = %g s: %.4g s\n", dt, std::fabs(offset));
  }
  return worstValue;
}

static void uniformFlow()
{
  std::printf("\nuniform flow: the exact steady solution tau_R = x/U\n");
  uniform(0.3, 1, true);              // U dt = 1.2 h
  // First order: halving dt halves the departure from x/U.
  const Real e1 = uniform(0.3, 1, false);
  const Real e2 = uniform(0.15, 1, false);
  const Real e3 = uniform(0.075, 1, false);
  check(std::fabs(e1 / e2 - 2) < 0.25 && std::fabs(e2 / e3 - 2) < 0.25,
    "error halves when dt halves (first order in time)", e1 / e2, 2.0);
  std::printf("       %.5g -> %.5g -> %.5g s\n", e1, e2, e3);

  // Sub-stepping the characteristic must not change a linear field.
  Box a = box(40, 4, 4, 0.1, 0.01, 0.01, false);
  (void)a;
  const Real one = uniform(0.3, 1, false);
  const Real four = uniform(0.3, 4, false);
  check(std::fabs(one - four) < 1e-9,
    "sub-stepping the foot leaves a linear field unchanged",
    std::fabs(one - four), 0);
}

// ---------------------------------------------------------------------------
// 3. Quiescent fluid and the ceiling.
// ---------------------------------------------------------------------------
static void quiescent()
{
  std::printf("\nquiescent fluid: tau_R counts the seconds and stops at the cap\n");
  Box m = box(6, 4, 4, 0.01, 0.01, 0.01, false);
  const RealView replay = replayOf(m, 0.0, false);
  const Real dt = 0.5, cap = 20.0;
  Real worst = 0;
  for (long n = 1; n <= 30; ++n)
  {
    advectResidence(m.d, replay, 1, 0, 1, dt, dt, cap);
    wallResidence(m.d);
    const Real want = std::min<Real>(n * dt, cap);
    for (int i = 0; i < m.nodes; ++i)
      worst = std::max(worst, std::fabs(m.d.residence(i) - want));
  }
  check(worst < 1e-12, "tau_R = min(n dt, cap) at every vertex", worst, 0);
  Real above = 0;
  for (int i = 0; i < m.nodes; ++i)
    above = std::max(above, m.d.residence(i) - cap);
  check(above <= 0, "the ceiling is never exceeded", above, 0);
}

// ---------------------------------------------------------------------------
// 4. The no-slip wall takes its value from the fluid above it.
// ---------------------------------------------------------------------------
static void wall()
{
  std::printf("\nno-slip wall: tau_R comes from the fluid above, not from the wall\n");
  Box m = box(20, 8, 2, 0.1, 0.02, 0.01, true);
  const RealView replay = replayOf(m, 0.02, true); // zero on both walls in y
  const Real dt = 0.5, cap = 1e6;
  const long steps = 200;
  for (long n = 0; n < steps; ++n)
  {
    advectResidence(m.d, replay, 1, 0, 1, dt, dt, cap);
    wallResidence(m.d);
  }
  // Without wallResidence() a wall vertex would hold steps * dt exactly.
  const Real naive = steps * dt;
  Real worstWall = 0, maxWall = 0;
  int walls = 0;
  for (int i = 0; i < m.nodes; ++i)
  {
    if (m.onWall[i] != 1)
      continue;
    ++walls;
    maxWall = std::max(maxWall, m.d.residence(i));
    // The expected value: the volume-weighted mean of the advected values of
    // the neighbours off the wall, recomputed here from the mesh.
    Real sum = 0, weight = 0;
    for (int j = m.d.nodeOffsets(i); j < m.d.nodeOffsets(i + 1); ++j)
      for (int a = 0; a < 4; ++a)
      {
        const int v = m.d.cellVertices(4 * m.d.nodeCells(j) + a);
        if (!m.d.interior(v))
          continue;
        const Real w = m.d.volume(v);
        sum += w * m.d.residenceAdvected(v);
        weight += w;
      }
    if (weight > 0)
      worstWall = std::max(worstWall, std::fabs(m.d.residence(i) - sum / weight));
  }
  std::printf("       %d wall vertices, %ld steps of %g s\n", walls, steps, dt);

  // measureResidence(): the same two means, recomputed here from the mesh.
  Real got[2] = {0, 0}, want[2] = {0, 0}, weight[2] = {0, 0};
  measureResidence(m.d, got[0], got[1]);
  for (int i = 0; i < m.nodes; ++i)
  {
    if (m.d.interior(i) || !(m.d.wallArea(i) > 0))
      continue;
    const int g = m.d.region(i) ? 0 : 1;
    want[g] += m.d.wallArea(i) * m.d.residence(i);
    weight[g] += m.d.wallArea(i);
  }
  for (int g = 0; g < 2; ++g)
    want[g] = weight[g] > 0 ? want[g] / weight[g] : 0;
  check(std::fabs(got[0] - want[0]) < 1e-12 && std::fabs(got[1] - want[1]) < 1e-12,
    "measureResidence(): the two wall means are right", got[0], want[0]);
  std::printf("       tau_R on the wall: %.4g s in the region, %.4g s off it\n",
    got[0], got[1]);
  check(worstWall < 1e-12, "the wall value is the mean of the fluid above it",
    worstWall, 0);
  check(maxWall < 0.5 * naive,
    "the wall does not simply count the steps (n dt would be the bug)",
    maxWall, naive);
}

// ---------------------------------------------------------------------------
// 5. The trap: a spin-up that is too short reports its initial condition.
//
// tau_R is started at the ceiling, so a region settles from above over several
// exchange times. In a box of length L swept at U the exact mean of x/U over
// the vertices is close to L/(2U), and the exchange time is L/U. Spinning for
// a small fraction of L/U leaves the field essentially where it started, and
// the number that comes out is the ceiling and not the flow.
//
// This is not hypothetical. The first version of the solver spun for three
// cardiac periods, 2.55 s of blood against a ceiling of 600 s, and reported
// 550 s on the wall of the appendage -- 8 % away from its initial value and
// perhaps twenty times the true residence. The check below pins the two ends
// of that mistake so it cannot come back unnoticed.
// ---------------------------------------------------------------------------
static Real spunMean(Real transits)
{
  const Real Lx = 0.1, U = 0.01, dt = 0.3, cap = 600;  // one transit = 10 s
  Box m = box(40, 4, 4, Lx, 0.01, 0.01, false);
  const RealView replay = replayOf(m, U, false);
  for (int i = 0; i < m.nodes; ++i)
    m.d.residence(i) = cap;                            // the solver's start
  const long steps = static_cast<long>(transits * (Lx / U) / dt);
  for (long n = 0; n < steps; ++n)
  {
    advectResidence(m.d, replay, 1, 0, 1, dt, dt, cap);
    wallResidence(m.d);
  }
  Real sum = 0;
  for (int i = 0; i < m.nodes; ++i)
    sum += m.d.residence(i);
  return sum / m.nodes;
}

static void spinUp()
{
  std::printf("\nan under-spun tau_R reports its initial condition\n");
  const Real exact = 0.1 / (2 * 0.01);                 // mean of x/U = L/(2U)
  const Real brief = spunMean(0.05);                   // the old bug
  const Real settled = spunMean(6.0);
  check(brief > 10 * exact,
    "0.05 transits: still the ceiling, not the flow", brief, 600.0);
  // The converged field is x/U plus the inlet offset bounded by one step, so
  // its mean is L/(2U) + that offset: dt is the tolerance, not a percentage.
  check(std::fabs(settled - exact) < 0.3,
    "6 transits: L/(2U) to within one step", settled, exact);
  std::printf("       %.4g s after 0.05 transits, %.4g s after 6, exact %.4g s"
    " (+%.3g of inlet offset)\n", brief, settled, exact, settled - exact);
}

// ---------------------------------------------------------------------------
// 6. The two convergence criteria, side by side on the same field.
//
// The spin-up has to decide when tau_R has stopped moving. The first version
// of the solver compared the RELATIVE CHANGE PER PERIOD,
//     |tau(t) - tau(t - w)| / tau  <  tol,
// which is (dtau/dt) w / tau and therefore shrinks with the window: it can be
// satisfied by making w small, whatever the field is doing. In the atrium, with
// w = 0.85 s and a mean of 242 s still climbing at 0.26 s/s, it came to 0.097 %
// against a tolerance of 0.1 % and declared victory. The field then kept
// climbing right through the chemistry.
//
// The criterion now is the DRIFT RATE dtau/dt, dimensionless because both are
// times: exactly 1 at the start -- with no exchange a parcel ages a second per
// second -- and zero at the steady state. No window to game.
//
// This check runs both on the same box and pins the difference.
// ---------------------------------------------------------------------------
static void criteria()
{
  std::printf("\nthe drift-rate criterion against the per-period one\n");
  const Real Lx = 0.1, U = 0.01, dt = 0.1, cap = 1e6;
  const Real window = 3 * dt;             // the "period" of the old criterion
  const Real tol = 1e-3;

  Box m = box(40, 4, 4, Lx, 0.01, 0.01, false);
  const RealView replay = replayOf(m, U, false);
  const auto mean = [&] {
    Real s = 0;
    for (int i = 0; i < m.nodes; ++i)
      s += m.d.residence(i);
    return s / m.nodes;
  };

  Real was = 0, driftAtOld = -1, errorAtNew = -1, settled = 0;
  bool firedOld = false, firedNew = false;
  const Real asymptote = 0.1 / (2 * 0.01);  // L/(2U), to within the inlet offset
  for (long n = 1; n <= 20000; ++n)
  {
    advectResidence(m.d, replay, 1, 0, 1, dt, dt, cap);
    wallResidence(m.d);
    if (n % 3)
      continue;
    const Real now = mean();
    const Real drift = std::fabs(now - was) / window;
    const Real relative = std::fabs(now - was) / std::max(now, Real(1e-9));
    if (!firedOld && n > 3 && relative < tol)
    {
      firedOld = true;
      driftAtOld = drift;
    }
    if (!firedNew && n > 3 && drift < tol)
    {
      firedNew = true;
      errorAtNew = std::fabs(now - asymptote);
      settled = now;
    }
    was = now;
  }
  check(firedOld && firedNew, "both criteria fire eventually",
    firedOld + firedNew, 2);
  // The old one fires while the field is still moving far faster than the
  // tolerance it claims to enforce. That gap IS the bug.
  check(driftAtOld > 10 * tol,
    "the per-period rule fires while still drifting fast", driftAtOld, tol);
  // The new one only fires once the mean is where it belongs. The target is
  // L/(2U) plus the inlet offset that the first check of this file bounds by
  // one step, so one step is the tolerance here too, not a percentage.
  check(errorAtNew >= 0 && errorAtNew < dt,
    "the drift rule fires at L/(2U), within one step", errorAtNew, dt);
  std::printf("       per-period fired at drift %.4g s/s against a tolerance of"
    " %.4g: %.0fx too loose\n", driftAtOld, tol, driftAtOld / tol);
  std::printf("       drift rule settled at %.4g s, L/(2U) = %.4g, offset %.3g\n",
    settled, asymptote, settled - asymptote);
}

// ---------------------------------------------------------------------------
// 5. Stored feet. Poiseuille flow between two walls in y, three sub-steps, a
// pulsating cycle of four snapshots: the feet are Still on the walls, Opening
// near the inlet and Inside elsewhere. One copy traces at every step, the
// other reads the table of its phase; the two must agree exactly.
// ---------------------------------------------------------------------------
static void storedFeet()
{
  std::printf("\nstored feet: the same tau_R as feet traced at every step\n");
  Box traced = box(20, 8, 2, 0.1, 0.02, 0.01, true);
  Box stored = box(20, 8, 2, 0.1, 0.02, 0.01, true);
  const int snapshots = 4, substeps = 3;
  const Real dt = 0.6, dtSub = dt / substeps, cap = 1e6;
  const int nodes = traced.nodes;
  RealView replay(3 * nodes * snapshots);
  for (int s = 0; s < snapshots; ++s)
  {
    const RealView u = replayOf(traced, 0.02 * (1 + 0.5 * s), true);
    for (int k = 0; k < 3 * nodes; ++k)
      replay(3L * s * nodes + k) = u(k);
  }
  std::vector<FootTableT<IntView, RealView>> tables(snapshots);
  int kinds[3] = {0, 0, 0};
  for (int s = 0; s < snapshots; ++s)
  {
    tables[s] = {IntView(nodes), RealView(4 * nodes)};
    const Nodal& d = stored.d;
    for (int i = 0; i < nodes; ++i)
    {
      int c = 0;
      Real b[4];
      const Foot foot = traceFoot(i, replay, snapshots, s, substeps, dtSub, d.cellVertices,
        d.cellNeighbours, d.nodeOffsets, d.nodeCells, d.coordinates, nodes, c, b);
      tables[s].code(i) = footCode(foot, c);
      for (int a = 0; a < 4; ++a)
        tables[s].weight(i + a * nodes) = b[a];
      ++kinds[static_cast<int>(foot)];
    }
  }
  check(kinds[0] > 0 && kinds[1] > 0 && kinds[2] > 0,
    "the table holds Still, Inside and Opening feet", kinds[0] + kinds[1] + kinds[2],
    3 * nodes);
  Real worst = 0;
  for (long n = 1; n <= 40; ++n)
  {
    const int phase = static_cast<int>(n % snapshots);
    advectResidence(traced.d, replay, snapshots, phase, substeps, dtSub, dt, cap);
    wallResidence(traced.d);
    advectResidence(stored.d, replay, snapshots, phase, substeps, dtSub, dt, cap,
      tables[phase]);
    wallResidence(stored.d);
  }
  for (int i = 0; i < nodes; ++i)
    worst = std::max(worst, std::fabs(traced.d.residence(i) - stored.d.residence(i)));
  check(worst == 0, "stored and traced feet: max |difference| of tau_R", worst, 0);
}

int main()
{
  uniformFlow();
  quiescent();
  wall();
  storedFeet();
  spinUp();
  criteria();
  std::printf("\n%s (%d failures)\n",
    failures ? "SOME CHECKS FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

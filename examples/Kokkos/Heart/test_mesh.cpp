// Checks of the two mesh-level pieces of AtriumThrombosis.cpp that a silent
// bug would ruin: the walk that finds the foot of a characteristic
// (locateFoot, taken verbatim) and the share-out of the wall dose over the
// first layer of vertices off the wall (the same algorithm as the solver).
//
// The mesh is a cube of n^3 cells of six tetrahedra, which has a wall (all the
// boundary) and a known volume, so the dose can be checked against the area.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real fabs(Real x) { return std::fabs(x); }
}
/// std::vector with the operator() of a Kokkos view.
template <class T>
struct V
{
    const std::vector<T>* v;
    V(const std::vector<T>& x) : v(&x) {}
    T operator()(int i) const { return (*v)[static_cast<size_t>(i)]; }
};
#include "foot_extract.inc"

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

struct Mesh
{
    int n, nodes, cells;
    std::vector<Real> x;      // nodes * 3, as the solver: i + k * nodes
    std::vector<int> cv;      // 4 per cell
    std::vector<int> nb;      // 4 per cell, -1 wall, -2 opening
    std::vector<int> offsets, incident;
    std::vector<Real> volume; // lumped
    std::vector<char> interior;
    std::vector<Real> area;   // lumped wall area
    Real h;
};

static Mesh cube(int n, bool openTop)
{
  Mesh m;
  m.n = n;
  const int s = n + 1;
  m.nodes = s * s * s;
  m.h = 1.0 / n;
  m.x.resize(3 * m.nodes);
  const auto id = [&](int i, int j, int k) { return (k * s + j) * s + i; };
  for (int k = 0; k <= n; ++k)
    for (int j = 0; j <= n; ++j)
      for (int i = 0; i <= n; ++i)
      {
        const int v = id(i, j, k);
        m.x[v] = i * m.h;
        m.x[v + m.nodes] = j * m.h;
        m.x[v + 2 * m.nodes] = k * m.h;
      }
  // Six tetrahedra per cube, the Kuhn subdivision: every one has the diagonal
  // 0-7, so the faces match between neighbouring cubes.
  static const int kuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7},
    {0, 4, 5, 7}, {0, 4, 6, 7}};
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i)
      {
        const int c[8] = {id(i, j, k), id(i + 1, j, k), id(i, j + 1, k),
          id(i + 1, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i, j + 1, k + 1),
          id(i + 1, j + 1, k + 1)};
        for (auto& t : kuhn)
        {
          for (int a = 0; a < 4; ++a)
            m.cv.push_back(c[t[a]]);
        }
      }
  m.cells = static_cast<int>(m.cv.size()) / 4;
  // Node to cell incidence and the lumped volume.
  m.offsets.assign(m.nodes + 1, 0);
  m.volume.assign(m.nodes, 0.0);
  for (int c = 0; c < m.cells; ++c)
  {
    for (int a = 0; a < 4; ++a)
      ++m.offsets[m.cv[4 * c + a] + 1];
  }
  for (int i = 0; i < m.nodes; ++i)
    m.offsets[i + 1] += m.offsets[i];
  m.incident.assign(4 * m.cells, 0);
  std::vector<int> next(m.offsets.begin(), m.offsets.end() - 1);
  for (int c = 0; c < m.cells; ++c)
  {
    Real e[3][3];
    for (int a = 1; a < 4; ++a)
    {
      for (int k = 0; k < 3; ++k)
        e[a - 1][k] = m.x[m.cv[4 * c + a] + k * m.nodes] - m.x[m.cv[4 * c] + k * m.nodes];
    }
    const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
      e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
      e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
    for (int a = 0; a < 4; ++a)
    {
      m.incident[next[m.cv[4 * c + a]]++] = c;
      m.volume[m.cv[4 * c + a]] += std::fabs(det) / 24;
    }
  }
  // Neighbour across each face, matched by the sorted vertices (as the solver).
  m.nb.assign(4 * m.cells, -1);
  {
    std::vector<std::pair<long long, int>> faces;
    faces.reserve(4 * m.cells);
    for (int c = 0; c < m.cells; ++c)
    {
      for (int a = 0; a < 4; ++a)
      {
        long long v[3] = {m.cv[4 * c + (a + 1) % 4], m.cv[4 * c + (a + 2) % 4],
          m.cv[4 * c + (a + 3) % 4]};
        std::sort(v, v + 3);
        faces.push_back({(v[0] << 42) | (v[1] << 21) | v[2], 4 * c + a});
      }
    }
    std::sort(faces.begin(), faces.end());
    for (size_t i = 1; i < faces.size(); ++i)
    {
      if (faces[i].first == faces[i - 1].first)
      {
        m.nb[faces[i].second] = faces[i - 1].second / 4;
        m.nb[faces[i - 1].second] = faces[i].second / 4;
      }
    }
  }
  // The boundary: all of it is wall, unless openTop, where z = 1 is an opening.
  m.interior.assign(m.nodes, 1);
  m.area.assign(m.nodes, 0.0);
  for (int c = 0; c < m.cells; ++c)
  {
    for (int a = 0; a < 4; ++a)
    {
      if (m.nb[4 * c + a] >= 0)
        continue;
      const int v[3] = {m.cv[4 * c + (a + 1) % 4], m.cv[4 * c + (a + 2) % 4],
        m.cv[4 * c + (a + 3) % 4]};
      bool top = true;
      for (int t = 0; t < 3; ++t)
        top = top && std::fabs(m.x[v[t] + 2 * m.nodes] - 1.0) < 1e-12;
      if (openTop && top)
      {
        m.nb[4 * c + a] = -2;
        continue;
      }
      Real e1[3], e2[3];
      for (int k = 0; k < 3; ++k)
      {
        e1[k] = m.x[v[1] + k * m.nodes] - m.x[v[0] + k * m.nodes];
        e2[k] = m.x[v[2] + k * m.nodes] - m.x[v[0] + k * m.nodes];
      }
      const Real cr[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0]};
      const Real twice = std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
      for (int t = 0; t < 3; ++t)
      {
        m.interior[v[t]] = 0;
        m.area[v[t]] += twice / 6; // a third of the face area
      }
    }
  }
  return m;
}

/// The share-out of the solver, verbatim in its logic.
static void layer(const Mesh& m, const std::vector<Real>& activation,
  std::vector<Real>& source, std::vector<Real>& sink, size_t& isolated)
{
  source.assign(m.nodes, 0.0);
  sink.assign(m.nodes, 0.0);
  isolated = 0;
  constexpr int maxLevels = 6;
  std::vector<int> stamp(m.nodes, -1), frontier, next, neighbourhood;
  for (int i = 0; i < m.nodes; ++i)
  {
    if (m.interior[i] || m.area[i] <= 0)
      continue;
    neighbourhood.clear();
    frontier.assign(1, i);
    stamp[i] = i;
    int level = 0;
    while (neighbourhood.empty() && level < maxLevels && !frontier.empty())
    {
      next.clear();
      for (int f : frontier)
      {
        for (int j = m.offsets[f]; j < m.offsets[f + 1]; ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = m.cv[4 * m.incident[j] + a];
            if (stamp[v] == i)
              continue;
            stamp[v] = i;
            if (m.interior[v])
              neighbourhood.push_back(v);
            else
              next.push_back(v);
          }
        }
      }
      frontier.swap(next);
      ++level;
    }
    if (neighbourhood.empty())
    {
      ++isolated;
      continue;
    }
    Real weight = 0;
    for (int v : neighbourhood)
      weight += m.volume[v];
    if (!(weight > 0))
    {
      ++isolated;
      continue;
    }
    const Real dose = activation[i] * m.area[i] / weight;
    const Real protection = (1 - activation[i]) * m.area[i] / weight;
    for (int v : neighbourhood)
    {
      source[v] += dose;
      sink[v] += protection;
    }
  }
}

int main()
{
  std::printf("Mesh pieces of AtriumThrombosis\n");
  const int n = 6;
  const Mesh m = cube(n, false);
  Real totalVolume = 0, totalArea = 0;
  for (int i = 0; i < m.nodes; ++i)
  {
    totalVolume += m.volume[i];
    totalArea += m.area[i];
  }
  check(std::fabs(totalVolume - 1) < 1e-12, "lumped volume of the unit cube", totalVolume, 1);
  check(std::fabs(totalArea - 6) < 1e-12, "lumped area of its boundary", totalArea, 6);

  // 1. locateFoot: a point inside must land in a cell that contains it.
  {
    int wrong = 0;
    Real worst = 0;
    for (int t = 0; t < 4000; ++t)
    {
      Real X[3];
      for (int k = 0; k < 3; ++k)
        X[k] = 0.02 + 0.96 * ((t * 7919 + k * 104729) % 1000) / 1000.0;
      int c = (t * 31) % m.cells; // start anywhere
      Real b[4];
      const bool opening = locateFoot(X, c, b, V<int>(m.cv), V<int>(m.nb), V<Real>(m.x), m.nodes);
      Real Y[3] = {0, 0, 0};
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          Y[k] += b[a] * m.x[m.cv[4 * c + a] + k * m.nodes];
      }
      Real d = 0;
      for (int k = 0; k < 3; ++k)
        d = std::max(d, std::fabs(Y[k] - X[k]));
      worst = std::max(worst, d);
      if (d > 1e-10 || opening)
        ++wrong;
    }
    check(wrong == 0, "4000 interior points found by the walk", worst, 0);
  }

  // 2. A foot pushed out through the wall comes back onto the boundary, and
  //    through an opening it is reported as such.
  {
    const Mesh open = cube(n, true);
    Real X[3] = {0.5, 0.5, -0.4};
    int c = 0;
    Real b[4];
    bool opening = locateFoot(X, c, b, V<int>(open.cv), V<int>(open.nb), V<Real>(open.x), open.nodes);
    Real sum = 0, zMin = 1;
    for (int a = 0; a < 4; ++a)
    {
      sum += b[a];
      if (b[a] > 1e-12)
        zMin = std::min(zMin, open.x[open.cv[4 * c + a] + 2 * open.nodes]);
    }
    check(!opening && std::fabs(sum - 1) < 1e-12 && zMin < 1e-12,
      "a foot below the floor comes back to the wall", zMin, 0);
    Real Z[3] = {0.5, 0.5, 1.4};
    c = 0;
    opening = locateFoot(Z, c, b, V<int>(open.cv), V<int>(open.nb), V<Real>(open.x), open.nodes);
    check(opening, "a foot above the open top is an opening", opening ? 1 : 0, 1);
  }

  // 3. The dose: sum_k V_k s_k must be sum_i E_i A_i, for any E.
  {
    std::vector<Real> activation(m.nodes, 0.0);
    for (int i = 0; i < m.nodes; ++i)
    {
      if (!m.interior[i])
        activation[i] = 0.3 + 0.7 * ((i * 37) % 11) / 10.0; // anything in [0.3, 1]
    }
    std::vector<Real> source, sink;
    size_t isolated = 0;
    layer(m, activation, source, sink, isolated);
    Real dosed = 0, wanted = 0, protection = 0, wantedProtection = 0;
    for (int i = 0; i < m.nodes; ++i)
    {
      dosed += m.volume[i] * source[i];
      protection += m.volume[i] * sink[i];
      if (!m.interior[i])
      {
        wanted += activation[i] * m.area[i];
        wantedProtection += (1 - activation[i]) * m.area[i];
      }
    }
    check(std::fabs(dosed - wanted) < 1e-12 * wanted, "int s_X dV = j_X int E dA", dosed,
      wanted);
    check(std::fabs(protection - wantedProtection) < 1e-12 * wantedProtection,
      "int (q/delta) dV = int (1 - E) dA", protection, wantedProtection);
    check(isolated == 0, "every wall vertex has a neighbour off the wall",
      static_cast<double>(isolated), 0);
    // Only the first layer receives, and its concentration scales as 1/h.
    int receivers = 0;
    for (int i = 0; i < m.nodes; ++i)
      receivers += source[i] > 0 ? 1 : 0;
    std::printf("       %d of %d vertices receive the dose (h = %.3f)\n", receivers,
      m.nodes, m.h);
    const Mesh fine = cube(2 * n, false);
    std::vector<Real> one(fine.nodes, 1.0), s2, k2;
    size_t none = 0;
    layer(fine, one, s2, k2, none);
    std::vector<Real> oneCoarse(m.nodes, 1.0), s1, k1;
    layer(m, oneCoarse, s1, k1, none);
    const Real max1 = *std::max_element(s1.begin(), s1.end());
    const Real max2 = *std::max_element(s2.begin(), s2.end());
    std::printf("       max s_X/j_X: h = %.3f -> %.1f 1/m, h/2 -> %.1f 1/m, ratio %.2f\n",
      m.h, max1, max2, max2 / max1);
    check(max2 / max1 > 1.5 && max2 / max1 < 2.5,
      "the layer concentration scales as 1/h (it is sub-grid)", max2 / max1, 2);
  }

  std::printf("%s (%d failures)\n", failures ? "FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

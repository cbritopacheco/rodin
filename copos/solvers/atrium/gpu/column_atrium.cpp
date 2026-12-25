/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// The column_g6 closure on the real atrium (CPU, no flow): loads a Medit
// mesh of the Atrium family (wall attribute 4, veins 1, 2, 3, 5, mitral 6,
// millimetres), audits where a column of length delta + b fits along the
// vertex normal (section 3.4 of the 1D specification), displaces a copy of
// the species mesh harmonically so the columns are not superposed on the
// volume (section 3.2, openings protected), and runs the stasis limit
// (gamma = 0, the thrombotic regime) with the v2.4 regulation everywhere:
// on the regulated levels of the columns and, where no column fits, on the
// wall vertex itself, so that refining never removes the wall law.
//
//   column_atrium Coarse.mesh [seconds] [output.csv]
//
// The activation patch is synthetic (the deepest wall pocket by graph
// distance from the opening rims): the real E needs the flow stage.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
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
#include "ptagx/column3d.inc"
#include "ptagx/foot.inc"

struct IW
{
  const int* p;
  int operator()(int i) const { return p[i]; }
};

struct RW
{
  const Real* p;
  Real operator()(long i) const { return p[i]; }
};

static double seconds()
{
  return std::chrono::duration<double>(
    std::chrono::steady_clock::now().time_since_epoch())
    .count();
}

// ---------------------------------------------------------------------------
struct Atrium
{
  int N = 0, nt = 0;
  std::vector<Real> xyz;       ///< Planar coordinates (m), xyz[v + k N].
  std::vector<int> cv, nb;     ///< Tetrahedra and face neighbours (-2 opening).
  std::vector<int> firstTet;
  std::vector<int> wallTri;    ///< Triangles of attribute 4.
  std::vector<char> rim;       ///< Wall vertices on an opening rim.
  std::vector<char> onWall;
};

static Atrium loadAtrium(const char* path)
{
  std::ifstream in(path);
  if (!in)
  {
    std::fprintf(stderr, "cannot open %s\n", path);
    std::exit(2);
  }
  Atrium a;
  std::string word;
  std::vector<std::array<int, 4>> tets;
  std::vector<std::array<int, 4>> tris;  // three vertices and the attribute
  while (in >> word)
  {
    if (word == "Vertices")
    {
      in >> a.N;
      a.xyz.assign(3 * static_cast<size_t>(a.N), 0);
      for (int v = 0; v < a.N; ++v)
      {
        Real x, y, z;
        int ref;
        in >> x >> y >> z >> ref;
        a.xyz[v] = 1e-3 * x;  // millimetres of the Atrium meshes
        a.xyz[v + a.N] = 1e-3 * y;
        a.xyz[v + 2L * a.N] = 1e-3 * z;
      }
    }
    else if (word == "Tetrahedra")
    {
      int n;
      in >> n;
      tets.resize(n);
      for (auto& t : tets)
      {
        int ref;
        in >> t[0] >> t[1] >> t[2] >> t[3] >> ref;
      }
    }
    else if (word == "Triangles")
    {
      int n;
      in >> n;
      tris.resize(n);
      for (auto& t : tris)
        in >> t[0] >> t[1] >> t[2] >> t[3];
    }
  }
  a.nt = static_cast<int>(tets.size());
  a.cv.reserve(4 * tets.size());
  for (const auto& t : tets)
  {
    for (int k = 0; k < 4; ++k)
      a.cv.push_back(t[k] - 1);
  }
  // Face adjacency; a boundary face is an opening (-2) unless it is wall.
  a.nb.assign(a.cv.size(), -1);
  const auto key = [](int u, int v, int w) {
    int f[3] = {u, v, w};
    std::sort(f, f + 3);
    return (static_cast<unsigned long long>(f[0]) << 42) |
      (static_cast<unsigned long long>(f[1]) << 21) | static_cast<unsigned long long>(f[2]);
  };
  std::unordered_map<unsigned long long, int> open;
  open.reserve(2 * a.cv.size());
  for (int t = 0; t < a.nt; ++t)
  {
    for (int s = 0; s < 4; ++s)
    {
      int f[3];
      for (int m = 0, w = 0; m < 4; ++m)
      {
        if (m != s)
          f[w++] = a.cv[4 * t + m];
      }
      const auto k = key(f[0], f[1], f[2]);
      const auto it = open.find(k);
      if (it == open.end())
        open[k] = 4 * t + s;
      else
      {
        a.nb[4 * t + s] = it->second / 4;
        a.nb[it->second] = t;
        open.erase(it);
      }
    }
  }
  a.onWall.assign(a.N, 0);
  std::vector<char> onOpen(a.N, 0);
  for (const auto& t : tris)
  {
    if (t[3] == 4)
    {
      for (int k = 0; k < 3; ++k)
      {
        a.wallTri.push_back(t[k] - 1);
        a.onWall[t[k] - 1] = 1;
      }
    }
    else
    {
      for (int k = 0; k < 3; ++k)
        onOpen[t[k] - 1] = 1;
    }
  }
  for (const auto& t : tris)
  {
    if (t[3] == 4)
      continue;
    const auto k = key(t[0] - 1, t[1] - 1, t[2] - 1);
    const auto it = open.find(k);
    if (it != open.end())
      a.nb[it->second] = -2;
  }
  a.rim.assign(a.N, 0);
  for (int v = 0; v < a.N; ++v)
    a.rim[v] = a.onWall[v] && onOpen[v];
  a.firstTet.assign(a.N, -1);
  for (int t = 0; t < a.nt; ++t)
  {
    for (int k = 0; k < 4; ++k)
    {
      if (a.firstTet[a.cv[4 * t + k]] < 0)
        a.firstTet[a.cv[4 * t + k]] = t;
    }
  }
  return a;
}

// ---------------------------------------------------------------------------
// P1 geometry on a coordinate set: gradients, volumes, lumped masses.
struct P1Geometry
{
  std::vector<Real> grad;  ///< 13 per tetrahedron (gradients, volume).
  std::vector<Real> lump;
  Real volume = 0;
  int inverted = 0;
  Real posOff = 0;  ///< Largest positive off-diagonal of K (1/m).
};

static P1Geometry p1Geometry(const Atrium& a, const std::vector<Real>& xyz, bool measureK)
{
  P1Geometry g;
  g.grad.assign(13 * static_cast<size_t>(a.nt), 0);
  g.lump.assign(a.N, 0);
  for (int t = 0; t < a.nt; ++t)
  {
    Real P[4][3], J[3][3];
    for (int k = 0; k < 4; ++k)
    {
      const int v = a.cv[4 * t + k];
      P[k][0] = xyz[v];
      P[k][1] = xyz[v + a.N];
      P[k][2] = xyz[v + 2L * a.N];
    }
    for (int k = 0; k < 3; ++k)
    {
      for (int m = 1; m < 4; ++m)
        J[k][m - 1] = P[m][k] - P[0][k];
    }
    const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
      J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
      J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    if (!(det > 0) && !(det < 0))
      ++g.inverted;
    Real* q = &g.grad[13 * t];
    q[3 + 0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
    q[3 + 1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
    q[3 + 2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
    q[6 + 0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
    q[6 + 1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
    q[6 + 2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
    q[9 + 0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
    q[9 + 1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
    q[9 + 2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
    for (int k = 0; k < 3; ++k)
      q[k] = -(q[3 + k] + q[6 + k] + q[9 + k]);
    const Real vol = std::fabs(det) / 6;
    q[12] = det < 0 ? -vol : vol;  // sign records the inversion
    g.volume += vol;
    for (int k = 0; k < 4; ++k)
      g.lump[a.cv[4 * t + k]] += vol / 4;
    if (measureK)
    {
      for (int i = 0; i < 4; ++i)
      {
        for (int j = 0; j < i; ++j)
        {
          const Real w = vol *
            (q[3 * i] * q[3 * j] + q[3 * i + 1] * q[3 * j + 1] + q[3 * i + 2] * q[3 * j + 2]);
          g.posOff = std::max(g.posOff, w);
        }
      }
    }
  }
  return g;
}

// ---------------------------------------------------------------------------
// The stiffness matrix in CSR form, assembled once from a geometry.
struct CSR
{
  std::vector<long> row;
  std::vector<int> col;
  std::vector<Real> val;

  void assemble(const Atrium& a, const P1Geometry& g)
  {
    std::vector<std::pair<int, int>> edges;
    edges.reserve(16L * a.nt);
    for (int t = 0; t < a.nt; ++t)
    {
      for (int i = 0; i < 4; ++i)
      {
        for (int j = 0; j < 4; ++j)
          edges.emplace_back(a.cv[4 * t + i], a.cv[4 * t + j]);
      }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    row.assign(a.N + 1, 0);
    col.resize(edges.size());
    for (size_t e = 0; e < edges.size(); ++e)
    {
      ++row[edges[e].first + 1];
      col[e] = edges[e].second;
    }
    for (int v = 0; v < a.N; ++v)
      row[v + 1] += row[v];
    val.assign(edges.size(), 0);
    for (int t = 0; t < a.nt; ++t)
    {
      const Real* q = &g.grad[13 * t];
      const Real vol = std::fabs(q[12]);
      for (int i = 0; i < 4; ++i)
      {
        const int vi = a.cv[4 * t + i];
        for (int j = 0; j < 4; ++j)
        {
          const int vj = a.cv[4 * t + j];
          const Real w = vol *
            (q[3 * i] * q[3 * j] + q[3 * i + 1] * q[3 * j + 1] + q[3 * i + 2] * q[3 * j + 2]);
          const int* b = &col[row[vi]];
          const int* e = &col[row[vi + 1]];
          val[row[vi] + (std::lower_bound(b, e, vj) - b)] += w;
        }
      }
    }
  }

  void apply(const Real* x, Real* y) const
  {
    const int n = static_cast<int>(row.size()) - 1;
    for (int i = 0; i < n; ++i)
    {
      Real s = 0;
      for (long e = row[i]; e < row[i + 1]; ++e)
        s += val[e] * x[col[e]];
      y[i] = s;
    }
  }
};

// Jacobi CG for (diag + c K) x = r, with optional Dirichlet projection.
static int cg(const CSR& K, const std::vector<Real>& diag, Real c, const std::vector<char>* fix,
  std::vector<Real>& x, std::vector<Real>& r, Real tol)
{
  const int n = static_cast<int>(diag.size());
  std::vector<Real> p(n), q(n), z(n), prec(n);
  for (int i = 0; i < n; ++i)
  {
    const int* b = &K.col[K.row[i]];
    prec[i] = diag[i] + c * K.val[K.row[i] + (std::lower_bound(b, &K.col[K.row[i + 1]], i) - b)];
  }
  // r starts as the load; make it the residual of the initial guess.
  K.apply(x.data(), q.data());
  for (int i = 0; i < n; ++i)
    r[i] -= diag[i] * x[i] + c * q[i];
  if (fix)
  {
    for (int i = 0; i < n; ++i)
    {
      if ((*fix)[i])
        r[i] = 0;
    }
  }
  Real rz = 0, r0 = 0;
  for (int i = 0; i < n; ++i)
  {
    z[i] = r[i] / prec[i];
    p[i] = z[i];
    rz += r[i] * z[i];
    r0 += r[i] * r[i];
  }
  if (!(r0 > 0))
    return 0;
  int it = 0;
  for (; it < 10000; ++it)
  {
    K.apply(p.data(), q.data());
    Real pq = 0;
    for (int i = 0; i < n; ++i)
    {
      q[i] = diag[i] * p[i] + c * q[i];
      if (fix && (*fix)[i])
        q[i] = p[i];
      pq += p[i] * q[i];
    }
    const Real alpha = rz / pq;
    Real rr = 0;
    for (int i = 0; i < n; ++i)
    {
      x[i] += alpha * p[i];
      r[i] -= alpha * q[i];
      rr += r[i] * r[i];
    }
    if (rr < tol * tol * r0)
      break;
    Real rz2 = 0;
    for (int i = 0; i < n; ++i)
    {
      z[i] = r[i] / prec[i];
      rz2 += r[i] * z[i];
    }
    const Real beta = rz2 / rz;
    rz = rz2;
    for (int i = 0; i < n; ++i)
      p[i] = z[i] + beta * p[i];
  }
  return it + 1;
}

// ---------------------------------------------------------------------------
int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::fprintf(stderr, "usage: column_atrium mesh [seconds] [out.csv]\n");
    return 2;
  }
  const Real horizon = argc > 2 ? std::atof(argv[2]) : 120.;
  const char* out = argc > 3 ? argv[3] : "atrium_estasis.csv";
  double t0 = seconds();
  const Atrium a = loadAtrium(argv[1]);
  const P1Geometry g0 = p1Geometry(a, a.xyz, true);
  std::printf("[mesh] %d vertices, %d tetrahedra, |Omega| = %.4g ml, inverted %d\n", a.N, a.nt,
    1e6 * g0.volume, g0.inverted);
  std::printf("[mesh] largest positive off-diagonal of K: %.4g (graph control of section 5)\n",
    g0.posOff);
  std::vector<Real> area, normal;
  tributaryAreas(a.wallTri, a.xyz, a.N, area, normal);
  Real wallArea = 0;
  int nwall = 0;
  for (int v = 0; v < a.N; ++v)
  {
    wallArea += area[v];
    nwall += area[v] > 0;
  }
  std::printf("[wall] %d vertices, %.4g cm^2, %zu triangles\n", nwall, 1e4 * wallArea,
    a.wallTri.size() / 3);
  const double tLoad = seconds() - t0;

  // Orientation of the normals by the probe of section 3, and the fit audit
  // of section 3.4: the largest prefix of the column that stays in the fluid.
  t0 = seconds();
  Chemistry chem;
  chem.setGain(.035, .2);
  chem.iiaTotal = 34e-6;
  const Real delta = chem.filmThickness(0, .005), bFull = 160e-6, Lfull = delta + bFull;
  const IW cvW{a.cv.data()}, nbW{a.nb.data()};
  const RW xW{a.xyz.data()};
  std::vector<Real> Lfit(a.N, 0);
  int flipped = 0, unfit = 0, reduced = 0, full = 0;
  for (int v = 0; v < a.N; ++v)
  {
    if (!(area[v] > 0) || a.rim[v])
      continue;
    Real n[3] = {normal[v], normal[v + a.N], normal[v + 2L * a.N]};
    const Real nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int k = 0; k < 3; ++k)
      n[k] /= nn;
    const auto reach = [&](Real sign) {
      int prefix = 0;
      for (int step = 1; step <= 8; ++step)
      {
        Real X[3];
        for (int k = 0; k < 3; ++k)
          X[k] = a.xyz[v + static_cast<long>(k) * a.N] + sign * n[k] * Lfull * step / 8;
        int c = a.firstTet[v];
        Real b[4];
        const bool opening = locateFoot(X, c, b, cvW, nbW, xW, a.N);
        Real rec = 0;
        for (int k = 0; k < 3; ++k)
        {
          Real xk = 0;
          for (int m = 0; m < 4; ++m)
            xk += b[m] * a.xyz[a.cv[4 * c + m] + static_cast<long>(k) * a.N];
          rec = std::max(rec, std::fabs(xk - X[k]));
        }
        if (opening || rec > 1e-9)
          break;
        prefix = step;
      }
      return prefix;
    };
    int prefix = reach(1);
    if (prefix == 0)
    {
      const int other = reach(-1);
      if (other > 0)
      {
        ++flipped;
        for (int k = 0; k < 3; ++k)
          normal[v + static_cast<long>(k) * a.N] = -normal[v + static_cast<long>(k) * a.N];
        prefix = other;
      }
    }
    Lfit[v] = Lfull * prefix / 8;
    if (prefix == 8)
      ++full;
    else if (Lfit[v] > delta + 10e-6)
      ++reduced;
    else
      ++unfit;
  }
  std::printf("[fit] full %d, reduced b %d, wall-law only %d, flipped normals %d\n", full,
    reduced, unfit, flipped);
  const double tFit = seconds() - t0;

  // Harmonic displacement of the species-mesh copy (section 3.2): u = L n on
  // the wall, zero on the openings and their rims, inverted elements relaxed
  // by halving the offending Dirichlet lengths.
  t0 = seconds();
  CSR K;
  K.assemble(a, g0);
  std::vector<char> fix(a.N, 0);
  for (int v = 0; v < a.N; ++v)
    fix[v] = (area[v] > 0) || a.rim[v];
  // Every boundary vertex is fixed: openings and their rims at zero.
  for (int t = 0; t < a.nt; ++t)
  {
    for (int s = 0; s < 4; ++s)
    {
      if (a.nb[4 * t + s] == -2)
      {
        for (int m = 0; m < 4; ++m)
        {
          if (m != s)
            fix[a.cv[4 * t + m]] = 1;
        }
      }
    }
  }
  std::vector<Real> disp(3 * static_cast<size_t>(a.N), 0);
  std::vector<Real> zeroDiag(a.N, 0);
  P1Geometry g1;
  int rounds = 0, lastInverted = 0, cgIts = 0;
  std::vector<Real> xyz1(a.xyz);
  for (rounds = 1; rounds <= 6; ++rounds)
  {
    for (int k = 0; k < 3; ++k)
    {
      std::vector<Real> x(a.N, 0), r(a.N, 0);
      for (int v = 0; v < a.N; ++v)
      {
        x[v] = area[v] > 0 && !a.rim[v]
          ? Lfit[v] * normal[v + static_cast<long>(k) * a.N] /
            std::max(1e-300,
              std::sqrt(normal[v] * normal[v] + normal[v + a.N] * normal[v + a.N] +
                normal[v + 2L * a.N] * normal[v + 2L * a.N]))
          : Real(0);
      }
      cgIts += cg(K, zeroDiag, 1, &fix, x, r, 1e-10);
      for (int v = 0; v < a.N; ++v)
        disp[v + static_cast<long>(k) * a.N] = x[v];
    }
    for (long i = 0; i < 3L * a.N; ++i)
      xyz1[i] = a.xyz[i] + disp[i];
    g1 = p1Geometry(a, xyz1, false);
    lastInverted = 0;
    std::vector<char> offending(a.N, 0);
    for (int t = 0; t < a.nt; ++t)
    {
      if (g1.grad[13 * t + 12] < 0)
      {
        ++lastInverted;
        for (int m = 0; m < 4; ++m)
          offending[a.cv[4 * t + m]] = 1;
      }
    }
    if (lastInverted == 0)
      break;
    int relaxedNow = 0;
    for (int v = 0; v < a.N; ++v)
    {
      if (offending[v] && Lfit[v] > 0)
      {
        Lfit[v] *= .5;
        if (Lfit[v] < delta + 10e-6)
          Lfit[v] = 0;
        ++relaxedNow;
      }
    }
    std::printf("[displacement] round %d: %d inverted, %d lengths relaxed\n", rounds,
      lastInverted, relaxedNow);
  }
  Real swept = 0;
  for (int v = 0; v < a.N; ++v)
    swept += area[v] * Lfit[v];
  std::printf("[displacement] rounds %d (%d CG iterations), inverted left %d,"
              " |Omega'| %.4g ml, swept %.4g ml, defect %.3g %%\n",
    rounds, cgIts, lastInverted, 1e6 * g1.volume, 1e6 * swept,
    100 * (g1.volume + swept - g0.volume) / g0.volume);
  const double tDisp = seconds() - t0;
  if (lastInverted > 0)
  {
    std::fprintf(stderr, "inverted elements remain: stopping before the run\n");
    return 1;
  }

  // The synthetic activation patch: the deepest wall pocket by breadth-first
  // distance from the opening rims. The real E needs the flow stage.
  t0 = seconds();
  std::vector<int> dist(a.N, -1);
  std::vector<int> queue;
  for (int v = 0; v < a.N; ++v)
  {
    if (a.rim[v])
    {
      dist[v] = 0;
      queue.push_back(v);
    }
  }
  // Wall-vertex adjacency from the wall triangles.
  {
    std::vector<std::vector<int>> adj(a.N);
    for (size_t f = 0; f + 2 < a.wallTri.size(); f += 3)
    {
      for (int e = 0; e < 3; ++e)
      {
        adj[a.wallTri[f + e]].push_back(a.wallTri[f + (e + 1) % 3]);
        adj[a.wallTri[f + e]].push_back(a.wallTri[f + (e + 2) % 3]);
      }
    }
    for (size_t h = 0; h < queue.size(); ++h)
    {
      for (const int w : adj[queue[h]])
      {
        if (dist[w] < 0)
        {
          dist[w] = dist[queue[h]] + 1;
          queue.push_back(w);
        }
      }
    }
  }
  int maxd = 0;
  for (int v = 0; v < a.N; ++v)
    maxd = std::max(maxd, dist[v]);
  std::vector<Real> E(a.N, 0);
  Real activeArea = 0;
  for (int v = 0; v < a.N; ++v)
  {
    if (area[v] > 0 && dist[v] >= 3 * maxd / 4)
    {
      E[v] = .8;
      activeArea += area[v];
    }
  }
  std::printf("[activation] synthetic pocket: depth %d hops, E = 0.8 on %.4g cm^2"
              " (%.3g %% of the wall)\n",
    maxd, 1e4 * activeArea, 100 * activeArea / wallArea);

  // Columns on the displaced geometry, factored once per fitted length (the
  // audit quantizes L to eighths, so there are at most eight distinct rules).
  K.assemble(a, g1);  // the species system lives on the displaced copy
  std::vector<int> bucketOf(a.N, -1);
  std::vector<ColumnRule> rules;
  std::vector<ColumnFactors> factors;
  const Real dt = .1, D = chem.diffusivity;
  for (int v = 0; v < a.N; ++v)
  {
    if (!(area[v] > 0) || Lfit[v] < delta + 10e-6)
      continue;
    int b = -1;
    for (size_t q = 0; q < rules.size(); ++q)
    {
      Real sum = 0;
      for (const Real m : rules[q].m)
        sum += m;
      if (std::fabs(sum - Lfit[v]) < 1e-12)
        b = static_cast<int>(q);
    }
    if (b < 0)
    {
      rules.push_back(buildColumnRule(delta, Lfit[v] - delta));
      factors.push_back(factorColumn(rules.back(), D, dt, Lfit[v]));
      b = static_cast<int>(rules.size()) - 1;
    }
    bucketOf[v] = b;
  }
  int ncol = 0;
  for (int v = 0; v < a.N; ++v)
    ncol += bucketOf[v] >= 0;
  std::printf("[columns] %d columns in %zu length buckets, %d wall-law vertices\n", ncol,
    rules.size(), nwall - ncol);
  const int nlev = static_cast<int>(rules.empty() ? 0 : rules[0].s.size());
  // Column states: NF per level, indexed by a dense column id.
  std::vector<int> colId(a.N, -1);
  std::vector<int> colVertex;
  for (int v = 0; v < a.N; ++v)
  {
    if (bucketOf[v] >= 0)
    {
      colId[v] = static_cast<int>(colVertex.size());
      colVertex.push_back(v);
    }
  }
  const Real inP = chem.plasmaProthrombin(), inG = chem.fibrinogen0;
  std::vector<Real> lev(static_cast<size_t>(ncol) * nlev * NF, 0);
  for (int c = 0; c < ncol; ++c)
  {
    for (int j = 0; j < nlev; ++j)
    {
      lev[(static_cast<size_t>(c) * nlev + j) * NF] = inP;
      lev[(static_cast<size_t>(c) * nlev + j) * NF + 2] = inG;
    }
  }
  std::vector<Real> U(static_cast<size_t>(a.N) * NS, 0), volF(a.N, 0), volC(a.N, 0);
  for (int v = 0; v < a.N; ++v)
  {
    U[v * NS] = inP;
    U[v * NS + 2] = inG;
  }
  // Diagonal of the diffusion system and the inventory of the G family.
  std::vector<Real> diag(g1.lump);
  for (int c = 0; c < ncol; ++c)
    diag[colVertex[c]] += area[colVertex[c]] * factors[bucketOf[colVertex[c]]].eta;
  const auto inventory = [&] {
    Real inv = 0;
    for (int v = 0; v < a.N; ++v)
      inv += g1.lump[v] * (U[v * NS + 2] + U[v * NS + 4] + volF[v]);
    for (int c = 0; c < ncol; ++c)
    {
      const ColumnRule& rule = rules[bucketOf[colVertex[c]]];
      for (int j = 0; j < nlev; ++j)
      {
        const Real* s = &lev[(static_cast<size_t>(c) * nlev + j) * NF];
        inv += area[colVertex[c]] * rule.m[j] * (s[2] + s[4] + s[NS]);
      }
    }
    return inv;
  };
  const Real inv0 = inventory();
  const double tSetup = seconds() - t0;

  // The stasis run: no advection (u = 0 is the Still foot of the production
  // kernel), implicit diffusion with the columns condensed on their traces,
  // then the v2.4 reaction with the regulation on the regulated levels and
  // on the wall-law vertices, never lost by refinement.
  t0 = seconds();
  const int steps = static_cast<int>(std::lround(horizon / dt));
  const Real flux = 4e-13;
  std::vector<Real> rhs(a.N), x(a.N), w(static_cast<size_t>(ncol) * nlev);
  Real smallest = 0;
  int totalCg = 0;
  for (int s = 1; s <= steps; ++s)
  {
    for (int m = 0; m < NS; ++m)
    {
      for (int v = 0; v < a.N; ++v)
        rhs[v] = g1.lump[v] * U[v * NS + m];
      for (int c = 0; c < ncol; ++c)
      {
        const int v = colVertex[c];
        const ColumnRule& rule = rules[bucketOf[v]];
        const ColumnFactors& f = factors[bucketOf[v]];
        Real* wc = &w[static_cast<size_t>(c) * nlev];
        for (int j = 0; j < nlev; ++j)
          wc[j] = rule.m[j] * lev[(static_cast<size_t>(c) * nlev + j) * NF + m];
        if (m == 3)
          wc[0] += dt * flux * E[v];
        columnSolve(nlev, f.low.data(), f.invp.data(), wc);
        rhs[v] += area[v] * f.ell * wc[nlev - 1];
      }
      if (m == 3)
      {
        for (int v = 0; v < a.N; ++v)
        {
          if (colId[v] < 0 && area[v] > 0 && E[v] > 0)
            rhs[v] += dt * flux * E[v] * area[v];  // wall-law dose
        }
      }
      for (int v = 0; v < a.N; ++v)
        x[v] = U[v * NS + m];
      totalCg += cg(K, diag, dt * D, nullptr, x, rhs, 1e-12);
      for (int v = 0; v < a.N; ++v)
        U[v * NS + m] = x[v];
      for (int c = 0; c < ncol; ++c)
      {
        const int v = colVertex[c];
        const ColumnFactors& f = factors[bucketOf[v]];
        const Real* wc = &w[static_cast<size_t>(c) * nlev];
        for (int j = 0; j < nlev; ++j)
          lev[(static_cast<size_t>(c) * nlev + j) * NF + m] = wc[j] + f.ell * x[v] * f.v[j];
      }
    }
    for (int c = 0; c < ncol; ++c)
    {
      reactColumn(chem, nlev, rules[bucketOf[colVertex[c]]].regulated,
        &lev[static_cast<size_t>(c) * nlev * NF], E[colVertex[c]], dt);
    }
    for (int v = 0; v < a.N; ++v)
    {
      Real* cval = &U[static_cast<size_t>(v) * NS];
      const bool wallLaw = colId[v] < 0 && area[v] > 0 && !a.rim[v];
      const Real chi = wallLaw ? chem.sequestered(E[v], cval[1]) : Real(0);
      const Real phi =
        wallLaw ? chem.proteinCBrake(chi, chem.activeThrombin(cval[1])) : Real(1);
      chem.react(cval, volF[v], volC[v], dt, 0, chi, phi, false);
      for (int m = 0; m < NS; ++m)
        smallest = std::min(smallest, cval[m]);
    }
    if (s % (10 * static_cast<int>(std::lround(1 / dt))) == 0)
    {
      Real deposit = 0, maxF = 0, active = 0;
      for (int c = 0; c < ncol; ++c)
      {
        const int v = colVertex[c];
        const ColumnRule& rule = rules[bucketOf[v]];
        Real bandc = 0;
        for (int j = 0; j < rule.regulated; ++j)
          bandc += rule.m[j] * lev[(static_cast<size_t>(c) * nlev + j) * NF + NS];
        deposit += area[v] * bandc;
        maxF = std::max(maxF, bandc / delta);
        if (E[v] > 0)
          active += area[v] * bandc;
      }
      for (int v = 0; v < a.N; ++v)
        deposit += g1.lump[v] * volF[v];
      std::printf("[run] t = %3.0f s: deposit %.4g nmol, peak band %.4g nM, active-mean"
                  " %.4g nM, min %.2g, G inventory drift %.2g\n",
        s * dt, 1e15 * deposit / 1e6, 1e6 * maxF, 1e6 * active / (activeArea * delta),
        smallest, (inventory() - inv0) / inv0);
    }
  }
  const double tRun = seconds() - t0;
  std::printf("[time] load %.1f s, fit %.1f s, displacement %.1f s, setup %.1f s,"
              " run %.1f s (%d CG iterations, %.1f per solve)\n",
    tLoad, tFit, tDisp, tSetup, tRun, totalCg,
    static_cast<double>(totalCg) / (static_cast<double>(steps) * NS));

  // Per-vertex results for the maps.
  std::FILE* csv = std::fopen(out, "w");
  std::fprintf(csv, "vertex,x_mm,y_mm,z_mm,area_mm2,L_um,E,band_nM\n");
  for (int v = 0; v < a.N; ++v)
  {
    if (!(area[v] > 0))
      continue;
    Real bandc = 0;
    if (colId[v] >= 0)
    {
      const ColumnRule& rule = rules[bucketOf[v]];
      for (int j = 0; j < rule.regulated; ++j)
        bandc += rule.m[j] * lev[(static_cast<size_t>(colId[v]) * nlev + j) * NF + NS];
      bandc /= delta;
    }
    else
      bandc = volF[v];
    std::fprintf(csv, "%d,%.5g,%.5g,%.5g,%.5g,%.4g,%.2g,%.6g\n", v, 1e3 * a.xyz[v],
      1e3 * a.xyz[v + a.N], 1e3 * a.xyz[v + 2L * a.N], 1e6 * area[v], 1e6 * Lfit[v], E[v],
      1e6 * bandc);
  }
  std::fclose(csv);
  std::printf("[out] %s\n", out);
  return 0;
}

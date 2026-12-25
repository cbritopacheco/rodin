/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the column_g6 closure on the extruded duct of section 3.2 of the
// 1D specification: the first mixed 1D/3D geometry. The volume is a
// Freudenthal tetrahedral box from the trace plane to the top; the columns
// hang from the wall below it, one per wall vertex with its tributary area.
// Covers the prism inversion and point location (T01), the discrete geometry
// (T02), the constant state (T03), tangential translation with the advection
// audit (T08), and the full duct at gamma = 10, m = 1, I = 34 nM against an
// R64 reference and the plane CMAME bench (T10/T12-lite).
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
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

// Accessor wrappers with the call syntax of the device views of foot.inc.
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

// ---------------------------------------------------------------------------
// The extruded duct: a box [0, Lx] x [yp0, H] x [0, Lz] of Freudenthal
// tetrahedra over a structured grid with prescribed y planes. Node order
// (i, k, j) -> ((i (nz + 1)) + k) ny + j keeps the band of the matrix small.
struct Duct
{
  int nx = 0, nz = 0, ny = 0, N = 0, nt = 0;
  Real dx = 0, dz = 0;
  std::vector<Real> yp;      ///< y of the planes; yp[0] is the trace.
  std::vector<Real> xyz;     ///< Coordinates, planar: xyz[v + k N].
  std::vector<int> cv;       ///< 4 vertices per tetrahedron.
  std::vector<int> nb;       ///< Neighbour per face; -1 wall, -2 opening.
  std::vector<int> firstTet; ///< One incident tetrahedron per node.
  std::vector<Real> lump;    ///< Lumped mass per node.
  std::vector<Real> grad;    ///< 13 per tetrahedron: gradients and volume.
  std::vector<int> wallTri;  ///< Trace-plane triangles, 3 nodes each.

  int node(int i, int k, int j) const { return (i * (nz + 1) + k) * ny + j; }
};

static Duct buildDuct(int nx, int nz, Real dx, Real dz, const std::vector<Real>& yp)
{
  Duct d;
  d.nx = nx;
  d.nz = nz;
  d.ny = static_cast<int>(yp.size());
  d.dx = dx;
  d.dz = dz;
  d.yp = yp;
  d.N = (nx + 1) * (nz + 1) * d.ny;
  d.xyz.assign(3 * static_cast<size_t>(d.N), 0);
  for (int i = 0; i <= nx; ++i)
  {
    for (int k = 0; k <= nz; ++k)
    {
      for (int j = 0; j < d.ny; ++j)
      {
        const int v = d.node(i, k, j);
        d.xyz[v] = i * dx;
        d.xyz[v + d.N] = yp[j];
        d.xyz[v + 2 * d.N] = k * dz;
      }
    }
  }
  // Freudenthal: six tetrahedra per cell along the 0-7 diagonal, conforming
  // across cells; local corner index b = 4 bx + 2 by + bz.
  const int bitof[3] = {4, 2, 1};
  const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  for (int i = 0; i < nx; ++i)
  {
    for (int k = 0; k < nz; ++k)
    {
      for (int j = 0; j + 1 < d.ny; ++j)
      {
        int corner[8];
        for (int b = 0; b < 8; ++b)
          corner[b] = d.node(i + (b >> 2), k + (b & 1), j + ((b >> 1) & 1));
        for (const auto& p : perms)
        {
          int b = 0;
          d.cv.push_back(corner[0]);
          for (int m = 0; m < 3; ++m)
          {
            b += bitof[p[m]];
            d.cv.push_back(corner[b]);
          }
        }
      }
    }
  }
  d.nt = static_cast<int>(d.cv.size() / 4);
  // Face adjacency; the unmatched faces at x = 0 and x = Lx are openings.
  d.nb.assign(4 * static_cast<size_t>(d.nt), -1);
  std::map<std::array<int, 3>, std::pair<int, int>> open;
  for (int t = 0; t < d.nt; ++t)
  {
    for (int a = 0; a < 4; ++a)
    {
      std::array<int, 3> f;
      for (int m = 0, w = 0; m < 4; ++m)
      {
        if (m != a)
          f[w++] = d.cv[4 * t + m];
      }
      std::sort(f.begin(), f.end());
      const auto it = open.find(f);
      if (it == open.end())
        open[f] = {t, a};
      else
      {
        d.nb[4 * t + a] = it->second.first;
        d.nb[4 * it->second.first + it->second.second] = t;
        open.erase(it);
      }
    }
  }
  for (const auto& [f, ta] : open)
  {
    bool inlet = true, outlet = true, trace = true;
    for (const int v : f)
    {
      inlet = inlet && d.xyz[v] == 0;
      outlet = outlet && d.xyz[v] == nx * dx;
      trace = trace && d.xyz[v + d.N] == yp[0];
    }
    if (inlet || outlet)
      d.nb[4 * ta.first + ta.second] = -2;
    if (trace)
    {
      for (int m = 0; m < 4; ++m)
      {
        if (m != ta.second)
          d.wallTri.push_back(d.cv[4 * ta.first + m]);
      }
    }
  }
  // Gradients of the P1 basis and lumped masses, as the production kernel.
  d.firstTet.assign(d.N, -1);
  d.lump.assign(d.N, 0);
  d.grad.assign(13 * static_cast<size_t>(d.nt), 0);
  for (int t = 0; t < d.nt; ++t)
  {
    Real P[4][3], J[3][3];
    for (int a = 0; a < 4; ++a)
    {
      const int v = d.cv[4 * t + a];
      if (d.firstTet[v] < 0)
        d.firstTet[v] = t;
      for (int k = 0; k < 3; ++k)
        P[a][k] = d.xyz[v + k * d.N];
    }
    for (int k = 0; k < 3; ++k)
    {
      for (int a = 1; a < 4; ++a)
        J[k][a - 1] = P[a][k] - P[0][k];
    }
    const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
      J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
      J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    Real* g = &d.grad[13 * t];
    g[3 + 0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
    g[3 + 1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
    g[3 + 2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
    g[6 + 0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
    g[6 + 1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
    g[6 + 2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
    g[9 + 0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
    g[9 + 1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
    g[9 + 2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
    for (int k = 0; k < 3; ++k)
      g[k] = -(g[3 + k] + g[6 + k] + g[9 + k]);
    const Real vol = std::fabs(det) / 6;
    g[12] = vol;
    for (int a = 0; a < 4; ++a)
      d.lump[d.cv[4 * t + a]] += vol / 4;
  }
  return d;
}

// ---------------------------------------------------------------------------
// Banded Cholesky of a symmetric positive definite matrix in lower band
// storage band[d][j] = S(j + d, j).
struct Banded
{
  int N = 0, bw = 0;
  std::vector<Real> L;  ///< (bw + 1) rows of N entries.

  Real& at(int d, int j) { return L[static_cast<size_t>(d) * N + j]; }

  const Real& at(int d, int j) const { return L[static_cast<size_t>(d) * N + j]; }

  void factor()
  {
    for (int j = 0; j < N; ++j)
    {
      for (int i = j; i <= std::min(j + bw, N - 1); ++i)
      {
        Real s = at(i - j, j);
        for (int k = std::max(0, i - bw); k < j; ++k)
          s -= at(i - k, k) * at(j - k, k);
        if (i == j)
        {
          assert(s > 0);
          at(0, j) = std::sqrt(s);
        }
        else
          at(i - j, j) = s / at(0, j);
      }
    }
  }

  void solve(Real* r) const
  {
    for (int i = 0; i < N; ++i)
    {
      Real s = r[i];
      for (int k = std::max(0, i - bw); k < i; ++k)
        s -= at(i - k, k) * r[k];
      r[i] = s / at(0, i);
    }
    for (int i = N - 1; i >= 0; --i)
    {
      Real s = r[i];
      for (int k = i + 1; k <= std::min(i + bw, N - 1); ++k)
        s -= at(k - i, i) * r[k];
      r[i] = s / at(0, i);
    }
  }
};

// ---------------------------------------------------------------------------
// The duct solver: columns below the trace plane, SL-P1 above, implicit
// normal diffusion condensed on the trace, v2.4 chemistry with the
// regulation only on the regulated levels.
struct DuctRun
{
  Real band = 0, smallest = 0, posOff = 0, zSpread = 0, footBad = 0, drift = 0;
  std::vector<Real> profile;
};

static DuctRun runDuct(Real gamma, Real mult, Real anti, const ColumnRule& rule, bool chem_on,
  int steps = 1200)
{
  Chemistry kin;
  kin.setGain(.035, .2);
  kin.iiaTotal = anti * 1e-6;
  const int nx = 80, nz = 2;
  const Real Lx = .01, dx = Lx / nx, dz = 125e-6, H = 1e-3, D = kin.diffusivity, dt = .1;
  const Real flux = mult * 4e-13;
  Real L0 = 0, delta = 0;
  for (size_t j = 0; j < rule.m.size(); ++j)
  {
    L0 += rule.m[j];
    if (static_cast<int>(j) < rule.regulated)
      delta += rule.m[j];
  }
  // Volume planes with the geometric spacing of the bench.
  std::vector<Real> yp(1, L0);
  Real z0 = 8e-6;
  while (H - yp.back() > 1e-12)
  {
    const Real l = H - yp.back() < 1.5 * z0 ? H - yp.back() : z0;
    yp.push_back(yp.back() + l);
    z0 *= 1.25;
  }
  const Duct d = buildDuct(nx, nz, dx, dz, yp);
  const int N = d.N, nlev = static_cast<int>(rule.s.size());
  const int ncol = (nx + 1) * (nz + 1);
  DuctRun res;
  // Tributary areas and normals of the trace triangulation (one column per
  // wall vertex; the probe point checks the orientation).
  std::vector<Real> area, normal;
  tributaryAreas(d.wallTri, d.xyz, d.N, area, normal);
  // The matrix M + dt D K + the condensation of the columns on their traces.
  const ColumnFactors f = factorColumn(rule, D, dt, L0);
  Banded S;
  S.N = N;
  S.bw = 0;
  for (int t = 0; t < d.nt; ++t)
  {
    for (int a = 0; a < 4; ++a)
    {
      for (int b = 0; b < 4; ++b)
        S.bw = std::max(S.bw, std::abs(d.cv[4 * t + a] - d.cv[4 * t + b]));
    }
  }
  S.L.assign(static_cast<size_t>(S.bw + 1) * N, 0);
  // Assemble M + dt D K and measure the positive off-diagonal entries of K,
  // which section 5 asks to report; the base method applies no correction.
  for (int v = 0; v < N; ++v)
    S.at(0, v) = d.lump[v];
  for (int t = 0; t < d.nt; ++t)
  {
    const Real* g = &d.grad[13 * t];
    for (int a = 0; a < 4; ++a)
    {
      for (int b = 0; b <= a; ++b)
      {
        const Real w = g[12] *
          (g[3 * a] * g[3 * b] + g[3 * a + 1] * g[3 * b + 1] + g[3 * a + 2] * g[3 * b + 2]);
        const int i = d.cv[4 * t + a], j = d.cv[4 * t + b];
        if (a == b)
          S.at(0, i) += dt * D * w;
        else
        {
          if (w > 0 && i != j)
            res.posOff = std::max(res.posOff, w);
          if (i >= j)
            S.at(i - j, j) += dt * D * w;
          else
            S.at(j - i, i) += dt * D * w;
        }
      }
    }
  }
  for (int c = 0; c < ncol; ++c)
    S.at(0, c * d.ny) += area[c * d.ny] * f.eta;
  S.factor();
  // Activation: the strip x in [2.5, 7.5] mm as the P1 interpolant of the
  // cell indicator of the bench, so that the total dose matches it.
  std::vector<Real> E(ncol, 0);
  for (int i = 0; i <= nx; ++i)
  {
    const Real e = (i > nx / 4 && i < 3 * nx / 4) ? .8 : (i == nx / 4 || i == 3 * nx / 4) ? .4 : 0.;
    for (int k = 0; k <= nz; ++k)
      E[i * (nz + 1) + k] = e;
  }
  // States: the five mobile species per volume node, F and C per node, and
  // NF values per level per column.
  const Real inP = kin.plasmaProthrombin(), inG = kin.fibrinogen0;
  std::vector<Real> U(static_cast<size_t>(N) * NS, 0), volF(N, 0), volC(N, 0);
  std::vector<Real> lev(static_cast<size_t>(ncol) * nlev * NF, 0);
  for (int v = 0; v < N; ++v)
  {
    U[v * NS] = inP;
    U[v * NS + 2] = inG;
  }
  for (int c = 0; c < ncol; ++c)
  {
    for (int j = 0; j < nlev; ++j)
    {
      lev[(static_cast<size_t>(c) * nlev + j) * NF] = inP;
      lev[(static_cast<size_t>(c) * nlev + j) * NF + 2] = inG;
    }
  }
  // Feet of the volume nodes, once: the flow is steady. code -1: inlet.
  const IW cvW{d.cv.data()}, nbW{d.nb.data()};
  const RW xW{d.xyz.data()};
  std::vector<int> fcell(N, -1);
  std::vector<Real> fw(static_cast<size_t>(4) * N, 0);
  for (int v = 0; v < N; ++v)
  {
    const Real y = d.xyz[v + N];
    Real X[3] = {d.xyz[v] - gamma * y * dt, y, d.xyz[v + 2 * N]};
    if (X[0] < 0)
      continue;
    int c = d.firstTet[v];
    Real b[4];
    const bool opening = locateFoot(X, c, b, cvW, nbW, xW, N);
    Real rec = 0;
    for (int k = 0; k < 3; ++k)
    {
      Real xk = 0;
      for (int a = 0; a < 4; ++a)
        xk += b[a] * d.xyz[d.cv[4 * c + a] + k * N];
      rec = std::max(rec, std::fabs(xk - X[k]));
    }
    if (opening)
      continue;  // left through the inlet mid-walk: the inlet state.
    if (rec > 1e-9)
    {
      res.footBad += 1;  // a clipped foot is a real failure, not a foot.
      continue;
    }
    fcell[v] = c;
    for (int a = 0; a < 4; ++a)
      fw[4 * static_cast<size_t>(v) + a] = b[a];
  }
  // Feet of the levels, once: tangential translation at u = gamma s_j,
  // interpolated in the layer through the prism inversion of section 4.2.
  struct LevelFoot
  {
    int tri = -1;  ///< -1: the inlet state.
    Real lam[3] = {0, 0, 0};
    Real theta = 0;
  };
  std::vector<LevelFoot> lfeet(static_cast<size_t>(ncol) * nlev);
  for (int c = 0; c < ncol; ++c)
  {
    const int iw = c / (nz + 1);
    const Real zc = (c % (nz + 1)) * dz;
    for (int j = 0; j < nlev; ++j)
    {
      const Real s = rule.s[j];
      const Real xf = iw * dx - gamma * s * dt;
      LevelFoot& ft = lfeet[static_cast<size_t>(c) * nlev + j];
      if (xf < 0)
        continue;
      const int ci = std::min(static_cast<int>(xf / dx), nx - 1);
      const int ck = std::min(static_cast<int>(zc / dz), nz - 1);
      const Real X[3] = {xf, s, zc};
      bool done = false;
      for (size_t w = 0; w + 2 < d.wallTri.size() && !done; w += 3)
      {
        // Only the two triangles of the (ci, ck) wall cell can contain it.
        bool mine = true;
        for (int a = 0; a < 3; ++a)
        {
          const int v = d.wallTri[w + a];
          const Real xa = d.xyz[v], za = d.xyz[v + 2 * N];
          mine = mine && xa >= ci * dx - 1e-12 && xa <= (ci + 1) * dx + 1e-12 &&
            za >= ck * dz - 1e-12 && za <= (ck + 1) * dz + 1e-12;
        }
        if (!mine)
          continue;
        Real base[9], top[9];
        const Real sTop = j + 1 < nlev ? rule.s[j + 1] : L0;
        for (int a = 0; a < 3; ++a)
        {
          const int v = d.wallTri[w + a];
          base[3 * a] = top[3 * a] = d.xyz[v];
          base[3 * a + 2] = top[3 * a + 2] = d.xyz[v + 2 * N];
          base[3 * a + 1] = s;
          top[3 * a + 1] = sTop;
        }
        Real lam[3], theta;
        if (invertPrism(X, base, top, lam, theta))
        {
          ft.tri = static_cast<int>(w);
          ft.lam[0] = lam[0];
          ft.lam[1] = lam[1];
          ft.lam[2] = lam[2];
          ft.theta = theta;
          done = true;
        }
      }
      if (!done)
        res.footBad += 1;
    }
  }
  // The run.
  std::vector<Real> advU(U.size()), advLev(lev.size());
  std::vector<Real> rhs(N), wcol(static_cast<size_t>(ncol) * nlev);
  const int reg = rule.regulated;
  for (int s = 1; s <= steps; ++s)
  {
    // Advection: volume by the stored feet, levels through the layer.
    for (int v = 0; v < N; ++v)
    {
      for (int m = 0; m < NS; ++m)
      {
        Real val = 0;
        if (fcell[v] < 0)
          val = m == 0 ? inP : m == 2 ? inG : Real(0);
        else
        {
          for (int a = 0; a < 4; ++a)
            val += fw[4 * static_cast<size_t>(v) + a] * U[d.cv[4 * fcell[v] + a] * NS + m];
        }
        advU[v * NS + m] = val;
      }
    }
    for (int c = 0; c < ncol; ++c)
    {
      for (int j = 0; j < nlev; ++j)
      {
        const LevelFoot& ft = lfeet[static_cast<size_t>(c) * nlev + j];
        for (int m = 0; m < NS; ++m)
        {
          Real val = 0;
          if (ft.tri < 0)
            val = m == 0 ? inP : m == 2 ? inG : Real(0);
          else
          {
            for (int a = 0; a < 3; ++a)
            {
              const int v = d.wallTri[ft.tri + a];
              const int ca = v / d.ny;
              const Real lower = lev[(static_cast<size_t>(ca) * nlev + j) * NF + m];
              const Real upper = j + 1 < nlev
                ? lev[(static_cast<size_t>(ca) * nlev + j + 1) * NF + m]
                : U[v * NS + m];
              val += ft.lam[a] * ((1 - ft.theta) * lower + ft.theta * upper);
            }
          }
          advLev[(static_cast<size_t>(c) * nlev + j) * NF + m] = val;
        }
      }
    }
    // Implicit diffusion per species: columns condensed onto their traces.
    for (int m = 0; m < NS; ++m)
    {
      for (int v = 0; v < N; ++v)
        rhs[v] = d.lump[v] * advU[v * NS + m];
      for (int c = 0; c < ncol; ++c)
      {
        Real* w = &wcol[static_cast<size_t>(c) * nlev];
        for (int j = 0; j < nlev; ++j)
          w[j] = rule.m[j] * advLev[(static_cast<size_t>(c) * nlev + j) * NF + m];
        if (m == 3)
          w[0] += dt * flux * E[c];
        columnSolve(nlev, f.low.data(), f.invp.data(), w);
        rhs[c * d.ny] += area[c * d.ny] * f.ell * w[nlev - 1];
      }
      S.solve(rhs.data());
      for (int v = 0; v < N; ++v)
        U[v * NS + m] = rhs[v];
      for (int c = 0; c < ncol; ++c)
      {
        const Real cb = rhs[c * d.ny];
        const Real* w = &wcol[static_cast<size_t>(c) * nlev];
        for (int j = 0; j < nlev; ++j)
          lev[(static_cast<size_t>(c) * nlev + j) * NF + m] = w[j] + f.ell * cb * f.v[j];
      }
    }
    // v2.4 chemistry: chi and phi only on the regulated levels.
    if (chem_on)
    {
      for (int c = 0; c < ncol; ++c)
        reactColumn(kin, nlev, reg, &lev[static_cast<size_t>(c) * nlev * NF], E[c], dt);
      for (int v = 0; v < N; ++v)
      {
        Real* cval = &U[static_cast<size_t>(v) * NS];
        kin.react(cval, volF[v], volC[v], dt, 0);
        for (int m = 0; m < NS; ++m)
          res.smallest = std::min(res.smallest, cval[m]);
      }
      for (const Real v : lev)
        res.smallest = std::min(res.smallest, v);
    }
  }
  // Without chemistry and without a dose the plasma state is a fixed point
  // of translation and diffusion: its drift certifies the partition of unity
  // of the feet and the constant through the condensed interface (T03/T08).
  if (!chem_on && mult == 0)
  {
    for (int v = 0; v < N; ++v)
      res.drift = std::max(res.drift, std::fabs(U[v * NS] - inP) / inP);
    for (int c = 0; c < ncol; ++c)
    {
      for (int j = 0; j < nlev; ++j)
      {
        res.drift = std::max(res.drift,
          std::fabs(lev[(static_cast<size_t>(c) * nlev + j) * NF] - inP) / inP);
      }
    }
  }
  // Measurements: the regulated deposit per column and its x profile.
  res.profile.assign(nx + 1, 0);
  std::vector<Real> rowArea(nx + 1, 0);
  Real total = 0, atotal = 0;
  std::vector<Real> perZ(nz + 1, 0), aZ(nz + 1, 0);
  for (int c = 0; c < ncol; ++c)
  {
    Real bandc = 0;
    for (int j = 0; j < reg; ++j)
      bandc += rule.m[j] * lev[(static_cast<size_t>(c) * nlev + j) * NF + NS];
    const Real A = area[c * d.ny];
    total += A * bandc;
    atotal += A;
    res.profile[c / (nz + 1)] += A * bandc;
    rowArea[c / (nz + 1)] += A;
    perZ[c % (nz + 1)] += A * bandc;
    aZ[c % (nz + 1)] += A;
  }
  res.band = 1e6 * total / (atotal * delta);
  for (int i = 0; i <= nx; ++i)
    res.profile[i] *= 1e6 / (rowArea[i] * delta);
  Real zlo = 1e300, zhi = -1e300;
  for (int k = 0; k <= nz; ++k)
  {
    const Real v = perZ[k] / aZ[k];
    zlo = std::min(zlo, v);
    zhi = std::max(zhi, v);
  }
  // The Freudenthal diagonals break the z symmetry of the P1 operator, so a
  // z-invariant problem develops a small spread between the z rows; it is a
  // property of the mesh, shared by every rule on it, not of the columns.
  res.zSpread = (zhi - zlo) / (total / atotal);
  return res;
}

// ---------------------------------------------------------------------------
static void inversion()
{
  std::printf("T01 prism inversion and point location\n");
  // A skewed prism, random interior points: weights against the forward map.
  const Real base[9] = {0, 0, 0, 1, 0, .02, .03, .01, 1.01};
  const Real top[9] = {.03, 1.05, .01, .99, 1.09, .01, .04, 1.08, .98};
  unsigned long seed = 13579;
  const auto urand = [&seed] {
    seed = seed * 6364136223846793005UL + 1442695040888963407UL;
    return static_cast<Real>((seed >> 11) * (1.0 / 9007199254740992.0));
  };
  Real worst = 0, dual = 0;
  for (int q = 0; q < 300; ++q)
  {
    Real l1 = urand(), l2 = urand() * (1 - l1), t = urand();
    Real X[3] = {0, 0, 0};
    const Real lam0[3] = {1 - l1 - l2, l1, l2};
    for (int a = 0; a < 3; ++a)
    {
      for (int k = 0; k < 3; ++k)
        X[k] += lam0[a] * ((1 - t) * base[3 * a + k] + t * top[3 * a + k]);
    }
    Real lam[3], theta;
    const bool ok = invertPrism(X, base, top, lam, theta);
    if (!ok)
      worst = 1;
    for (int a = 0; a < 3; ++a)
      worst = std::max(worst, std::fabs(lam[a] - lam0[a]));
    worst = std::max(worst, std::fabs(theta - t));
    dual = std::max(dual, std::fabs(lam[0] + lam[1] + lam[2] - 1));
  }
  check(worst < 1e-11, "prism weights reproduced", worst);
  check(dual < 1e-12, "partition of unity", dual);
  {
    Real lam[3], theta;
    const Real out[3] = {2.5, .5, .5};
    check(!invertPrism(out, base, top, lam, theta), "outside point refused");
  }
  // Point location on the duct, with the walk from a far cell.
  std::vector<Real> yp = {0., 1e-4, 2.2e-4, 4e-4, 7e-4, 1e-3};
  const Duct d = buildDuct(8, 2, 1.25e-3, 1.25e-4, yp);
  const IW cvW{d.cv.data()}, nbW{d.nb.data()};
  const RW xW{d.xyz.data()};
  Real recw = 0;
  for (int q = 0; q < 200; ++q)
  {
    Real X[3] = {urand() * 8 * 1.25e-3, urand() * 1e-3, urand() * 2.5e-4};
    int c = 0;
    Real b[4];
    const bool opening = locateFoot(X, c, b, cvW, nbW, xW, d.N);
    Real rec = 0, bmin = 0;
    for (int k = 0; k < 3; ++k)
    {
      Real xk = 0;
      for (int a = 0; a < 4; ++a)
        xk += b[a] * d.xyz[d.cv[4 * c + a] + k * d.N];
      rec = std::max(rec, std::fabs(xk - X[k]));
    }
    for (int a = 0; a < 4; ++a)
      bmin = std::min(bmin, b[a]);
    recw = std::max(recw, opening || bmin < -1e-12 ? Real(1) : rec);
  }
  check(recw < 1e-12, "interior points located from a far cell", recw);
}

static void geometry()
{
  std::printf("T02 discrete geometry of the extruded duct\n");
  std::vector<Real> yp = {1.866e-4, 2.666e-4, 3.866e-4, 5.566e-4, 7.866e-4, 1e-3};
  const Duct d = buildDuct(8, 2, 1.25e-3, 1.25e-4, yp);
  Real vol = 0;
  for (int t = 0; t < d.nt; ++t)
    vol += d.grad[13 * t + 12];
  Real lumped = 0;
  for (const Real m : d.lump)
    lumped += m;
  const Real box = 8 * 1.25e-3 * (1e-3 - yp[0]) * 2.5e-4;
  check(std::fabs(vol - box) < 1e-12 * box, "tetrahedra fill the box", (vol - box) / box);
  check(std::fabs(lumped - box) < 1e-12 * box, "lumped masses fill the box",
    (lumped - box) / box);
  std::vector<Real> area, normal;
  tributaryAreas(d.wallTri, d.xyz, d.N, area, normal);
  Real atot = 0;
  for (const Real a : area)
    atot += a;
  const Real wall = 8 * 1.25e-3 * 2.5e-4;
  check(std::fabs(atot - wall) < 1e-12 * wall, "tributary areas fill the wall",
    (atot - wall) / wall);
  // Orientation of the normals towards the blood: the probe point locates.
  const IW cvW{d.cv.data()}, nbW{d.nb.data()};
  const RW xW{d.xyz.data()};
  Real good = 1;
  for (int v = 0; v < d.N; ++v)
  {
    if (!(area[v] > 0))
      continue;
    const Real ny = normal[v + d.N] > 0 ? 1. : -1.;
    Real X[3] = {d.xyz[v], d.xyz[v + d.N] + ny * 1e-7, d.xyz[v + 2 * d.N]};
    int c = d.firstTet[v];
    Real b[4];
    const bool opening = locateFoot(X, c, b, cvW, nbW, xW, d.N);
    Real bmin = 0;
    for (int a = 0; a < 4; ++a)
      bmin = std::min(bmin, b[a]);
    if (opening || bmin < -1e-12)
      good = 0;
  }
  check(good == 1, "probe along the normal lands in the fluid", good, 1);
  // The whole domain: columns plus volume equal the full duct.
  Real cols = 0;
  for (int v = 0; v < d.N; ++v)
  {
    if (area[v] > 0)
      cols += area[v] * yp[0];
  }
  const Real full = 8 * 1.25e-3 * 1e-3 * 2.5e-4;
  check(std::fabs(cols + vol - full) < 1e-12 * full, "columns + volume = duct",
    (cols + vol - full) / full);
}

static void stillAndTranslated()
{
  std::printf("T03/T08 constant state and tangential translation\n");
  const ColumnRule rule = buildColumnRule(26.570813e-6, 160e-6);
  const DuctRun still = runDuct(0, 0, 34, rule, false, 10);
  check(still.band == 0 && still.footBad == 0 && still.drift < 1e-13,
    "gamma = 0: plasma is an exact fixed point", still.drift);
  // The same at gamma = 10: the feet are active, so the exactness of the
  // constant certifies the partition of unity and the condensed interface.
  const DuctRun moved = runDuct(10, 0, 34, rule, false, 20);
  check(moved.footBad == 0, "no localization failures at gamma = 10", moved.footBad);
  check(moved.drift < 1e-12, "plasma exact through 20 advected steps", moved.drift);
}

static void duct()
{
  std::printf("T10/T12-lite duct at gamma = 10, m = 1, I = 34 nM\n");
  const Chemistry probe;
  const Real delta = probe.filmThickness(10, .005), b = 160e-6;
  const ColumnRule g6 = buildColumnRule(delta, b);
  ColumnRule r64;
  r64.regulated = 64;
  {
    const Real a4 = std::asinh(Real(4));
    std::vector<Real> edges;
    for (int i = 0; i <= 64; ++i)
      edges.push_back(delta * i / 64);
    for (int i = 1; i <= 48; ++i)
      edges.push_back(delta + b * std::sinh(a4 * i / 48) / 4);
    for (size_t i = 0; i + 1 < edges.size(); ++i)
    {
      r64.s.push_back((edges[i] + edges[i + 1]) / 2);
      r64.m.push_back(edges[i + 1] - edges[i]);
    }
  }
  const DuctRun a = runDuct(10, 1, 34, g6, true);
  const DuctRun c = runDuct(10, 1, 34, r64, true);
  std::printf("       positive off-diagonal of K (max, m^-1): %.3g\n", a.posOff);
  std::printf("       G6 band %.4f nM, R64 band %.4f nM (1D bench: 230.1514, 226.7102)\n",
    a.band, c.band);
  check(a.footBad == 0 && c.footBad == 0, "no foot failures", a.footBad + c.footBad);
  check(a.smallest > -1e-12, "no negative species in the G6 run", a.smallest);
  std::printf("       z spread of the Freudenthal mesh: G6 %.4f, R64 %.4f (same mesh bias)\n",
    a.zSpread, c.zSpread);
  check(a.zSpread < 2e-2 && std::fabs(a.zSpread - c.zSpread) < 5e-3,
    "the z bias is the mesh's, shared by both rules", a.zSpread, c.zSpread);
  Real l1 = 0, ref = 0;
  for (size_t i = 0; i < a.profile.size(); ++i)
  {
    l1 += std::fabs(a.profile[i] - c.profile[i]);
    ref += c.profile[i];
  }
  const Real pct = 100 * l1 / ref;
  std::printf("       G6 against R64 in the duct: %.4f %% (plane bench: 1.5179)\n", pct);
  check(std::fabs(pct - 1.5179) < .6, "G6/R64 gap as the plane bench", pct, 1.5179);
  check(std::fabs(a.band - 230.1514) / 230.1514 < .03,
    "G6 band within 3 % of the plane bench", a.band, 230.1514);
  check(std::fabs(c.band - 226.7102) / 226.7102 < .03,
    "R64 band within 3 % of the plane bench", c.band, 226.7102);
}

int main()
{
  inversion();
  geometry();
  stillAndTranslated();
  duct();
  if (failures)
  {
    std::printf("%d failures\n", failures);
    return 1;
  }
  std::printf("all checks passed\n");
  return 0;
}

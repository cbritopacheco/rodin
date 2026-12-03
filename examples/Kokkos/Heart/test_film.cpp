// Checks of the wall film of AtriumThrombosis.cpp: the film step
// (Chemistry::film, taken verbatim in chem_extract.inc) and the setup of the
// neighbourhoods and of delta_c (buildFilm, verbatim in film_extract.inc), on
// the cube of test_mesh.cpp.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
  inline Real fabs(Real x) { return std::fabs(x); }
}
#include "chem_extract.inc"
#include "film_extract.inc"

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

// The cube of test_mesh.cpp (n^3 cubes of six tetrahedra, all of it wall).
struct Mesh
{
    int n, nodes, cells;
    std::vector<Real> x, volume, area, normal;
    std::vector<int> cv, offsets, incident;
    std::vector<char> interior;
    Real h;
};
static Mesh cube(int n)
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
          for (int a = 0; a < 4; ++a)
            m.cv.push_back(c[t[a]]);
      }
  m.cells = static_cast<int>(m.cv.size()) / 4;
  m.offsets.assign(m.nodes + 1, 0);
  m.volume.assign(m.nodes, 0.0);
  for (int c = 0; c < m.cells; ++c)
    for (int a = 0; a < 4; ++a)
      ++m.offsets[m.cv[4 * c + a] + 1];
  for (int i = 0; i < m.nodes; ++i)
    m.offsets[i + 1] += m.offsets[i];
  m.incident.assign(4 * m.cells, 0);
  std::vector<int> next(m.offsets.begin(), m.offsets.end() - 1);
  for (int c = 0; c < m.cells; ++c)
  {
    Real e[3][3];
    for (int a = 1; a < 4; ++a)
      for (int k = 0; k < 3; ++k)
        e[a - 1][k] = m.x[m.cv[4 * c + a] + k * m.nodes] - m.x[m.cv[4 * c] + k * m.nodes];
    const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
      e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
      e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
    for (int a = 0; a < 4; ++a)
    {
      m.incident[next[m.cv[4 * c + a]]++] = c;
      m.volume[m.cv[4 * c + a]] += std::fabs(det) / 24;
    }
  }
  // Wall: all the boundary. Area: a face of h^2 per vertex, quarter at edges
  // (the exact lumped area is not needed here, only a positive one). Normal:
  // outward, averaged at edges and corners.
  m.interior.assign(m.nodes, 1);
  m.area.assign(m.nodes, 0.0);
  m.normal.assign(3 * m.nodes, 0.0);
  for (int v = 0; v < m.nodes; ++v)
  {
    Real nn[3] = {0, 0, 0};
    int faces = 0;
    for (int k = 0; k < 3; ++k)
    {
      const Real c = m.x[v + k * m.nodes];
      if (c < 1e-12) { nn[k] = -1; ++faces; }
      if (c > 1 - 1e-12) { nn[k] = 1; ++faces; }
    }
    if (faces == 0)
      continue;
    m.interior[v] = 0;
    m.area[v] = m.h * m.h / faces;
    const Real l = std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
    for (int k = 0; k < 3; ++k)
      m.normal[v + k * m.nodes] = nn[k] / l;
  }
  return m;
}

int main()
{
  Chemistry c;
  std::printf("Wall film of AtriumThrombosis\n");

  // 1. Steady Xa of a film against a renewed fluid (c_int = 0), j_X E alone:
  //    delta dX/dt = j E - delta k_dX X - (2D/delta) X.
  {
    const Real delta = 50e-6, E = 1, j = 4e-13;
    for (Real dt : {0.1, 1.0, 10.0})
    {
      Real f[5] = {c.prothrombin0, 0, c.fibrinogen0, 0, 0};
      const Real cInt[4] = {c.prothrombin0, 0, c.fibrinogen0, 0};
      Real out[4];
      for (int k = 0; k < static_cast<int>(3000 / dt); ++k)
        c.film(f, cInt, dt, delta, E, j, 0.0, out);
      const Real want = (j / delta) / (2 * c.diffusivity / (delta * delta) + c.xaDecay);
      char what[96];
      std::snprintf(what, sizeof what, "steady X_w = (j/delta)/(2D/delta^2 + k_dX), dt=%g", dt);
      check(std::fabs(f[3] - want) < 1e-6 * want, what, f[3], want);
    }
  }

  // 2. A closed pair film + well-mixed fluid (area A, volume W): the exchange
  //    moves matter and does not make it. G + F is exactly conserved by the
  //    reaction, so film + fluid must keep it to round-off, with a dose that
  //    ignites.
  {
    const Real delta = 40e-6, A = 1e-6, W = 2e-10, dt = 0.1, E = 1, j = 400 * 4e-13;
    Real f[5] = {c.prothrombin0, 0, c.fibrinogen0, 0, 0};
    Real fluid[4] = {c.prothrombin0, 0, c.fibrinogen0, 0}, fluidF = 0;
    const Real total0 = A * delta * (f[2] + f[4]) + W * (fluid[2] + fluidF);
    Real worst = 0, peak = 0;
    bool positive = true;
    for (int k = 0; k < 6000; ++k)
    {
      Real out[4];
      c.film(f, fluid, dt, delta, E, j, 0.0, out);
      for (int s = 0; s < 4; ++s)
        fluid[s] += out[s] * A / W;
      c.react(fluid, fluidF, dt, 0.0, 0.0);
      const Real total = A * delta * (f[2] + f[4]) + W * (fluid[2] + fluidF);
      worst = std::max(worst, std::fabs(total - total0) / total0);
      peak = std::max(peak, f[1]);
      for (int s = 0; s < 5; ++s)
        positive = positive && f[s] >= 0;
      for (int s = 0; s < 4; ++s)
        positive = positive && fluid[s] >= 0;
    }
    check(worst < 1e-12, "film + fluid conserve G + F (relative drift)", worst, 0);
    check(positive, "every concentration stays non-negative", positive ? 1 : 0, 1);
    check(peak > 1e-4, "the film ignites at 400 x Kastrup (peak T, mol/m^3)", peak, 1e-4);
  }

  // 3. Thrombomodulin of a healthy film (E = 0): a seed of thrombin decays
  //    faster than with the volume inhibition alone.
  {
    const Real delta = 50e-6, dt = 0.1;
    Real a[5] = {c.prothrombin0, 2e-5, c.fibrinogen0, 0, 0};
    Real b[5] = {c.prothrombin0, 2e-5, c.fibrinogen0, 0, 0};
    const Real cInt[4] = {c.prothrombin0, 0, c.fibrinogen0, 0};
    Real out[4];
    for (int k = 0; k < 100; ++k)
    {
      c.film(a, cInt, dt, delta, 0.0, 0.0, 1e-5, out);
      c.film(b, cInt, dt, delta, 0.0, 0.0, 0.0, out);
    }
    check(a[1] < 0.5 * b[1], "a healthy film (k_TM/delta = 0.2 1/s) removes thrombin",
      a[1] / b[1], 0.5);
  }

  // 4. Setup on the cube: neighbourhoods, h_w, where the film goes, and the
  //    share-out of what leaves a film.
  for (int n : {6, 12})
  {
    const Mesh m = cube(n);
    std::vector<Real> shear(m.nodes, 0.0);
    // Units scaled to the unit cube: D and k_dX such that the Xa range is
    // h/3 (a film under the mesh) on the coarse cube.
    const Real D = 1.0, decay = 9.0 * 36.0; // range 1/18 = h/3 for n = 6
    const FilmSetup s = buildFilm(m.nodes, m.offsets, m.incident, m.cv, m.interior,
      m.area, m.volume, m.x, m.normal, shear, D, decay, 1.0, true);
    int faceVertices = 0, faceOk = 0, csr = 1;
    Real hWorst = 0;
    for (int i = 0; i < m.nodes; ++i)
    {
      if (s.offsets[i + 1] < s.offsets[i])
        csr = 0;
      if (m.interior[i])
        continue;
      int faces = 0;
      for (int k = 0; k < 3; ++k)
      {
        const Real c0 = m.x[i + k * m.nodes];
        faces += (c0 < 1e-12 || c0 > 1 - 1e-12) ? 1 : 0;
      }
      if (faces != 1)
        continue;
      ++faceVertices;
      hWorst = std::max(hWorst, std::fabs(s.height[i] - m.h) / m.h);
      Real w = 0;
      for (int j = s.offsets[i]; j < s.offsets[i + 1]; ++j)
        w += m.volume[s.neighbours[j]];
      if (std::fabs(w - s.weight[i]) < 1e-14 && s.delta[i] > 0)
        ++faceOk;
    }
    std::printf("       n = %d: %zu wall vertices, film on %zu, %zu deep, %zu isolated\n", n,
      s.wall, s.active, s.deep, s.isolated);
    check(csr == 1 && s.isolated == 0, "compressed rows valid, no isolated vertex", 1, 1);
    check(hWorst < 1e-12, "h_w = h at the vertices of a face (relative error)", hWorst, 0);
    const Real range = std::sqrt(D / decay);
    if (n == 6)
      check(faceOk == faceVertices, "film on every face vertex (range h/3 < h)", faceOk,
        faceVertices);
    else
      check(faceOk == faceVertices, "film on every face vertex (range 2h/3 < h)", faceOk,
        faceVertices);
    // Share-out: a film that loses m moles per area gives m A_i/W_i to each
    // neighbour; sum_k V_k dc_k = m A_i exactly. Overlapping neighbourhoods add.
    Real given = 0, received = 0;
    std::vector<Real> dc(m.nodes, 0.0);
    for (int i = 0; i < m.nodes; ++i)
    {
      if (!(s.delta[i] > 0))
        continue;
      const Real moles = 1e-9 * (1 + (i % 7));
      given += moles * m.area[i];
      for (int j = s.offsets[i]; j < s.offsets[i + 1]; ++j)
        dc[s.neighbours[j]] += moles * m.area[i] / s.weight[i];
    }
    for (int v = 0; v < m.nodes; ++v)
      received += m.volume[v] * dc[v];
    check(std::fabs(received - given) < 1e-12 * given,
      "sum_k V_k dc_k = sum_i A_i m_i (exchange conservative)", received, given);
    (void)range;
  }

  // 5. Where the mesh resolves the film it is not used: range 2h on n = 6.
  {
    const Mesh m = cube(6);
    std::vector<Real> shear(m.nodes, 0.0);
    const FilmSetup s = buildFilm(m.nodes, m.offsets, m.incident, m.cv, m.interior,
      m.area, m.volume, m.x, m.normal, shear, 1.0, 9.0, 1.0, true);
    check(s.active == 0, "no film where delta_c (2h) > h_w", static_cast<double>(s.active), 0);
  }

  // 6. delta_c: Leveque at high shear, the Xa range at low shear, 1/3 power.
  {
    const Real D = 4.6e-11, kd = 1e-2, xi = 5e-3;
    const Real reach = std::sqrt(D / kd);
    check(std::fabs(filmThickness(D, kd, xi, 0.0) - reach) < 1e-18,
      "no shear: delta_c = sqrt(D/k_dX) (um)", 1e6 * filmThickness(D, kd, xi, 0.0),
      1e6 * reach);
    const Real d100 = filmThickness(D, kd, xi, 100.0), d800 = filmThickness(D, kd, xi, 800.0);
    check(std::fabs(d100 / d800 - 2.0) < 1e-12, "Leveque: 8 x the shear halves delta_c",
      d100 / d800, 2.0);
    Real lo = 0.01, hi = 1e4;
    for (int k = 0; k < 200; ++k)
    {
      const Real mid = std::sqrt(lo * hi);
      (std::cbrt(D * xi / mid) / 0.538 > reach ? lo : hi) = mid;
    }
    std::printf("       delta_c leaves the Xa range (%.1f um) above %.2f 1/s (xi = %.0f mm)\n",
      1e6 * reach, hi, 1e3 * xi);
  }

  std::printf("%s (%d failures)\n", failures ? "FAILED" : "all checks passed", failures);
  return failures ? 1 : 0;
}

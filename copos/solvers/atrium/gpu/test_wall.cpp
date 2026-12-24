/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Set-up of the wall of the atrial FSI (fsi/prestress.inc) on a sphere: the
// prestretch that balances a pressure obeys the law of Laplace, the fibres run
// around the axis they are given and the imaged wall is left in equilibrium.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <vector>

#include <Eigen/Sparse>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
  inline Real exp(Real x) { return std::exp(x); }
}
#include "fsi/membrane.inc"
#include "fsi/prestress.inc"

static int failures = 0;

static void check(bool ok, const char* what, double got = 0, double want = 0)
{
  if (!ok)
  {
    ++failures;
    std::printf("  FAIL %-58s got %.6g want %.6g\n", what, got, want);
  }
  else
    std::printf("  ok   %-58s %.6g\n", what, got);
}

/// Sphere of radius R from an icosahedron split `levels` times, normals out.
static WallMesh sphere(Real R, int levels)
{
  const Real t = (1 + std::sqrt(5.0)) / 2;
  std::vector<std::array<Real, 3>> p = {
    {-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t},
    {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
  std::vector<std::array<int, 3>> f = {
    {0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
    {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8},
    {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
  for (int level = 0; level < levels; ++level)
  {
    std::map<std::pair<int, int>, int> middle;
    const auto mid = [&](int a, int b) {
      const auto key = std::minmax(a, b);
      const auto found = middle.find(key);
      if (found != middle.end())
        return found->second;
      p.push_back({(p[a][0] + p[b][0]) / 2, (p[a][1] + p[b][1]) / 2, (p[a][2] + p[b][2]) / 2});
      return middle[key] = static_cast<int>(p.size()) - 1;
    };
    std::vector<std::array<int, 3>> next;
    for (const auto& tri : f)
    {
      const int a = mid(tri[0], tri[1]), b = mid(tri[1], tri[2]), c = mid(tri[2], tri[0]);
      next.push_back({tri[0], a, c});
      next.push_back({tri[1], b, a});
      next.push_back({tri[2], c, b});
      next.push_back({a, b, c});
    }
    f = next;
  }
  WallMesh m;
  for (const auto& q : p)
  {
    const Real size = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    for (int k = 0; k < 3; ++k)
      m.x.push_back(R * q[k] / size);
  }
  for (const auto& tri : f)
    m.triangles.insert(m.triangles.end(), {tri[0], tri[1], tri[2]});
  m.clamped.assign(p.size(), 0);
  m.fiber.assign(3 * f.size(), 0);
  for (size_t k = 0; k < f.size(); ++k)
    m.fiber[3 * k] = 1; // overwritten by the tests that use fibres
  return m;
}

/// Largest |elastic + pressure + reaction| over the free vertices, relative
/// to the largest pressure force.
static Real imbalance(const WallMesh& m, const WallState& s, const Membrane& law, Real pressure)
{
  std::vector<Real> total(s.reaction);
  Real scale = 0;
  for (size_t t = 0; t < m.triangleCount(); ++t)
  {
    const TriangleFrame frame(m, t);
    Real x[3][3], b[3][2], f[9], k[9][9];
    for (int a = 0; a < 3; ++a)
    {
      for (int i = 0; i < 3; ++i)
        x[a][i] = m.x[3 * m.triangles[3 * t + a] + i];
      b[a][0] = s.gradients[6 * t + 2 * a];
      b[a][1] = s.gradients[6 * t + 2 * a + 1];
    }
    law.element(x, b, &s.fiber[2 * t], s.volume[t], 1, 0, f, k);
    for (int a = 0; a < 3; ++a)
    {
      for (int i = 0; i < 3; ++i)
        total[3 * m.triangles[3 * t + a] + i] += f[3 * a + i] + pressure * frame.area * frame.n[i] / 3;
    }
    scale = std::fmax(scale, pressure * frame.area);
  }
  Real worst = 0;
  for (size_t i = 0; i < m.vertexCount(); ++i)
  {
    if (!m.clamped[i])
    {
      for (int k = 0; k < 3; ++k)
        worst = std::fmax(worst, std::fabs(total[3 * i + k]));
    }
  }
  return worst / scale;
}

static void testLaplace()
{
  std::printf("Prestretch of an isotropic sphere under pressure\n");
  const Real R = 0.03, pressure = 1066;
  WallMesh m = sphere(R, 3);
  Membrane law;
  law.fiberScale = 0;
  const WallState s = prestress(m, law, pressure);
  check(s.residual < 1e-3, "the elastic forces balance the pressure", s.residual, 0);
  std::printf("       %d iterations, prestretch %.5f to %.5f\n", s.iterations, s.stretchMin,
    s.stretchMax);
  // Tension of a triangle: h tr(F S F^T) / 2, h being the imaged thickness,
  // against p R / 2 for the sphere.
  Real mean = 0, low = 1e30, high = 0;
  for (size_t t = 0; t < m.triangleCount(); ++t)
  {
    Real F[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    for (int a = 0; a < 3; ++a)
      for (int i = 0; i < 3; ++i)
        for (int al = 0; al < 2; ++al)
          F[i][al] += m.x[3 * m.triangles[3 * t + a] + i] * s.gradients[6 * t + 2 * a + al];
    Real c[3] = {0, 0, 0}, S[3], d[3][3];
    for (int i = 0; i < 3; ++i)
    {
      c[0] += F[i][0] * F[i][0];
      c[1] += F[i][1] * F[i][1];
      c[2] += F[i][0] * F[i][1];
    }
    law.law(c, &s.fiber[2 * t], S, d);
    const Real tension = law.thickness * (c[0] * S[0] + c[1] * S[1] + 2 * c[2] * S[2]) / 2;
    mean += tension / m.triangleCount();
    low = std::fmin(low, tension);
    high = std::fmax(high, tension);
  }
  const Real expected = pressure * R / 2;
  check(std::fabs(mean - expected) < 0.02 * expected, "law of Laplace: mean tension (N/m)",
        mean, expected);
  check(high - low < 0.15 * expected, "the tension is uniform (spread, N/m)", high - low, 0);
  check(imbalance(m, s, law, pressure) < 1e-10, "the imaged wall is in equilibrium",
        imbalance(m, s, law, pressure), 0);
}

static void testFibers()
{
  std::printf("Fibres around the axis and a clamped rim\n");
  const Real R = 0.03, pressure = 1066;
  WallMesh m = sphere(R, 3);
  const size_t nv = m.vertexCount();
  std::vector<char> south(nv, 0), north(nv, 0);
  for (size_t i = 0; i < nv; ++i)
  {
    south[i] = m.x[3 * i + 2] < -0.9 * R;
    north[i] = m.x[3 * i + 2] > 0.97 * R;
    m.clamped[i] = south[i];
  }
  circumferentialFibers(m, south, north);
  Real axial = 0, normal = 0, size = 0;
  for (size_t t = 0; t < m.triangleCount(); ++t)
  {
    const TriangleFrame frame(m, t);
    Real centre[3] = {0, 0, 0};
    for (int a = 0; a < 3; ++a)
      for (int k = 0; k < 3; ++k)
        centre[k] += m.x[3 * m.triangles[3 * t + a] + k] / 3;
    if (std::fabs(centre[2]) > 0.8 * R)
      continue; // away from the two sets, where phi is not smooth
    const Real* f = &m.fiber[3 * t];
    axial = std::fmax(axial, std::fabs(f[2]));
    normal = std::fmax(normal,
      std::fabs(f[0] * frame.n[0] + f[1] * frame.n[1] + f[2] * frame.n[2]));
    size = std::fmax(size, std::fabs(f[0] * f[0] + f[1] * f[1] + f[2] * f[2] - 1));
  }
  check(axial < 0.1, "the fibres turn around the axis (|f . z|)", axial, 0);
  check(normal < 1e-12 && size < 1e-12, "and are unit tangents", normal + size, 0);

  Membrane law;
  const WallState s = prestress(m, law, pressure);
  std::printf("       %d iterations, residual %.3g, prestretch %.4f to %.4f\n", s.iterations,
    s.residual, s.stretchMin, s.stretchMax);
  check(s.residual < 0.02, "prestress with fibres and a clamped cap", s.residual, 0);
  check(s.stretchMin > 0.9 && s.stretchMax < 1.3, "moderate prestretch", s.stretchMax, 1.1);
  check(imbalance(m, s, law, pressure) < 1e-10, "the imaged wall is in equilibrium",
        imbalance(m, s, law, pressure), 0);
}

int main()
{
  testLaplace();
  testFibers();
  if (failures)
  {
    std::printf("%d check(s) FAILED\n", failures);
    return EXIT_FAILURE;
  }
  std::printf("all checks passed (0 failures)\n");
  return EXIT_SUCCESS;
}

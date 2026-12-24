/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// The wall law of the atrial FSI (fsi/membrane.inc, Kokkos stubbed out): the
// force is minus the gradient of the energy, the matrix is minus that of the
// force, the unloaded state is stress free, rigid motions cost nothing and an
// inflated sphere obeys the law of Laplace.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
  inline Real exp(Real x) { return std::exp(x); }
}
#include "fsi/membrane.inc"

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

/// A triangle of the size of a wall face, its gradients in its own plane with
/// a prestretch F0 folded in (b_a = F0^T B_a) and a unit fibre.
struct Triangle
{
  Real x[3][3];
  Real b[3][2];
  Real g[2];
  Real volume;
};

static Triangle makeTriangle(std::mt19937& rng, bool prestretch)
{
  std::uniform_real_distribution<Real> u(-1, 1);
  Triangle t;
  const Real L = 1e-3;
  // Reference triangle in its plane.
  const Real X[3][2] = {{0, 0}, {L * (1 + 0.2 * u(rng)), 0.1 * L * u(rng)},
                        {L * 0.3 * u(rng), L * (0.9 + 0.2 * u(rng))}};
  const Real e1[2] = {X[1][0] - X[0][0], X[1][1] - X[0][1]};
  const Real e2[2] = {X[2][0] - X[0][0], X[2][1] - X[0][1]};
  const Real det = e1[0] * e2[1] - e1[1] * e2[0];
  Real B[3][2];
  B[1][0] = e2[1] / det;  B[1][1] = -e2[0] / det;
  B[2][0] = -e1[1] / det; B[2][1] = e1[0] / det;
  B[0][0] = -B[1][0] - B[2][0];
  B[0][1] = -B[1][1] - B[2][1];
  Real F0[2][2] = {{1, 0}, {0, 1}};
  if (prestretch)
  {
    F0[0][0] = 1.1 + 0.1 * u(rng); F0[0][1] = 0.1 * u(rng);
    F0[1][0] = 0.1 * u(rng);       F0[1][1] = 1.05 + 0.1 * u(rng);
  }
  for (int a = 0; a < 3; ++a)
    for (int al = 0; al < 2; ++al)
      t.b[a][al] = F0[0][al] * B[a][0] + F0[1][al] * B[a][1];
  const Real angle = 3.14159 * u(rng);
  t.g[0] = std::cos(angle);
  t.g[1] = std::sin(angle);
  t.volume = 0.5 * det * 1e-3;
  // Current position: the plane triangle in space, in the plane z = 0.
  for (int a = 0; a < 3; ++a)
  {
    t.x[a][0] = X[a][0];
    t.x[a][1] = X[a][1];
    t.x[a][2] = 0;
  }
  return t;
}

static void perturb(Triangle& t, std::mt19937& rng, Real size)
{
  std::uniform_real_distribution<Real> u(-1, 1);
  for (int a = 0; a < 3; ++a)
    for (int i = 0; i < 3; ++i)
      t.x[a][i] += size * u(rng);
}

static void testDerivatives()
{
  std::printf("Force and matrix against finite differences\n");
  std::mt19937 rng(7);
  Membrane wall;
  wall.geometric = Membrane::Geometric::Full;
  Real worstForce = 0, worstMatrix = 0, worstSymmetry = 0;
  for (int trial = 0; trial < 20; ++trial)
  {
    Triangle t = makeTriangle(rng, true);
    perturb(t, rng, 1.5e-4);
    Real f[9], k[9][9];
    wall.element(t.x, t.b, t.g, t.volume, 1, 0, f, k);
    Real scaleF = 0, scaleK = 0;
    for (int p = 0; p < 9; ++p)
    {
      scaleF = std::fmax(scaleF, std::fabs(f[p]));
      for (int r = 0; r < 9; ++r)
        scaleK = std::fmax(scaleK, std::fabs(k[p][r]));
    }
    const Real h = 1e-9;
    for (int r = 0; r < 9; ++r)
    {
      Triangle plus = t, minus = t;
      plus.x[r / 3][r % 3] += h;
      minus.x[r / 3][r % 3] -= h;
      Real fp[9], fm[9], unused[9][9];
      const Real Ep = wall.element(plus.x, plus.b, plus.g, plus.volume, 1, 0, fp, unused);
      const Real Em = wall.element(minus.x, minus.b, minus.g, minus.volume, 1, 0, fm, unused);
      worstForce = std::fmax(worstForce, std::fabs(-(Ep - Em) / (2 * h) - f[r]) / scaleF);
      for (int p = 0; p < 9; ++p)
      {
        worstMatrix = std::fmax(worstMatrix,
          std::fabs(-(fp[p] - fm[p]) / (2 * h) - k[p][r]) / scaleK);
        worstSymmetry = std::fmax(worstSymmetry, std::fabs(k[p][r] - k[r][p]) / scaleK);
      }
    }
  }
  check(worstForce < 1e-5, "force = -dE/dx (relative error)", worstForce, 0);
  check(worstMatrix < 1e-5, "matrix = -df/dx (relative error)", worstMatrix, 0);
  check(worstSymmetry < 1e-12, "matrix symmetric", worstSymmetry, 0);
}

static void testInvariance()
{
  std::printf("Unloaded state, rigid motions and damping\n");
  std::mt19937 rng(11);
  Membrane wall;
  Triangle t = makeTriangle(rng, false);
  Real f[9], k[9][9];
  Real E = wall.element(t.x, t.b, t.g, t.volume, 1, 0, f, k);
  Real worst = 0;
  for (int p = 0; p < 9; ++p)
    worst = std::fmax(worst, std::fabs(f[p]));
  check(std::fabs(E) < 1e-20 && worst < 1e-16, "no energy or force without strain", worst, 0);

  // Rotate and translate a strained triangle: same energy, forces rotate.
  Triangle s = makeTriangle(rng, true);
  perturb(s, rng, 1e-4);
  E = wall.element(s.x, s.b, s.g, s.volume, 1, 0, f, k);
  const Real ca = std::cos(0.7), sa = std::sin(0.7);
  const Real R[3][3] = {{ca, -sa, 0}, {sa * 0.6, ca * 0.6, -0.8}, {sa * 0.8, ca * 0.8, 0.6}};
  Triangle r = s;
  for (int a = 0; a < 3; ++a)
    for (int i = 0; i < 3; ++i)
      r.x[a][i] = R[i][0] * s.x[a][0] + R[i][1] * s.x[a][1] + R[i][2] * s.x[a][2] + 0.01 * (i + 1);
  Real fr[9], kr[9][9];
  const Real Er = wall.element(r.x, r.b, r.g, r.volume, 1, 0, fr, kr);
  check(std::fabs(Er - E) < 1e-10 * E, "energy unchanged by a rigid motion", Er, E);
  Real net = 0, torque = 0, scale = 0;
  for (int i = 0; i < 3; ++i)
  {
    net = std::fmax(net, std::fabs(fr[i] + fr[3 + i] + fr[6 + i]));
    const int j = (i + 1) % 3, l = (i + 2) % 3;
    Real moment = 0;
    for (int a = 0; a < 3; ++a)
      moment += r.x[a][j] * fr[3 * a + l] - r.x[a][l] * fr[3 * a + j];
    torque = std::fmax(torque, std::fabs(moment));
    for (int a = 0; a < 3; ++a)
      scale = std::fmax(scale, std::fabs(fr[3 * a + i]));
  }
  check(net < 1e-12 * scale, "forces of a triangle add to zero", net, 0);
  check(torque < 1e-12 * scale, "and carry no moment", torque / scale, 0);

  // Damping: none for a rigid velocity, positive otherwise.
  Real kv[9][9];
  wall.element(r.x, r.b, r.g, r.volume, 0, 1, fr, kv);
  const Real omega[3] = {3, -2, 5};
  Real v[9], w[9];
  for (int a = 0; a < 3; ++a)
  {
    v[3 * a + 0] = omega[1] * r.x[a][2] - omega[2] * r.x[a][1] + 0.3;
    v[3 * a + 1] = omega[2] * r.x[a][0] - omega[0] * r.x[a][2] - 0.1;
    v[3 * a + 2] = omega[0] * r.x[a][1] - omega[1] * r.x[a][0] + 0.2;
  }
  Real rigid = 0, size = 0, power = 0;
  std::uniform_real_distribution<Real> u(-1, 1);
  for (int p = 0; p < 9; ++p)
    w[p] = u(rng);
  for (int p = 0; p < 9; ++p)
  {
    Real row = 0;
    for (int q = 0; q < 9; ++q)
    {
      row += kv[p][q] * v[q];
      power += w[p] * kv[p][q] * w[q];
      size = std::fmax(size, std::fabs(kv[p][q]));
    }
    rigid = std::fmax(rigid, std::fabs(row));
  }
  check(rigid < 1e-10 * size, "no damping of a rigid velocity", rigid / size, 0);
  check(power > 0, "damping dissipates", power, 0);
}

static void testTensilePart()
{
  std::printf("Tensile part of the stress\n");
  Real a[3] = {3, 1, 0.5};
  Membrane::tensilePart(a);
  check(a[0] == 3 && a[1] == 1 && a[2] == 0.5, "a tensile stress is kept", a[0], 3);
  Real c[3] = {-3, -1, 0.5};
  Membrane::tensilePart(c);
  check(c[0] == 0 && c[1] == 0 && c[2] == 0, "a compressive one is dropped", c[0], 0);
  // 2 n(x)n - 1 m(x)m with n = (cos, sin) of 30 degrees.
  const Real cs = std::cos(0.5235987755982988), sn = std::sin(0.5235987755982988);
  Real m[3] = {2 * cs * cs - sn * sn, 2 * sn * sn - cs * cs, 3 * cs * sn};
  Membrane::tensilePart(m);
  const Real error = std::fabs(m[0] - 2 * cs * cs) + std::fabs(m[1] - 2 * sn * sn)
                   + std::fabs(m[2] - 2 * cs * sn);
  check(error < 1e-14, "a mixed one keeps its tensile direction", error, 0);
}

/// Equibiaxial stretch lambda of an isotropic sheet (no fibre): the tension
/// per unit of current length is T = h lambda^-2 * a exp(b(I1-3)) (lambda^2 - lambda^-4),
/// and a sphere of radius lambda R holds the pressure 2 T / (lambda R).
static void testLaplace()
{
  std::printf("Equibiaxial tension and the law of Laplace\n");
  Membrane wall;
  wall.fiberScale = 0;
  const Real lambda = 1.15, R = 0.03;
  const Real c[3] = {lambda * lambda, lambda * lambda, 0};
  const Real g[2] = {1, 0};
  Real s[3], d[3][3];
  wall.law(c, g, s, d);
  // Cauchy stress lambda^2 S, current thickness h / lambda^2.
  const Real tension = wall.thickness * s[0];
  const Real I1 = 2 * lambda * lambda + std::pow(lambda, -4);
  const Real expected = wall.thickness / (lambda * lambda) * wall.matrixScale
    * std::exp(wall.matrixExponent * (I1 - 3)) * (lambda * lambda - std::pow(lambda, -4));
  check(std::fabs(tension - expected) < 1e-12 * expected, "tension of the sheet (N/m)",
        tension, expected);
  check(std::fabs(s[2]) < 1e-12 * s[0], "no shear stress", s[2], 0);
  const Real pressure = 2 * tension / (lambda * R);
  check(pressure > 500 && pressure < 5000, "pressure held by a 3 cm sphere at 15 % (Pa)",
        pressure, 1300);
}

int main()
{
  testDerivatives();
  testInvariance();
  testTensilePart();
  testLaplace();
  if (failures)
  {
    std::printf("%d check(s) FAILED\n", failures);
    return EXIT_FAILURE;
  }
  std::printf("all checks passed (0 failures)\n");
  return EXIT_SUCCESS;
}

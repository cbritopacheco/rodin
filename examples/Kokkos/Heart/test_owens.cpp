/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// The local updates of rheology/owens.inc (Kokkos stubbed out) against
// fine Runge-Kutta integrations of their equations, and the identities of
// Owens' model that the drivers rely on.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>

using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos
{
  inline Real sqrt(Real x) { return std::sqrt(x); }
  inline Real exp(Real x) { return std::exp(x); }
  inline Real log(Real x) { return std::log(x); }
  inline Real pow(Real x, Real y) { return std::pow(x, y); }
  inline Real fabs(Real x) { return std::fabs(x); }
}
#include "rheology/owens.inc"

static int failures = 0;

static void check(bool ok, const char* what, double got)
{
  if (!ok)
    ++failures;
  std::printf("  %s %-60s %.3g\n", ok ? "ok  " : "FAIL", what, got);
}

/// dc/dt = L c + c L^T - (c - I)/lambda.
static Tensor rate(const Tensor& c, const Tensor& L, Real lambda)
{
  const Tensor lc = multiply(L, c);
  Tensor r;
  for (int i = 0; i < 3; ++i)
  {
    for (int j = 0; j < 3; ++j)
      r.a[i][j] = lc.a[i][j] + lc.a[j][i] - (c.a[i][j] - (i == j)) / lambda;
  }
  return r;
}

/// c after t by RK4 with @p steps steps.
static Tensor integrate(Tensor c, const Tensor& L, Real lambda, Real t, int steps = 20000)
{
  const Real h = t / steps;
  const auto add = [](const Tensor& x, const Tensor& y, Real s) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = x.a[i][j] + s * y.a[i][j];
    }
    return r;
  };
  for (int s = 0; s < steps; ++s)
  {
    const Tensor k1 = rate(c, L, lambda);
    const Tensor k2 = rate(add(c, k1, h / 2), L, lambda);
    const Tensor k3 = rate(add(c, k2, h / 2), L, lambda);
    const Tensor k4 = rate(add(c, k3, h), L, lambda);
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        c.a[i][j] +=
          h / 6 * (k1.a[i][j] + 2 * k2.a[i][j] + 2 * k3.a[i][j] + k4.a[i][j]);
      }
    }
  }
  return c;
}

/// Largest |x_ij - y_ij| / max(1, |y|).
static Real distance(const Tensor& x, const Tensor& y)
{
  Real d = 0, s = 1;
  for (int i = 0; i < 3; ++i)
  {
    for (int j = 0; j < 3; ++j)
    {
      d = std::fmax(d, std::fabs(x.a[i][j] - y.a[i][j]));
      s = std::fmax(s, std::fabs(y.a[i][j]));
    }
  }
  return d / s;
}

static void toPsi(const Tensor& c, Real psi[6])
{
  Real w[3];
  Tensor r;
  eigen(c, w, r);
  for (Real& v : w)
    v = std::log(v);
  const Tensor l = spectral(w, r);
  psi[0] = l.a[0][0], psi[1] = l.a[1][1], psi[2] = l.a[2][2];
  psi[3] = l.a[0][1], psi[4] = l.a[0][2], psi[5] = l.a[1][2];
}

int main()
{
  const Rheology m = makeRheology(0.005, 1.2e-3);
  std::printf("Owens' blood (rheology/owens.inc): G = %.4g Pa, b floor %.4g 1/s above "
              "%.4g 1/s\n", m.modulus, m.bPeak, m.gdPeak);

  // G lambda(n_st) = eta_CY - eta_plasma below the floor of b.
  Real worst = 0;
  for (Real gd = 1e-3; gd < m.gdPeak; gd *= 1.1)
  {
    const Real lhs = m.modulus * m.relaxation(m.steadySize(gd), gd);
    worst = std::fmax(worst, std::fabs(lhs / (m.viscosity(gd) - m.etaPlasma) - 1));
  }
  check(worst < 1e-12, "G lambda(n_st) = eta_CY - eta_p below gd_peak", worst);
  worst = 0;
  for (Real gd = 1e-3; gd < 1e4; gd *= 1.1)
  {
    worst = std::fmax(worst,
      std::fabs(m.modulus * m.steadyRelaxation(gd) / (m.viscosity(gd) - m.etaPlasma) - 1));
  }
  check(worst < 1e-12, "VE: G lambda = eta_CY - eta_p", worst);
  worst = 0;
  for (Real gd = m.gdPeak; gd < 1e4; gd *= 1.1)
  {
    const Real lhs = m.modulus * m.relaxation(m.steadySize(gd), gd) + m.etaPlasma;
    worst = std::fmax(worst, std::fabs(lhs / m.viscosity(gd) - 1));
  }
  check(worst < 2e-3, "steady viscosity above gd_peak within 0.2 % of CY", worst);

  // Aggregate size: exact solution against RK4 of -(b/2)(n - n_st)(n + n_st - 1).
  worst = 0;
  for (Real gd : {0.0, 1.0, 5.78, 50.0, 300.0})
  {
    for (Real n0 : {1.0, 1.5, 3.0, 12.0})
    {
      const Real nst = m.steadySize(gd), b = m.fragmentation(gd);
      const Real t = 2 / (b * (2 * nst - 1) + 1e-30) < 5 ? 2 / (b * (2 * nst - 1)) : 5;
      Real n = n0;
      const int steps = 100000;
      const Real h = t / steps;
      const auto f = [&](Real x) { return -0.5 * b * (x - nst) * (x + nst - 1); };
      for (int s = 0; s < steps; ++s)
      {
        const Real k1 = f(n), k2 = f(n + h / 2 * k1), k3 = f(n + h / 2 * k2),
                   k4 = f(n + h * k3);
        n += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
      }
      worst = std::fmax(worst, std::fabs(aggregateSize(n0, nst, b, t) / n - 1));
    }
  }
  check(worst < 1e-10, "aggregate size: exact Riccati solution = RK4", worst);

  // Conformation: advance() against RK4, in a flow with rotation and
  // stretching, for dt |L| and dt/lambda from small to large.
  Tensor L;
  const Real l[3][3] = {{0.3, 2.0, -0.4}, {-0.7, -0.1, 0.9}, {0.2, -1.1, -0.2}};
  for (int i = 0; i < 3; ++i)
  {
    for (int j = 0; j < 3; ++j)
      L.a[i][j] = l[i][j];
  }
  Tensor c0 = identity();
  c0.a[0][0] = 2.0, c0.a[0][1] = c0.a[1][0] = 0.5, c0.a[1][1] = 1.5;
  worst = 0;
  for (Real scale : {0.1, 1.0, 10.0, 40.0})
  {
    for (Real lambda : {0.002, 0.05, 1.0})
    {
      Tensor Ls = L;
      for (auto& row : Ls.a)
      {
        for (Real& v : row)
          v *= scale;
      }
      const Real dt = 1e-3 * (lambda > 0.01 ? 10 : 1);
      Real psi[6];
      toPsi(c0, psi);
      advance(psi, Ls, lambda, dt, 0);
      const Tensor got = conformation(psi);
      worst = std::fmax(worst, distance(got, integrate(c0, Ls, lambda, dt)));
    }
  }
  // Simpson's rule on substeps h with h |L|, h/lambda <= 1/2: error O(h^5).
  check(worst < 1e-4, "log-conformation step = RK4 of the Oldroyd-B equation", worst);

  // The steady conformation of a simple shear, the inflow value of the veins,
  // is a fixed point of advance(), up to the error of Simpson's rule.
  worst = 0;
  for (Real gd : {1.0, 30.0, 300.0})
  {
    const Real lambda = m.steadyRelaxation(gd);
    Tensor S = {};
    S.a[0][1] = gd;
    Tensor c = identity();
    c.a[0][1] = c.a[1][0] = lambda * gd;
    c.a[0][0] += 2 * lambda * lambda * gd * gd;
    Real psi[6];
    toPsi(c, psi);
    advance(psi, S, lambda, 1e-3, 0);
    worst = std::fmax(worst, distance(conformation(psi), c));
  }
  check(worst < 1e-5, "steady shear conformation is a fixed point", worst);

  // Linear PTT: the steady shear of the inflow, eta/f and N1/f^2 with
  // f^3 - f^2 = 2 epsilon Wi^2, is a fixed point of advance().
  worst = 0;
  for (Real epsilon : {0.05, 0.5})
  {
    for (Real gd : {1.0, 30.0, 300.0})
    {
      const Real lambda = m.steadyRelaxation(gd);
      const Real f = steadyPTTFactor(lambda * gd, epsilon), wi = lambda * gd / f;
      Tensor S = {};
      S.a[0][1] = gd;
      Tensor c = identity();
      c.a[0][1] = c.a[1][0] = wi;
      c.a[0][0] += 2 * wi * wi;
      worst = std::fmax(worst, std::fabs(1 + epsilon * 2 * wi * wi - f) / f);
      Real psi[6];
      toPsi(c, psi);
      advance(psi, S, lambda, 1e-3, epsilon);
      worst = std::fmax(worst, distance(conformation(psi), c));
    }
  }
  check(worst < 1e-5, "steady shear of the linear PTT model is a fixed point", worst);

  // The multimode fluid: Campo-Deano's modes. The steady shear of every mode,
  // from rest, against tau_xy = eta gd/f and N1 = 2 eta lambda gd^2/f^2; and
  // the viscosity of the fluid GNP, the sum of them with the solvent.
  {
    Rheology blood;
    setBloodModes(blood);
    blood.modeViscosity = true;
    blood = makeRheology(0.005, 1.2e-3, blood);
    check(blood.tensors() == 4 && m.tensors() == 1, "conformation tensors: 4 and 1",
      blood.tensors());
    worst = 0;
    Real sum = 0;
    for (Real gd : {0.1, 1.0, 10.0, 100.0, 1000.0})
    {
      Real eta = blood.etaPlasma;
      for (int k = 0; k < blood.modes; ++k)
      {
        const Real lambda = blood.modeLambda[k], epsilon = blood.modeEpsilon[k];
        const Real f = steadyPTTFactor(lambda * gd, epsilon);
        Tensor S = {};
        S.a[0][1] = gd;
        Real psi[6] = {0, 0, 0, 0, 0, 0};
        const Real dt = std::fmin(1e-3, 0.1 * lambda);
        for (int s = 0; s < 20 * lambda / dt; ++s)
          advance(psi, S, lambda, dt, epsilon);
        const Tensor c = conformation(psi);
        const Real shear = blood.elasticity(k) * c.a[0][1] / gd;
        const Real n1 = blood.elasticity(k) * (c.a[0][0] - c.a[1][1]);
        eta += shear;
        worst = std::fmax(worst, std::fabs(shear * f / blood.modeEta[k] - 1));
        worst = std::fmax(
          worst, std::fabs(n1 * f * f / (2 * blood.modeEta[k] * lambda * gd * gd) - 1));
      }
      sum = std::fmax(sum, std::fabs(blood.viscosity(gd) / eta - 1));
    }
    check(worst < 1e-3, "PTT modes: steady viscosity and N1 of a shear from rest", worst);
    check(sum < 1e-3, "GNP: the steady viscosity of the modes and the solvent", sum);
    // The inflow of the veins, by a rotated shear.
    const Real n[3] = {0.6, 0, 0.8}, g[3] = {-16, 30, 12}, lambda = 0.02;
    Real psi[6];
    steadyShear(n, g, lambda, psi);
    Tensor S, before = conformation(psi);
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        S.a[i][j] = n[i] * g[j];
    }
    advance(psi, S, lambda, 1e-3, 0);
    worst = distance(conformation(psi), before);
    check(worst < 1e-5, "steadyShear() is a fixed point for any shear plane", worst);
  }

  // blood=ref: the limits of the set of Boyd et al.
  {
    const Rheology ref = makeRheology(0.005, 1.2e-3, referenceBlood());
    check(std::fabs(ref.viscosity(0) - 0.16) < 1e-14 &&
        std::fabs(ref.modulus - 2.3e-3 / 0.005) < 1e-14,
      "blood=ref: eta_0 and G", ref.modulus);
  }

  // Linear PTT: start of a shear from rest, against RK4 with the factor of the
  // current trace. The factor is taken at the start of a substep: first order.
  {
    const Real lambda = 0.1, gd = 200, epsilon = 0.5, t = 0.02;
    Tensor S = {};
    S.a[0][1] = gd;
    Tensor exact = identity();
    const int fine = 2000;
    for (int s = 0; s < fine; ++s)
    {
      const Real f = 1 + epsilon * (exact.a[0][0] + exact.a[1][1] + exact.a[2][2] - 3);
      const Tensor half = integrate(exact, S, lambda / f, t / fine / 2, 1);
      const Real g = 1 + epsilon * (half.a[0][0] + half.a[1][1] + half.a[2][2] - 3);
      exact = integrate(exact, S, lambda / g, t / fine, 1);
    }
    Real error[2];
    for (int k = 0; k < 2; ++k)
    {
      const int steps = 20 << k;
      Real psi[6] = {0, 0, 0, 0, 0, 0};
      for (int s = 0; s < steps; ++s)
        advance(psi, S, lambda, t / steps, epsilon);
      error[k] = distance(conformation(psi), exact);
    }
    check(error[0] < 3e-2, "linear PTT start-up, dt = 1 ms", error[0]);
    check(error[1] < 0.6 * error[0], "linear PTT start-up: error ratio on halving dt",
      error[1] / error[0]);
  }

  // A strong extension over a long step keeps c symmetric positive definite.
  {
    Tensor E = {};
    E.a[0][0] = 400, E.a[1][1] = -200, E.a[2][2] = -200;
    Real psi[6] = {0, 0, 0, 0, 0, 0}, largest = 0;
    advance(psi, E, 0.02, 1e-3, 0);
    conformation(psi, largest);
    const Real exact = (1 / 0.02) / (1 / 0.02 - 800) *
      (1 - std::exp((800 - 1 / 0.02) * 1e-3)) + std::exp((800 - 1 / 0.02) * 1e-3);
    check(std::isfinite(largest) && std::fabs(largest / exact - 1) < 1e-4,
      "uniaxial extension: c_xx = exact solution", std::fabs(largest / exact - 1));
  }

  std::printf(failures ? "%d checks FAILED\n" : "all checks passed\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}

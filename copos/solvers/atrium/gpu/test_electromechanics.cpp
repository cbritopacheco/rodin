/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// The pieces of AtriumElectromechanics.cpp (electromechanics/*.inc) with Kokkos stubbed
// out by serial loops: the active law against Rodin::Solid::ActiveFiberLaw, that of the
// CPU model; the arrival times against exact ones; the force, the matrix and the term of
// the cavity against finite differences; a free sheet that contracts against the
// equations of a point; and the energy of a cavity that vibrates. Every group has a
// control, which a wrong formula would pass and the check must reject.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Sparse>

#include <Rodin/Solid/Constitutive/ActiveFiberLaw.h>

#include "Check.h"
#include "SerialKokkos.h"

using namespace Copos::Check;

#include "fsi/membrane.inc"
#include "fsi/prestress.inc"
#include "electromechanics/vectors.inc"
#include "electromechanics/surface.inc"
#include "electromechanics/fiber.inc"
#include "electromechanics/element.inc"
#include "electromechanics/eikonal.inc"
#include "electromechanics/bending.inc"
#include "electromechanics/dynamics.inc"
#include "test_sphere.inc"

/// Rodin's law with the constants of the device one.
static Rodin::Solid::ActiveFiberLaw referenceLaw(const ActiveFiber& law)
{
  Rodin::Solid::ActiveFiberLaw::Parameters p;
  p.stiffness = law.stiffness;
  p.damping = law.damping;
  p.crossBridgeStiffness = law.crossBridgeStiffness;
  p.contractility = law.contractility;
  p.destructionRate = law.destruction;
  return Rodin::Solid::ActiveFiberLaw(p);
}

/// Electrical drive like that of a beat: a short positive peak and a long rest.
static Real beat(Real t)
{
  return t < 0.005 ? 25 * std::sin(M_PI * t / 0.005) : -80 + 60 * std::exp(-t / 0.1);
}

static void testFiber()
{
  std::printf("Active stress against Rodin::Solid::ActiveFiberLaw\n");
  const ActiveFiber law;
  const auto reference = referenceLaw(law);
  ActiveFiber other = law;
  other.destruction = 2.9;
  const Real dt = 1e-3;
  Real worst = 0, worstStress = 0, worstSlope = 0, control = 0, peak = 0, lost = 0;
  ActiveFiber::State state;
  Real strain = 0.08;
  state.extension = strain;
  for (int k = 1; k <= 400; ++k)
  {
    const Real t = k * dt, drive = beat(t);
    const Real next = 0.08 - 0.1 * std::sin(M_PI * t / 0.4);
    const Real em = (strain + next) / 2;
    ActiveFiber::State out, wrong;
    const auto response = law.respond(dt, state, em, drive, out);
    lost += response.converged ? 0 : 1;
    other.respond(dt, state, em, drive, wrong);
    Rodin::Solid::ActiveFiberLaw::State old, now;
    old.gamma = state.gamma;
    old.beta = state.beta;
    // The residual of the three equations at the solution of the device, each over the
    // size of its terms.
    const auto error = [&](const ActiveFiber::State& s) {
      now.gamma = s.gamma;
      now.beta = s.beta;
      Rodin::Solid::ActiveFiberLaw::Residual r;
      reference.getResidual(r, dt, old, now, em, state.extension, s.extension, drive);
      Real sum = std::fabs(r.value[0]) / law.stiffness;
      sum = larger(sum, std::fabs(r.value[1]) / (s.gamma * s.gamma));
      return larger(sum, std::fabs(r.value[2]) / (std::fabs(s.beta) + 1));
    };
    worst = larger(worst, error(out));
    control = larger(control, error(wrong));
    const Real cm = (state.extension + out.extension) / 2;
    worstStress = larger(
      worstStress, std::fabs(response.stress - reference.stress(em, cm)) / law.stiffness);
    peak = larger(peak, response.stress);
    // The slope with the strain, away from the corner of |c - c_n|.
    const Real h = 1e-7;
    ActiveFiber::State a, b;
    const Real up = law.respond(dt, state, em + h, drive, a).stress;
    const Real down = law.respond(dt, state, em - h, drive, b).stress;
    if ((a.extension - state.extension) * (b.extension - state.extension) > 0)
    {
      worstSlope = larger(
        worstSlope, std::fabs((up - down) / (2 * h) - response.tangent) / law.stiffness);
    }
    state = out;
    strain = next;
  }
  check(lost == 0, "the internal variables are found at every step", lost, 0);
  check(worst < 1e-9, "they solve the equations of Rodin's law", worst, 0);
  check(worstStress < 1e-12, "same stress", worstStress, 0);
  check(worstSlope < 1e-5, "slope with the strain = finite difference", worstSlope, 0);
  check(peak > 1e3, "the fibre pulls (Pa)", peak, 1e3);
  check(
    control > 1e-6, "control: another destruction rate does not solve them", control, 0);
}

/// Square sheet of n x n x 2 triangles of side L in the plane z = 0, fibres at an angle.
static WallMesh sheet(int n, Real L, Real angle, Real skew = 0)
{
  WallMesh m;
  for (int j = 0; j <= n; ++j)
  {
    for (int i = 0; i <= n; ++i)
    {
      const bool inside = i > 0 && i < n && j > 0 && j < n;
      const Real shift = inside ? skew * L / n * std::sin(7.0 * i + 13.0 * j) : 0;
      m.x.insert(m.x.end(), {L * i / n + shift, L * j / n - shift, 0});
    }
  }
  for (int j = 0; j < n; ++j)
  {
    for (int i = 0; i < n; ++i)
    {
      const int a = i + j * (n + 1), b = a + 1, c = a + n + 1, d = c + 1;
      if ((i + j) % 2)
        m.triangles.insert(m.triangles.end(), {a, b, d, a, d, c});
      else
        m.triangles.insert(m.triangles.end(), {a, b, c, b, d, c});
    }
  }
  m.clamped.assign(m.vertexCount(), 0);
  for (size_t t = 0; t < m.triangleCount(); ++t)
    m.fiber.insert(m.fiber.end(), {std::cos(angle), std::sin(angle), 0});
  return m;
}

/// Largest error of the arrival from the centre of a sheet with fibres at an angle,
/// over the vertices beyond a tenth of its side.
static Real sheetError(int n, Real cl, Real ct, Real solvedCt)
{
  const Real L = 0.05, angle = 0.5;
  const WallMesh m = sheet(n, L, angle, 0.2);
  const std::array<Real, 3> centre{L / 2, L / 2, 0};
  const auto exact = [&](size_t v) {
    const Real x = m.x[3 * v] - centre[0], y = m.x[3 * v + 1] - centre[1];
    const Real f = x * std::cos(angle) + y * std::sin(angle);
    const Real s = -x * std::sin(angle) + y * std::cos(angle);
    return std::sqrt(f * f / (cl * cl) + s * s / (ct * ct));
  };
  // The exact arrival around the centre: the error is that of the front, and not that
  // of its start at a point.
  std::vector<Real> start(m.vertexCount(), unreached);
  for (size_t v = 0; v < m.vertexCount(); ++v)
  {
    if (exact(v) * cl < 0.1 * L)
      start[v] = exact(v);
  }
  const RealView arrival = upload("arrival", start.data(), start.size());
  solveEikonal(makeEikonalSurface(m), cl, solvedCt, arrival);
  Real worst = 0;
  for (size_t v = 0; v < m.vertexCount(); ++v)
    worst = larger(worst, std::fabs(arrival(v) - exact(v)));
  return worst;
}

static void testEikonal()
{
  std::printf("Arrival times\n");
  const Real cl = 1.2, ct = 0.5;
  const Real coarse = sheetError(20, cl, ct, ct), middle = sheetError(40, cl, ct, ct),
             fine = sheetError(80, cl, ct, ct);
  std::printf("       largest error %.3e %.3e %.3e s\n", coarse, middle, fine);
  const Real order = std::log2(middle / fine);
  check(fine < 1e-3, "anisotropic front from a point (s)", fine, 0);
  check(order > 0.8, "order of convergence", order, 1);
  check(std::log2(sheetError(40, cl, ct, cl) / sheetError(80, cl, ct, cl)) < 0.1,
    "control: without the fibres it does not converge");

  // A sphere of one speed: the arrival is the arc from the pole.
  const Real R = 0.03;
  Real error[2];
  for (int level = 3; level < 5; ++level)
  {
    const WallMesh m = sphere(R, level);
    int iterations = 0;
    const auto arrival =
      arrivalTimes(m, 1, 1, {{{m.x[0], m.x[1], m.x[2]}, 0}}, 1e-9, 1, iterations);
    error[level - 3] = 0;
    for (size_t v = 0; v < m.vertexCount(); ++v)
    {
      const Real cosine = dotProduct(&m.x[0], &m.x[3 * v]) / (R * R);
      const Real exact = R * std::acos(std::min(Real(1), std::max(Real(-1), cosine)));
      error[level - 3] = larger(error[level - 3], std::fabs(arrival[v] - exact));
    }
  }
  std::printf("       arc on a sphere: largest error %.3e %.3e s\n", error[0], error[1]);
  check(error[1] < 0.02 * M_PI * R, "arc on a sphere (s)", error[1], 0);
  check(
    error[1] < 0.7 * error[0], "which decreases with the mesh", error[1] / error[0], 0.5);

  // Two sites: the earlier wave wins at every vertex.
  const WallMesh m = sheet(30, 0.05, 0.3);
  const ActivationSite one{{0, 0, 0}, 0}, two{{0.05, 0.05, 0}, 0.02};
  int iterations = 0;
  const auto both = arrivalTimes(m, cl, ct, {one, two}, 1e-9, 0, iterations);
  const auto first = arrivalTimes(m, cl, ct, {one}, 1e-9, 0, iterations);
  const auto second = arrivalTimes(m, cl, ct, {two}, 1e-9, 0, iterations);
  // The equality is exact but where the two fronts meet in one triangle.
  Real above = 0, share = 0;
  for (size_t v = 0; v < m.vertexCount(); ++v)
  {
    const Real gap = std::min(first[v], second[v]) - both[v];
    above = larger(above, -gap);
    share += gap > 1e-12 ? 1.0 / m.vertexCount() : 0;
  }
  check(above < 1e-12, "two sites: never later than each one alone (s)", above, 0);
  check(share < 0.2, "and different only where the fronts meet (share)", share, 0);
}

/// Sphere without two caps: the mitral ring below and a vein above.
static CavityWall openSphere(Real R, int levels, bool symmetric = false)
{
  const WallMesh m = sphere(R, levels);
  LabelledFaces faces;
  faces.x = m.x;
  for (size_t t = 0; t < m.triangleCount(); ++t)
  {
    Real z = 0;
    for (int a = 0; a < 3; ++a)
      z += m.x[3 * m.triangles[3 * t + a] + 2] / (3 * R);
    // Half of the triangles are turned over: the reader has to give them one side.
    int v[3] = {m.triangles[3 * t], m.triangles[3 * t + 1], m.triangles[3 * t + 2]};
    if (t % 2 && !symmetric)
      std::swap(v[1], v[2]);
    faces.vertices.insert(faces.vertices.end(), v, v + 3);
    faces.sizes.push_back(3);
    faces.labels.push_back(z < -0.8 ? mitralLabel : (z > 0.9 ? 1 : endocardiumLabel));
  }
  return makeCavityWall(faces);
}

/// Fibres of a cavity from its mitral ring to its farthest vertex.
static void giveFibers(CavityWall& w)
{
  std::vector<char> to(w.surface.vertexCount(), 0);
  for (size_t v = 0; v < to.size(); ++v)
    to[v] = w.surface.clamped[v];
  circumferentialFibers(w.surface, w.ring, to);
}

/// The first positions of a wall, moved at random where it is free.
static std::vector<Real> moved(const CavityWall& w, Real size, unsigned seed)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<Real> u(-1, 1);
  std::vector<Real> x = w.surface.x;
  for (size_t v = 0; v < w.surface.vertexCount(); ++v)
  {
    for (int k = 0; k < 3; ++k)
      x[3 * v + k] += w.surface.clamped[v] ? 0 : size * u(rng);
  }
  return x;
}

static void testCavity()
{
  std::printf("Cavity: volume, its gradient and the force of the pressure\n");
  const Real R = 0.03;
  CavityWall w = openSphere(R, 3);
  const Real whole = 4 * M_PI * R * R * R / 3, volume = cavityVolume(w);
  check(volume > 0.9 * whole && volume < whole, "volume of an open sphere (mL)",
    1e6 * volume, 1e6 * whole);
  const Membrane law;
  giveFibers(w);
  const WallState state = prestress(w.surface, law, 1000, 3);
  const ElectricWall wall = makeElectricWall(w, state, law);
  const Cavity cavity{RealView(3 * wall.vertices), RealView(3 * wall.vertices)};
  const std::vector<Real> x0 = moved(w, 1e-4, 3), d = [&] {
    std::vector<Real> out = moved(w, 1e-4, 4);
    for (size_t i = 0; i < out.size(); ++i)
      out[i] -= w.surface.x[i];
    return out;
  }();
  const auto shifted = [&](Real h) {
    std::vector<Real> x = x0;
    for (size_t i = 0; i < x.size(); ++i)
      x[i] += h * d[i];
    return upload("x", x.data(), x.size());
  };
  check(std::fabs(evaluateCavity(
                    wall, upload("x", w.surface.x.data(), 3 * wall.vertices), cavity) /
            volume -
          1) < 1e-12,
    "same volume on the device and on the host");
  const Real slope = (evaluateCavity(wall, shifted(1e-3), cavity) -
                       evaluateCavity(wall, shifted(-1e-3), cavity)) /
    2e-3;
  evaluateCavity(wall, shifted(0), cavity);
  Real along = 0, loaded = 0, inner = 0;
  for (int i = 0; i < 3 * wall.vertices; ++i)
  {
    along += cavity.gradient(i) * d[i];
    loaded += cavity.load(i) * d[i];
    if (!w.ring[i / 3])
      inner = larger(inner, std::fabs(cavity.gradient(i) - cavity.load(i)));
  }
  check(std::fabs(along / slope - 1) < 1e-7, "gradient = finite difference",
    along / slope, 1);
  check(inner < 1e-15, "away from the ring it is the force of a unit pressure", inner, 0);
  check(std::fabs(loaded / slope - 1) > 1e-4,
    "control: at the ring, whose cone also moves, it is not", loaded / slope, 1);
}

/// What the equation of a step needs in the tests.
struct Problem
{
  CavityWall cavity;
  WallState state;
  ElectricWall wall;
  WallMaterial material;
  WallScheme scheme;
  WallSystem system;
  RealView x;
};

static Problem makeProblem(Real R, int levels, Membrane law, Real pressure)
{
  Problem p;
  p.cavity = openSphere(R, levels);
  giveFibers(p.cavity);
  p.state = prestress(p.cavity.surface, law, pressure);
  p.wall = makeElectricWall(p.cavity, p.state, law);
  p.material.passive = law;
  p.system = WallSystem(p.wall);
  p.x = upload("x", p.cavity.surface.x.data(), p.cavity.surface.x.size());
  p.scheme.position = RealView(3 * p.wall.vertices);
  p.scheme.velocity = RealView(3 * p.wall.vertices);
  return p;
}

static void testMatrix()
{
  std::printf("Matrix of a step against finite differences\n");
  Membrane law;
  law.geometric = Membrane::Geometric::Full;
  Problem p = makeProblem(0.03, 2, law, 1000);
  ElectricWall& w = p.wall;
  w.ringStiffness = 2e3;
  w.ringDamping = 50;
  w.bedStiffness = 1e5;
  w.bedDamping = 100;
  std::mt19937 rng(9);
  std::uniform_real_distribution<Real> u(-1, 1);
  // A step in the middle of the contraction: the wall moves, the fibres pull.
  const Real dt = 1e-3;
  p.material.dt = dt;
  p.scheme.inertia = 4 / (dt * dt);
  p.scheme.velocitySlope = p.material.velocitySlope = 2 / dt;
  const auto start = moved(p.cavity, 2e-5, 5), guess = moved(p.cavity, 2e-5, 6);
  copyField(upload("x", start.data(), start.size()), p.scheme.position);
  for (int i = 0; i < 3 * w.vertices; ++i)
    p.scheme.velocity(i) = w.fixed(i / 3) ? 0 : 0.02 * u(rng);
  for (int t = 0; t < w.triangles; ++t)
  {
    w.strain(t) = 0.1 + 0.02 * u(rng);
    w.extension(t) = 0.1 + 0.02 * u(rng);
    w.gamma(t) = 100 + 10 * u(rng);
    w.beta(t) = 200 + 10 * u(rng);
    w.drive(t) = 20 * u(rng);
  }
  const Real conductance = 5e-7;
  const auto residual = [&](const RealView& x, Real& rankOne) {
    const Real volume = evaluateCavity(w, x, p.system.cavity);
    p.material.pressure = 1000 - (volume - 1e-4) / (dt * conductance) * 1e-2;
    rankOne = 1e-2 / (dt * conductance);
    Real norm = 0;
    assembleWall(w, p.material, p.scheme, x, p.system, norm);
    return *p.system.residual.values;
  };
  std::vector<Real> d(3 * w.vertices);
  for (int i = 0; i < 3 * w.vertices; ++i)
    d[i] = w.fixed(i / 3) ? 0 : w.normal(i) + 0.3 * u(rng);
  const auto at = [&](Real h) {
    std::vector<Real> x = guess;
    for (size_t i = 0; i < x.size(); ++i)
      x[i] += h * d[i];
    return upload("x", x.data(), x.size());
  };
  // J d, with the preconditioner undone: apply() multiplies D^-1 first.
  const auto error = [&]() {
    const Real h = 1e-9;
    Real unused = 0;
    const auto up = residual(at(h), unused), down = residual(at(-h), unused);
    residual(at(0), p.system.rankOne);
    WallSystem plain = p.system;
    plain.inverse = RealView(9 * w.vertices);
    for (int v = 0; v < w.vertices; ++v)
      plain.inverse(9 * v) = plain.inverse(9 * v + 4) = plain.inverse(9 * v + 8) = 1;
    const RealView direction = upload("d", d.data(), d.size());
    const RealView z(3 * w.vertices), y(3 * w.vertices);
    WallSolver::apply(w, plain, direction, z, y);
    Real worst = 0, scale = 0;
    for (int i = 0; i < 3 * w.vertices; ++i)
    {
      if (w.fixed(i / 3))
        continue;
      worst = larger(worst, std::fabs(-(up[i] - down[i]) / (2 * h) - y(i)));
      scale = larger(scale, std::fabs(y(i)));
    }
    return worst / scale;
  };
  const Real exact = error();
  check(exact < 1e-6, "matrix = -dR/dx, with the cavity and the active stress", exact, 0);

  // The linear solver, with a residual computed apart from it.
  const WallSolver solver(w.vertices);
  const int iterations = solver.solve(w, p.system,
    1e-10 * std::sqrt(dotFields(p.system.residual, p.system.residual)), 2000);
  WallSystem plain = p.system;
  plain.inverse = RealView(9 * w.vertices);
  for (int v = 0; v < w.vertices; ++v)
    plain.inverse(9 * v) = plain.inverse(9 * v + 4) = plain.inverse(9 * v + 8) = 1;
  const RealView z(3 * w.vertices), y(3 * w.vertices);
  WallSolver::apply(w, plain, solver.solution, z, y);
  Real left = 0, size = 0;
  for (int i = 0; i < 3 * w.vertices; ++i)
  {
    left += (y(i) - p.system.residual(i)) * (y(i) - p.system.residual(i));
    size += p.system.residual(i) * p.system.residual(i);
  }
  check(iterations > 0 && std::sqrt(left / size) < 1e-8, "the solver solves J d = R",
    std::sqrt(left / size), 0);

  p.system.rankOne = 0;
  WallSolver::apply(w, plain, upload("d", d.data(), d.size()), z, y);
  plain.rankOne = 0;
  const RealView without(3 * w.vertices);
  WallSolver::apply(w, plain, upload("d", d.data(), d.size()), z, without);
  Real difference = 0, scale = 0;
  for (int i = 0; i < 3 * w.vertices; ++i)
  {
    difference = larger(difference, std::fabs(y(i) - without(i)));
    scale = larger(scale, std::fabs(y(i)));
  }
  check(difference / scale > 1e-4,
    "control: without the term of the cavity it is another", difference / scale, 0);
}

/// Step of the average acceleration, as the program does it.
struct Newmark
{
  Problem& p;
  RealView velocity, acceleration, lastX;
  Real dt;

  Newmark(Problem& problem, Real step)
    : p(problem),
      velocity(3 * problem.wall.vertices),
      acceleration(3 * problem.wall.vertices),
      lastX(3 * problem.wall.vertices),
      dt(step)
  {
    p.scheme.inertia = 4 / (dt * dt);
    p.scheme.velocitySlope = p.material.velocitySlope = 2 / dt;
    p.material.dt = dt;
  }

  template <class Balance>
  WallStep advance(
    const Balance& balance, const WallTolerances& limits, const WallSolver& solver)
  {
    copyField(p.x, lastX);
    for (int i = 0; i < 3 * p.wall.vertices; ++i)
    {
      p.scheme.position(i) = p.x(i) + dt * velocity(i) + dt * dt / 4 * acceleration(i);
      p.scheme.velocity(i) = velocity(i) + dt / 2 * acceleration(i);
      if (!p.wall.fixed(i / 3))
        p.x(i) = p.scheme.position(i);
    }
    const WallStep out =
      solveWall(p.wall, p.material, p.scheme, balance, limits, solver, p.system, p.x);
    for (int i = 0; i < 3 * p.wall.vertices; ++i)
    {
      const Real change = p.wall.fixed(i / 3) ? 0 : p.x(i) - p.scheme.position(i);
      acceleration(i) = p.scheme.inertia * change;
      velocity(i) = p.wall.fixed(i / 3) ? 0 : p.scheme.velocity(i) + 2 / dt * change;
    }
    acceptWall(p.wall);
    return out;
  }
};

/// A free sheet with parallel fibres, without mass, that contracts: every triangle has
/// the same strain, that of a point whose stresses add to zero.
static void testContraction()
{
  std::printf("Free sheet that contracts against the equations of a point\n");
  Membrane law;
  law.density = 1e-6;
  Problem p;
  p.cavity.surface = sheet(4, 0.01, 0.4, 0.2);
  const size_t nv = p.cavity.surface.vertexCount();
  p.cavity.ring.assign(nv, 0);
  p.cavity.rimLength.assign(nv, 0);
  p.state = prestress(p.cavity.surface, law, 0, 0);
  // Unloaded: the mesh is the free shape of the sheet.
  for (size_t t = 0; t < p.cavity.surface.triangleCount(); ++t)
  {
    const TriangleFrame frame(p.cavity.surface, t);
    for (int a = 0; a < 3; ++a)
    {
      for (int al = 0; al < 2; ++al)
        p.state.gradients[6 * t + 2 * a + al] = frame.B[a][al];
    }
    const Real f[3] = {std::cos(0.4), std::sin(0.4), 0};
    p.state.fiber[2 * t] = dotProduct(f, frame.e1);
    p.state.fiber[2 * t + 1] = dotProduct(f, frame.e2);
  }
  p.wall = makeElectricWall(p.cavity, p.state, law);
  p.material.passive = law;
  p.material.passive.geometric = Membrane::Geometric::Full;
  p.system = WallSystem(p.wall);
  p.x = upload("x", p.cavity.surface.x.data(), p.cavity.surface.x.size());
  p.scheme.position = RealView(3 * p.wall.vertices);
  p.scheme.velocity = RealView(3 * p.wall.vertices);
  const Real dt = 1e-3;
  Newmark run(p, dt);
  const WallSolver solver(p.wall.vertices);
  WallTolerances limits;
  limits.newton = 1e-9; // of 1 N, without pressure
  limits.linear = 1e-8;

  const auto reference = referenceLaw(p.material.active);
  Rodin::Solid::ActiveFiberLaw::State old;
  Real extension = 0, e1 = 0;
  Real l1 = 1, l2 = 1, v1 = 0, v2 = 0, a1 = 0, a2 = 0;
  Real worst = 0, spread = 0, passive = 0, shortest = 0, failures = 0;
  for (int k = 1; k <= 60; ++k)
  {
    for (int t = 0; t < p.wall.triangles; ++t)
      p.wall.drive(t) = beat(k * dt);
    const WallStep step =
      run.advance([](Real) { return CavityPressure{0, 0}; }, limits, solver);
    failures += step.converged ? 0 : 1;
    // Stretches along and across the fibres, by the sheet.
    const Real strain = p.wall.strain(0);
    for (int t = 0; t < p.wall.triangles; ++t)
      spread = larger(spread, std::fabs(p.wall.strain(t) - strain));
    const Real n1 = std::sqrt(1 + 2 * strain);
    // The area gives the stretch across them.
    Real area = 0;
    for (int t = 0; t < p.wall.triangles; ++t)
    {
      Real X[3][3], n[3];
      for (int a = 0; a < 3; ++a)
      {
        for (int i = 0; i < 3; ++i)
          X[a][i] = p.x(3 * p.wall.corners(3 * t + a) + i);
      }
      areaVector(X, n);
      area += std::sqrt(dotProduct(n, n));
    }
    const Real n2 = area / 1e-4 / n1;
    // Rates of the scheme, from the stretches alone.
    const Real s1 = l1 + dt * v1 + dt * dt / 4 * a1, s2 = l2 + dt * v2 + dt * dt / 4 * a2;
    const Real w1 = v1 + dt / 2 * a1 + 2 / dt * (n1 - s1);
    const Real w2 = v2 + dt / 2 * a2 + 2 / dt * (n2 - s2);
    a1 = 4 / (dt * dt) * (n1 - s1);
    a2 = 4 / (dt * dt) * (n2 - s2);
    v1 = w1;
    v2 = w2;
    l1 = n1;
    l2 = n2;
    // The active stress by Rodin's law, whose extension is found by bisection.
    const Real em = (strain + e1) / 2;
    Real low = -0.9 - extension, high = 1;
    for (int i = 0; i < 200; ++i)
    {
      const Real c = (low + high) / 2;
      const auto now = reference.update(dt, old, extension, c, beat(k * dt));
      Rodin::Solid::ActiveFiberLaw::Residual r;
      reference.getResidual(r, dt, old, now, em, extension, c, beat(k * dt));
      (r.value[0] > 0 ? high : low) = c;
    }
    const auto now = reference.update(dt, old, extension, low, beat(k * dt));
    const Real active = reference.stress(em, (low + extension) / 2);
    old = now;
    extension = low;
    e1 = strain;
    // Passive stresses in the axes of the fibre, by the principal stretches.
    const Real C1 = n1 * n1, C2 = n2 * n2, C3 = 1 / (C1 * C2);
    const Real matrix =
      law.matrixScale * std::exp(law.matrixExponent * (C1 + C2 + C3 - 3));
    const Real fibers =
      2 * law.fiberScale * (C1 - 1) * std::exp(law.fiberExponent * (C1 - 1) * (C1 - 1));
    // The viscous ones of nu dE/dt, with the pressure that gives none across the sheet.
    const Real E1 = n1 * w1, E2 = n2 * w2, E3 = -C3 * (E1 / C1 + E2 / C2);
    const Real V1 = law.viscosity * (E1 - E3 * C3 / C1);
    const Real V2 = law.viscosity * (E2 - E3 * C3 / C2);
    const Real S1 = matrix * (1 - C3 / C1) + fibers + V1 + active;
    const Real S2 = matrix * (1 - C3 / C2) + V2;
    worst = larger(worst, larger(std::fabs(S1), std::fabs(S2)));
    passive = larger(passive, active);
    shortest = std::min(shortest, strain);
  }
  std::printf(
    "       largest active stress %.1f Pa, fibre strain %.4f\n", passive, shortest);
  check(failures == 0, "every step converges", failures, 0);
  check(spread < 1e-8, "the strain is uniform", spread, 0);
  check(shortest < -0.02, "the sheet shortens along its fibres", shortest, -0.02);
  check(worst < 1e-4 * passive, "the stresses of a point add to zero (Pa)", worst, 0);
  check(passive > 100 * worst, "control: without the active one they do not", passive, 0);
}

/// Energy of the bending of a wall, summed on the host.
static Real bentEnergy(const Hinges& hinges, const ElectricWall& w, const RealView& x)
{
  Real sum = 0;
  for (size_t h = 0; h < hinges.count(); ++h)
  {
    for (int k = 0; k < 3; ++k)
    {
      Real bent = 0;
      for (int a = 0; a < 4; ++a)
      {
        const int e = 3 * hinges.vertices[4 * h + a] + k;
        bent += hinges.weights[4 * h + a] * (x(e) - w.unbent(e));
      }
      sum += w.bending * bent * bent / 2;
    }
  }
  return sum;
}

/// Energy of the bending of a sheet of equilateral or right triangles with a wave of one
/// length along it, over that of a plate. @param flat The same of a sheet that turns.
static Real waveEnergy(int n, bool equilateral, Real angle, Real& flat)
{
  const Real L = 0.05, depth = 1e-4, k = 2 * M_PI / L;
  WallMesh m;
  for (int j = 0; j <= n; ++j)
  {
    for (int i = 0; i <= n; ++i)
    {
      const Real x = L * i / n, y = L * j / n;
      m.x.insert(m.x.end(),
        {equilateral ? x + y / 2 : x, equilateral ? y * std::sqrt(3.0) / 2 : y, 0});
    }
  }
  for (int j = 0; j < n; ++j)
  {
    for (int i = 0; i < n; ++i)
    {
      const int a = i + j * (n + 1), b = a + 1, c = a + n + 1, d = c + 1;
      m.triangles.insert(m.triangles.end(), {a, b, c, b, d, c});
    }
  }
  m.clamped.assign(m.vertexCount(), 0);
  for (size_t t = 0; t < m.triangleCount(); ++t)
    m.fiber.insert(m.fiber.end(), {1, 0, 0});
  CavityWall cavity;
  cavity.surface = m;
  cavity.ring.assign(m.vertexCount(), 0);
  cavity.rimLength.assign(m.vertexCount(), 0);
  const Membrane law;
  const ElectricWall w = makeElectricWall(cavity, prestress(m, law, 0, 0), law);
  const Hinges hinges = makeHinges(m);
  const auto along = [&](const Real* x) {
    return k * (x[0] * std::cos(angle) + x[1] * std::sin(angle));
  };
  std::vector<Real> wave = m.x, tilt = m.x;
  for (size_t v = 0; v < m.vertexCount(); ++v)
  {
    wave[3 * v + 2] += depth * std::sin(along(&m.x[3 * v]));
    tilt[3 * v + 2] += 0.1 * m.x[3 * v] - 0.2 * m.x[3 * v + 1];
  }
  // D/2 times the integral of (Lap w)^2, with D of a plate of modulus 4 a.
  const Real D = 4 * law.matrixScale * std::pow(law.thickness, 3) / 12;
  Real exact = 0;
  for (size_t t = 0; t < m.triangleCount(); ++t)
  {
    Real centre[3] = {0, 0, 0};
    for (int a = 0; a < 9; ++a)
      centre[a % 3] += m.x[3 * m.triangles[3 * t + a / 3] + a % 3] / 3;
    const Real lap = k * k * depth * std::sin(along(centre));
    exact += D / 2 * lap * lap * TriangleFrame(m, t).area;
  }
  flat = bentEnergy(hinges, w, upload("x", tilt.data(), tilt.size())) / exact;
  return bentEnergy(hinges, w, upload("x", wave.data(), wave.size())) / exact;
}

static void testBending()
{
  std::printf("Bending of a sheet\n");
  Real flat = 0, worst = 0;
  for (const bool equilateral : {true, false})
  {
    for (const Real angle : {0.0, 0.4, M_PI / 4, M_PI / 2})
    {
      const Real coarse = std::fabs(waveEnergy(40, equilateral, angle, flat) - 1);
      const Real fine = std::fabs(waveEnergy(80, equilateral, angle, flat) - 1);
      std::printf("       %s triangles, wave at %.2f rad: error %.3e %.3e\n",
        equilateral ? "equilateral" : "right", angle, coarse, fine);
      if (equilateral)
      {
        check(fine < 0.05 && fine < 0.7 * coarse, "the energy tends to that of a plate",
          fine, 0);
      }
      else
        worst = larger(worst, fine);
    }
  }
  check(
    worst < 0.25, "right triangles, whose edges have two lengths: within 25 %", worst, 0);
  check(flat < 1e-9, "a sheet that turns does not bend", flat, 0);
}

/// Energy of a closed passive cavity that vibrates after a kick.
static Real energyDefect(Real dt, Real viscosity, Real& given, Real& balance)
{
  Membrane law;
  law.viscosity = viscosity;
  Problem p = makeProblem(0.03, 2, law, 1000);
  p.material.contracts = false;
  p.wall.ringStiffness = 2e3;
  Real norm = 0;
  p.material.pressure = 1000;
  p.scheme.inertia = 0;
  copyField(p.x, p.scheme.position);
  assembleWall(p.wall, p.material, p.scheme, p.x, p.system, norm);
  for (int i = 0; i < 3 * p.wall.vertices; ++i)
    p.wall.reaction(i) = p.wall.fixed(i / 3) ? 0 : -p.system.residual(i);
  Newmark run(p, dt);
  // The kick is along the normal, five centimetres per second.
  for (int i = 0; i < 3 * p.wall.vertices; ++i)
    run.velocity(i) = p.wall.fixed(i / 3) ? 0 : 0.05 * p.wall.normal(i);
  const WallSolver solver(p.wall.vertices);
  WallTolerances limits;
  limits.newton = 1e-10;
  const auto kinetic = [&]() {
    Real sum = 0;
    for (int i = 0; i < 3 * p.wall.vertices; ++i)
      sum += p.wall.mass(i / 3) * run.velocity(i) * run.velocity(i) / 2;
    return sum;
  };
  // Energies of the bending, of the ring and of the constant reaction.
  const Hinges hinges = makeHinges(p.cavity.surface);
  const auto rest = [&]() {
    Real sum = bentEnergy(hinges, p.wall, p.x);
    for (int i = 0; i < 3 * p.wall.vertices; ++i)
    {
      const Real d = p.x(i) - p.wall.reference(i);
      sum += p.wall.ringStiffness * p.wall.rimLength(i / 3) * d * d / 2 -
        p.wall.reaction(i) * d;
    }
    return sum;
  };
  const Real first =
    assembleWall(p.wall, p.material, p.scheme, p.x, p.system, norm).energy;
  given = kinetic();
  Real worst = 0, dissipated = 0, pushed = 0;
  std::vector<Real> viscous(3 * p.wall.vertices, 0), load(3 * p.wall.vertices);
  evaluateCavity(p.wall, p.x, p.system.cavity);
  load = *p.system.cavity.load.values;
  const int steps = static_cast<int>(std::lround(0.04 / dt));
  for (int k = 0; k < steps; ++k)
  {
    const WallStep step =
      run.advance([](Real) { return CavityPressure{1000, 0}; }, limits, solver);
    if (!step.converged)
      return std::nan("");
    // Work of the viscosity and of the pressure, by the rule of the scheme.
    for (int i = 0; i < 3 * p.wall.vertices; ++i)
    {
      const Real moved = p.x(i) - run.lastX(i);
      dissipated -= (viscous[i] + p.system.viscous(i)) * moved / 2;
      pushed += 1000 * (load[i] + p.system.cavity.load(i)) * moved / 2;
      viscous[i] = p.system.viscous(i);
      load[i] = p.system.cavity.load(i);
    }
    const Real defect =
      kinetic() - given + step.energy - first + rest() + dissipated - pushed;
    worst = larger(worst, std::fabs(defect));
  }
  balance = dissipated / given;
  return worst / given;
}

static void testEnergy()
{
  std::printf("Energy of a passive cavity that vibrates\n");
  Real given = 0, lost = 0;
  const Real coarse = energyDefect(4e-4, 0, given, lost);
  const Real fine = energyDefect(2e-4, 0, given, lost);
  std::printf("       largest defect over the energy given: %.3e %.3e\n", coarse, fine);
  check(fine < 1e-2, "the energy is kept without viscosity", fine, 0);
  check(std::log2(coarse / fine) > 1.7, "with the second order of the scheme",
    std::log2(coarse / fine), 2);
  const Real viscous = energyDefect(2e-4, 1e3, given, lost);
  check(viscous < 1e-2, "and what is lost is what the viscosity dissipates", viscous, 0);
  check(lost > 0.5, "control: the viscosity dissipates much more than that", lost, 1);
}

int main()
{
  testFiber();
  testEikonal();
  testCavity();
  testMatrix();
  testContraction();
  testBending();
  testEnergy();
  return finish();
}

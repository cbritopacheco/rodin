/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the atrial wall of fsi/shell.inc, on the host:
//   1. the interface (fsi/interface.inc): the projection on the endocardium
//      interpolates linear fields exactly, and IQN-ILS solves a linear
//      interface problem on which the fixed point diverges, as with the
//      added mass of the blood;
//   2. Taylor test of the wedge tangent (static and dynamic): the remainder
//      |R(x + e d) - R(x) - e K d| falls as e^2;
//   3. static inflation to 6.6 mmHg from the mesh geometry, against
//      atriumShell (104.5 -> 157.7 mL, README);
//   4. Newmark steps of 1 ms under a step of 1 mmHg as nodal forces, the
//      load of the fluid: every step converges and the cavity grows;
//   5. Taylor test of the assembled Newton matrix of a Newmark step (ring
//      springs and dashpots, Kelvin-Voigt, inertia, constraints): one Newton
//      step from rest under a load e f misses the solution by O(e^2).
//
//   g++ -O3 -std=c++17 -I<eigen3> test_shell.cpp -o test_shell -pthread
//   ./test_shell AtriumShell_Wedges_1mm.mesh [v]
// v: the iterations of Newton. SHELL_QUICK=1 skips the inflation.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

using Real = double;

#include "shell.inc"
#include "interface.inc"

namespace
{
  int failures = 0;

  void check(bool ok, const std::string& what)
  {
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << std::endl;
    failures += !ok;
  }

  /// @return The observed order of the Taylor remainder of one wedge.
  Real taylor(Shell& wall, size_t cell, const Shell::Load& load, Real mass, Real velocity,
    Real viscosity, std::mt19937& random)
  {
    const auto& mesh = wall.mesh();
    std::uniform_real_distribution<Real> uniform(-1, 1);
    std::vector<Real> u = wall.displacement(), p = wall.pressure();
    for (int a : mesh.cells[cell])
    {
      for (int k = 0; k < 3; ++k)
        u[3 * a + k] += 0.05 * uniform(random);
      p[a] += 0.5 * uniform(random);
    }
    wall.setState(u, p);
    constexpr int E = Shell::E;
    Real R0[E], K[E * E], R[E], dummy[E * E], d[E];
    wall.element(cell, load, mass, velocity, viscosity, R0, K);
    for (auto& x : d)
      x = uniform(random);
    std::vector<Real> remainder;
    for (Real e = 0.1; e > 1e-4; e /= 2)
    {
      std::vector<Real> ue = u, pe = p;
      const auto& v = mesh.cells[cell];
      for (int a = 0; a < 6; ++a)
      {
        for (int k = 0; k < 3; ++k)
          ue[3 * v[a] + k] += e * d[4 * a + k];
        pe[v[a]] += e * d[4 * a + 3];
      }
      wall.setState(ue, pe);
      wall.element(cell, load, mass, velocity, viscosity, R, dummy);
      Real s = 0;
      for (int i = 0; i < E; ++i)
      {
        Real kd = 0;
        for (int j = 0; j < E; ++j)
          kd += K[i * E + j] * d[j];
        const Real r = R[i] - R0[i] - e * kd;
        s += r * r;
      }
      remainder.push_back(std::sqrt(s));
    }
    wall.setState(u, p);
    const size_t n = remainder.size();
    return std::log2(remainder[n - 3] / remainder[n - 2]);
  }
}

int main(int argc, char** argv)
{
  const std::string path = argc > 1 ? argv[1] : "AtriumShell_Wedges_1mm.mesh";
  ShellMesh mesh;
  const std::string error = mesh.load(path);
  if (!error.empty())
  {
    std::cerr << error << std::endl;
    return 1;
  }
  std::cout << mesh.X.size() << " vertices, " << mesh.cells.size() << " wedges, "
            << mesh.triangles.size() << " triangles, " << mesh.quads.size()
            << " quadrilaterals" << std::endl;
  ShellParameters parameters;
  parameters.verbose = argc > 2;
  Shell wall(mesh, parameters);
  std::cout << wall.log();
  const Real mmHg = 0.133322;
  const Real target = 6.6 * mmHg;

  const bool quick = std::getenv("SHELL_QUICK") != nullptr;
  std::cout << "1. Interface" << std::endl;
  {
    // Points 0.3 mm off the endocardium, at random barycentric positions.
    std::mt19937 random(11);
    std::uniform_real_distribution<Real> uniform(0, 1);
    std::vector<Real> points, field;
    const auto f = [](const Real* x) { return 2 * x[0] - 3 * x[1] + 0.5 * x[2] + 7; };
    for (size_t c = 0; c < mesh.cells.size(); c += 37)
    {
      const auto& v = mesh.cells[c];
      Real l[3] = {uniform(random), uniform(random), 0};
      if (l[0] + l[1] > 1)
        l[0] = 1 - l[0], l[1] = 1 - l[1];
      l[2] = 1 - l[0] - l[1];
      // Off the triangle along its normal: p itself is the closest point,
      // unless the wall folds back within 0.3 mm.
      Real p[3], e1[3], e2[3];
      for (int k = 0; k < 3; ++k)
      {
        p[k] = l[0] * mesh.X[v[0]][k] + l[1] * mesh.X[v[1]][k] + l[2] * mesh.X[v[2]][k];
        e1[k] = mesh.X[v[1]][k] - mesh.X[v[0]][k];
        e2[k] = mesh.X[v[2]][k] - mesh.X[v[0]][k];
      }
      const Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0]};
      const Real s = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      field.push_back(f(p));
      for (int k = 0; k < 3; ++k)
        points.push_back(p[k] + 0.3 * n[k] / s);
    }
    std::vector<int> triangle;
    std::vector<Real> weight;
    const Real largest = projectOnEndocardium(wall, points, triangle, weight);
    size_t found = 0;
    const auto& endo = wall.endocardium();
    for (size_t q = 0; q < field.size(); ++q)
    {
      Real value = 0;
      for (int a = 0; a < 3; ++a)
        value += weight[3 * q + a] * f(mesh.X[endo[triangle[3 * q + a]]].data());
      found += std::abs(value - field[q]) < 1e-9;
    }
    std::printf("  %zu points 0.3 mm off the endocardium: largest distance %.3f mm, %zu "
                "back on their own point\n", field.size(), largest, found);
    check(largest < 0.3 + 1e-9, "projection distance");
    check(found >= 0.95 * field.size(), "the closest point is found");

    // H(x) = A x + b, A = -3 I + small: plain fixed point diverges.
    const int n = 30;
    Eigen::MatrixXd A = -3 * Eigen::MatrixXd::Identity(n, n) +
      0.1 * Eigen::MatrixXd::Random(n, n);
    const Eigen::VectorXd b = Eigen::VectorXd::Random(n);
    const Eigen::VectorXd exact = (Eigen::MatrixXd::Identity(n, n) - A).lu().solve(b);
    InterfaceQuasiNewton iqn(0.1, 0);
    iqn.begin();
    Eigen::VectorXd x = Eigen::VectorXd::Zero(n);
    int k = 0;
    for (; k < 3 * n; ++k)
    {
      const Eigen::VectorXd h = A * x + b;
      if ((h - x).norm() < 1e-10 * b.norm())
        break;
      x = iqn.next(x, h);
    }
    std::printf("  IQN-ILS: %d iterations, error %.1e\n", k, (x - exact).norm());
    check(k <= n + 2 && (x - exact).norm() < 1e-8, "IQN-ILS solves a linear problem in n + 1 iterations");
  }

  std::cout << "2. Taylor test of the wedge tangent" << std::endl;
  {
    std::mt19937 random(7);
    std::vector<Real> uStar(3 * mesh.X.size()), vStar(3 * mesh.X.size());
    std::uniform_real_distribution<Real> uniform(-1, 1);
    for (auto& x : uStar)
      x = 0.02 * uniform(random);
    for (auto& x : vStar)
      x = 0.5 * uniform(random);
    wall.setPredictors(uStar, vStar);
    Real worstStatic = 10, worstDynamic = 10;
    for (size_t c = 0; c < mesh.cells.size(); c += mesh.cells.size() / 7)
    {
      worstStatic = std::min(worstStatic,
        taylor(wall, c, Shell::Load{target, nullptr}, 0, 0, 0, random));
      worstDynamic = std::min(worstDynamic,
        taylor(wall, c, Shell::Load{target, nullptr}, 1 / (0.25 * 1e-6), 2 / (0.25 * 1e-3),
          parameters.viscosity, random));
    }
    check(worstStatic > 1.9, "static order " + std::to_string(worstStatic));
    check(worstDynamic > 1.9, "dynamic order " + std::to_string(worstDynamic));
    wall.setState(std::vector<Real>(3 * mesh.X.size(), 0), std::vector<Real>(mesh.X.size(), 0));
    wall.setPredictors(std::vector<Real>(3 * mesh.X.size(), 0),
      std::vector<Real>(3 * mesh.X.size(), 0));
  }

  const Real unloaded = wall.cavityVolume();
  std::cout << "3. Static inflation to 6.6 mmHg (atriumShell: 104.5 -> 157.7 mL)"
            << std::endl;
  if (!quick)
  {
    Shell inflated(mesh, parameters);
    const bool ok = inflated.inflate(target, 20);
    std::cout << inflated.log();
    const Real volume = inflated.cavityVolume();
    std::printf("  cavity %.1f -> %.1f mL, min J %.3f\n", unloaded, volume,
      inflated.minimumJacobian());
    check(ok, "every increment converged");
    check(std::abs(unloaded - 104.5) < 1.5, "unloaded volume");
    check(std::abs(volume - 157.7) < 0.03 * 157.7, "inflated volume within 3 %");
    inflated.writeVTK("shell_inflated.vtk");
  }

  std::cout << "4. Newmark under a step of 1 mmHg as nodal forces" << std::endl;
  {
    // The follower pressure as nodal forces on the endocardium of the mesh:
    // the load of the fluid, which the coupling updates at every iteration.
    std::vector<Real> R0(4 * mesh.X.size()), R1(4 * mesh.X.size());
    wall.residual(Shell::Load{0, nullptr}, 0, 0, 0, R0);
    wall.residual(Shell::Load{mmHg, nullptr}, 0, 0, 0, R1);
    std::vector<Real> forces(3 * mesh.X.size());
    for (size_t i = 0; i < mesh.X.size(); ++i)
    {
      for (int k = 0; k < 3; ++k)
        forces[3 * i + k] = R0[4 * i + k] - R1[4 * i + k];
    }
    const Real dt = 1e-3;
    Real largest = 0, previous = unloaded;
    bool converged = true, growing = true;
    for (int n = 0; n < 5; ++n)
    {
      wall.beginStep(dt);
      const ShellSolve s = wall.trialStep(forces);
      converged = converged && s.converged;
      wall.acceptStep();
      for (Real x : wall.displacement())
        largest = std::max(largest, std::abs(x));
      const Real volume = wall.cavityVolume();
      growing = growing && volume > previous;
      previous = volume;
      std::printf("  step %d: %d iterations, %d factorisations, |R| %.1e, max |u| %.3f mm, "
                  "cavity %.2f mL\n", n + 1, s.iterations, s.factorizations, s.residual,
        largest, volume);
    }
    check(converged, "every step converged");
    check(growing, "the cavity grows under the step");
  }
  std::cout << "5. Taylor test of the Newton matrix of a Newmark step" << std::endl;
  {
    std::vector<Real> R0(4 * mesh.X.size()), R1(4 * mesh.X.size());
    wall.residual(Shell::Load{0, nullptr}, 0, 0, 0, R0);
    wall.residual(Shell::Load{mmHg, nullptr}, 0, 0, 0, R1);
    ShellParameters once = parameters;
    once.maxIterations = 1;
    Shell newton(mesh, once), exact(mesh, parameters);
    exact.setTolerances(1e-12, 1e-12);
    std::vector<Real> errors;
    for (const Real e : {8.0, 4.0, 2.0, 1.0})
    {
      std::vector<Real> forces(3 * mesh.X.size());
      for (size_t i = 0; i < mesh.X.size(); ++i)
      {
        for (int k = 0; k < 3; ++k)
          forces[3 * i + k] = e * (R0[4 * i + k] - R1[4 * i + k]);
      }
      for (Shell* s : {&newton, &exact})
      {
        s->restartStep();
        s->beginStep(1e-3);
        s->trialStep(forces);
      }
      Real d = 0;
      for (size_t i = 0; i < newton.displacement().size(); ++i)
        d = std::max(d, std::abs(newton.displacement()[i] - exact.displacement()[i]));
      errors.push_back(d);
      std::printf("  load %.0f mmHg: one Newton step misses by %.3e mm\n", e, d);
    }
    Real order = 10;
    for (size_t k = 1; k < errors.size(); ++k)
      order = std::min(order, std::log2(errors[k - 1] / errors[k]));
    check(order > 1.8, "one Newton step converges as e^2, order " + std::to_string(order));
  }
  std::cout << (failures ? "FAILED" : "passed") << std::endl;
  return failures ? 1 : 0;
}

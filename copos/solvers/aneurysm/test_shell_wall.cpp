/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_shell_wall.cpp
 * @brief Checks of the wall of wedges: exact inflations, the tangent of the whole
 *        system, the supports and the energy of the time schemes.
 *
 * The exact solutions are those of an incompressible thick sphere and of an
 * incompressible thick tube that keeps its length, so the wall is made almost
 * incompressible for them. Each check that could pass for a wrong reason has a control
 * that has to fail.
 */
#include <random>

#include "../atrium/gpu/Check.h"
#include "TestShapes.h"

using namespace Copos::Aneurysm;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  constexpr Real Pressure = 13332.0; ///< A hundred millimetres of mercury (Pa).
  constexpr Real AlmostIncompressible = 1000.0; ///< Factor of the bulk modulus.

  /// @brief Mean distance of the vertices of the lumen to an axis or to the origin.
  Real getRadius(const ShellWall& wall, bool isSphere)
  {
    Real mean = 0;
    for (int v = 0; v < wall.getVertexCount(); ++v)
    {
      const Vector3 x = wall.getPosition(v);
      mean += isSphere ? x.norm() : std::hypot(x(0), x(1));
    }
    return mean / wall.getVertexCount();
  }

  /**
   * @brief Error of the inflation of half a sphere, relative to the displacement.
   * @param[in] sac Wall.
   * @param[in] level Subdivisions of the sphere.
   * @param[in] exactThickness Thickness of the exact solution over that of the wall;
   *            the control compares with the sphere of another thickness.
   * @return Inflated radius less the exact one, over the exact displacement.
   */
  Real getSphereError(const WallMaterial& sac, int level, Real exactThickness)
  {
    ShellParameters parameters;
    parameters.sac = sac;
    parameters.sac.bulk *= AlmostIncompressible;
    const Real radius = 3.5e-3;
    ShellWall wall(Test::makeHemisphere(radius, level, Region::Sac), parameters);
    if (!wall.solveStatic(Pressure, 4).isConverged)
      return std::numeric_limits<Real>::quiet_NaN();
    const Real exact = Test::getInflatedRadius(parameters.sac, radius,
      radius + exactThickness * parameters.sacThickness, Pressure, true);
    return (getRadius(wall, true) - exact) / (exact - radius);
  }

  /// @brief A random state of appreciable size for a wall.
  Eigen::VectorXd makeState(const ShellWall& wall, Real displacement, Real pressure)
  {
    std::mt19937 engine(11);
    std::uniform_real_distribution<Real> random(-1.0, 1.0);
    Eigen::VectorXd state = wall.getState();
    for (int n = 0; n < 2 * wall.getVertexCount(); ++n)
    {
      for (int c = 0; c < 3; ++c)
        state(4 * n + c) = displacement * random(engine);
      state(4 * n + 3) = pressure * random(engine);
    }
    return state;
  }

  /**
   * @brief Error of the tangent of the whole wall along a direction, against the
   *        central difference of its residual.
   * @param[in] isDynamic Whether it is the system of a coupling iteration.
   * @param[in] otherPressure Pressure of the lumen of the tangent; the control uses
   *            another than that of the residual.
   */
  Real getSystemError(ShellWall& wall, bool isDynamic, Real otherPressure)
  {
    const int size = static_cast<int>(wall.getState().size());
    const Real shear = wall.getParameters().artery.getShearModulus();
    const Eigen::VectorXd state = makeState(wall, 3e-5, 0.05 * shear);
    Eigen::VectorXd direction = makeState(wall, 1.0, 1.0);
    // A direction of the size of the state in each kind of unknown.
    for (int k = 0; k < size; ++k)
      direction(k) *= (k < 8 * wall.getVertexCount() && k % 4 == 3) ? 0.05 * shear : 3e-5;
    Eigen::VectorXd datum = Eigen::VectorXd::Constant(3 * wall.getVertexCount(), 700.0);
    const Real alpha = 2.0e3;
    const auto getResidual = [&](const Eigen::VectorXd& x, Real pressure,
                               Eigen::SparseMatrix<Real>* tangent) {
      Eigen::VectorXd residual;
      if (isDynamic)
        wall.getStepSystem(x, alpha, datum, residual, tangent);
      else
        wall.getStaticSystem(x, pressure, residual, tangent);
      return residual;
    };
    Eigen::SparseMatrix<Real> tangent;
    getResidual(state, otherPressure, &tangent);
    const Eigen::VectorXd change = tangent * direction;
    Real best = std::numeric_limits<Real>::infinity();
    for (const Real step : {1e-3, 1e-4, 1e-5})
    {
      const Eigen::VectorXd slope =
        (getResidual(state + step * direction, Pressure, nullptr) -
          getResidual(state - step * direction, Pressure, nullptr)) /
        (2 * step);
      // Rows of force and rows of volume have different units: each is compared with
      // its own size.
      Real error = 0;
      for (const int unknown : {0, 3})
      {
        Real difference = 0;
        Real scale = 0;
        for (int n = 0; n < 2 * wall.getVertexCount(); ++n)
        {
          const int rows = unknown == 0 ? 3 : 1;
          difference +=
            (slope.segment(4 * n + unknown, rows) - change.segment(4 * n + unknown, rows))
              .squaredNorm();
          scale += slope.segment(4 * n + unknown, rows).squaredNorm();
        }
        error = larger(error, std::sqrt(difference / scale));
      }
      best = std::min(best, error);
    }
    return best;
  }

  /// @brief Energy of a wall that vibrates alone, at each step, over the first one.
  std::vector<Real> getFreeEnergies(const WallScheme& scheme, Real* robinDefect = nullptr)
  {
    ShellParameters parameters;
    parameters.scheme = scheme;
    ShellWall wall(Test::makeHemisphere(3.5e-3, 2, Region::Sac), parameters);
    const int count = wall.getVertexCount();
    Eigen::VectorXd velocity(6 * count);
    for (int n = 0; n < 2 * count; ++n)
      velocity.segment<3>(3 * n) = 0.05 * wall.getReference()[n].normalized();
    wall.setVelocity(velocity);
    const Real dt = 2.0e-5;
    const Real alpha = robinDefect ? 500.0 : 0.0;
    // With the Robin condition the blood is a wall that does not move: u = 0 and no
    // traction, so the condition only takes energy out.
    const Eigen::VectorXd datum = Eigen::VectorXd::Zero(3 * count);
    std::vector<Real> energies{wall.getKineticEnergy() + wall.getElasticEnergy()};
    Real worst = -std::numeric_limits<Real>::infinity();
    static constexpr int Steps = 60;
    for (int step = 0; step < Steps; ++step)
    {
      wall.beginStep(dt);
      const auto report = wall.solveStep(alpha, datum);
      if (!report.isConverged)
        return {};
      const Real power = wall.getInterfacePower(alpha, datum);
      wall.endStep();
      energies.push_back(wall.getKineticEnergy() + wall.getElasticEnergy());
      // What the energy grew beyond what came through the interface.
      worst =
        larger(worst, (energies[step + 1] - energies[step] - dt * power) / energies[0]);
    }
    if (robinDefect)
      *robinDefect = worst;
    const Real first = energies[0];
    for (auto& energy : energies)
      energy /= first;
    return energies;
  }
}

int main()
{
  std::printf("Wall of wedges\n");

  // S1: half a sphere of each sac against the exact inflation.
  for (const char* name : {"S", "H"})
  {
    const Real coarse = getSphereError(makeSac(name), 3, 1.0);
    const Real fine = getSphereError(makeSac(name), 4, 1.0);
    std::printf(
      " sphere of sac %s: error %.3f %% and %.3f %%\n", name, 100 * coarse, 100 * fine);
    check(
      std::abs(fine) < 0.006, "S1 inflated radius of the sphere, relative error", fine);
    check(std::abs(coarse) < 0.015, "S1 the same with half the vertices", coarse);
  }
  // Control: the exact sphere of a wall a tenth thicker is told apart.
  const Real other = getSphereError(makeStiffSac(), 4, 1.1);
  check(std::abs(other) > 0.03, "S1 control: a wall a tenth thicker is seen", other);

  // S2: a tube that keeps its length, the artery, with two rims.
  {
    ShellParameters parameters;
    parameters.artery.bulk *= AlmostIncompressible;
    const Real radius = 2.0e-3;
    ShellWall wall(Test::makeTube(radius, 8.0e-3, 32, 21), parameters);
    const auto report = wall.solveStatic(Pressure, 2);
    const Real exact = Test::getInflatedRadius(
      parameters.artery, radius, radius + parameters.arteryThickness, Pressure, false);
    const Real error = (getRadius(wall, false) - exact) / (exact - radius);
    check(report.isConverged && std::abs(error) < 0.015,
      "S2 inflated radius of the tube, relative error", error);

    // S3: the supports. The rims stay in their planes and the tube does not drift.
    Real axial = 0;
    Vector3 drift = Vector3::Zero();
    Real spread = 0;
    for (int v = 0; v < wall.getVertexCount(); ++v)
    {
      const Vector3 x = wall.getPosition(v);
      drift += wall.getDisplacement(v) / wall.getVertexCount();
      spread = larger(spread, std::abs(std::hypot(x(0), x(1)) - getRadius(wall, false)));
      if (wall.getSurface().opening[v] >= 0)
        axial = larger(axial, std::abs(wall.getDisplacement(v)(2)));
    }
    check(
      axial < 1e-4 * (exact - radius), "S3 axial displacement of the rims (m)", axial);
    check(
      drift.norm() < 1e-6 * (exact - radius), "S3 drift of the tube (m)", drift.norm());
    check(spread < 1e-3 * (exact - radius), "S3 the tube stays round (m)", spread);
  }

  // S4: tangent of the whole wall against its residual, with two regions, the pressure
  // that follows the lumen, the supports, and then the inertia and the Robin term.
  {
    ShellParameters parameters;
    parameters.externalPressure = 800.0;
    parameters.externalStiffness = 3.0e6;
    ShellWall wall(Test::makeTube(2.0e-3, 6.0e-3, 12, 6, 0.5), parameters);
    wall.beginStep(1.0e-3);
    const Real statics = getSystemError(wall, false, Pressure);
    check(statics < 1e-7, "S4 tangent of the equilibrium under pressure", statics);
    const Real control = getSystemError(wall, false, 0.5 * Pressure);
    // The pressure is a small part of the tangent, so the control is relative.
    static constexpr Real Seen = 1e3;
    check(control > Seen * statics, "S4 control: the tangent of another pressure is seen",
      control);
    const Real dynamics = getSystemError(wall, true, 0.0);
    check(dynamics < 1e-7, "S4 tangent of a coupling iteration", dynamics);
  }

  // S5: energy of a sphere that breathes alone. The trapezoidal rule keeps it, the
  // default scheme and backward Euler lose it, and none gains it.
  {
    const auto trapezoid = getFreeEnergies({.beta = 0.25, .gamma = 0.5});
    const auto damped = getFreeEnergies({});
    const auto euler = getFreeEnergies({.beta = 0.0});
    check(
      !trapezoid.empty() && !damped.empty() && !euler.empty(), "S5 the steps converge");
    Real drift = 0;
    Real gain = 0;
    for (std::size_t n = 1; n < trapezoid.size(); ++n)
    {
      drift = larger(drift, std::abs(trapezoid[n] - 1));
      gain = larger(gain, larger(damped[n] - damped[n - 1], euler[n] - euler[n - 1]));
    }
    check(drift < 5e-3, "S5 trapezoidal rule: largest change of the energy", drift);
    check(gain < 1e-9, "S5 damped schemes: largest gain of a step", gain);
    check(euler.back() < damped.back() && damped.back() < 0.999,
      "S5 energy left: Euler below the default scheme", euler.back(), damped.back());

    // S6: the Robin condition against blood at rest only takes energy out, by what
    // getInterfacePower says: the energy never grows more than that work.
    Real defect = 0;
    const auto robin = getFreeEnergies({.beta = 0.0}, &defect);
    check(!robin.empty() && defect < 1e-9,
      "S6 Euler with Robin: gain beyond the interface", defect);
    check(robin.back() < euler.back(), "S6 the Robin condition damps the wall",
      robin.back(), euler.back());
  }
  return Copos::Check::finish();
}

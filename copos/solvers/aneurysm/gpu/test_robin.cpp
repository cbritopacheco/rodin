/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_robin.cpp
 * @brief The Robin condition of the wall in the system of the blood: the terms that
 *        the device assembles against the same integrals evaluated on the host.
 *
 * The device adds, face by face of its own list of the boundary and with the closed
 * form of the mass of a face, @f$ \alpha \int u \cdot v @f$ to the matrix and
 * @f$ \int (\alpha w - \lambda) \cdot v @f$ to the right-hand side. The host evaluates
 * the same two integrals over the triangles of the wall of the coupling
 * (Lumen::surface, the list that the wall itself integrates on), with the rule of the
 * three midpoints of the edges, which is exact for them. The mesh is the one that a few
 * steps of a beat left, away from the observed one, and @f$ u @f$, @f$ w @f$ and
 * @f$ \lambda @f$ are random at the vertices, so no term is hidden by a symmetry.
 *
 * Controls: the traction with the wrong sign, on the host and on the device, and the
 * observed mesh in place of the present one.
 */
#include <random>

#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;

namespace
{
  /// @brief The two integrals of the wall, by vertex of the blood.
  struct WallIntegrals
  {
    std::vector<Real> action; ///< @f$ \alpha \int u \cdot \varphi @f$.
    std::vector<Real> load; ///< @f$ \int (\alpha w - \lambda) \cdot \varphi @f$.
  };

  /**
   * @brief Integrals of the wall on the host, with the rule of the midpoints.
   * @param[in] lumen Wall of the coupling.
   * @param[in] x Coordinates of the vertices of the blood, by components (m).
   * @param[in] u Velocity of the blood. @param[in] w Velocity of the wall.
   * @param[in] traction Traction. @param[in] alpha Robin coefficient.
   * @param[in] sign Sign of the traction: one, or minus one for the control.
   * @return Both integrals, three per vertex of the blood.
   */
  WallIntegrals integrate(const Lumen& lumen, const std::vector<Real>& x,
    const std::vector<Real>& u, const std::vector<Real>& w,
    const std::vector<Real>& traction, Real alpha, Real sign)
  {
    const std::size_t N = x.size() / 3;
    WallIntegrals result{std::vector<Real>(3 * N, 0.0), std::vector<Real>(3 * N, 0.0)};
    for (const auto& triangle : lumen.surface.triangles)
    {
      std::size_t d[3];
      Vector3 X[3];
      for (int a = 0; a < 3; ++a)
      {
        d[a] =
          static_cast<std::size_t>(lumen.vertex[static_cast<std::size_t>(triangle[a])]);
        X[a] = Vector3(x[d[a]], x[d[a] + N], x[d[a] + 2 * N]);
      }
      const Real area = 0.5 * (X[1] - X[0]).cross(X[2] - X[0]).norm();
      for (int q = 0; q < 3; ++q)
      {
        // Midpoint of the edge opposite to the vertex q: its two ends weigh one half.
        Real shape[3];
        for (int a = 0; a < 3; ++a)
          shape[a] = a == q ? 0.0 : 0.5;
        for (std::size_t k = 0; k < 3; ++k)
        {
          Real uq = 0, wq = 0, tq = 0;
          for (int a = 0; a < 3; ++a)
          {
            uq += shape[a] * u[d[a] + k * N];
            wq += shape[a] * w[d[a] + k * N];
            tq += shape[a] * traction[d[a] + k * N];
          }
          for (int a = 0; a < 3; ++a)
          {
            result.action[d[a] + k * N] += area / 3 * shape[a] * alpha * uq;
            result.load[d[a] + k * N] += area / 3 * shape[a] * (alpha * wq - sign * tq);
          }
        }
      }
    }
    return result;
  }

  /// @brief Values of a vector of PETSc on the host. @return Copy.
  std::vector<Real> getValues(::Vec vector)
  {
    PetscInt size = 0;
    VecGetSize(vector, &size);
    const PetscScalar* data = nullptr;
    VecGetArrayRead(vector, &data);
    std::vector<Real> values(data, data + size);
    VecRestoreArrayRead(vector, &data);
    return values;
  }

  /**
   * @brief Largest difference of two fields over the largest value of the second.
   * @param[in] a Values of the device, which may be longer. @param[in] b Of the host.
   * @return Relative difference.
   */
  Real getDifference(const std::vector<Real>& a, const std::vector<Real>& b)
  {
    Real difference = 0, scale = 0;
    for (std::size_t e = 0; e < b.size(); ++e)
    {
      difference = Copos::Check::larger(difference, std::abs(a[e] - b[e]));
      scale = Copos::Check::larger(scale, std::abs(b[e]));
    }
    return difference / scale;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv, "Robin term of the wall, device against host",
    [](const std::string& mesh, const std::string& results) {
      Case data = Test::makeCase(mesh, results);
      static constexpr std::size_t Steps = 5;
      data.steps = Steps;
      data.ramp = 0.005;
      RunControls controls;
      controls.isQuiet = true;
      Simulation simulation(data, BloodOptions(), controls);
      for (std::size_t step = 0; step < Steps; ++step)
        simulation.advance();
      const BloodState& state = simulation.getState();
      const Lumen& lumen = simulation.getLumen();
      const std::size_t N = static_cast<std::size_t>(state.nodes);
      const Real moved = Test::getLargest(state.displacement);
      check(moved > 1e-8, "the mesh is away from the observed one (m)", moved, 1e-8);

      // Random data at the vertices of the wall, of the sizes of a run.
      std::mt19937 random(11);
      std::uniform_real_distribution<Real> uniform(-1, 1);
      std::vector<Real> u(3 * N), w(3 * N, 0.0), traction(3 * N, 0.0), p(N);
      for (Real& value : u)
        value = uniform(random);
      for (Real& value : p)
        value = 1.0e4 * uniform(random);
      for (const int v : lumen.vertex)
      {
        for (std::size_t k = 0; k < 3; ++k)
        {
          w[static_cast<std::size_t>(v) + k * N] = uniform(random);
          traction[static_cast<std::size_t>(v) + k * N] = 1.0e4 * (1 + uniform(random));
        }
      }
      sendToDevice(w, state.wallVelocity);
      sendToDevice(traction, state.traction);
      StepData step = simulation.getStepData();
      FlowSystem& system = simulation.getSystem();

      // Device: the wall terms alone, and the matrix applied to (u, p).
      const auto assemble = [&](Real sign) {
        step.tractionSign = sign;
        system.assemble(state, step, WallTerm);
        ::Vec x = nullptr, y = nullptr;
        VecDuplicate(system.getVector(), &x);
        VecDuplicate(system.getVector(), &y);
        PetscScalar* values = nullptr;
        VecGetArrayWrite(x, &values);
        std::copy(u.begin(), u.end(), values);
        std::copy(p.begin(), p.end(), values + 3 * N);
        VecRestoreArrayWrite(x, &values);
        MatMult(system.getOperator(), x, y);
        WallIntegrals device{getValues(y), getValues(system.getVector())};
        VecDestroy(&x);
        VecDestroy(&y);
        return device;
      };
      const WallIntegrals device = assemble(1.0);
      const std::vector<Real> x = fetchToHost(state.coordinates);
      const WallIntegrals host = integrate(lumen, x, u, w, traction, step.robin, 1.0);

      static constexpr Real Rounding = 1e-12;
      const Real action = getDifference(device.action, host.action);
      const Real load = getDifference(device.load, host.load);
      check(action < Rounding, "matrix action alpha int u.v, per vertex (relative)",
        action, Rounding);
      check(load < Rounding, "residual int (alpha w - lambda).v, per vertex (relative)",
        load, Rounding);
      Real pressureRows = 0, offWall = 0;
      for (std::size_t i = 0; i < N; ++i)
      {
        pressureRows = Copos::Check::larger(pressureRows,
          std::abs(device.action[3 * N + i]) + std::abs(device.load[3 * N + i]));
        if (!simulation.getMesh().onWall[i])
        {
          for (std::size_t k = 0; k < 3; ++k)
          {
            offWall = Copos::Check::larger(offWall,
              std::abs(device.action[i + k * N]) + std::abs(device.load[i + k * N]));
          }
        }
      }
      check(
        pressureRows == 0, "the rows of the pressure have no wall term", pressureRows, 0);
      check(offWall == 0, "nor the vertices off the wall", offWall, 0);

      // Controls.
      const WallIntegrals wrongHost =
        integrate(lumen, x, u, w, traction, step.robin, -1.0);
      const Real seenOnHost = getDifference(device.load, wrongHost.load);
      check(seenOnHost > 0.1, "control, host with -lambda: the residual differs",
        seenOnHost, 0.1);
      const WallIntegrals wrongDevice = assemble(-1.0);
      const Real seenOnDevice = getDifference(wrongDevice.load, host.load);
      check(seenOnDevice > 0.1, "control, device with -lambda: the residual differs",
        seenOnDevice, 0.1);
      const Real sameAction = getDifference(wrongDevice.action, host.action);
      check(
        sameAction < Rounding, "and the matrix action does not", sameAction, Rounding);
      const WallIntegrals observed =
        integrate(lumen, fetchToHost(state.reference), u, w, traction, step.robin, 1.0);
      const Real seenMesh = getDifference(device.action, observed.action);
      check(seenMesh > 1e3 * Rounding,
        "control, observed mesh: the matrix action differs", seenMesh, 1e3 * Rounding);
    });
}

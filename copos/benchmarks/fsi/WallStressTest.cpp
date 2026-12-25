/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallStressTest.cpp
 * @brief Checks the stress of the blood on a wall against a linear flow.
 *
 * A velocity @f$ u = A x @f$ has a constant gradient, so the projection of the
 * gradient and the averages at the nodes are exact. On the wall @f$ y = 0 @f$, with the
 * outward normal @f$ n = -e_y @f$,
 * @f[
 *   \sigma_v = 2 \mu(\dot\gamma) D n, \qquad \tau = \sigma_v - (\sigma_v \cdot n) n,
 *   \qquad T = p n - \sigma_v, \qquad D = \tfrac12 (A + A^T) .
 * @f]
 * Then the box grows by a factor and the values at the nodes stay, so the gradient
 * falls by that factor. The test fails if the matrix of the projection stays from the
 * first mesh. The control takes the gradient in place of its symmetric part.
 */
#include <cmath>

#include <gtest/gtest.h>

#include <Rodin/PETSc.h>

#include "../Box.h"
#include "../Maximum.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Copos::Benchmarks::getFace;

namespace
{
  using Vector = Math::SpatialVector<Real>;

  /// @brief Stress of a linear flow on the wall.
  struct Stress
  {
    Eigen::Vector3d traction, shear;
  };

  /**
   * @brief Evaluates the formulas of the file.
   * @param[in] gradient Matrix, symmetric in the correct formula.
   * @param[in] pressure Pressure.
   * @param[in] n Outward normal.
   * @return Traction and shear stress.
   */
  Stress evaluate(
    const Eigen::Matrix3d& gradient, Real pressure, const Eigen::Vector3d& n)
  {
    const Rodin::Examples::Heart::BloodRheology blood;
    const Real rate =
      std::hypot(blood.gammaRegularization, std::sqrt(2.0) * gradient.norm());
    const Eigen::Vector3d viscous = 2.0 * blood(rate) * gradient * n;
    return {pressure * n - viscous, viscous - viscous.dot(n) * n};
  }

  TEST(Copos_WallStress, IsExactForALinearFlowOnEachMesh)
  {
    constexpr Real Side = 1.0e-3;
    constexpr Real Growth = 1.5;
    constexpr Real Pressure = 1.0e-1; // Pa, as large as the viscous stress
    const Eigen::Matrix3d A{{2.0, 40.0, -5.0}, {7.0, -3.0, 11.0}, {4.0, 20.0, 1.0}};
    const Eigen::Vector3d normal = -Eigen::Vector3d::UnitY();
    const Attribute wall = getFace(1, false);

    auto mesh = Copos::Benchmarks::makeBox<3>({3, 2, 4}, Side);
    H1 velocities(std::integral_constant<size_t, 1>{}, mesh, 3);
    H1 pressures(std::integral_constant<size_t, 1>{}, mesh);
    PETSc::Variational::GridFunction u(velocities);
    PETSc::Variational::GridFunction p(pressures);
    u = VectorFunction(3,
      [&](const Point& x) -> Vector { return A * Eigen::Vector3d(x.x(), x.y(), x.z()); });
    p = Pressure;
    Copos::Coronary::WallStress stress(u, p, {}, wall, "wall_stress_");

    const auto vertices = Copos::Coronary::getVertices(mesh);
    for (const Real growth : {Real(1), Growth})
    {
      auto moved = vertices;
      for (auto& x : moved)
        x *= growth;
      Copos::Coronary::setVertices(mesh, moved);
      stress.update();

      const Eigen::Matrix3d G = A / growth;
      const Stress exact = evaluate(0.5 * (G + G.transpose()), Pressure, normal);
      const Stress control = evaluate(G, Pressure, normal);
      Real error = 0, controlError = 0;
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const Index i = vertex->getIndex();
        const bool onWall = std::abs(moved[i](1)) < 1e-12;
        for (Index c = 0; c < 3; ++c)
        {
          const Index k = velocities.getGlobalIndex({0, i}, c);
          const Real shear = std::as_const(stress.getShear())[k];
          const Real traction = std::as_const(stress.getTraction())[k];
          if (!onWall)
          {
            EXPECT_EQ(shear, 0);
            EXPECT_EQ(traction, 0);
            continue;
          }
          error = Copos::Benchmarks::Maximum{}(error, std::abs(shear - exact.shear(c)));
          error =
            Copos::Benchmarks::Maximum{}(error, std::abs(traction - exact.traction(c)));
          controlError = std::max(controlError, std::abs(shear - control.shear(c)));
        }
      }
      EXPECT_LT(error, 1e-8 * exact.shear.norm());
      EXPECT_GT(controlError, 1e-1 * exact.shear.norm());
    }
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] { return RUN_ALL_TESTS(); });
}

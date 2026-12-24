/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file WallRecoveryTest.cpp
 * @brief The recovery of the wall shear stress reproduces the fields of its own
 *        space.
 *
 * The solvers recover the wall shear stress in two projections, both onto the
 * velocity space, of degree @f$K@f$. First every row of the velocity gradient,
 * @f[
 *   \int_\Omega g\cdot v\,dx=\int_\Omega\nabla u_i\cdot v\,dx ,
 * @f]
 * and then the stress @f$\tau@f$, with @f$t@f$ built from those rows and the
 * viscosity @f$\mu@f$,
 * @f[
 *   \int_{\Gamma}\tau\cdot v\,ds+\varepsilon\int_\Omega\tau\cdot v\,dx
 *   =\int_{\Gamma}\mu\,t\cdot v\,ds .
 * @f]
 * For a velocity of the space the first one is exact. With @f$\mu=1@f$ and
 * @f$t@f$ in the space, so is the second.
 *
 * They are so only if the loads are integrated with orders @f$2K-1@f$ and
 * @f$2K@f$. A vector of components of a Jacobian and a power law declare no
 * polynomial degree, and Rodin then takes the degree @f$K@f$ of the test
 * function. This is the negative control: the stress for both degrees, and the
 * gradient for @f$K=2@f$, are wrong by several percent at least on fields that they
 * should reproduce to rounding.
 */

#include <cmath>
#include <utility>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief Vertices per side of the box.
  constexpr size_t Vertices = 5;

  /// @brief Weight of the volume term, as in the solvers.
  constexpr Real Regularization = 1.0e-3;

  /// @brief A box with the incidences that the spaces and the traces need.
  LocalMesh getBox()
  {
    LocalMesh mesh;
    mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {Vertices, Vertices, Vertices});
    mesh.scale(1.0 / (Vertices - 1));
    for (const auto& [from, to] : {std::pair<size_t, size_t>{3, 0}, {3, 2}, {3, 1},
           {2, 3}, {2, 1}, {2, 0}, {1, 0}, {0, 3}, {3, 3}})
    {
      mesh.getConnectivity().compute(from, to);
    }
    return mesh;
  }

  /**
   * @brief Recovers the first row of the gradient of a velocity of degree two.
   * @param order Order of the load, or none to let Rodin infer it.
   * @return Largest error of a coefficient. The row is of order one.
   */
  Real getGradientError(const Optional<size_t>& order)
  {
    const LocalMesh mesh = getBox();
    H1 fes(std::integral_constant<size_t, 2>{}, mesh, 3);
    GridFunction velocity(fes);
    velocity = VectorFunction(F::x * F::x + F::y * F::z, F::x * F::z, F::y - F::z * F::z);
    GridFunction exact(fes);
    exact = VectorFunction(2.0 * F::x, F::z, F::y);

    const auto jac = Jacobian(velocity);
    TrialFunction row(fes);
    TestFunction v(fes);
    auto load = Integral(
      VectorFunction(Component(jac, 0, 0), Component(jac, 0, 1), Component(jac, 0, 2)),
      v);
    if (order)
      load.setOrder(*order);

    Problem recovery(row, v);
    recovery = Integral(row, v) - load;
    recovery.assemble();
    Solver::CG solver(recovery);
    solver.setTolerance(1.0e-14);
    solver.solve();
    return Copos::Benchmarks::getLargest(row.getSolution().getData() - exact.getData());
  }

  /**
   * @brief Recovers a field of degree K on the walls of a box.
   * @tparam K Degree of the space.
   * @param order Order of the load, or none to let Rodin infer it.
   * @return Largest error of a coefficient. The field is of order one.
   */
  template <size_t K>
  Real getStressError(const Optional<size_t>& order)
  {
    const LocalMesh mesh = getBox();
    H1 fes(std::integral_constant<size_t, K>{}, mesh, 3);
    GridFunction exact(fes);
    if constexpr (K == 1)
    {
      exact =
        VectorFunction(1.0 + 2.0 * F::x - F::y, 3.0 * F::z + F::x, F::y - 2.0 * F::z);
    }
    else
    {
      exact =
        VectorFunction(F::x * F::x - F::y, 3.0 * F::z * F::y + F::x, 1.0 - F::y * F::z);
    }

    // One everywhere, written as the power law of the solvers: no degree.
    const auto viscosity =
      Pow(1.0 + 0.0 * Sqrt(Dot(Jacobian(exact), Jacobian(exact))), -0.5);

    TrialFunction stress(fes);
    TestFunction v(fes);
    auto traction = BoundaryIntegral(Dot(viscosity * exact, v));
    if (order)
      traction.setOrder(*order);

    Problem recovery(stress, v);
    recovery = BoundaryIntegral(Dot(stress, v)) +
      Regularization * Integral(Dot(stress, v)) - traction -
      Regularization * Integral(Dot(exact, v));
    recovery.assemble();
    Solver::CG solver(recovery);
    solver.setTolerance(1.0e-14);
    solver.solve();
    return Copos::Benchmarks::getLargest(
      stress.getSolution().getData() - exact.getData());
  }

  TEST(WallRecovery, ReproducesTheGradientOfItsSpace)
  {
    EXPECT_LT(getGradientError(3), 1.0e-9);
  }

  TEST(WallRecovery, ReproducesTheStressOfItsSpace)
  {
    EXPECT_LT(getStressError<1>(2), 1.0e-9);
    EXPECT_LT(getStressError<2>(4), 1.0e-9);
  }

  TEST(WallRecovery, InferredOrderIsTooLow)
  {
    EXPECT_GT(getGradientError(std::nullopt), 0.1);
    EXPECT_GT(getStressError<1>(std::nullopt), 0.05);
    EXPECT_GT(getStressError<2>(std::nullopt), 0.1);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

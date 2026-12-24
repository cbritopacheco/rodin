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
 * The solvers recover the wall shear stress @f$\tau@f$ from
 * @f[
 *   \int_{\Gamma}\tau\cdot v\,ds+\varepsilon\int_\Omega\tau\cdot v\,dx
 *   =\int_{\Gamma}\mu\,t\cdot v\,ds ,
 * @f]
 * where @f$t@f$ is built from the recovered velocity gradient, of the degree
 * @f$K@f$ of the space, and the viscosity @f$\mu@f$ is a power law without
 * polynomial degree. With @f$\mu=1@f$ and @f$t@f$ in the space, the answer is
 * @f$t@f$ itself.
 *
 * It is so only if the load is integrated with order @f$2K@f$. Rodin cannot infer
 * the degree of a load whose coefficient has none and takes the degree
 * @f$K@f$ of the test function. This is the negative control: for @f$K=2@f$ the
 * recovery is then wrong by more than ten percent on a field that it should
 * reproduce to rounding.
 */

#include <cmath>
#include <utility>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief Vertices per side of the box.
  constexpr size_t Vertices = 5;

  /// @brief Weight of the volume term, as in the solvers.
  constexpr Real Regularization = 1.0e-3;

  /**
   * @brief Recovers a field of degree K on the walls of a box.
   * @tparam K Degree of the space.
   * @param order Order of the load, or none to let Rodin infer it.
   * @return Largest error of a coefficient. The field is of order one.
   */
  template <size_t K>
  Real getRecoveryError(const Optional<size_t>& order)
  {
    LocalMesh mesh;
    mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {Vertices, Vertices, Vertices});
    mesh.scale(1.0 / (Vertices - 1));
    for (const auto& [from, to] : {std::pair<size_t, size_t>{3, 0}, {3, 2}, {3, 1},
           {2, 3}, {2, 1}, {2, 0}, {1, 0}, {0, 3}, {3, 3}})
    {
      mesh.getConnectivity().compute(from, to);
    }

    H1 fes(std::integral_constant<size_t, K>{}, mesh, 3);
    GridFunction exact(fes);
    if constexpr (K == 1)
    {
      exact = VectorFunction(1.0 + 2.0 * F::x - F::y, 3.0 * F::z + F::x, F::y - 2.0 * F::z);
    }
    else
    {
      exact = VectorFunction(F::x * F::x - F::y, 3.0 * F::z * F::y + F::x, 1.0 - F::y * F::z);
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
    return (stress.getSolution().getData() - exact.getData()).cwiseAbs().maxCoeff();
  }

  TEST(WallRecovery, ReproducesTheFieldsOfItsSpace)
  {
    EXPECT_LT(getRecoveryError<1>(2), 1.0e-9);
    EXPECT_LT(getRecoveryError<2>(4), 1.0e-9);
  }

  TEST(WallRecovery, InferredOrderIsTooLowForDegreeTwo)
  {
    EXPECT_GT(getRecoveryError<2>(std::nullopt), 0.1);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

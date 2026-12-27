/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file OrthogonalProjectionTest.cpp
 * @brief The projection shared by the split stabilizations.
 *
 * **Lagged energy.** A step stores @f$\frac{\Delta t}{2}\|f\|^2@f$ with
 * @f$f=\sqrt\alpha\,b@f$ and the next one receives @f$\Pi f@f$, which is safe
 * because @f$\|f\|^2=\|\Pi f\|^2+\|f-\Pi f\|^2@f$. In an axisymmetric form the
 * norm carries the radius @f$r@f$, and the identity holds if the projection
 * carries it too. The control is the projection without the radius, for which
 * the identity fails.
 *
 * **Order of the load.** A callable declares none, and the load takes the degree
 * of the test function, one point. The control shows that a function of the space
 * then changes; with the order of the mass it stays.
 *
 * **Small fields.** Each solve starts from the last projection. The control
 * restores the divergence test of PETSc, which takes a load a million times
 * smaller for a divergence and stops at iteration 0. The projection then stops the
 * program instead of leaving the old values.
 *
 * **Kept matrix.** The matrix of the last product is used again. A projection
 * after another one, and after a change of product, has to be that of a new
 * object.
 *
 * **Stored entries.** The components do not mix in the mass matrix of a vector, so
 * it has as many entries for each component as the matrix of a scalar. The control
 * does not drop the zeros and stores all the blocks.
 */

#include <cmath>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

#include "../Box.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Rodin::Examples::Heart::OrthogonalProjection;

namespace
{
  /// @brief Squares per side of the unit square.
  constexpr size_t Cells = 16;

  /// @brief Exact for the radius times two functions of degree one.
  constexpr size_t MassOrder = 3;

  /// @brief Relative error left by the solver, whose tolerance is 1e-12.
  constexpr Real RoundOff = 1.0e-8;

  /// @brief Factor between the two fields of SmallFieldIsFollowed.
  constexpr Real Drop = 1.0e-6;

  /// @brief Weighted norm of a function, squared, with the radius F::y.
  template <class Function>
  Real getNorm(const Copos::Benchmarks::MeshType& mesh, const Function& f)
  {
    return Copos::Benchmarks::integrate(mesh, MassOrder, [&](const IntegrationPoint& ip) {
      const Point& p = ip.getPoint();
      const Real value = f.getValue(p);
      return p.getPhysicalCoordinates()(1) * value * value;
    });
  }

  TEST(OrthogonalProjection, WeightedNormSplits)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    P1 fes(mesh);
    OrthogonalProjection<decltype(fes)> projection(fes, "weighted_");

    // One on the first cell, which touches the axis, and zero on the others:
    // constant on each cell, so that the quadrature is exact.
    const RealFunction f(
      [](const Point& p) -> Real { return p.getPolytope().getIndex() == 0 ? 1 : 0; });
    const Real norm = getNorm(mesh, f);
    ASSERT_GT(norm, 0);
    const auto getDefect = [&] {
      const auto& pi = projection.get();
      return std::abs(1 - (getNorm(mesh, pi) + getNorm(mesh, f - pi)) / norm);
    };

    projection.project(F::y, f, MassOrder);
    EXPECT_LT(getDefect(), RoundOff);

    projection.project(f);
    EXPECT_GT(getDefect(), 0.01);
  }

  TEST(OrthogonalProjection, FunctionsOfTheSpaceAreKept)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    P1 fes(mesh);
    OrthogonalProjection<decltype(fes)> projection(fes, "kept_");
    const auto f = 1.0 + F::x - 2.0 * F::y;
    projection.project(F::y, f, MassOrder);
    const Real error =
      Copos::Benchmarks::integrate(mesh, MassOrder, [&](const IntegrationPoint& ip) {
        const Point& p = ip.getPoint();
        return std::abs(projection.get().getValue(p) - f.getValue(p));
      });
    EXPECT_LT(error, RoundOff);
  }

  TEST(OrthogonalProjection, LoadWithoutOrder)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    P1 fes(mesh);
    OrthogonalProjection<decltype(fes)> projection(fes, "order_");
    // In the space: its kink is on a line of the mesh.
    const RealFunction f([](const Point& p) -> Real {
      return std::abs(p.getPhysicalCoordinates()(0) - 0.5);
    });
    const auto getError = [&] {
      return Copos::Benchmarks::integrate(
        mesh, MassOrder, [&](const IntegrationPoint& ip) {
          const Point& p = ip.getPoint();
          return std::abs(projection.get().getValue(p) - f.getValue(p));
        });
    };
    projection.project(f, 2);
    EXPECT_LT(getError(), RoundOff);

    projection.project(f);
    EXPECT_GT(getError(), 1.0e-3);
  }

  TEST(OrthogonalProjection, KeptMatrixIsThatOfTheProduct)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    P1 fes(mesh);
    // One on the first cell, where the radius changes most.
    const RealFunction f(
      [](const Point& p) -> Real { return p.getPolytope().getIndex() == 0 ? 1 : 0; });
    OrthogonalProjection<decltype(fes)> reused(fes, "kept_");
    const auto getDistance = [&](const auto& project) {
      OrthogonalProjection<decltype(fes)> fresh(fes, "kept_");
      project(fresh);
      project(reused);
      return Copos::Benchmarks::integrate(
        mesh, MassOrder, [&](const IntegrationPoint& ip) {
          const Point& p = ip.getPoint();
          return std::abs(fresh.get().getValue(p) - reused.get().getValue(p));
        });
    };
    const auto plain = [&](auto& projection) { projection.project(f, MassOrder); };
    const auto weighted = [&](
                            auto& projection) { projection.project(F::y, f, MassOrder); };
    EXPECT_LT(getDistance(plain), RoundOff);
    EXPECT_LT(getDistance(plain), RoundOff);
    EXPECT_LT(getDistance(weighted), RoundOff);
    EXPECT_LT(getDistance(weighted), RoundOff);
    EXPECT_LT(getDistance(plain), RoundOff);

    // Control: the two products give different projections.
    OrthogonalProjection<decltype(fes)> other(fes, "kept_");
    weighted(other);
    EXPECT_GT(Copos::Benchmarks::integrate(mesh, MassOrder,
                [&](const IntegrationPoint& ip) {
                  const Point& p = ip.getPoint();
                  return std::abs(other.get().getValue(p) - reused.get().getValue(p));
                }),
      1.0e-5);
  }

  TEST(OrthogonalProjection, SmallFieldIsFollowed)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    P1 fes(mesh);
    const auto getError = [&](const std::string& prefix) {
      OrthogonalProjection<decltype(fes)> projection(fes, prefix);
      projection.project(1.0 + F::x);
      projection.project(Drop * (1.0 + F::x));
      return Copos::Benchmarks::integrate(
        mesh, MassOrder, [&](const IntegrationPoint& ip) {
          const Point& p = ip.getPoint();
          return std::abs(projection.get().getValue(p) / Drop - (1.0 + p.x()));
        });
    };
    EXPECT_LT(getError("small_"), RoundOff);

    Copos::Run::setDefaultOption("-control_ksp_divtol", "1e4");
    EXPECT_THROW(getError("control_"), std::runtime_error);
  }

  TEST(OrthogonalProjection, MassMatrixStoresNoZeros)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    const auto count = [](const auto& fes, bool drop) {
      Rodin::PETSc::Variational::TrialFunction u(fes);
      Rodin::PETSc::Variational::TestFunction v(fes);
      Problem mass(u, v);
      if (drop)
        Copos::Flow::dropZeroEntries(mass.getLinearSystem().getOperator(), "entries_");
      mass = Integral(u, v);
      mass.assemble();
      MatInfo info;
      Copos::Run::checkPETSc(
        MatGetInfo(mass.getLinearSystem().getOperator(), MAT_GLOBAL_SUM, &info));
      return info.nz_used;
    };
    const size_t dimension = mesh.getSpaceDimension();
    const H1 scalars(std::integral_constant<size_t, 1>{}, mesh);
    const H1 vectors(std::integral_constant<size_t, 1>{}, mesh, dimension);
    const Real single = count(scalars, false);
    EXPECT_EQ(count(vectors, true), dimension * single);
    EXPECT_EQ(count(vectors, false), dimension * dimension * single);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    for (const std::string name : {"weighted", "kept", "order", "small", "control"})
      Copos::Run::setDefaultOption("-" + name + "_ksp_rtol", "1e-12");
    return RUN_ALL_TESTS();
  });
}

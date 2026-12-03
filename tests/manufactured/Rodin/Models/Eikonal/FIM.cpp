/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <gtest/gtest.h>

#include "Rodin/Eikonal/FIM.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "Rodin/Geometry/SubMesh.h"
#include "Rodin/Variational/MatrixFunction.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

/// @brief Native multidimensional updates propagate an exact plane over multiple cells.
TEST(FIMManufactured, NativeGeometryPlanarWaves)
{
  for (auto geometry : {Polytope::Type::Segment, Polytope::Type::Triangle,
         Polytope::Type::Quadrilateral, Polytope::Type::Tetrahedron,
         Polytope::Type::Hexahedron, Polytope::Type::Pyramid, Polytope::Type::Wedge})
  {
    SCOPED_TRACE(static_cast<int>(geometry));
    const size_t dimension = Polytope::Traits(geometry).getDimension();
    auto mesh = dimension == 1 ? LocalMesh::UniformGrid(geometry, {3})
      : dimension == 2         ? LocalMesh::UniformGrid(geometry, {3, 3})
                               : LocalMesh::UniformGrid(geometry, {3, 3, 3});
    mesh.scale(Real(0.5));
    mesh.getConnectivity().compute(dimension, 0);
    mesh.getConnectivity().compute(0, dimension);
    P1 space(mesh);
    GridFunction arrival(space);
    IndexVector seeds;
    for (auto vertex = mesh.getVertex(); vertex; ++vertex)
    {
      if (vertex->getCoordinates()(0) == 0)
        seeds.push_back(vertex->getIndex());
    }
    ASSERT_FALSE(seeds.empty());
    Eikonal::FIM solver(arrival, [](const Point&) { return Real(2); });
    solver.seed(seeds).solve();
    for (auto vertex = mesh.getVertex(); vertex; ++vertex)
    {
      const Real computed = arrival[space.getDOFs(0, vertex->getIndex())[0]];
      const Real exact = vertex->getCoordinates()(0) / 2;
      ASSERT_TRUE(std::isfinite(computed));
      EXPECT_NEAR(computed, exact, 2e-5);
    }
  }
}

/// @brief Rotated constant-tensor point-source errors decrease under native mesh refinement.
TEST(FIMManufactured, AnisotropicPointSourceRefinement)
{
  Math::SpatialMatrix<Real> tensor(2, 2);
  tensor(0, 0) = 4;
  tensor(0, 1) = tensor(1, 0) = 1;
  tensor(1, 1) = 1;
  MatrixFunction coefficient(tensor);
  for (auto geometry : {Polytope::Type::Triangle, Polytope::Type::Quadrilateral})
  {
    Real previousError = std::numeric_limits<Real>::infinity();
    for (size_t intervals : {2u, 4u, 8u})
    {
      SCOPED_TRACE(static_cast<int>(geometry));
      SCOPED_TRACE(intervals);
      auto mesh = LocalMesh::UniformGrid(geometry, {intervals + 1, intervals + 1});
      mesh.scale(Real(1) / intervals);
      mesh.getConnectivity().compute(2, 0);
      mesh.getConnectivity().compute(0, 2);
      P1 space(mesh);
      GridFunction arrival(space);
      IndexVector seeds;
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        if (vertex->getCoordinates().squaredNorm() == 0)
          seeds.push_back(vertex->getIndex());
      }
      ASSERT_EQ(seeds.size(), 1);
      Eikonal::FIM solver(arrival, coefficient);
      solver.setLocalTolerance(1e-6).seed(seeds).solve();
      Real meanError = 0;
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const auto& point = vertex->getCoordinates();
        // M^{-1} = [1,-1; -1,4]/3, independently of the solver's factorization.
        const Real exact = std::sqrt(
          (point(0) * point(0) - 2 * point(0) * point(1) + 4 * point(1) * point(1)) / 3);
        const Real computed = arrival[space.getDOFs(0, vertex->getIndex())[0]];
        ASSERT_TRUE(std::isfinite(computed));
        EXPECT_GE(computed, exact - 1e-8);
        meanError += std::abs(computed - exact);
      }
      meanError /= mesh.getVertexCount();
      RecordProperty("mean_error_" + std::to_string(static_cast<int>(geometry)) + "_" +
          std::to_string(intervals),
        meanError);
      // Integrate the field error over the fixed physical domain. A changing
      // set of nodal samples overweights the exact source-cell stencil on
      // very coarse meshes and need not give a decreasing nodal average.
      Real integratedError = 0;
      const auto& quadrature = QF::QuadratureFormula::get(6, geometry);
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        for (size_t sample = 0; sample < quadrature.getSize(); ++sample)
        {
          const Point point(*cell, quadrature.getPoint(sample));
          const auto& coordinates = point.getPhysicalCoordinates();
          const Real exact = std::sqrt(
            (coordinates(0) * coordinates(0) - 2 * coordinates(0) * coordinates(1) +
              4 * coordinates(1) * coordinates(1)) /
            3);
          integratedError += quadrature.getWeight(sample) * point.getDistortion() *
            std::abs(arrival(point) - exact);
        }
      }
      RecordProperty("integrated_error_" + std::to_string(static_cast<int>(geometry)) +
          "_" + std::to_string(intervals),
        integratedError);
      EXPECT_LT(integratedError, previousError);
      previousError = integratedError;
    }
  }
}

/// @brief Cellwise sampling converges to the one-dimensional variable-speed arrival time.
TEST(FIMManufactured, CellwiseSpeedRefinement)
{
  Real previousError = std::numeric_limits<Real>::infinity();
  for (size_t intervals : {4u, 8u, 16u, 32u})
  {
    auto mesh = LocalMesh::UniformGrid(Polytope::Type::Segment, {intervals + 1});
    mesh.scale(Real(1) / intervals);
    mesh.getConnectivity().compute(1, 0);
    mesh.getConnectivity().compute(0, 1);
    P1 space(mesh);
    GridFunction arrival(space);
    Eikonal::FIM solver(arrival, [](const Point& point) { return 1 + point.x(); });
    solver.seed(IndexVector{0}).solve();
    const Index endpoint = mesh.getVertexCount() - 1;
    const Real error =
      std::abs(arrival[space.getDOFs(0, endpoint)[0]] - std::log(Real(2)));
    EXPECT_LT(error, previousError);
    previousError = error;
  }
}

/**
 * @brief An oblique tensor converges on fixed native three-dimensional meshes.
 *
 * The tensor is L L^T with rows (2,0,0), (1/2,1,0), (1/4,1/4,3/2).
 * Its point-source distance is evaluated by an explicit triangular substitution,
 * independently of the solver's metric factorization. Geometry stays fixed as
 * the tensor changes the characteristic directions relative to native faces.
 */
TEST(FIMManufactured, ThreeDimensionalAnisotropicPointSourceRefinement)
{
  Math::SpatialMatrix<Real> tensor(3, 3);
  tensor(0, 0) = 4;
  tensor(0, 1) = tensor(1, 0) = Real(1);
  tensor(0, 2) = tensor(2, 0) = Real(0.5);
  tensor(1, 1) = Real(1.25);
  tensor(1, 2) = tensor(2, 1) = Real(0.375);
  tensor(2, 2) = Real(2.375);
  const auto exact = [](const Math::SpatialPoint& x) {
    const Real first = x(0) / 2;
    const Real second = x(1) - first / 2;
    const Real third = (x(2) - first / 4 - second / 4) * Real(2) / 3;
    return std::sqrt(first * first + second * second + third * third);
  };
  MatrixFunction coefficient(tensor);
  for (auto geometry : {Polytope::Type::Tetrahedron, Polytope::Type::Hexahedron,
         Polytope::Type::Wedge, Polytope::Type::Pyramid})
  {
    Real previousError = std::numeric_limits<Real>::infinity();
    for (size_t intervals : {2u, 4u, 8u})
    {
      SCOPED_TRACE(static_cast<int>(geometry));
      SCOPED_TRACE(intervals);
      auto mesh =
        LocalMesh::UniformGrid(geometry, {intervals + 1, intervals + 1, intervals + 1});
      mesh.scale(Real(1) / intervals);
      mesh.getConnectivity().compute(3, 0);
      mesh.getConnectivity().compute(0, 3);
      P1 space(mesh);
      GridFunction arrival(space);
      IndexVector seeds;
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        if (vertex->getCoordinates().squaredNorm() == 0)
          seeds.push_back(vertex->getIndex());
      }
      ASSERT_EQ(seeds.size(), 1);
      Eikonal::FIM solver(arrival, coefficient);
      solver.setLocalTolerance(1e-6).seed(seeds).solve();
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const Real value = arrival[space.getDOFs(0, vertex->getIndex())[0]];
        ASSERT_TRUE(std::isfinite(value));
        EXPECT_GE(value, exact(vertex->getCoordinates()) - 1e-8);
      }
      Real integratedError = 0;
      const auto& quadrature = QF::QuadratureFormula::get(6, geometry);
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        for (size_t sample = 0; sample < quadrature.getSize(); ++sample)
        {
          const Point point(*cell, quadrature.getPoint(sample));
          integratedError += quadrature.getWeight(sample) * point.getDistortion() *
            std::abs(arrival(point) - exact(point.getPhysicalCoordinates()));
        }
      }
      RecordProperty("integrated_error_3d_" + std::to_string(static_cast<int>(geometry)) +
          "_" + std::to_string(intervals),
        integratedError);
      if (std::isfinite(previousError))
      {
        const Real rate = std::log2(previousError / integratedError);
        RecordProperty("rate_3d_" + std::to_string(static_cast<int>(geometry)) + "_" +
            std::to_string(intervals),
          rate);
        // Conservative regression envelope for these meshes and resolutions;
        // this is not a general convergence-rate bound for native cells.
        constexpr Real minimumRate = Real(0.2);
        EXPECT_GT(rate, minimumRate);
      }
      EXPECT_LT(integratedError, previousError);
      previousError = integratedError;
    }
  }
}

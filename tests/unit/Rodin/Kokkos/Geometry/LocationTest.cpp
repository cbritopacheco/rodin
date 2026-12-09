/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "../Variational/Common.h"

namespace Rodin::Tests::Unit
{
  namespace
  {
    void checkInterior(const HostMesh& source)
    {
      using Vector = DeviceGeometry::Vector;
      DeviceMesh mesh(TestContext{}, source);
      Variational::P1 fes(mesh);
      Variational::GridFunction field(fes);
      Math::Vector<Real> coefficients(source.getVertexCount());
      const Index d = source.getDimension();
      for (Index i = 0; i < source.getVertexCount(); ++i)
      {
        const auto x = source.getVertexCoordinates(i);
        coefficients(i) = 2;
        for (Index a = 0; a < d; ++a)
          coefficients(i) += (a + 1) * x(a);
      }
      field.getData().upload(coefficients);
      const Index n = source.getCellCount();
      ::Kokkos::View<Vector*, TestMemorySpace> points("physical points", n + 3);
      auto input = ::Kokkos::create_mirror_view(points);
      for (Index i = 0; i < n; ++i)
      {
        // Generate the physical query independently using the host cell map.
        const auto cell = *source.getCell(i);
        Math::SpatialPoint ref(d);
        ref.setConstant(Real(1) / (d + 1));
        Geometry::Point p(cell, ref);
        input(i) = Vector(d);
        for (Index a = 0; a < d; ++a)
          input(i)(a) = p(a);
      }
      input(n) = Vector(d);
      input(n)(0) = -100;
      input(n + 1) = input(0);
      input(n + 1)(0) = std::numeric_limits<Real>::quiet_NaN();
      input(n + 2) = Vector();
      ::Kokkos::deep_copy(points, input);
      const Location::AABB index(mesh);
      static_assert(std::is_same_v<decltype(index), const Location::AABB<DeviceMesh>>);
      const Location::AABB hostIndex(source);
      static_assert(std::is_same_v<decltype(hostIndex), const Location::AABB<HostMesh>>);
      const auto hits = index.locate(points);
      ::Kokkos::View<Real*, TestMemorySpace> values("values", n + 3);
      ::Kokkos::deep_copy(values, Real(-999));
      index.evaluate(hits, Kokkos::Variational::View<decltype(field)>(field), values);
      const auto cells =
        ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, hits);
      const auto result =
        ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, values);
      for (Index i = 0; i < n; ++i)
      {
        ASSERT_EQ(cells(i).cell, i);
        Math::SpatialPoint physical(d);
        for (Index a = 0; a < d; ++a)
          physical(a) = input(i)(a);
        const auto hostHit = hostIndex.locate(physical);
        ASSERT_TRUE(hostHit);
        EXPECT_EQ(hostHit->getPolytope().getIndex(), cells(i).cell);
        Real expected = 2;
        for (Index a = 0; a < d; ++a)
        {
          EXPECT_NEAR(cells(i).reference(a), Real(1) / (d + 1), 1e-12);
          expected += (a + 1) * input(i)(a);
        }
        EXPECT_NEAR(result(i), expected, 1e-12);
      }
      for (Index i = n; i < n + 3; ++i)
      {
        EXPECT_FALSE(cells(i).found());
        EXPECT_EQ(result(i), -999);
      }
    }
  }

  TEST(KokkosLocation, AffineSegmentsTrianglesAndTetrahedra)
  {
    checkInterior(HostMesh::UniformGrid(Polytope::Type::Segment, {6}));
    checkInterior(makeTriangleMesh());
    checkInterior(makeTetrahedronMesh());
  }

  TEST(KokkosLocation, CrossingAndSharedVertex)
  {
    const auto source = HostMesh::UniformGrid(Polytope::Type::Segment, {6});
    const DeviceMesh mesh(TestContext{}, source);
    ::Kokkos::View<DeviceGeometry::Vector*, TestMemorySpace> points(
      "transported points", 3);
    auto input = ::Kokkos::create_mirror_view(points);
    const Real shared = source.getVertexCoordinates(1)(0);
    const Real dx = (shared - source.getVertexCoordinates(0)(0)) / 4;
    for (Index i = 0; i < 3; ++i)
    {
      input(i) = DeviceGeometry::Vector(1);
      input(i)(0) = shared + (Real(i) - 1) * dx;
    }
    ::Kokkos::deep_copy(points, input);
    const Location::AABB index(mesh);
    const auto hits = index.locate(points);
    const auto cells = ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, hits);
    EXPECT_EQ(cells(0).cell, 0u);
    EXPECT_EQ(cells(1).cell, 0u);
    EXPECT_EQ(cells(2).cell, 1u);
  }

  TEST(KokkosLocation, ReusesDisplacedLocationsForQuadraticTargetAndGradient)
  {
    using Vector = DeviceGeometry::Vector;
    const auto source = withClosure(makeTriangleMesh());
    const DeviceMesh mesh(TestContext{}, source);
    constexpr std::integral_constant<size_t, 2> degree{};
    Variational::H1 hostSpace(degree, source);
    Variational::H1 deviceSpace(degree, mesh);
    Variational::GridFunction hostField(hostSpace);
    fillCoefficients(hostField.getData());
    Variational::GridFunction deviceField(deviceSpace);
    deviceField.getData().upload(hostField.getData());
    const auto hostGradient = Variational::Grad(hostField);
    const auto deviceGradient = Variational::Grad(deviceField);
    const Index n = source.getCellCount();
    ::Kokkos::View<Vector*, TestMemorySpace> points("displaced points", n);
    auto input = ::Kokkos::create_mirror_view(points);
    const Math::SpatialPoint reference{0.18, 0.57};
    for (Index i = 0; i < n; ++i)
    {
      const auto cell = *source.getCell(i);
      const Geometry::Point p(cell, reference);
      input(i) = Vector(2);
      for (Index k = 0; k < 2; ++k)
        input(i)(k) = p(k);
    }
    ::Kokkos::deep_copy(points, input);
    const Location::AABB index(mesh);
    const auto hits = index.locate(points);
    ::Kokkos::View<Real*, TestMemorySpace> values("target values", n);
    ::Kokkos::View<Vector*, TestMemorySpace> gradients("target gradients", n);
    index.evaluate(
      hits, Kokkos::Variational::View<decltype(deviceField)>(deviceField), values);
    index.evaluate(hits,
      Kokkos::Variational::View<std::decay_t<decltype(deviceGradient)>>(deviceGradient),
      gradients);
    const auto cells = ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, hits);
    const auto result =
      ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, values);
    const auto grad =
      ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, gradients);
    for (Index i = 0; i < n; ++i)
    {
      ASSERT_EQ(cells(i).cell, i);
      const auto cell = *source.getCell(i);
      const Geometry::Point p(cell, reference);
      EXPECT_NEAR(result(i), hostField.getValue(p), 1e-12);
      const auto expected = hostGradient.getValue(p);
      for (Index k = 0; k < 2; ++k)
        EXPECT_NEAR(grad(i)(k), expected(k), 1e-11);
    }
  }

  TEST(KokkosLocation, RejectsNonSimplicialMesh)
  {
    const auto source = HostMesh::UniformGrid(Polytope::Type::Quadrilateral, {2, 2});
    const DeviceMesh mesh(TestContext{}, source);
    EXPECT_THROW((void)Location::AABB(mesh), Alert::Exception);
  }
}

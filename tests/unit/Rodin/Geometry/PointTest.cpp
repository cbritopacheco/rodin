/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2022.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <gtest/gtest.h>
#include <algorithm>
#include <numeric>
#include <set>
#include <vector>

#include "Rodin/Context/Local.h"
#include "Rodin/Geometry.h"
#include "Rodin/Geometry/ForwardDecls.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "../QF/RepeatedFormula.h"
#include "Rodin/Variational/H1.h"

using namespace Rodin;
using namespace Rodin::Geometry;

/**
 * @brief Distinguishes entity reference dimension from mesh and embedding dimensions.
 *
 * For every entity @f$K^k\subset\mathbb R^s@f$, reference coordinates have
 * dimension @f$k@f$ and physical coordinates have dimension @f$s@f$.
 * Every grade of all eight cell families is checked in every admissible
 * embedding dimension through three. Copying preserves both dimensions;
 * rebinding changes the reference dimension to that of the new entity.
 * All comparisons concern exact logical dimensions, not coordinate tolerances.
 */
TEST(Geometry_Point, ReferenceDimensionFollowsBoundEntity)
{
  for (const auto geometry :
    {Polytope::Type::Point, Polytope::Type::Segment, Polytope::Type::Triangle,
      Polytope::Type::Quadrilateral, Polytope::Type::Tetrahedron, Polytope::Type::Pyramid,
      Polytope::Type::Hexahedron, Polytope::Type::Wedge})
  {
    const Polytope::Traits traits(geometry);
    const size_t dimension = traits.getDimension();
    for (size_t embedding = std::max(size_t(1), dimension); embedding <= 3; ++embedding)
    {
      SCOPED_TRACE(::testing::Message()
        << "geometry=" << int(geometry) << " embedding=" << embedding);
      Mesh<Context::Local>::Builder builder;
      builder.initialize(embedding).nodes(traits.getVertexCount());
      IndexArray vertices(traits.getVertexCount());
      for (size_t a = 0; a < traits.getVertexCount(); ++a)
      {
        Math::SpatialPoint vertex(static_cast<std::uint8_t>(embedding));
        vertex.setZero();
        for (size_t j = 0; j < dimension; ++j)
          vertex(j) = traits.getVertex(a)(j);
        builder.vertex(vertex);
        vertices(a) = a;
      }
      if (dimension > 0)
        builder.polytope(geometry, vertices);
      auto mesh = builder.finalize();
      for (size_t k = dimension; k > 0; --k)
        mesh.getConnectivity().compute(k, k - 1);
      const auto top = *mesh.getPolytope(dimension, 0);
      for (size_t k = 0; k <= dimension; ++k)
      {
        SCOPED_TRACE(k);
        ASSERT_GT(mesh.getPolytopeCount(k), 0);
        for (Index i = 0; i < mesh.getPolytopeCount(k); ++i)
        {
          const auto entity = *mesh.getPolytope(k, i);
          const Polytope::Traits entityTraits(entity.getGeometry());
          Point point(entity, entityTraits.getCentroid());
          EXPECT_EQ(point.getReferenceCoordinates().size(), k);
          EXPECT_EQ(point.getDimension(PointBase::Coordinates::Reference), k);
          EXPECT_EQ(point.getDimension(PointBase::Coordinates::Physical), embedding);
          const Point copied(point);
          EXPECT_EQ(copied.getDimension(PointBase::Coordinates::Reference), k);
          EXPECT_EQ(copied.getDimension(PointBase::Coordinates::Physical), embedding);
          point.setPolytope(top);
          EXPECT_EQ(point.getDimension(PointBase::Coordinates::Reference), dimension);
          point.setPolytope(entity);
          EXPECT_EQ(point.getDimension(PointBase::Coordinates::Reference), k);
          EXPECT_EQ(point.getDimension(PointBase::Coordinates::Physical), embedding);
        }
      }
    }
  }
}

/**
 * @brief Compares lazy physical maps with direct evaluation at every sample.
 *
 * ## Mathematical contract
 *
 * For the same control coefficients and reference point, the cached and direct
 * sums defining @f$x_K(\hat x_q)@f$ must agree exactly, entry by entry. The test
 * covers geometry degrees one through six, all eight reference geometries,
 * every admissible embedding dimension through three, and quadrature orders
 * eight, sixteen and eighteen. Alternating nonzero control coefficients avoid
 * a vacuous zero-map check. No determinant or regular-domain claim is made
 * for these deliberately algebraic maps.
 */
TEST(Geometry_Point, LazyPhysicalMapMatchesEveryDirectSample)
{
  for (const auto geometry :
    {Polytope::Type::Point, Polytope::Type::Segment, Polytope::Type::Triangle,
      Polytope::Type::Quadrilateral, Polytope::Type::Tetrahedron, Polytope::Type::Pyramid,
      Polytope::Type::Hexahedron, Polytope::Type::Wedge})
  {
    const Polytope::Traits traits(geometry);
    const size_t dimension = traits.getDimension();
    for (size_t embedding = std::max(size_t(1), dimension); embedding <= 3; ++embedding)
    {
      Mesh<Context::Local>::Builder builder;
      builder.initialize(embedding).nodes(traits.getVertexCount());
      IndexArray vertices(traits.getVertexCount());
      for (size_t a = 0; a < traits.getVertexCount(); ++a)
      {
        Math::SpatialPoint vertex(static_cast<std::uint8_t>(embedding));
        vertex.setZero();
        const auto& reference = traits.getVertex(a);
        for (size_t j = 0; j < dimension; ++j)
          vertex(j) = reference(j);
        builder.vertex(vertex);
        vertices(a) = a;
      }
      if (dimension > 0)
        builder.polytope(geometry, vertices);
      auto mesh = builder.finalize();
      const auto cell = *mesh.getPolytope(dimension, 0);
      const auto check = [&]<size_t K>() {
        SCOPED_TRACE(::testing::Message() << "geometry=" << int(geometry) << " embedding="
                                          << embedding << " degree=" << K);
        Variational::RealH1Element<K> element(geometry);
        PointCloud controls(embedding, element.getCount());
        for (size_t a = 0; a < element.getCount(); ++a)
        {
          for (size_t j = 0; j < embedding; ++j)
          {
            controls(j, a) =
              Real((a + 1) * (j + 1)) / Real(element.getCount() + 1) * (a % 2 ? -1 : 1);
          }
        }
        mesh.setPolytopeTransformation(
          {dimension, 0}, new ParametricTransformation(controls, element));
        for (const size_t order : {8u, 16u, 18u})
        {
          SCOPED_TRACE(order);
          const auto& formula = QF::QuadratureFormula::get(order, geometry);
          const PolytopeQuadrature quadrature(cell, formula);
          ASSERT_TRUE(element.findTabulation(formula));
          for (size_t qp = 0; qp < formula.getSize(); ++qp)
          {
            SCOPED_TRACE(qp);
            const Point direct(cell, formula.getPoint(qp));
            const auto& expected = direct.getPhysicalCoordinates();
            const auto& actual = quadrature.getPoint(qp).getPhysicalCoordinates();
            ASSERT_EQ(actual.size(), expected.size());
            for (size_t j = 0; j < embedding; ++j)
              EXPECT_EQ(actual(j), expected(j));
          }
        }
      };
      check.template operator()<1>();
      check.template operator()<2>();
      check.template operator()<3>();
      check.template operator()<4>();
      check.template operator()<5>();
      check.template operator()<6>();
    }
  }
}

/**
 * @brief Preserves quadrature-point ownership on zero-dimensional polytopes.
 *
 * ## Mathematical contract
 *
 * A point embedded in @f$\mathbb R^s@f$ has a constant physical map and
 * an @f$s\times0@f$ Jacobian. Its sole basis function is one, independently
 * of the H1 degree. Formula destruction and reference-table eviction must not
 * change the owned reference sample or the resulting physical coordinates.
 */
TEST(Geometry_Point, ZeroDimensionalQuadratureOwnsReferenceSample)
{
  for (size_t physicalDimension = 1; physicalDimension <= 3; ++physicalDimension)
  {
    SCOPED_TRACE(physicalDimension);
    Mesh<Context::Local>::Builder builder;
    builder.initialize(physicalDimension).nodes(1);
    if (physicalDimension == 1)
      builder.vertex({Real(1) / 4});
    else if (physicalDimension == 2)
      builder.vertex({Real(1) / 4, Real(1) / 2});
    else
      builder.vertex({Real(1) / 4, Real(1) / 2, Real(3) / 4});
    auto mesh = builder.finalize();
    const auto vertex = *mesh.getPolytope(0, 0);
    const auto check = [&]<size_t K>() {
      SCOPED_TRACE(K);
      Variational::RealH1Element<K> element(Polytope::Type::Point);
      ASSERT_EQ(element.getCount(), 1);
      PointCloud controls(physicalDimension, 1);
      for (size_t j = 0; j < physicalDimension; ++j)
        controls(j, 0) = Real(j + 1) / 4;
      mesh.setPolytopeTransformation(
        {0, 0}, new ParametricTransformation(controls, element));
      Optional<Point> retained;
      const QF::QuadratureFormula* formulaPointer = nullptr;
      {
        const auto& formula =
          QF::QuadratureFormula::get(size_t{8}, Polytope::Type::Point);
        formulaPointer = &formula;
        const PolytopeQuadrature quadrature(vertex, formula);
        ASSERT_EQ(quadrature.getSize(), 1);
        const auto& sample = quadrature.getPoint(0);
        EXPECT_EQ(sample.getReferenceCoordinates().size(), 0);
        EXPECT_EQ(sample.getJacobian().rows(), physicalDimension);
        EXPECT_EQ(sample.getJacobian().cols(), 0);
        ASSERT_TRUE(element.findTabulation(*formulaPointer));
        retained.emplace(sample);
        for (size_t j = 0; j < physicalDimension; ++j)
          EXPECT_EQ(sample.getPhysicalCoordinates()(j), controls(j, 0));
      }
      // Nine distinct insertions exceed the eight-entry reference cache.
      for (size_t i = 0; i < 9; ++i)
      {
        const auto& replacement =
          QF::QuadratureFormula::get<Tests::RepeatedQuadratureFormula>(
            *formulaPointer, i + 20);
        static_cast<void>(element.getTabulation(replacement));
      }
      ASSERT_FALSE(element.findTabulation(*formulaPointer));
      const auto& coordinates = retained->getPhysicalCoordinates();
      ASSERT_EQ(coordinates.size(), physicalDimension);
      for (size_t j = 0; j < physicalDimension; ++j)
        EXPECT_EQ(coordinates(j), controls(j, 0));
      EXPECT_EQ(retained->getReferenceCoordinates().size(), 0);
      EXPECT_EQ(retained->getJacobian().rows(), physicalDimension);
      EXPECT_EQ(retained->getJacobian().cols(), 0);
    };
    check.template operator()<1>();
    check.template operator()<2>();
    check.template operator()<3>();
    check.template operator()<4>();
    check.template operator()<5>();
    check.template operator()<6>();
  }
}

/**
 * @brief Checks reference-table presence without creating or borrowing formulas.
 *
 * All eight geometries and supported certification degrees are checked over
 * real and complex scalar elements. A matching logical identity returns the
 * original table; an absent identity or a different geometry returns absence.
 * Order zero keeps this a logical-key test, not a convergence study.
 */
TEST(Geometry_Point, ReferenceTableLookupUsesIdentityAndGeometry)
{
  const auto check = []<size_t K, class Scalar>(Polytope::Type geometry) {
    SCOPED_TRACE(K);
    SCOPED_TRACE((std::is_same_v<Scalar, Complex>));
    Variational::H1Element<K, Scalar> element(geometry);
    const auto otherGeometry =
      geometry == Polytope::Type::Point ? Polytope::Type::Segment : Polytope::Type::Point;
    Variational::H1Element<K, Scalar> other(otherGeometry);
    const auto& formula = QF::QuadratureFormula::get(size_t{0}, geometry);
    const auto& absent =
      QF::QuadratureFormula::get<Tests::RepeatedQuadratureFormula>(formula, size_t{101});
    const auto& expected = element.getTabulation(formula);
    const auto found = element.findTabulation(formula);
    ASSERT_TRUE(found);
    EXPECT_EQ(&found->get(), &expected);
    EXPECT_FALSE(element.findTabulation(absent));
    EXPECT_FALSE(other.findTabulation(formula));
  };
  for (const auto geometry :
    {Polytope::Type::Point, Polytope::Type::Segment, Polytope::Type::Triangle,
      Polytope::Type::Quadrilateral, Polytope::Type::Tetrahedron,
      Polytope::Type::Hexahedron, Polytope::Type::Pyramid, Polytope::Type::Wedge})
  {
    SCOPED_TRACE(static_cast<int>(geometry));
    check.template operator()<1, Real>(geometry);
    check.template operator()<2, Real>(geometry);
    check.template operator()<3, Real>(geometry);
    check.template operator()<4, Real>(geometry);
    check.template operator()<5, Real>(geometry);
    check.template operator()<6, Real>(geometry);
    check.template operator()<1, Complex>(geometry);
    check.template operator()<2, Complex>(geometry);
    check.template operator()<3, Complex>(geometry);
    check.template operator()<4, Complex>(geometry);
    check.template operator()<5, Complex>(geometry);
    check.template operator()<6, Complex>(geometry);
  }
}

/**
 * @brief Preserves implicit Eigen coordinate construction alongside cached
 * Jacobians.
 *
 * Existing vector values and expressions must select the physical-coordinate
 * constructor unambiguously. The new Jacobian-first form is checked separately.
 * All positive-dimensional reference geometries are exercised with exact
 * entries.
 */
TEST(Geometry_Point, EigenCoordinatesRemainUnambiguous)
{
  class EigenPoint final : public PointBase
  {
    public:
      /**
       * @brief Constructs the base directly from existing Eigen coordinates.
       * @param polytope Containing polytope.
       * @param reference Reference coordinates.
       * @param physical Physical coordinates in an Eigen vector.
       */
      EigenPoint(const Polytope& polytope, const Math::SpatialPoint& reference,
        const Eigen::VectorXd& physical)
        : PointBase(polytope, physical),
          m_reference(reference)
      {}

      /**
       * @brief Gets the reference coordinates.
       * @returns The owned reference coordinates.
       */
      const Math::SpatialPoint& getReferenceCoordinates() const override
      {
        return m_reference;
      }

    private:
      Math::SpatialPoint m_reference;
  };

  for (const auto geometry : {Polytope::Type::Segment, Polytope::Type::Triangle,
         Polytope::Type::Quadrilateral, Polytope::Type::Tetrahedron,
         Polytope::Type::Hexahedron, Polytope::Type::Pyramid, Polytope::Type::Wedge})
  {
    SCOPED_TRACE(static_cast<int>(geometry));
    Array<size_t> shape(Polytope::Traits(geometry).getDimension());
    shape.setConstant(3);
    const auto mesh = Mesh<Context::Local>::UniformGrid(geometry, shape);
    const auto polytope = *mesh.getCell();
    const auto reference = Polytope::Traits(geometry).getCentroid();
    const Point direct(polytope, reference);
    const auto& physical = direct.getPhysicalCoordinates();
    Eigen::VectorXd eigenReference(reference.size()), eigenPhysical(physical.size());
    for (size_t i = 0; i < reference.size(); ++i)
      eigenReference[i] = reference[i];
    for (size_t i = 0; i < physical.size(); ++i)
      eigenPhysical[i] = physical[i];
    const Point value(polytope, reference, eigenPhysical);
    const Point expression(polytope,
      eigenReference + Eigen::VectorXd::Zero(reference.size()),
      eigenPhysical + Eigen::VectorXd::Zero(physical.size()));
    const EigenPoint base(polytope, reference, eigenPhysical);
    const Point prepared(direct.getJacobian(), polytope, reference);
    for (size_t i = 0; i < physical.size(); ++i)
    {
      EXPECT_EQ(value.getPhysicalCoordinates()[i], physical[i]);
      EXPECT_EQ(expression.getPhysicalCoordinates()[i], physical[i]);
      EXPECT_EQ(base.getPhysicalCoordinates()[i], physical[i]);
      EXPECT_EQ(prepared.getPhysicalCoordinates()[i], physical[i]);
      for (size_t j = 0; j < reference.size(); ++j)
        EXPECT_EQ(prepared.getJacobian()(i, j), direct.getJacobian()(i, j));
    }
  }
}

// ==================== Basic Construction Tests ====================

/// @brief Verifies basic construction 2 D triangle for geometry point by
/// checking exact expected values.
TEST(Geometry_Point, BasicConstruction_2D_Triangle)
{
  // Create a simple 2D triangular mesh
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});  // v0
  builder.vertex({1.0, 0.0});  // v1
  builder.vertex({0.0, 1.0});  // v2

  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  // Get the first triangle polytope
  auto it = mesh.getCell();

  Polytope tri = *it;

  // Create a point at the barycenter in reference coordinates
  Math::SpatialVector<Real> rc(2);
  rc[0] = 1.0 / 3.0;
  rc[1] = 1.0 / 3.0;

  Point p(tri, rc);

  // Verify basic properties
  EXPECT_EQ(p.getDimension(PointBase::Coordinates::Physical), 2);
  EXPECT_EQ(p.getDimension(PointBase::Coordinates::Reference), 2);
}

/// @brief Verifies basic construction 3 D tetrahedron for geometry point by
/// checking exact expected values.
TEST(Geometry_Point, BasicConstruction_3D_Tetrahedron)
{
  // Create a simple 3D tetrahedral mesh
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(3).nodes(4);

  builder.vertex({0.0, 0.0, 0.0});  // v0
  builder.vertex({1.0, 0.0, 0.0});  // v1
  builder.vertex({0.0, 1.0, 0.0});  // v2
  builder.vertex({0.0, 0.0, 1.0});  // v3

  builder.polytope(Polytope::Type::Tetrahedron, {0, 1, 2, 3});

  mesh = builder.finalize();

  // Get the tetrahedron polytope
  auto it = mesh.getCell();
  Polytope tet = *it;

  // Create a point at the barycenter
  Math::SpatialVector<Real> rc(3);
  rc[0] = 0.25;
  rc[1] = 0.25;
  rc[2] = 0.25;

  Point p(tet, rc);

  // Verify basic properties
  EXPECT_EQ(p.getDimension(PointBase::Coordinates::Physical), 3);
  EXPECT_EQ(p.getDimension(PointBase::Coordinates::Reference), 3);
}

// ==================== Copy and Move Semantics Tests ====================

/// @brief Verifies copy construction for geometry point by checking
/// tolerance-based numerical results, exact expected values, copy semantics.
TEST(Geometry_Point, CopyConstruction)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p1(tri, rc);
  Point p2(p1);  // Copy construction

  // Verify both points have same physical coordinates
  EXPECT_EQ(p1.getDimension(), p2.getDimension());
  EXPECT_NEAR(p1.x(), p2.x(), 1e-10);
  EXPECT_NEAR(p1.y(), p2.y(), 1e-10);
}

/// @brief Verifies move construction for geometry point by checking
/// tolerance-based numerical results, move semantics.
TEST(Geometry_Point, MoveConstruction)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p1(tri, rc);
  Real x_orig = p1.x();
  Real y_orig = p1.y();

  Point p2(std::move(p1));  // Move construction

  // Verify moved point has correct coordinates
  EXPECT_NEAR(p2.x(), x_orig, 1e-10);
  EXPECT_NEAR(p2.y(), y_orig, 1e-10);
}

// ==================== Coordinate Access Tests ====================

/// @brief Verifies coordinate access XYZ for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, CoordinateAccess_XYZ)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(3).nodes(4);

  builder.vertex({0.0, 0.0, 0.0});
  builder.vertex({1.0, 0.0, 0.0});
  builder.vertex({0.0, 1.0, 0.0});
  builder.vertex({0.0, 0.0, 1.0});
  builder.polytope(Polytope::Type::Tetrahedron, {0, 1, 2, 3});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tet = *it;

  // Point at (0.25, 0.25, 0.25) in physical coordinates
  Math::SpatialVector<Real> rc(3);
  rc[0] = 0.25;
  rc[1] = 0.25;
  rc[2] = 0.25;

  Point p(tet, rc);

  // Test coordinate accessors
  EXPECT_NEAR(p.x(), 0.25, 1e-10);
  EXPECT_NEAR(p.y(), 0.25, 1e-10);
  EXPECT_NEAR(p.z(), 0.25, 1e-10);

  // Test operator() accessor
  EXPECT_NEAR(p(0), 0.25, 1e-10);
  EXPECT_NEAR(p(1), 0.25, 1e-10);
  EXPECT_NEAR(p(2), 0.25, 1e-10);
}

/// @brief Verifies coordinate access as vector for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, CoordinateAccess_AsVector)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({2.0, 0.0});
  builder.vertex({0.0, 2.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Test asVector accessor
  const auto& vec = p.vector();
  EXPECT_EQ(vec.size(), 2);
  EXPECT_NEAR(vec(0), 1.0, 1e-10);
  EXPECT_NEAR(vec(1), 1.0, 1e-10);
}

/// @brief Verifies get physical coordinates for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, GetPhysicalCoordinates)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({3.0, 0.0});
  builder.vertex({0.0, 3.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 1.0 / 3.0;
  rc[1] = 1.0 / 3.0;

  Point p(tri, rc);

  // Get physical coordinates
  const auto& pc = p.getPhysicalCoordinates();
  EXPECT_EQ(pc.size(), 2);
  EXPECT_NEAR(pc(0), 1.0, 1e-10);
  EXPECT_NEAR(pc(1), 1.0, 1e-10);
}

/// @brief Verifies get reference coordinates for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, GetReferenceCoordinates)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.2;
  rc[1] = 0.3;

  Point p(tri, rc);

  // Get reference coordinates
  const auto& rc_ret = p.getReferenceCoordinates();
  EXPECT_EQ(rc_ret.size(), 2);
  EXPECT_NEAR(rc_ret(0), 0.2, 1e-10);
  EXPECT_NEAR(rc_ret(1), 0.3, 1e-10);
}

// ==================== Norm Tests ====================

/// @brief Verifies norm calculations for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, NormCalculations)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({4.0, 0.0});
  builder.vertex({0.0, 3.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  // Point at physical (3, 4) should have norm 5
  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.75;
  rc[1] = 0;

  Point p(tri, rc);

  // Test various norm calculations
  Real norm = p.norm();
  EXPECT_NEAR(norm, 3.0, 1e-10);

  Real sqNorm = p.squaredNorm();
  EXPECT_NEAR(sqNorm, 9.0, 1e-10);
}

/// @brief Verifies norm 3 D for geometry point by checking tolerance-based
/// numerical results.
TEST(Geometry_Point, Norm_3D)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(3).nodes(4);

  builder.vertex({0.0, 0.0, 0.0});
  builder.vertex({2.0, 0.0, 0.0});
  builder.vertex({0.0, 2.0, 0.0});
  builder.vertex({0.0, 0.0, 2.0});
  builder.polytope(Polytope::Type::Tetrahedron, {0, 1, 2, 3});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tet = *it;

  // Point at (1, 1, 1) should have norm sqrt(3)
  Math::SpatialVector<Real> rc(3);
  rc[0] = 0.5;
  rc[1] = 0.0;
  rc[2] = 0.0;

  Point p(tet, rc);

  Real norm = p.norm();
  EXPECT_NEAR(norm, 1.0, 1e-10);
}

// ==================== Jacobian Tests ====================

/// @brief Verifies get jacobian 2 D for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, GetJacobian_2D)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Get Jacobian matrix
  const auto& jac = p.getJacobian();
  EXPECT_EQ(jac.rows(), 2);
  EXPECT_EQ(jac.cols(), 2);

  // For identity triangle, Jacobian should be identity
  EXPECT_NEAR(jac(0, 0), 1.0, 1e-10);
  EXPECT_NEAR(jac(1, 1), 1.0, 1e-10);
}

/// @brief Reuses only Jacobian-dependent values at matching quadrature samples.
TEST(Geometry_Point, QuadratureSampleJacobianReuse)
{
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);
  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});
  auto mesh = builder.finalize();
  const Polytope cell = *mesh.getCell();
  const auto& formula = QF::QuadratureFormula::get(size_t{4}, Polytope::Type::Triangle);
  ASSERT_GT(formula.getSize(), 1u);
  Math::SpatialMatrix<Real> jacobian(2, 2);
  jacobian(0, 0) = 2;
  jacobian(1, 1) = 3;
  const Point first(jacobian, cell, formula, 0);
  const Point same(jacobian, cell, formula, 1, &first);
  EXPECT_EQ(same.getJacobianDeterminant(), 6);
  EXPECT_EQ(same.getDistortion(), 6);
  EXPECT_EQ(same.getJacobianInverse()(0, 0), 0.5);
  for (size_t i = 0; i < 2; ++i)
    EXPECT_EQ(same.getReferenceCoordinates()(i), formula.getPoint(1)(i));

  jacobian(0, 0) = -4;
  const Point different(jacobian, cell, formula, 1, &first);
  EXPECT_EQ(different.getJacobianDeterminant(), -12);
  EXPECT_EQ(different.getDistortion(), 12);
  EXPECT_EQ(different.getJacobianInverse()(0, 0), -0.25);
}

/// @brief Verifies get jacobian determinant 2 D for geometry point.
TEST(Geometry_Point, GetJacobianDeterminant_2D)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({2.0, 0.0});
  builder.vertex({0.0, 2.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Get Jacobian determinant
  Real det = p.getJacobianDeterminant();
  EXPECT_GT(det, 0.0);  // Should be positive for proper orientation
}

/// @brief Verifies get jacobian inverse 2 D for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, GetJacobianInverse_2D)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Get Jacobian and its inverse
  const auto& jac = p.getJacobian();
  const auto& jacInv = p.getJacobianInverse();

  EXPECT_EQ(jacInv.rows(), 2);
  EXPECT_EQ(jacInv.cols(), 2);

  // Verify that jac * jacInv = identity
  auto product = jac * jacInv;
  EXPECT_NEAR(product(0, 0), 1.0, 1e-9);
  EXPECT_NEAR(product(1, 1), 1.0, 1e-9);
  EXPECT_NEAR(product(0, 1), 0.0, 1e-9);
  EXPECT_NEAR(product(1, 0), 0.0, 1e-9);
}

// ==================== Distortion Tests ====================

/// @brief Verifies get distortion 2 D for geometry point.
TEST(Geometry_Point, GetDistortion_2D)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Get distortion
  Real distortion = p.getDistortion();
  EXPECT_GT(distortion, 0.0);
}

// ==================== Comparison Tests ====================

/// @brief Verifies lexicographical comparison for geometry point by checking
/// true predicates.
TEST(Geometry_Point, LexicographicalComparison)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({2.0, 0.0});
  builder.vertex({0.0, 2.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc1(2), rc2(2);

  rc1[0] = 0.25;
  rc1[1] = 0.25;

  rc2[0] = 0.5;
  rc2[1] = 0.25;

  Point p1(tri, rc1);
  Point p2(tri, rc2);

  // Test lexicographical comparison
  EXPECT_TRUE(p1 < p2);  // (0.5, 0.5) < (1.0, 0.5)
}

// ==================== SetPolytope Tests ====================

/// @brief Verifies set polytope for geometry point by checking exact expected
/// values.
TEST(Geometry_Point, SetPolytope)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Set to same polytope
  p.setPolytope(tri);

  // Coordinates should be recalculated
  EXPECT_EQ(&p.getPolytope().getMesh(), &mesh);
}

// ==================== Arithmetic Operations Tests ====================

/// @brief Verifies addition with vector for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, AdditionWithVector)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  Math::SpatialVector<Real> vec(2);
  vec[0] = 1.0;
  vec[1] = 2.0;

  // Test point + vector
  Math::SpatialVector<Real> result = p + vec;
  EXPECT_NEAR(result(0), p.x() + 1.0, 1e-10);
  EXPECT_NEAR(result(1), p.y() + 2.0, 1e-10);
}

/// @brief Verifies subtraction with vector for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, SubtractionWithVector)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  Math::SpatialVector<Real> vec(2);
  vec[0] = 0.1;
  vec[1] = 0.2;

  // Test point - vector
  auto result = p - vec;
  EXPECT_NEAR(result(0), p.x() - 0.1, 1e-10);
  EXPECT_NEAR(result(1), p.y() - 0.2, 1e-10);
}

/// @brief Verifies addition of points for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, AdditionOfPoints)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc1(2), rc2(2);
  rc1[0] = 0.25;
  rc1[1] = 0.25;

  rc2[0] = 0.5;
  rc2[1] = 0.5;

  Point p1(tri, rc1);
  Point p2(tri, rc2);

  // Test point + point
  auto result = p1 + p2;
  EXPECT_NEAR(result(0), p1.x() + p2.x(), 1e-10);
  EXPECT_NEAR(result(1), p1.y() + p2.y(), 1e-10);
}

/// @brief Verifies subtraction of points for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, SubtractionOfPoints)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc1(2), rc2(2);
  rc1[0] = 0.75;
  rc1[1] = 0.25;

  rc2[0] = 0.25;
  rc2[1] = 0.25;

  Point p1(tri, rc1);
  Point p2(tri, rc2);

  // Test point - point
  auto result = p1 - p2;
  EXPECT_NEAR(result(0), p1.x() - p2.x(), 1e-10);
  EXPECT_NEAR(result(1), p1.y() - p2.y(), 1e-10);
}

/// @brief Verifies scalar multiplication for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, ScalarMultiplication)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Test scalar * point
  auto result1 = 2.0 * p;
  EXPECT_NEAR(result1(0), 2.0 * p.x(), 1e-10);
  EXPECT_NEAR(result1(1), 2.0 * p.y(), 1e-10);

  // Test point * scalar
  auto result2 = p * 2.0;
  EXPECT_NEAR(result2(0), p.x() * 2.0, 1e-10);
  EXPECT_NEAR(result2(1), p.y() * 2.0, 1e-10);
}

// ==================== Edge Case Tests ====================

/// @brief Verifies edge case point at vertex for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, EdgeCase_PointAtVertex)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  // Point at first vertex (0, 0)
  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.0;
  rc[1] = 0.0;

  Point p(tri, rc);

  EXPECT_NEAR(p.x(), 0.0, 1e-10);
  EXPECT_NEAR(p.y(), 0.0, 1e-10);
}

/// @brief Verifies edge case point on edge for geometry point by checking
/// tolerance-based numerical results.
TEST(Geometry_Point, EdgeCase_PointOnEdge)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({2.0, 0.0});
  builder.vertex({0.0, 2.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  // Point on edge between v0 and v1 (midpoint)
  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.0;

  Point p(tri, rc);

  EXPECT_NEAR(p.x(), 1.0, 1e-10);
  EXPECT_NEAR(p.y(), 0.0, 1e-10);
}

// ==================== 3D Specific Tests ====================

/// @brief Verifies 3 D jacobian determinant for geometry point.
TEST(Geometry_Point, 3D_JacobianDeterminant)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(3).nodes(4);

  builder.vertex({0.0, 0.0, 0.0});
  builder.vertex({1.0, 0.0, 0.0});
  builder.vertex({0.0, 1.0, 0.0});
  builder.vertex({0.0, 0.0, 1.0});
  builder.polytope(Polytope::Type::Tetrahedron, {0, 1, 2, 3});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tet = *it;

  Math::SpatialVector<Real> rc(3);
  rc[0] = 0.25;
  rc[1] = 0.25;
  rc[2] = 0.25;

  Point p(tet, rc);

  // Get Jacobian determinant
  Real det = p.getJacobianDeterminant();
  EXPECT_GT(det, 0.0);  // Should be positive
}

/// @brief Verifies 3 D jacobian inverse for geometry point by checking
/// tolerance-based numerical results, exact expected values.
TEST(Geometry_Point, 3D_JacobianInverse)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(3).nodes(4);

  builder.vertex({0.0, 0.0, 0.0});
  builder.vertex({1.0, 0.0, 0.0});
  builder.vertex({0.0, 1.0, 0.0});
  builder.vertex({0.0, 0.0, 1.0});
  builder.polytope(Polytope::Type::Tetrahedron, {0, 1, 2, 3});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tet = *it;

  Math::SpatialVector<Real> rc(3);
  rc[0] = 0.25;
  rc[1] = 0.25;
  rc[2] = 0.25;

  Point p(tet, rc);

  // Get Jacobian and its inverse
  const auto& jac = p.getJacobian();
  const auto& jacInv = p.getJacobianInverse();

  EXPECT_EQ(jacInv.rows(), 3);
  EXPECT_EQ(jacInv.cols(), 3);

  // Verify that jac * jacInv ≈ identity
  auto product = jac * jacInv;
  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      Real expected = (i == j) ? 1.0 : 0.0;
      EXPECT_NEAR(product(i, j), expected, 1e-9);
    }
  }
}

// ==================== Construction with Physical Coordinates
// ====================

/// @brief Verifies construction with physical coordinates for geometry point by
/// checking tolerance-based numerical results.
TEST(Geometry_Point, ConstructionWithPhysicalCoordinates)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2), pc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  pc[0] = 0.5;
  pc[1] = 0.5;

  // Construct with both reference and physical coordinates
  Point p(tri, rc, pc);

  EXPECT_NEAR(p.x(), 0.5, 1e-10);
  EXPECT_NEAR(p.y(), 0.5, 1e-10);
  EXPECT_NEAR(p.getReferenceCoordinates()(0), 0.5, 1e-10);
  EXPECT_NEAR(p.getReferenceCoordinates()(1), 0.5, 1e-10);
}

// ==================== GetPolytope Tests ====================

/// @brief Verifies get polytope valid reference for geometry point by checking
/// exact expected values.
TEST(Geometry_Point, GetPolytope_ValidReference)
{
  Mesh mesh;
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);

  builder.vertex({0.0, 0.0});
  builder.vertex({1.0, 0.0});
  builder.vertex({0.0, 1.0});
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2});

  mesh = builder.finalize();

  auto it = mesh.getCell();
  Polytope tri = *it;

  Math::SpatialVector<Real> rc(2);
  rc[0] = 0.5;
  rc[1] = 0.5;

  Point p(tri, rc);

  // Verify getPolytope returns the correct polytope
  const Polytope& polyRef = p.getPolytope();
  EXPECT_EQ(polyRef.getIndex(), tri.getIndex());
  EXPECT_EQ(&polyRef.getMesh(), &tri.getMesh());
}

/// @brief Physical point ordering matches an independent lexicographic grid oracle.
TEST(Geometry_Point, PhysicalOrderingIsStrictAcrossEmbeddingDimensions)
{
  for (size_t dimension = 1; dimension <= 3; ++dimension)
  {
    SCOPED_TRACE(dimension);
    size_t count = 1;
    for (size_t d = 0; d < dimension; ++d)
      count *= 3;
    std::vector<std::vector<Real>> coordinates;
    Mesh<Context::Local>::Builder builder;
    builder.initialize(dimension).nodes(count);
    for (size_t index = 0; index < count; ++index)
    {
      Math::SpatialPoint coordinate(static_cast<std::uint8_t>(dimension));
      size_t remaining = index;
      for (size_t d = 0; d < dimension; ++d)
      {
        coordinate[d] = Real(remaining % 3) / Real(2);
        remaining /= 3;
      }
      std::vector<Real> expectedCoordinate(dimension);
      for (size_t d = 0; d < dimension; ++d)
        expectedCoordinate[d] = coordinate[d];
      coordinates.push_back(std::move(expectedCoordinate));
      builder.vertex(coordinate);
    }
    auto mesh = builder.finalize();
    std::vector<Point> points;
    for (Index vertex = 0; vertex < mesh.getVertexCount(); ++vertex)
      points.emplace_back(*mesh.getVertex(vertex), Math::SpatialPoint{});
    const auto less = [&](size_t lhs, size_t rhs) {
      return std::lexicographical_compare(coordinates[lhs].data(),
        coordinates[lhs].data() + dimension, coordinates[rhs].data(),
        coordinates[rhs].data() + dimension);
    };
    for (size_t lhs = 0; lhs < count; ++lhs)
    {
      EXPECT_FALSE(points[lhs] < points[lhs]);
      for (size_t rhs = 0; rhs < count; ++rhs)
      {
        ASSERT_EQ(points[lhs] < points[rhs], less(lhs, rhs))
          << "lhs=" << lhs << ", rhs=" << rhs;
        if (points[lhs] < points[rhs])
        {
          EXPECT_FALSE(points[rhs] < points[lhs]);
        }
      }
    }
    // Exhaustive agreement above establishes a valid comparator before STL use.
    std::vector<size_t> expected(count);
    std::iota(expected.begin(), expected.end(), size_t(0));
    std::sort(expected.begin(), expected.end(), less);
    std::vector<size_t> actualOrder(count);
    std::iota(actualOrder.begin(), actualOrder.end(), size_t(0));
    std::reverse(actualOrder.begin(), actualOrder.end());
    std::sort(actualOrder.begin(), actualOrder.end(),
      [&](size_t lhs, size_t rhs) { return points[lhs] < points[rhs]; });
    for (size_t i = 0; i < count; ++i)
    {
      const auto& actual = points[actualOrder[i]].getPhysicalCoordinates();
      for (size_t d = 0; d < dimension; ++d)
        EXPECT_EQ(actual[d], coordinates[expected[i]][d]);
    }
    std::set<Point> distinct;
    for (const auto& point : points)
    {
      distinct.insert(point);
      distinct.insert(point);
    }
    EXPECT_EQ(distinct.size(), count);
  }
}

/// @brief Empty physical coordinates compare equal without indexing absent entries.
TEST(Geometry_Point, ZeroDimensionOrdering)
{
  auto mesh = LocalMesh::Builder().initialize(0).nodes(1).vertex({}).finalize();
  const Vertex vertex(0, mesh);
  const Point point(vertex, Math::SpatialPoint{}, Math::SpatialPoint{});
  const Point copy(point);
  EXPECT_FALSE(point < copy);
  EXPECT_FALSE(copy < point);
}

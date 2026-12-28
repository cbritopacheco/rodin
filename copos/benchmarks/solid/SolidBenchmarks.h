/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_SOLID_SOLIDBENCHMARKS_H
#define COPOS_BENCHMARKS_SOLID_SOLIDBENCHMARKS_H

/**
 * @file SolidBenchmarks.h
 * @brief Geometries and laws of the published problems of nearly incompressible solids.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/Solid.h>

#include "../Box.h"
#include "Copos/Run/Mesh.h"

namespace Copos::Benchmarks
{
  /**
   * @brief Compressible solid of the Cook membrane of Pelteret and McBride,
   * @f$ W = \frac{\mu}{2} (J^{-2/3} I_1 - 3) + \frac{\kappa}{4} (J^2 - 1 - 2 \ln J) @f$.
   */
  class IsochoricNeoHookean final
    : public Rodin::Solid::HyperElasticLaw<IsochoricNeoHookean>
  {
    public:
      using Real = Rodin::Real;
      using Matrix = Rodin::Math::SpatialMatrix<Real>;

      /**
       * @brief Builds the law.
       * @param[in] mu Shear modulus.
       * @param[in] kappa Bulk modulus.
       */
      IsochoricNeoHookean(Real mu, Real kappa)
        : m_mu(mu),
          m_kappa(kappa)
      {}

      /// @brief Prepares the law at a point.
      IsochoricNeoHookean& setConstitutivePoint(
        const Rodin::Solid::ConstitutivePoint& point)
      {
        m_state = point.getKinematicState();
        const Matrix& F = m_state->getDeformationGradient();
        // In the plane the third stretch is one.
        m_trace = F.dot(F) + (F.rows() == 2 ? 1 : 0);
        m_scale = m_mu * std::pow(m_state->getJacobian(), -2.0 / 3);
        return *this;
      }

      /// @brief Returns the kinematics of the prepared point.
      const Rodin::Solid::KinematicState& getKinematicState() const
      {
        return *m_state;
      }

      /// @brief Returns the energy per reference volume.
      Real getStrainEnergyDensity() const
      {
        const Real J = m_state->getJacobian();
        return 0.5 * (m_scale * m_trace - 3 * m_mu) +
          0.25 * m_kappa * (J * J - 1 - 2 * std::log(J));
      }

      /// @brief Computes the first Piola-Kirchhoff stress.
      void getFirstPiolaKirchhoffStress(Matrix& P) const
      {
        const Real J = m_state->getJacobian();
        const Matrix& G = m_state->getDeformationGradientInverseTranspose();
        P = m_scale * m_state->getDeformationGradient();
        P += (0.5 * m_kappa * (J * J - 1) - m_scale * m_trace / 3) * G;
      }

      /// @brief Computes the change of the first Piola-Kirchhoff stress.
      void getMaterialTangent(Matrix& dP, const Matrix& dF) const
      {
        const Real J = m_state->getJacobian();
        const Matrix& F = m_state->getDeformationGradient();
        const Matrix& G = m_state->getDeformationGradientInverseTranspose();
        const Real volume = G.dot(dF);
        dP = m_scale * dF;
        dP += (-2.0 / 3 * m_scale * volume) * F;
        dP += (2.0 / 3 * m_scale * (volume * m_trace / 3 - F.dot(dF)) +
                m_kappa * J * J * volume) *
          G;
        dP += (m_scale * m_trace / 3 - 0.5 * m_kappa * (J * J - 1)) *
          (G * dF.transpose() * G);
      }

    private:
      Real m_mu, m_kappa;
      Rodin::Optional<Rodin::Solid::KinematicState> m_state;
      Real m_trace = 0, m_scale = 0;
  };

  /**
   * @brief Value of a field at the vertex nearest to a position.
   * @param[in] field Field.
   * @param[in] position Position.
   */
  template <class Field>
  auto getVertexValue(const Field& field, const Rodin::Math::SpatialPoint& position)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    const auto& mesh = field.getFiniteElementSpace().getMesh();
    Real nearest = std::numeric_limits<Real>::infinity();
    Index cell = 0;
    size_t corner = 0;
    for (auto it = mesh.getCell(); it; ++it)
    {
      const auto& vertices = it->getVertices();
      for (size_t i = 0; i < size_t(vertices.size()); ++i)
      {
        const Real distance = (mesh.getVertexCoordinates(vertices[i]) - position).norm();
        if (distance < nearest)
        {
          nearest = distance;
          cell = it->getIndex();
          corner = i;
        }
      }
    }
    const auto polytope = mesh.getPolytope(mesh.getDimension(), cell);
    const Point point(
      *polytope, Polytope::Traits(polytope->getGeometry()).getVertex(corner));
    return field.getValue(point);
  }

  /**
   * @brief Tapered panel of Cook, clamped on the left and sheared on the right.
   *
   * Its corners are (0, 0), (48, 44), (48, 60) and (0, 44).
   *
   * @param[in] n Cells along each side.
   * @return Mesh with the attributes of @ref getFace: the first axis goes from the clamp
   *         to the load.
   */
  inline MeshType makeCookMembrane(size_t n)
  {
    using Rodin::Real;
    constexpr Real Length = 48, Clamp = 44, Load = 16;
    auto mesh = makeUnitBox<2>(n);
    for (Rodin::Index i = 0; i < mesh.getVertexCount(); ++i)
    {
      const auto r = mesh.getVertexCoordinates(i);
      mesh.setVertexCoordinates(i,
        Rodin::Math::SpatialPoint{
          Length * r(0), Clamp * r(0) + r(1) * (Clamp + (Load - Clamp) * r(0))});
    }
    mesh.flush();
    return mesh;
  }

  /// @brief Truncated ellipsoid of revolution, a ventricle at rest (mm).
  struct Ellipsoid
  {
    static constexpr Rodin::Real InnerRadius = 7, InnerLength = 17;
    static constexpr Rodin::Real Thickness = 3;
    static constexpr Rodin::Real Base = 5; ///< Height of the flat base.

    /// @brief Labels of the faces.
    enum Labels : Rodin::Geometry::Attribute
    {
      Endocardium = 1,
      Epicardium,
      BaseRing,
      Symmetry
    };
  };

  /**
   * @brief A quarter of the ellipsoid, between the planes x = 0 and y = 0.
   *
   * The sheet over the endocardium is a sector of triangles with its corner at the apex:
   * the ring k has k + 1 vertices. Through the wall each triangle is a column of prisms,
   * cut into tetrahedra with the order of the vertices so that neighbours match.
   *
   * @param[in] rings Rings from the apex to the base.
   * @param[in] layers Layers through the wall.
   * @return Mesh with the labels of @ref Ellipsoid.
   */
  inline MeshType makeEllipsoid(size_t rings, size_t layers)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    constexpr Real QuarterTurn = std::numbers::pi / 2;

    const auto getNumber = [](
                             size_t ring, size_t i) { return ring * (ring + 1) / 2 + i; };
    const size_t sheet = getNumber(rings + 1, 0);
    std::vector<Math::SpatialPoint> vertices;
    for (size_t layer = 0; layer <= layers; ++layer)
    {
      const Real depth = Ellipsoid::Thickness * layer / layers;
      const Real radius = Ellipsoid::InnerRadius + depth;
      const Real length = Ellipsoid::InnerLength + depth;
      const Real opening = std::numbers::pi - std::acos(Ellipsoid::Base / length);
      for (size_t ring = 0; ring <= rings; ++ring)
      {
        const Real angle = opening * ring / rings;
        for (size_t i = 0; i <= ring; ++i)
        {
          const Real turn = ring > 0 ? QuarterTurn * i / ring : 0;
          vertices.push_back(Math::SpatialPoint{radius * std::sin(angle) * std::cos(turn),
            radius * std::sin(angle) * std::sin(turn), -length * std::cos(angle)});
        }
      }
    }

    LocalMesh::Builder build;
    build.initialize(3).nodes(vertices.size());
    build.reserve(3, 3 * layers * rings * rings);
    for (const auto& vertex : vertices)
      build.vertex(vertex);
    const auto addColumn = [&](std::array<Index, 3> base) {
      std::ranges::sort(base);
      const auto [a, b, c] = base;
      for (size_t layer = 0; layer < layers; ++layer)
      {
        const Index low = layer * sheet, high = low + sheet;
        for (std::array cell : {std::array{low + a, low + b, low + c, high + c},
               std::array{low + a, low + b, high + c, high + b},
               std::array{low + a, high + b, high + c, high + a}})
        {
          Eigen::Matrix3d edges;
          for (int i = 0; i < 3; ++i)
          {
            for (int j = 0; j < 3; ++j)
              edges(i, j) = vertices[cell[j + 1]](i) - vertices[cell[0]](i);
          }
          if (edges.determinant() < 0)
            std::swap(cell[0], cell[1]);
          build.polytope(
            Polytope::Type::Tetrahedron, {cell[0], cell[1], cell[2], cell[3]});
        }
      }
    };
    for (size_t ring = 0; ring < rings; ++ring)
    {
      for (size_t i = 0; i <= ring; ++i)
      {
        addColumn(
          {getNumber(ring, i), getNumber(ring + 1, i), getNumber(ring + 1, i + 1)});
        if (i < ring)
        {
          addColumn(
            {getNumber(ring, i), getNumber(ring, i + 1), getNumber(ring + 1, i + 1)});
        }
      }
    }
    MeshType mesh = build.finalize();
    Run::computeConnectivity(mesh);

    constexpr Real Flat = 1e-9;
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto& corners = it->getVertices();
      const auto all = [&](const auto& test) {
        return std::all_of(corners.begin(), corners.end(), test);
      };
      Attribute label = Ellipsoid::Symmetry;
      if (all([&](Index v) { return size_t(v) < sheet; }))
        label = Ellipsoid::Endocardium;
      else if (all([&](Index v) { return size_t(v) >= layers * sheet; }))
        label = Ellipsoid::Epicardium;
      else if (all([&](Index v) {
                 return std::abs(vertices[v](2) - Ellipsoid::Base) < Flat;
               }))
        label = Ellipsoid::BaseRing;
      mesh.setAttribute({2, it->getIndex()}, label);
    }
    return mesh;
  }
}

#endif

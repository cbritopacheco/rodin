/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Interface.h
 * @brief Twins of the interface between the meshes of the fluid and of the wall.
 *
 * Both meshes have the same faces on the interface, with another numbering.
 */
#ifndef COPOS_CORONARY_INTERFACE_H
#define COPOS_CORONARY_INTERFACE_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

namespace Copos::Coronary
{
  /**
   * @brief Finds the twin of each point in another set of points.
   *
   * Two points are twins when their distance is below a millionth of the diagonal of
   * the box of the candidates. This is far below the size of a face and far above the
   * rounding of the coordinates.
   *
   * @param[in] points Points in space.
   * @param[in] candidates Points where the twins are searched.
   * @return Index of the nearest twin of each point, empty when it has none.
   */
  inline std::vector<Rodin::Optional<std::size_t>> matchPoints(
    const std::vector<Rodin::Math::SpatialPoint>& points,
    const std::vector<Rodin::Math::SpatialPoint>& candidates)
  {
    using Rodin::Real;
    constexpr Real RelativeTolerance = 1.0e-6;
    constexpr Real SmallestTolerance = 1.0e-12;

    std::array<Real, 3> lower, upper;
    lower.fill(std::numeric_limits<Real>::max());
    upper.fill(std::numeric_limits<Real>::lowest());
    for (const auto& x : candidates)
    {
      for (Rodin::Index i = 0; i < 3; ++i)
      {
        lower[i] = std::min(lower[i], x(i));
        upper[i] = std::max(upper[i], x(i));
      }
    }
    const Real tolerance = std::max(SmallestTolerance,
      RelativeTolerance *
        std::hypot(upper[0] - lower[0], upper[1] - lower[1], upper[2] - lower[2]));

    // The boxes of this grid are as wide as the tolerance, so the twin of a point is
    // in its box or in one of the neighbours.
    using Box = std::array<long long, 3>;
    const auto boxOf = [&](const Rodin::Math::SpatialPoint& x) {
      Box box;
      for (Rodin::Index i = 0; i < 3; ++i)
        box[i] = static_cast<long long>(std::floor(x(i) / tolerance));
      return box;
    };
    std::map<Box, std::vector<std::size_t>> grid;
    for (std::size_t k = 0; k < candidates.size(); ++k)
      grid[boxOf(candidates[k])].push_back(k);

    std::vector<Rodin::Optional<std::size_t>> twins(points.size());
    for (std::size_t k = 0; k < points.size(); ++k)
    {
      Real nearest = tolerance;
      const Box center = boxOf(points[k]);
      for (int neighbour = 0; neighbour < 27; ++neighbour)
      {
        const auto found = grid.find({center[0] + neighbour / 9 - 1,
          center[1] + neighbour / 3 % 3 - 1, center[2] + neighbour % 3 - 1});
        if (found == grid.end())
          continue;
        for (const std::size_t candidate : found->second)
        {
          const Real distance = (candidates[candidate] - points[k]).norm();
          if (distance <= nearest)
          {
            nearest = distance;
            twins[k] = candidate;
          }
        }
      }
    }
    return twins;
  }

  /// @brief Triangle of the other mesh that coincides with a triangle.
  struct FaceTwin
  {
    Rodin::Index face; ///< Index of the twin.
    std::array<std::size_t, 3> vertices; ///< Place in the twin of each vertex.
  };

  /// @brief Twin of each face of the interface, from one mesh to the other.
  struct FaceTwins
  {
    std::unordered_map<Rodin::Index, FaceTwin> fluidToSolid;
    std::unordered_map<Rodin::Index, FaceTwin> solidToFluid;
  };

  /**
   * @brief Pairs the triangles of the interface by their centres and their vertices.
   * @tparam MeshType Type of the meshes. This process must hold the whole interface.
   * @param[in] fluid Mesh of the fluid, in the reference position.
   * @param[in] fluidLabel Label of the interface in the mesh of the fluid.
   * @param[in] solid Mesh of the wall, in the reference position.
   * @param[in] solidLabel Label of the interface in the mesh of the wall.
   * @return Twins of the faces. A face of the fluid without twin throws.
   */
  template <class MeshType>
  FaceTwins matchFaces(const MeshType& fluid, Rodin::Geometry::Attribute fluidLabel,
    const MeshType& solid, Rodin::Geometry::Attribute solidLabel)
  {
    using Rodin::Index;
    using Triangle = std::array<Rodin::Math::SpatialPoint, 3>;
    struct Surface
    {
      std::vector<Index> faces;
      std::vector<Triangle> triangles;
      std::vector<Rodin::Math::SpatialPoint> centers;
    };
    const auto surfaceOf = [](const MeshType& mesh, Rodin::Geometry::Attribute label) {
      Surface surface;
      for (auto it = mesh.getBoundary(); it; ++it)
      {
        if (it->getAttribute() != label)
          continue;
        const auto& vertices = it->getVertices();
        if (vertices.size() != 3)
          throw std::runtime_error("The interface has a face that is not a triangle.");
        Triangle x;
        for (std::size_t i = 0; i < 3; ++i)
          x[i] = mesh.getVertexCoordinates(vertices[i]);
        surface.faces.push_back(it->getIndex());
        surface.centers.push_back((x[0] + x[1] + x[2]) / Rodin::Real(3));
        surface.triangles.push_back(std::move(x));
      }
      return surface;
    };
    const Surface wet = surfaceOf(fluid, fluidLabel);
    const Surface wall = surfaceOf(solid, solidLabel);
    const auto match = matchPoints(wet.centers, wall.centers);

    const auto unmatched = std::count(match.begin(), match.end(), std::nullopt);
    if (unmatched > 0)
    {
      throw std::runtime_error(std::to_string(unmatched) + " of " +
        std::to_string(match.size()) +
        " faces of the interface of the fluid have no twin among the " +
        std::to_string(wall.faces.size()) +
        " of the wall. The label of the interface is wrong, or the meshes do not "
        "coincide there.");
    }

    FaceTwins twins;
    for (std::size_t k = 0; k < match.size(); ++k)
    {
      FaceTwin toSolid{wall.faces[*match[k]], {}}, toFluid{wet.faces[k], {}};
      for (std::size_t i = 0; i < 3; ++i)
      {
        const auto distance = [&](const Rodin::Math::SpatialPoint& x) {
          return (x - wet.triangles[k][i]).norm();
        };
        const auto& candidates = wall.triangles[*match[k]];
        const std::size_t j =
          std::ranges::min_element(candidates, {}, distance) - candidates.begin();
        toSolid.vertices[i] = j;
        toFluid.vertices[j] = i;
      }
      twins.fluidToSolid.emplace(wet.faces[k], toSolid);
      twins.solidToFluid.emplace(toSolid.face, toFluid);
    }
    return twins;
  }

  /**
   * @brief Finds a point of the interface on the twin face of the other mesh.
   *
   * The two points are the same particle of the interface: they have the same
   * barycentric coordinates with respect to the pairs of vertices. The positions in
   * space do not matter, so each mesh can have its own displacement.
   *
   * @tparam MeshType Type of the mesh.
   * @param[in] p Point on a face of the interface.
   * @param[in] mesh The other mesh.
   * @param[in] twins Twins of the faces, from the mesh of the point to the other one.
   * @return Point on the twin face.
   */
  template <class MeshType>
  Rodin::Geometry::Point movePointToTwin(const Rodin::Geometry::Point& p,
    const MeshType& mesh, const std::unordered_map<Rodin::Index, FaceTwin>& twins)
  {
    const auto found = twins.find(p.getPolytope().getIndex());
    if (found == twins.end())
      throw std::runtime_error("The point is not on a face of the interface.");
    const auto& [face, vertices] = found->second;
    const auto& x = p.getReferenceCoordinates();
    std::array<Rodin::Real, 3> barycentric;
    barycentric[vertices[0]] = 1 - x(0) - x(1);
    barycentric[vertices[1]] = x(0);
    barycentric[vertices[2]] = x(1);
    return Rodin::Geometry::Point(
      *mesh.getFace(face), Rodin::Math::SpatialPoint{{barycentric[1], barycentric[2]}});
  }

  /**
   * @brief Computes the area of a triangle after a displacement over its area before.
   * @tparam Displacement Vector field of PETSc of degree one.
   * @param[in] p Point on a triangle of the mesh of the displacement, with the vertices
   *            in the position before.
   * @param[in] displacement Displacement of the vertices.
   * @return Ratio of the areas, one for a triangle without area.
   */
  template <class Displacement>
  Rodin::Real getArealStretch(
    const Rodin::Geometry::Point& p, const Displacement& displacement)
  {
    using Rodin::Real;
    using Triangle = std::array<Rodin::Math::SpatialPoint, 3>;
    const auto areaOf = [](const Triangle& x) -> Real {
      const Rodin::Math::SpatialPoint e1 = x[1] - x[0];
      const Rodin::Math::SpatialPoint e2 = x[2] - x[0];
      const Real nx = e1(1) * e2(2) - e1(2) * e2(1);
      const Real ny = e1(2) * e2(0) - e1(0) * e2(2);
      const Real nz = e1(0) * e2(1) - e1(1) * e2(0);
      return 0.5 * std::sqrt(nx * nx + ny * ny + nz * nz);
    };
    const auto& space = displacement.getFiniteElementSpace();
    const auto& vertices = p.getPolytope().getVertices();
    Triangle before, after;
    for (std::size_t i = 0; i < 3; ++i)
    {
      before[i] = space.getMesh().getVertexCoordinates(vertices[i]);
      after[i] = before[i];
      for (Rodin::Index c = 0; c < 3; ++c)
        after[i](c) += displacement[space.getGlobalIndex({0, vertices[i]}, c)];
    }
    const Real area = areaOf(before);
    return (area > 0.0) ? areaOf(after) / area : 1.0;
  }

  /**
   * @brief Young modulus of an isotropic material at small strains.
   * @param[in] shear Shear modulus (Pa).
   * @param[in] bulk Bulk modulus (Pa).
   * @return Young modulus (Pa).
   */
  inline Rodin::Real getYoungModulus(Rodin::Real shear, Rodin::Real bulk)
  {
    return 9.0 * bulk * shear / (3.0 * bulk + shear);
  }

  /**
   * @brief Collects the vertices of the boundary faces that have one of two labels.
   * @tparam MeshType Type of the mesh.
   * @param[in] mesh Mesh. A distributed one gives the faces that the process owns.
   * @param[in] a First label.
   * @param[in] b Second label.
   * @return Indices of the vertices.
   */
  template <class MeshType>
  std::unordered_set<Rodin::Index> getSurfaceVertices(
    const MeshType& mesh, Rodin::Geometry::Attribute a, Rodin::Geometry::Attribute b)
  {
    std::unordered_set<Rodin::Index> vertices;
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto label = it->getAttribute();
      if (label != a && label != b)
        continue;
      for (const auto& vertex : it->getVertices())
        vertices.insert(vertex);
    }
    return vertices;
  }

  /// @brief Labels of the interface of a mesh: its coupled part and its clamped ring.
  struct InterfaceLabels
  {
    Rodin::Geometry::Attribute coupled;
    Rodin::Geometry::Attribute ring;
  };

  /**
   * @brief Pairs the vertices of the interface by their positions.
   * @tparam MeshType Type of the meshes. This process must hold the whole interface.
   * @param[in] fluid Mesh of the fluid, in the reference position.
   * @param[in] fluidLabels Labels of the interface in the mesh of the fluid.
   * @param[in] solid Mesh of the wall, in the reference position.
   * @param[in] solidLabels Labels of the interface in the mesh of the wall.
   * @return Pairs of a vertex of the fluid and its twin of the wall. A vertex without
   *         twin throws.
   */
  template <class MeshType>
  std::vector<std::pair<Rodin::Index, Rodin::Index>> matchVertices(const MeshType& fluid,
    const InterfaceLabels& fluidLabels, const MeshType& solid,
    const InterfaceLabels& solidLabels)
  {
    struct Surface
    {
      std::vector<Rodin::Index> vertices;
      std::vector<Rodin::Math::SpatialPoint> positions;
    };
    const auto surfaceOf = [](const MeshType& mesh, const InterfaceLabels& labels) {
      Surface surface;
      for (const Rodin::Index v : getSurfaceVertices(mesh, labels.coupled, labels.ring))
      {
        surface.vertices.push_back(v);
        surface.positions.push_back(mesh.getVertexCoordinates(v));
      }
      return surface;
    };
    const Surface wet = surfaceOf(fluid, fluidLabels);
    const Surface wall = surfaceOf(solid, solidLabels);
    const auto match = matchPoints(wet.positions, wall.positions);
    if (wet.vertices.size() != wall.vertices.size() ||
      std::count(match.begin(), match.end(), std::nullopt) > 0)
    {
      throw std::runtime_error("The " + std::to_string(wet.vertices.size()) +
        " vertices of the interface of the fluid do not coincide with the " +
        std::to_string(wall.vertices.size()) + " of the wall.");
    }

    std::vector<std::pair<Rodin::Index, Rodin::Index>> pairs;
    for (std::size_t k = 0; k < match.size(); ++k)
      pairs.emplace_back(wet.vertices[k], wall.vertices[*match[k]]);
    return pairs;
  }

  /**
   * @brief Copies the values of the nodes of the interface from one mesh to the other,
   *        in a program with one process.
   *
   * The fields are vector fields of degree one. InterfaceScatter does the same between
   * distributed meshes.
   */
  class InterfacePairs
  {
    public:
      /**
       * @brief Pairs the vertices of the interface, with the meshes in the reference
       *        position.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @param[in] solid Any field of the space of the wall.
       * @param[in] solidLabels Labels of the interface in the mesh of the wall.
       * @param[in] fluid Any field of the space of the fluid.
       * @param[in] fluidLabels Labels of the interface in the mesh of the fluid.
       */
      template <class SolidField, class FluidField>
      InterfacePairs(const SolidField& solid, const InterfaceLabels& solidLabels,
        const FluidField& fluid, const InterfaceLabels& fluidLabels)
      {
        const auto& solidSpace = solid.getFiniteElementSpace();
        const auto& fluidSpace = fluid.getFiniteElementSpace();
        for (const auto& [wet, dry] : matchVertices(
               fluidSpace.getMesh(), fluidLabels, solidSpace.getMesh(), solidLabels))
          for (Rodin::Index c = 0; c < 3; ++c)
            m_rows.emplace_back(fluidSpace.getGlobalIndex({0, wet}, c),
              solidSpace.getGlobalIndex({0, dry}, c));
      }

      /**
       * @brief Copies the values of the wall to the fluid.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @param[in] solid Field of the wall.
       * @param[in,out] fluid Field of the fluid. It keeps its values outside the
       *                interface.
       */
      template <class SolidField, class FluidField>
      void copyToFluid(const SolidField& solid, FluidField& fluid) const
      {
        for (const auto& [wet, dry] : m_rows)
          fluid[wet] = solid[dry];
        solid.flush();
        fluid.flush();
      }

      /**
       * @brief Copies the values of the fluid to the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @param[in] fluid Field of the fluid.
       * @param[in,out] solid Field of the wall. It keeps its values outside the
       *                interface.
       */
      template <class FluidField, class SolidField>
      void copyToSolid(const FluidField& fluid, SolidField& solid) const
      {
        for (const auto& [wet, dry] : m_rows)
          solid[dry] = fluid[wet];
        fluid.flush();
        solid.flush();
      }

      /// @brief Returns the number of pairs of vertices.
      std::size_t getSize() const
      {
        return m_rows.size() / 3;
      }

    private:
      /// Degree of freedom of the fluid and its twin of the wall.
      std::vector<std::pair<Rodin::Index, Rodin::Index>> m_rows;
  };
}

#endif

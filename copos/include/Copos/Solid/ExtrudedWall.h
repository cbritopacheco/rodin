/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExtrudedWall.h
 * @brief Mesh of a wall of constant thickness around the mesh of its lumen.
 */
#ifndef COPOS_SOLID_EXTRUDEDWALL_H
#define COPOS_SOLID_EXTRUDEDWALL_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

#include "Copos/Run/Mesh.h"

namespace Copos::Solid
{
  /// @brief Labels of the faces that extrudeWall() adds.
  struct ExtrudedWallLabels
  {
    Rodin::Geometry::Attribute outer; ///< Outer face.
    Rodin::Geometry::Attribute rim; ///< Sides, over the edges of the surface.
  };

  /**
   * @brief Builds the wall around some faces of the boundary of a mesh.
   *
   * Each vertex moves along the mean of the normals of its faces, weighted by their angle
   * at the vertex. So the way the surface is cut in triangles does not matter, and the
   * thickness is the given one where the surface is flat. Each triangle gives
   * one prism per layer, and each prism three tetrahedra. Its vertices are taken in the
   * order of their numbers, so two neighbours cut their common side along the same
   * diagonal.
   *
   * In a crease with a radius below the thickness the normals cross and the cells would
   * turn inside out. There the wall is thinner, just enough to keep the cells.
   *
   * @param[in] lumen Mesh of the fluid, with tetrahedra and its incidences.
   * @param[in] labels Labels of the faces that carry the wall. The inner faces keep them.
   * @param[in] added Labels of the other faces of the wall.
   * @param[in] thickness Thickness (m).
   * @param[in] layers Number of layers of cells.
   * @return Mesh of the wall with its incidences.
   */
  inline Run::LocalMesh extrudeWall(const Run::LocalMesh& lumen,
    const Rodin::FlatSet<Rodin::Geometry::Attribute>& labels,
    const ExtrudedWallLabels& added, Rodin::Real thickness, std::size_t layers)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    using Vector = Math::SpatialPoint;
    const auto cross = [](const Vector& a, const Vector& b) {
      return Vector{{a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2),
        a(0) * b(1) - a(1) * b(0)}};
    };

    // Vertices of the surface with new numbers, and its triangles.
    struct Face
    {
      std::array<Index, 3> vertices;
      Attribute label;
      Vector normal; // outward, with a length of twice the area
    };
    std::vector<Face> faces;
    std::vector<Vector> positions, normals;
    std::unordered_map<Index, Index> numbers;
    for (auto it = lumen.getBoundary(); it; ++it)
    {
      const auto label = it->getAttribute();
      if (!label || !labels.contains(*label))
        continue;
      Face face{{}, *label, Vector{{0, 0, 0}}};
      Vector center{{0, 0, 0}};
      for (std::size_t i = 0; i < 3; ++i)
      {
        const Index vertex = it->getVertices()[i];
        const auto [number, isNew] = numbers.try_emplace(vertex, positions.size());
        if (isNew)
        {
          positions.push_back(lumen.getVertexCoordinates(vertex));
          normals.push_back(Vector{{0, 0, 0}});
        }
        face.vertices[i] = number->second;
        center += positions[number->second] / Real(3);
      }
      Vector normal = cross(positions[face.vertices[1]] - positions[face.vertices[0]],
        positions[face.vertices[2]] - positions[face.vertices[0]]);
      const auto cell =
        lumen.getConnectivity().getIncidence({2, 3}, it->getIndex()).at(0);
      Vector inside{{0, 0, 0}};
      for (const Index vertex : lumen.getPolytope(3, cell)->getVertices())
        inside += lumen.getVertexCoordinates(vertex) / Real(4);
      if (normal.dot(center - inside) < 0)
        normal *= -1;
      for (std::size_t i = 0; i < 3; ++i)
      {
        const Vector& corner = positions[face.vertices[i]];
        const Vector next = positions[face.vertices[(i + 1) % 3]] - corner;
        const Vector last = positions[face.vertices[(i + 2) % 3]] - corner;
        const Real angle = std::atan2(cross(next, last).norm(), next.dot(last));
        normals[face.vertices[i]] += angle / normal.norm() * normal;
      }
      std::ranges::sort(face.vertices);
      face.normal = normal;
      faces.push_back(face);
    }
    if (faces.empty())
      throw std::runtime_error("The mesh has no faces for the wall.");

    const std::size_t count = positions.size();
    std::vector<Real> local(count, thickness); // thickness at each vertex
    const auto getVertex = [&](Index vertex) -> Vector {
      const std::size_t i = vertex % count;
      const Real shift = local[i] * (vertex / count) / layers;
      return positions[i] + shift / normals[i].norm() * normals[i];
    };
    // Cells of a face. Each has six times the volume of the last argument of the visit,
    // positive when the cell keeps its side.
    const auto forEachCell = [&](const Face& face, const auto& visit) {
      const auto& [a, b, c] = face.vertices;
      const Vector normal =
        cross(positions[b] - positions[a], positions[c] - positions[a]);
      // Side of the triangle, in the order of the numbers, that looks outwards.
      const Real side = normal.dot(face.normal) > 0 ? 1 : -1;
      for (std::size_t layer = 0; layer < layers; ++layer)
      {
        const Index low = layer * count, high = low + count;
        for (std::array cell : {std::array{low + a, low + b, low + c, high + c},
               std::array{low + a, low + b, high + c, high + b},
               std::array{low + a, high + b, high + c, high + a}})
        {
          const Vector origin = getVertex(cell[0]);
          const Real volume =
            cross(getVertex(cell[1]) - origin, getVertex(cell[2]) - origin)
              .dot(getVertex(cell[3]) - origin);
          if (side < 0)
            std::swap(cell[0], cell[1]);
          visit(cell, normal.norm(), side * volume);
        }
      }
    };

    constexpr Real SmallestCell = 0.1; // over the volume that a flat wall gives
    constexpr Real Thinning = 0.8; // of the vertices of a cell that is too small
    constexpr std::size_t MaxSweeps = 50;
    for (std::size_t sweep = 0;; ++sweep)
    {
      std::unordered_set<Index> folded;
      for (const Face& face : faces)
      {
        const auto& [a, b, c] = face.vertices;
        const Real thinnest = std::min({local[a], local[b], local[c]});
        forEachCell(face, [&](const auto&, Real area, Real volume) {
          if (!(volume > SmallestCell * area * thinnest / layers))
            folded.insert(face.vertices.begin(), face.vertices.end());
        });
      }
      if (folded.empty())
        break;
      if (sweep == MaxSweeps)
        throw std::runtime_error("The surface has faces that cannot carry a wall.");
      for (const Index number : folded)
        local[number] *= Thinning;
    }

    LocalMesh::Builder build;
    build.initialize(3).nodes((layers + 1) * count).reserve(3, 3 * layers * faces.size());
    for (Index vertex = 0; vertex < (layers + 1) * count; ++vertex)
      build.vertex(getVertex(vertex));
    for (const Face& face : faces)
    {
      forEachCell(face, [&](const auto& cell, Real, Real) {
        build.polytope(Polytope::Type::Tetrahedron, {cell[0], cell[1], cell[2], cell[3]});
      });
    }
    LocalMesh wall = build.finalize();
    Run::computeConnectivity(wall);

    const auto key = [count](std::array<Index, 3> triangle) {
      std::ranges::sort(triangle);
      return (triangle[0] * count + triangle[1]) * count + triangle[2];
    };
    std::unordered_map<Index, Attribute> inner;
    for (const Face& face : faces)
      inner.emplace(key(face.vertices), face.label);
    for (auto it = wall.getBoundary(); it; ++it)
    {
      const auto& corners = it->getVertices();
      const std::array triangle{corners[0], corners[1], corners[2]};
      Attribute label = added.rim;
      if (std::ranges::all_of(triangle, [&](Index v) { return v < count; }))
        label = inner.at(key(triangle));
      else if (std::ranges::all_of(
                 triangle, [&](Index v) { return v >= layers * count; }))
        label = added.outer;
      wall.setAttribute({2, it->getIndex()}, label);
    }
    return wall;
  }
}

#endif

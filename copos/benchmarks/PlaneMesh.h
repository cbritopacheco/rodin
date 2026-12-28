/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_PLANEMESH_H
#define COPOS_BENCHMARKS_PLANEMESH_H

/**
 * @file PlaneMesh.h
 * @brief Mesh of triangles of a plane domain made of structured blocks.
 */

#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

#include "Box.h"

namespace Copos::Benchmarks
{
  /**
   * @brief Fraction of the points of a segment whose cells grow by a fixed ratio.
   * @param[in] i Number of the point.
   * @param[in] cells Cells of the segment.
   * @param[in] stretch Logarithm of the size of the last cell over the first one, more
   *            or less. It is not zero.
   * @return Value from zero to one.
   */
  inline Rodin::Real getGraded(size_t i, size_t cells, Rodin::Real stretch)
  {
    return std::expm1(stretch * Rodin::Real(i) / cells) / std::expm1(stretch);
  }

  /// @brief Builder that joins blocks by the vertices that they share.
  class PlaneMesh
  {
    public:
      /// @brief Coordinates of a vertex.
      using Position = std::array<Rodin::Real, 2>;

      /**
       * @brief Adds a grid of quadrilaterals, each one split in two triangles.
       * @tparam Function Callable that takes the column and the row of a vertex.
       * @param[in] columns Cells along the first index.
       * @param[in] rows Cells along the second index.
       * @param[in] position Gives the coordinates of the vertices of the grid.
       */
      template <class Function>
      void addBlock(size_t columns, size_t rows, const Function& position)
      {
        std::vector<Rodin::Index> grid;
        for (size_t i = 0; i <= columns; ++i)
        {
          for (size_t j = 0; j <= rows; ++j)
            grid.push_back(addVertex(position(i, j)));
        }
        for (size_t i = 0; i < columns; ++i)
        {
          for (size_t j = 0; j < rows; ++j)
          {
            const auto a = grid[i * (rows + 1) + j], b = grid[(i + 1) * (rows + 1) + j];
            const auto c = grid[(i + 1) * (rows + 1) + j + 1];
            const auto d = grid[i * (rows + 1) + j + 1];
            // The diagonals alternate, so the mesh prefers no direction.
            const bool other = (i + j) % 2 == 0;
            addCell({a, b, other ? d : c});
            addCell({other ? b : a, c, d});
          }
        }
      }

      /**
       * @brief Builds the mesh.
       * @tparam Function Callable that takes the middle point of an edge.
       * @param[in] label Gives the attribute of each edge of the boundary.
       * @return The mesh with its incidences.
       */
      template <class Function>
      MeshType build(const Function& label) const
      {
        using namespace Rodin::Geometry;
        MeshType::Builder build;
        build.initialize(2).nodes(m_vertices.size());
        for (const auto& [x, y] : m_vertices)
          build.vertex({x, y});
        build.reserve(2, m_cells.size());
        for (const auto& [a, b, c] : m_cells)
          build.polytope(Polytope::Type::Triangle, {a, b, c});
        MeshType mesh = build.finalize();
        for (size_t d = 0; d <= 2; ++d)
        {
          for (size_t dp = 0; dp <= 2; ++dp)
            mesh.getConnectivity().compute(d, dp);
        }
        for (auto it = mesh.getBoundary(); it; ++it)
          mesh.setAttribute({1, it->getIndex()}, label(getMiddle(mesh, *it)));
        return mesh;
      }

      /// @brief Middle point of an edge.
      static Position getMiddle(
        const MeshType& mesh, const Rodin::Geometry::Polytope& edge)
      {
        Position middle{0, 0};
        for (const Rodin::Index vertex : edge.getVertices())
        {
          for (size_t c = 0; c < 2; ++c)
            middle[c] += mesh.getVertexCoordinates(vertex)(c) / 2;
        }
        return middle;
      }

    private:
      Rodin::Index addVertex(const Position& x)
      {
        constexpr Rodin::Real Tolerance = 1e-9;
        const auto [entry, isNew] = m_numbers.try_emplace(
          {std::llround(x[0] / Tolerance), std::llround(x[1] / Tolerance)},
          m_vertices.size());
        if (isNew)
          m_vertices.push_back(x);
        return entry->second;
      }

      void addCell(std::array<Rodin::Index, 3> cell)
      {
        const auto& [a, b, c] = cell;
        const auto &x = m_vertices[a], &y = m_vertices[b], &z = m_vertices[c];
        if ((y[0] - x[0]) * (z[1] - x[1]) < (y[1] - x[1]) * (z[0] - x[0]))
          std::swap(cell[1], cell[2]);
        m_cells.push_back(cell);
      }

      std::map<std::array<long long, 2>, Rodin::Index> m_numbers;
      std::vector<Position> m_vertices;
      std::vector<std::array<Rodin::Index, 3>> m_cells;
  };

  /**
   * @brief Value of a field at a vertex. A position without vertex throws.
   * @tparam Field Type of the field.
   * @param[in] field Field.
   * @param[in] position Coordinates of the vertex.
   */
  template <class Field>
  auto getValueAt(const Field& field, const PlaneMesh::Position& position)
  {
    constexpr Rodin::Real Tolerance = 1e-9;
    const MeshType& mesh = field.getFiniteElementSpace().getMesh();
    for (auto v = mesh.getVertex(); v; ++v)
    {
      if (std::hypot(v->x() - position[0], v->y() - position[1]) < Tolerance)
      {
        return field.getValue(Rodin::Geometry::Point(
          *v, Rodin::Math::SpatialPoint(Rodin::Math::SpatialPoint::Zero(0))));
      }
    }
    throw std::runtime_error("No vertex of the mesh is at the position.");
  }
}

#endif

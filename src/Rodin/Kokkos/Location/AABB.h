/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_LOCATION_AABB_H
#define RODIN_KOKKOS_LOCATION_AABB_H

/**
 * @file
 * @brief Device point location and evaluation on local affine meshes.
 */

#include <bit>
#include <limits>

#include "Rodin/Kokkos/Geometry/Mesh.h"
#include "Rodin/Location/AABB.h"

namespace Rodin::Location
{
  /**
   * @brief Batched physical point location on a local resident simplicial mesh.
   *
   * The balanced box hierarchy groups consecutive cell indices. Shared points
   * select the lowest containing cell index. Only full-dimensional affine
   * simplices are supported. Construct again after changing the mesh coordinates,
   * transformations or connectivity; the mesh must outlive the queries.
   * @tparam Backend Kokkos execution backend.
   */
  template <class Backend>
  class AABB<Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>> final
  {
    using Mesh = Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>;
    using Execution = typename Mesh::ExecutionSpace;
    using Space = typename Mesh::MemorySpace;
    using Vector = Kokkos::Geometry::Vector;
    using Policy = ::Kokkos::RangePolicy<Execution, ::Kokkos::IndexType<Index>>;
    using MeshView = Kokkos::View<Geometry::MeshBase>;
    using Type = Geometry::Polytope::Type;

    struct Box
    {
      Vector lower, upper;
    };

    public:
      /// @brief Cell and reference coordinates, or an explicit miss.
      struct Result
      {
        static constexpr Index Missing = std::numeric_limits<Index>::max();
        Index cell = Missing;
        Vector reference;

        /// @returns Whether a cell contains the physical point.
        KOKKOS_INLINE_FUNCTION bool found() const
        {
          return cell != Missing;
        }
      };

      /// @brief Resident physical queries.
      using Points = ::Kokkos::View<const Vector*, Space>;

      /// @brief Resident point locations in input order.
      using Results = ::Kokkos::View<Result*, Space>;

      /**
       * @brief Builds cell bounds from the actual geometric transformations.
       * @param mesh Fixed local mesh.
       */
      explicit AABB(const Mesh& mesh)
        : m_execution(mesh.getContext().getExecutionSpace()),
          m_mesh(mesh.getView()),
          m_count(mesh.getCellCount()),
          m_first(std::bit_ceil(m_count)),
          m_boxes(::Kokkos::view_alloc(m_execution, "Rodin cell hierarchy"), 2 * m_first)
      {
        const Index d = mesh.getDimension();
        if (d != mesh.getSpaceDimension() || d == 0 || d > 3)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Point location requires full-dimensional simplices." << Alert::Raise;
        }
        const auto cells = m_mesh;
        const auto boxes = m_boxes;
        const Index first = m_first;
        const Type shape =
          d == 1 ? Type::Segment : (d == 2 ? Type::Triangle : Type::Tetrahedron);
        Index invalid = 0;
        ::Kokkos::parallel_reduce(
          "Rodin cell boxes", Policy(m_execution, 0, m_count),
          KOKKOS_LAMBDA(Index i, Index & errors) {
            const auto cell = cells.getCell(i);
            if (cell.getGeometry() != shape)
            {
              ++errors;
              return;
            }
            const auto origin = cell.getPoint(Vector(d));
            const Real det = origin.getJacobianDeterminant();
            if (!::Kokkos::isfinite(det) || det == 0)
            {
              ++errors;
              return;
            }
            Box bounds{origin.getPhysicalCoordinates(), origin.getPhysicalCoordinates()};
            for (Index a = 0; a < d; ++a)
            {
              Vector ref(d);
              ref(a) = 1;
              const auto x = cell.getPoint(ref).getPhysicalCoordinates();
              for (Index k = 0; k < d; ++k)
              {
                bounds.lower(k) = ::Kokkos::min(bounds.lower(k), x(k));
                bounds.upper(k) = ::Kokkos::max(bounds.upper(k), x(k));
              }
            }
            boxes(first + i) = bounds;
          },
          invalid);
        if (invalid)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Point location requires nonsingular affine simplices." << Alert::Raise;
        }
        for (Index level = first / 2, count = m_count; level; level /= 2)
        {
          const Index parents = (count + 1) / 2;
          ::Kokkos::parallel_for(
            "Rodin enclosing boxes", Policy(m_execution, 0, parents),
            KOKKOS_LAMBDA(Index i) {
              const Index left = 2 * (level + i);
              Box bounds = boxes(left);
              if (2 * i + 1 < count)
              {
                const Box right = boxes(left + 1);
                for (Index k = 0; k < d; ++k)
                {
                  bounds.lower(k) = ::Kokkos::min(bounds.lower(k), right.lower(k));
                  bounds.upper(k) = ::Kokkos::max(bounds.upper(k), right.upper(k));
                }
              }
              boxes(level + i) = bounds;
            });
          count = parents;
        }
      }

      /**
       * @brief Locates physical points without a host transfer.
       * @param points Resident coordinate tuples in the mesh embedding.
       * @returns Locations; outside, nonfinite and wrong-dimension queries miss.
       */
      Results locate(const Points& points) const
      {
        Results results(::Kokkos::view_alloc(m_execution, "Rodin located points"), points.extent(0));
        const auto boxes = m_boxes;
        const auto mesh = m_mesh;
        const Index first = m_first, count = m_count, d = mesh.getDimension();
        ::Kokkos::parallel_for(
          "Rodin locate points", Policy(m_execution, 0, points.extent(0)),
          KOKKOS_LAMBDA(Index i) {
            const Vector x = points(i);
            Result result;
            Index node = count && x.size() == d ? 1 : 0;
            while (node)
            {
              const Box bounds = boxes(node);
              bool inside = bounds.lower.size() == d;
              for (Index k = 0; inside && k < d; ++k)
                inside = bounds.lower(k) <= x(k) && x(k) <= bounds.upper(k);
              if (inside && node < first)
              {
                node *= 2;
                continue;
              }
              if (inside)
              {
                const auto cell = mesh.getCell(node - first);
                const auto origin = cell.getPoint(Vector(d));
                const auto inverse = origin.getJacobianInverse();
                Vector ref(d);
                Real sum = 0;
                constexpr Real tolerance = 32 * std::numeric_limits<Real>::epsilon();
                for (Index k = 0; k < d; ++k)
                {
                  for (Index a = 0; a < d; ++a)
                    ref(k) += inverse(k, a) * (x(a) - origin(a));
                  inside = inside && ref(k) >= -tolerance;
                  ref(k) = ::Kokkos::max(ref(k), Real(0));
                  sum += ref(k);
                }
                if (inside && sum <= 1 + tolerance)
                {
                  if (sum > 1)
                  {
                    for (Index k = 0; k < d; ++k)
                      ref(k) /= sum;
                  }
                  const auto mapped = cell.getPoint(ref);
                  for (Index k = 0; k < d; ++k)
                  {
                    const Real scale = ::Kokkos::max(
                      bounds.upper(k) - bounds.lower(k), ::Kokkos::abs(x(k)));
                    inside =
                      inside && ::Kokkos::abs(mapped(k) - x(k)) <= tolerance * scale;
                  }
                  if (inside)
                  {
                    result = {node - first, ref};
                    break;
                  }
                }
              }
              // Skip the visited subtree and its completed right ancestors.
              while (node & 1)
                node /= 2;
              if (node)
                ++node;
            }
            results(i) = result;
          });
        return results;
      }

      /**
       * @brief Evaluates an existing device field view at successful locations.
       * @param locations Results from this mesh.
       * @param field Device expression on the same mesh (value or derivative).
       * @param values Destination; entries for misses are left untouched.
       */
      template <class Field, class Values>
      void evaluate(
        const Results& locations, const Field& field, const Values& values) const
      {
        if (locations.extent(0) != values.extent(0))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Expected one output per location." << Alert::Raise;
        }
        const auto mesh = m_mesh;
        ::Kokkos::parallel_for(
          "Rodin evaluate located field", Policy(m_execution, 0, locations.extent(0)),
          KOKKOS_LAMBDA(Index i) {
            const auto hit = locations(i);
            if (hit.found())
              values(i) = field.getValue(mesh.getCell(hit.cell).getPoint(hit.reference));
          });
      }

    private:
      Execution m_execution;
      MeshView m_mesh;
      Index m_count, m_first;
      ::Kokkos::View<Box*, Space> m_boxes;
  };

}

#endif

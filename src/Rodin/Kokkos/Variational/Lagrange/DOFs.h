/*
 *          Copyright Jean-Baptiste KECK 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_VARIATIONAL_LAGRANGE_DOFS_H
#define RODIN_KOKKOS_VARIATIONAL_LAGRANGE_DOFS_H

/**
 * @file
 * @brief Device numbering and basis evaluation of Lagrange degrees of freedom.
 */

#include <cassert>
#include <string>

#include "Basis.h"

namespace Rodin::Kokkos::Variational::Lagrange
{
  /**
   * @brief Degrees of freedom of an H1 space of degree K on the device.
   *
   * Holds the local to global numbering of every polytope of the mesh,
   * copied from the host space, and the basis. Component @f$ r @f$ of the
   * scalar degree of freedom @f$ q @f$ has the global index @f$ q + r n @f$,
   * where @f$ n @f$ is the stride, the size of the scalar space.
   *
   * The quadratic simplices keep the closed form of QuadraticBasis, the
   * other polytopes take Basis.
   *
   * @tparam K Polynomial degree.
   * @tparam MemorySpace Kokkos memory space of the tables.
   */
  template <size_t K, class MemorySpace>
  class DOFs
  {
    public:
      /// @brief Empty tables.
      DOFs() = default;

      /**
       * @brief Copies the numbering of a scalar host space to the device.
       * @param fes Scalar host space of degree K.
       * @param execution Execution space ordering the transfers.
       */
      template <class FES, class ExecutionSpace>
      DOFs(const FES& fes, const ExecutionSpace& execution)
        : m_stride(fes.getSize()),
          m_basis(execution)
      {
        if constexpr (K == 2)
          m_quadratic = QuadraticBasis::get();
        const auto& mesh = fes.getMesh();
        assert(mesh.getDimension() < m_dofs.size());
        for (size_t d = 0; d <= mesh.getDimension(); ++d)
        {
          // Polytopes of one node count take a fixed stride, others offsets.
          const Index count = mesh.getPolytopeCount(d);
          Index uniform = count > 0 ? fes.getDOFs(d, 0).size() : 0;
          Index total = 0;
          for (Index i = 0; i < count; ++i)
          {
            const Index n = fes.getDOFs(d, i).size();
            total += n;
            if (n != uniform)
              uniform = 0;
          }
          m_counts[d] = uniform;
          m_dofs[d] = ::Kokkos::View<Index*, MemorySpace>(
            ::Kokkos::view_alloc(execution, std::string("Rodin H1 degrees of freedom")),
            total);
          auto host = ::Kokkos::create_mirror_view(m_dofs[d]);
          Index position = 0;
          for (Index i = 0; i < count; ++i)
          {
            const auto& dofs = fes.getDOFs(d, i);
            for (Index q = 0; q < static_cast<Index>(dofs.size()); ++q)
              host(position++) = dofs(q);
          }
          ::Kokkos::deep_copy(execution, m_dofs[d], host);
          if (uniform == 0)
          {
            m_offsets[d] = ::Kokkos::View<Index*, MemorySpace>(
              ::Kokkos::view_alloc(execution, std::string("Rodin H1 offsets")),
              count + 1);
            auto offsets = ::Kokkos::create_mirror_view(m_offsets[d]);
            offsets(0) = 0;
            for (Index i = 0; i < count; ++i)
              offsets(i + 1) = offsets(i) + fes.getDOFs(d, i).size();
            ::Kokkos::deep_copy(execution, m_offsets[d], offsets);
          }
        }
        execution.fence("Rodin H1 degrees of freedom transfer");
      }

      /**
       * @brief Gets the number of local degrees of freedom of a polytope.
       * @param vertices Number of vertices of a polytope.
       * @return Maximum node count over the geometries of at most
       * @p vertices vertices.
       */
      KOKKOS_INLINE_FUNCTION static constexpr Index getCapacity(Index vertices)
      {
        using Type = ::Rodin::Geometry::Polytope::Type;
        using BasisType = Basis<K, MemorySpace>;
        Index result = 1;
        if (vertices >= 2)
          result = BasisType::getCount(Type::Segment);
        if (vertices >= 3)
          result = BasisType::getCount(Type::Triangle);
        if (vertices >= 4)
        {
          result = BasisType::getCount(Type::Quadrilateral) >
              BasisType::getCount(Type::Tetrahedron)
            ? BasisType::getCount(Type::Quadrilateral)
            : BasisType::getCount(Type::Tetrahedron);
        }
        if (vertices >= 6 && BasisType::getCount(Type::Wedge) > result)
          result = BasisType::getCount(Type::Wedge);
        if (vertices >= 8 && BasisType::getCount(Type::Hexahedron) > result)
          result = BasisType::getCount(Type::Hexahedron);
        return result;
      }

      /**
       * @brief Gets the number of local degrees of freedom of a geometry.
       * @param g Reference geometry.
       * @return Number of nodes, zero for the unsupported pyramid.
       */
      KOKKOS_INLINE_FUNCTION static constexpr Index getCount(
        ::Rodin::Geometry::Polytope::Type g)
      {
        return Basis<K, MemorySpace>::getCount(g);
      }

      /// @brief Gets the offset between components. @return Scalar space size.
      KOKKOS_INLINE_FUNCTION Index getStride() const
      {
        return m_stride;
      }

      /**
       * @brief Gets the global degrees of freedom of a polytope.
       * @param polytope Polytope of the mesh.
       * @return Scalar global indices in local order.
       */
      KOKKOS_INLINE_FUNCTION ::Rodin::Kokkos::View<::Rodin::IndexVector> bind(
        const ::Rodin::Kokkos::View<::Rodin::Geometry::Polytope>& polytope) const
      {
        const Index d = polytope.getDimension();
        const Index i = polytope.getIndex();
        const Index n = m_counts[d];
        if (n > 0)
          return {m_dofs[d].data() + i * n, n};
        const Index begin = m_offsets[d](i);
        return {m_dofs[d].data() + begin, m_offsets[d](i + 1) - begin};
      }

      /// @param ip Integration point. @param q Local index. @return Basis value.
      template <class Point>
      KOKKOS_INLINE_FUNCTION Real getBasis(const Point& ip, Index q) const
      {
        if constexpr (K == 2)
        {
          if (isSimplex(ip.getPoint().getPolytope()))
            return m_quadratic.getBasis(ip, q);
        }
        return m_basis.getBasis(ip, q);
      }

      /// @param ip Integration point. @param q Local index. @return Physical gradient.
      template <class Point>
      KOKKOS_INLINE_FUNCTION Geometry::Vector getGradient(const Point& ip, Index q) const
      {
        if constexpr (K == 2)
        {
          if (isSimplex(ip.getPoint().getPolytope()))
            return m_quadratic.getGradient(ip, q);
        }
        return m_basis.getGradient(ip, q);
      }

      /// @param polytope Polytope. @param q Local index. @return Reference node.
      KOKKOS_INLINE_FUNCTION Geometry::Vector getNode(
        const ::Rodin::Kokkos::View<::Rodin::Geometry::Polytope>& polytope, Index q) const
      {
        if constexpr (K == 2)
        {
          if (isSimplex(polytope))
            return m_quadratic.getNode(polytope, q);
        }
        return m_basis.getNode(polytope, q);
      }

    private:
      /**
       * @brief Tells whether a polytope is a simplex.
       * @param polytope Device polytope.
       * @return Whether @p polytope is a point, a segment, a triangle or a
       * tetrahedron.
       */
      KOKKOS_INLINE_FUNCTION static bool isSimplex(
        const ::Rodin::Kokkos::View<::Rodin::Geometry::Polytope>& polytope)
      {
        using Type = ::Rodin::Geometry::Polytope::Type;
        const Type g = polytope.getGeometry();
        return g == Type::Point || g == Type::Segment || g == Type::Triangle ||
          g == Type::Tetrahedron;
      }

      Index m_stride = 0;
      QuadraticBasis m_quadratic;
      Basis<K, MemorySpace> m_basis;
      ::Kokkos::Array<Index, 4> m_counts = {};
      ::Kokkos::Array<::Kokkos::View<Index*, MemorySpace>, 4> m_dofs;
      ::Kokkos::Array<::Kokkos::View<Index*, MemorySpace>, 4> m_offsets;
  };
}

#endif

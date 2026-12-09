/*
 *          Copyright Jean-Baptiste KECK 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_VARIATIONAL_LAGRANGE_SPACE_H
#define RODIN_KOKKOS_VARIATIONAL_LAGRANGE_SPACE_H

/**
 * @file
 * @brief Host Lagrange spaces and their device degree-of-freedom tables.
 */

#include <cassert>
#include <memory>
#include <optional>
#include <type_traits>

#include "Rodin/Alert/Notation.h"
#include "Rodin/Kokkos/Geometry/Mesh.h"
#include "Rodin/Variational/H1/H1.h"

#include "DOFs.h"

namespace Rodin::Kokkos::Variational::Lagrange
{
  /**
   * @brief Host copy of a resident mesh with the H1 spaces of degree K built
   * on it.
   *
   * The host spaces number the degrees of freedom and answer the form
   * language queries; the scalar numbering is copied to the device.
   *
   * @tparam K Polynomial degree.
   * @tparam Backend Kokkos backend of the mesh context.
   */
  template <size_t K, class Backend>
  class Space
  {
    public:
      /// @brief Resident mesh type.
      using MeshType = ::Rodin::Geometry::Mesh<
        ::Rodin::Context::Kokkos<::Rodin::Context::Local, Backend>>;

      /// @brief Host mesh type.
      using HostMeshType = ::Rodin::Geometry::Mesh<::Rodin::Context::Local>;

      /// @brief Memory space of the device tables.
      using MemorySpace = typename MeshType::MemorySpace;

      /// @brief Scalar host space.
      using ScalarSpace = ::Rodin::Variational::H1<K, Real, HostMeshType>;

      /// @brief Vector host space.
      using VectorSpace =
        ::Rodin::Variational::H1<K, ::Rodin::Math::SpatialVector<Real>, HostMeshType>;

      /**
       * @brief Builds the host spaces and copies the numbering to the device.
       * @param mesh Resident mesh without pyramids and with the prepared
       * incidences @f$ d \to d - 1 @f$.
       * @param vdim Vector dimension, zero for a scalar space only.
       */
      Space(const MeshType& mesh, size_t vdim)
        : m_mesh(download(mesh)),
          m_scalar(std::integral_constant<size_t, K>{}, *m_mesh),
          m_dofs(m_scalar, mesh.getContext().getExecutionSpace())
      {
        if (vdim > 0)
          m_vector.emplace(std::integral_constant<size_t, K>{}, *m_mesh, vdim);
      }

      /**
       * @brief Not copyable, the host spaces referring to the held host mesh.
       * @param other Space not copied.
       */
      Space(const Space& other) = delete;

      /**
       * @brief Not copy assignable, the host spaces referring to the held host mesh.
       * @param other Space not copied.
       * @return Reference to this space.
       */
      Space& operator=(const Space& other) = delete;

      /// @brief Gets the scalar host space. @return Scalar space.
      const ScalarSpace& getScalar() const
      {
        return m_scalar;
      }

      /// @brief Gets the vector host space. @return Vector space.
      const VectorSpace& getVector() const
      {
        assert(m_vector);
        return *m_vector;
      }

      /// @brief Gets the device numbering. @return Scalar degrees of freedom.
      const DOFs<K, MemorySpace>& getDOFs() const
      {
        return m_dofs;
      }

    private:
      /**
       * @brief Copies the prepared mesh to the host for numbering, the
       * spaces built on the same unchanged mesh sharing one copy.
       * @param mesh Resident mesh.
       * @return Host copy of @p mesh.
       * @throws Alert::Exception If the mesh has pyramids or a required
       * incidence is missing or dirty.
       */
      static std::shared_ptr<const HostMeshType> download(const MeshType& mesh)
      {
        using Type = ::Rodin::Geometry::Polytope::Type;
        if (mesh.getPolytopeCount(Type::Pyramid) > 0)
        {
          Alert::Exception() << "Kokkos H1 spaces do not support pyramids."
                             << Alert::Raise;
        }
        const auto& connectivity = mesh.getConnectivity();
        for (size_t d = mesh.getDimension(); d > 0; --d)
        {
          if (!connectivity.isPrepared(d, d - 1))
          {
            Alert::Exception() << Alert::Notation::Incidence(d, d - 1)
                               << " must be prepared with mesh.getConnectivity().compute("
                               << d << ", " << d - 1
                               << ") before constructing a Kokkos H1 space."
                               << Alert::Raise;
          }
        }
        return mesh.share();
      }

      std::shared_ptr<const HostMeshType> m_mesh;
      ScalarSpace m_scalar;
      std::optional<VectorSpace> m_vector;
      DOFs<K, MemorySpace> m_dofs;
  };
}

#endif

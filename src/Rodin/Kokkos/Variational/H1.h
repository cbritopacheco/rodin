/*
 *          Copyright Jean-Baptiste KECK 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_VARIATIONAL_H1_H
#define RODIN_KOKKOS_VARIATIONAL_H1_H

/**
 * @file
 * @brief H1 Lagrange spaces on a resident Kokkos mesh.
 */

#include <functional>
#include <memory>
#include <type_traits>
#include <utility>

#include "Rodin/Variational/H1/H1.h"
#include "Rodin/Variational/H1/Div.h"
#include "Rodin/Variational/H1/Grad.h"
#include "Rodin/Variational/H1/Jacobian.h"
#include "Rodin/Variational/H1/ShapeFunction.h"

#include "Lagrange/Space.h"

namespace Rodin::Variational
{
  /**
   * @ingroup H1Specializations
   * @brief Real valued H1 Lagrange space on a resident Kokkos mesh.
   *
   * The space numbers its degrees of freedom as the host space of the same
   * degree built on Geometry::Mesh::download(), so the two share their global
   * numbering. The host space is kept for the form language queries, and
   * its numbering is copied to the device, where the basis is evaluated by
   * Rodin::Kokkos::Variational::Lagrange::DOFs.
   *
   * Every geometry but the pyramid is available on the device.
   *
   * @tparam K Polynomial degree.
   * @tparam Backend Kokkos backend of the mesh context.
   */
  template <size_t K, class Backend>
  class H1<K, Real, Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>> final
    : public FiniteElementSpace<Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>,
        H1<K, Real, Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>>>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Range type of value.
      using RangeType = ScalarType;

      /// @brief Context of the mesh.
      using ContextType = Context::Kokkos<Context::Local, Backend>;

      /// @brief Type of mesh on which the space is built.
      using MeshType = Geometry::Mesh<ContextType>;

      /// @brief Type of finite element.
      using ElementType = H1Element<K, RangeType>;

      /// @brief Parent class.
      using Parent = FiniteElementSpace<MeshType, H1<K, RangeType, MeshType>>;

      /// @brief Device degrees of freedom.
      using DOFsType =
        Rodin::Kokkos::Variational::Lagrange::DOFs<K, typename MeshType::MemorySpace>;

      /**
       * @brief Constructs the space on a resident mesh.
       * @param[in] degree Polynomial degree.
       * @param[in] mesh Mesh without pyramids and with the incidences
       * @f$ d \to d - 1 @f$ prepared. It must outlive the space.
       */
      H1([[maybe_unused]] std::integral_constant<size_t, K> degree, const MeshType& mesh)
        : m_mesh(mesh),
          m_space(std::make_shared<const SpaceType>(mesh, 0))
      {}

      /**
       * @brief Copy constructor.
       * @param[in] other Space to copy.
       */
      H1(const H1& other)
        : Parent(other),
          m_mesh(other.m_mesh),
          m_space(other.m_space)
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Space to move from.
       */
      H1(H1&& other)
        : Parent(std::move(other)),
          m_mesh(std::move(other.m_mesh)),
          m_space(std::move(other.m_space))
      {}

      /**
       * @brief Copy assignment operator.
       * @param[in] other Space to copy.
       * @return Reference to this space.
       */
      H1& operator=(const H1& other)
      {
        if (this != &other)
        {
          Parent::operator=(other);
          m_mesh = other.m_mesh;
          m_space = other.m_space;
        }
        return *this;
      }

      /**
       * @brief Move assignment operator.
       * @param[in] other Space to move from.
       * @return Reference to this space.
       */
      H1& operator=(H1&& other)
      {
        if (this != &other)
        {
          Parent::operator=(std::move(other));
          m_mesh = std::move(other.m_mesh);
          m_space = std::move(other.m_space);
        }
        return *this;
      }

      /**
       * @brief Gets the finite element of a polytope.
       * @param[in] d Dimension of the polytope.
       * @param[in] i Index of the polytope.
       * @return Element of the polytope's reference geometry.
       */
      const ElementType& getFiniteElement(size_t d, Index i) const
      {
        return m_space->getScalar().getFiniteElement(d, i);
      }

      /// @brief Gets the number of degrees of freedom. @return Size of the space.
      size_t getSize() const override
      {
        return m_space->getScalar().getSize();
      }

      /// @brief Gets the vector dimension. @return One, the space being scalar.
      size_t getVectorDimension() const override
      {
        return 1;
      }

      /// @brief Gets the underlying mesh. @return Resident mesh.
      const MeshType& getMesh() const override
      {
        return m_mesh.get();
      }

      /**
       * @brief Gets the global degrees of freedom of a polytope.
       * @param[in] d Dimension of the polytope.
       * @param[in] i Index of the polytope.
       * @return Global indices in local order.
       */
      const IndexArray& getDOFs(size_t d, Index i) const override
      {
        return m_space->getScalar().getDOFs(d, i);
      }

      /**
       * @brief Converts a local degree of freedom to its global index.
       * @param[in] idx Pair of dimension and polytope index.
       * @param[in] local Local index within the polytope.
       * @return Global index.
       */
      Index getGlobalIndex(
        const std::pair<size_t, Index>& idx, Index local) const override
      {
        return m_space->getScalar().getGlobalIndex(idx, local);
      }

      /**
       * @brief Builds the host space with the same numbering.
       * @param[in] mesh Host copy of the mesh, see Geometry::Mesh::download().
       * @return Scalar H1 space on @p mesh.
       */
      H1<K, RangeType, Geometry::Mesh<Context::Local>> download(
        const Geometry::Mesh<Context::Local>& mesh) const
      {
        return H1<K, RangeType, Geometry::Mesh<Context::Local>>(
          std::integral_constant<size_t, K>{}, mesh);
      }

      /**
       * @brief Gets the pullback of a callable on a polytope, as on the host.
       * @param[in] idx Pair of dimension and polytope index.
       * @param[in] v Callable of the physical points.
       * @return Callable of the reference coordinates.
       */
      template <class Callable>
      auto getPullback(const std::pair<size_t, Index>& idx, Callable&& v) const
      {
        using Pullback = typename H1<K, RangeType,
          Geometry::Mesh<Context::Local>>::template Pullback<Callable>;
        const auto& [d, i] = idx;
        return Pullback(*getMesh().getPolytope(d, i), std::forward<Callable>(v));
      }

      /// @brief Gets the device degrees of freedom. @return Device numbering and basis.
      const DOFsType& getDOFsView() const
      {
        return m_space->getDOFs();
      }

    private:
      using SpaceType = Rodin::Kokkos::Variational::Lagrange::Space<K, Backend>;

      std::reference_wrapper<const MeshType> m_mesh;
      std::shared_ptr<const SpaceType> m_space;
  };

  /**
   * @ingroup H1Specializations
   * @brief Vector valued H1 Lagrange space on a resident Kokkos mesh.
   *
   * The space numbers its degrees of freedom as the host vector space:
   * component @f$ r @f$ of the scalar degree of freedom @f$ q @f$ has the
   * global index @f$ q + r n @f$, where @f$ n @f$ is the size of the scalar
   * space, and the local index @f$ a\,d + r @f$ when @f$ q @f$ is the local
   * node @f$ a @f$ of a polytope and @f$ d @f$ the vector dimension.
   *
   * @tparam K Polynomial degree.
   * @tparam Backend Kokkos backend of the mesh context.
   */
  template <size_t K, class Backend>
  class H1<K, ::Rodin::Math::SpatialVector<Real>,
    Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>>
    final
    : public FiniteElementSpace<Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>,
        H1<K, ::Rodin::Math::SpatialVector<Real>,
          Geometry::Mesh<Context::Kokkos<Context::Local, Backend>>>>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Range type of value.
      using RangeType = ::Rodin::Math::SpatialVector<ScalarType>;

      /// @brief Context of the mesh.
      using ContextType = Context::Kokkos<Context::Local, Backend>;

      /// @brief Type of mesh on which the space is built.
      using MeshType = Geometry::Mesh<ContextType>;

      /// @brief Type of finite element.
      using ElementType = H1Element<K, RangeType>;

      /// @brief Parent class.
      using Parent = FiniteElementSpace<MeshType, H1<K, RangeType, MeshType>>;

      /// @brief Device degrees of freedom.
      using DOFsType =
        Rodin::Kokkos::Variational::Lagrange::DOFs<K, typename MeshType::MemorySpace>;

      /**
       * @brief Constructs the vector space on a resident mesh.
       * @param[in] degree Polynomial degree.
       * @param[in] mesh Mesh without pyramids and with the incidences
       * @f$ d \to d - 1 @f$ prepared. It must outlive the space.
       * @param[in] vdim Vector dimension, at most three.
       */
      H1([[maybe_unused]] std::integral_constant<size_t, K> degree, const MeshType& mesh,
        size_t vdim)
        : m_mesh(mesh),
          m_vdim(vdim),
          m_space(std::make_shared<const SpaceType>(mesh, vdim))
      {
        assert(vdim > 0 && vdim <= RODIN_MAXIMAL_SPACE_DIMENSION);
      }

      /**
       * @brief Copy constructor.
       * @param[in] other Space to copy.
       */
      H1(const H1& other)
        : Parent(other),
          m_mesh(other.m_mesh),
          m_vdim(other.m_vdim),
          m_space(other.m_space)
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Space to move from.
       */
      H1(H1&& other)
        : Parent(std::move(other)),
          m_mesh(std::move(other.m_mesh)),
          m_vdim(other.m_vdim),
          m_space(std::move(other.m_space))
      {}

      /**
       * @brief Copy assignment operator.
       * @param[in] other Space to copy.
       * @return Reference to this space.
       */
      H1& operator=(const H1& other)
      {
        if (this != &other)
        {
          Parent::operator=(other);
          m_mesh = other.m_mesh;
          m_vdim = other.m_vdim;
          m_space = other.m_space;
        }
        return *this;
      }

      /**
       * @brief Move assignment operator.
       * @param[in] other Space to move from.
       * @return Reference to this space.
       */
      H1& operator=(H1&& other)
      {
        if (this != &other)
        {
          Parent::operator=(std::move(other));
          m_mesh = std::move(other.m_mesh);
          m_vdim = other.m_vdim;
          m_space = std::move(other.m_space);
        }
        return *this;
      }

      /**
       * @brief Gets the finite element of a polytope.
       * @param[in] d Dimension of the polytope.
       * @param[in] i Index of the polytope.
       * @return Vector element of the polytope's reference geometry.
       */
      const ElementType& getFiniteElement(size_t d, Index i) const
      {
        return m_space->getVector().getFiniteElement(d, i);
      }

      /// @brief Gets the number of degrees of freedom. @return Size of the space.
      size_t getSize() const override
      {
        return m_space->getVector().getSize();
      }

      /// @brief Gets the vector dimension. @return Number of components.
      size_t getVectorDimension() const override
      {
        return m_vdim;
      }

      /// @brief Gets the underlying mesh. @return Resident mesh.
      const MeshType& getMesh() const override
      {
        return m_mesh.get();
      }

      /**
       * @brief Gets the global degrees of freedom of a polytope.
       * @param[in] d Dimension of the polytope.
       * @param[in] i Index of the polytope.
       * @return Global indices in local order.
       */
      const IndexArray& getDOFs(size_t d, Index i) const override
      {
        return m_space->getVector().getDOFs(d, i);
      }

      /**
       * @brief Converts a local degree of freedom to its global index.
       * @param[in] idx Pair of dimension and polytope index.
       * @param[in] local Local index within the polytope.
       * @return Global index.
       */
      Index getGlobalIndex(
        const std::pair<size_t, Index>& idx, Index local) const override
      {
        return m_space->getVector().getGlobalIndex(idx, local);
      }

      /**
       * @brief Builds the host space with the same numbering.
       * @param[in] mesh Host copy of the mesh, see Geometry::Mesh::download().
       * @return Vector H1 space on @p mesh.
       */
      H1<K, RangeType, Geometry::Mesh<Context::Local>> download(
        const Geometry::Mesh<Context::Local>& mesh) const
      {
        return H1<K, RangeType, Geometry::Mesh<Context::Local>>(
          std::integral_constant<size_t, K>{}, mesh, m_vdim);
      }

      /**
       * @brief Gets the pullback of a callable on a polytope, as on the host.
       * @param[in] idx Pair of dimension and polytope index.
       * @param[in] v Callable of the physical points.
       * @return Callable of the reference coordinates.
       */
      template <class Callable>
      auto getPullback(const std::pair<size_t, Index>& idx, Callable&& v) const
      {
        using Pullback = typename H1<K, RangeType,
          Geometry::Mesh<Context::Local>>::template Pullback<Callable>;
        const auto& [d, i] = idx;
        return Pullback(*getMesh().getPolytope(d, i), std::forward<Callable>(v));
      }

      /// @brief Gets the device degrees of freedom. @return Scalar device numbering and basis.
      const DOFsType& getDOFsView() const
      {
        return m_space->getDOFs();
      }

    private:
      using SpaceType = Rodin::Kokkos::Variational::Lagrange::Space<K, Backend>;

      std::reference_wrapper<const MeshType> m_mesh;
      size_t m_vdim;
      std::shared_ptr<const SpaceType> m_space;
  };
}

namespace Rodin::Kokkos::Variational
{
  /// @brief Quadratic H1 space on a resident mesh.
  template <class Range, class Backend>
  using KokkosH1Space = ::Rodin::Variational::H1<2, Range,
    ::Rodin::Geometry::Mesh<::Rodin::Context::Kokkos<::Rodin::Context::Local, Backend>>>;

  /// @brief Real valued quadratic H1 space on a resident mesh.
  template <class Backend>
  using KokkosH1 = KokkosH1Space<Real, Backend>;

  /// @brief Vector valued quadratic H1 space on a resident mesh.
  template <class Backend>
  using KokkosVectorH1 = KokkosH1Space<::Rodin::Math::SpatialVector<Real>, Backend>;
}

#endif

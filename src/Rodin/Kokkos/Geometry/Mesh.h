/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_GEOMETRY_MESH_H
#define RODIN_KOKKOS_GEOMETRY_MESH_H

/**
 * @file
 * @brief Resident Kokkos specialization of MeshBase.
 */

#include <cmath>
#include <memory>
#include <typeinfo>
#include <utility>
#include "Rodin/Geometry/Mesh.h"
#include "Rodin/Revision.h"
#include "Rodin/Geometry/IdentityTransformation.h"
#include "Rodin/Geometry/ParametricTransformation.h"
#include "Rodin/Variational/P1/P1Element.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "Connectivity.h"

namespace Rodin::Geometry
{
  /**
   * @brief Local mesh whose authoritative data resides in Kokkos memory.
   * @tparam Backend Kokkos execution backend, including the CUDA tag.
   * @ingroup MeshTypes
   *
   * ## Architecture
   *
   * This specialization implements MeshBase directly. Connectivity, vertices,
   * attributes and geometric maps are owned Kokkos arrays in the context's
   * memory space. Host meshes are temporary construction and file-format
   * adapters only; no LocalMesh is retained. There is no upload lifecycle.
   * Mutators execute on the selected execution instance and finish before
   * returning. Device kernels borrow getView(), which contains no host
   * objects. Coordinate changes invalidate host evaluation caches using the
   * same flush semantics as the local mesh. Copies deep-copy resident arrays.
   *
   * Legacy host iterators and reference-returning queries use the resident
   * data through explicit transfers and the existing evaluation caches.
   * Connectivity computation discovers entities on the device. Attribute and
   * map tables grow during connectivity mutation, preserving existing local IDs.
   * Identity and real P1 maps on all Rodin reference
   * families are supported. Higher-order and custom maps are rejected.
   * Geometry must remain unchanged during evaluation. Borrowed views expire
   * when the owner is destroyed, moved from, or changed by mutation, load or assignment.
   * The application initializes Kokkos before construction and finalizes it
   * after all meshes and kernels have finished.
   */
  template <class Backend>
  class Mesh<Rodin::Context::Kokkos<Rodin::Context::Local, Backend>> final
    : public MeshBase
  {
    public:
      /// Host polymorphic interface.
      using Parent = MeshBase;

      /// Distribution and execution context.
      using ContextType = Rodin::Context::Kokkos<Rodin::Context::Local, Backend>;

      /// Context alias used by geometry traits.
      using Context = ContextType;

      /// Execution-space type.
      using ExecutionSpace = typename ContextType::ExecutionSpaceType;

      /// Resident memory space.
      using MemorySpace = typename ContextType::MemorySpaceType;

      /// Resident connectivity specialization.
      using ConnectivityType = Connectivity<ContextType>;

      /// Borrowed device mesh handle.
      using View = ::Rodin::Kokkos::View<Mesh<ContextType>>;

      /**
       * @brief Constructs resident meshes with the existing local builder vocabulary.
       *
       * Construction inputs are host data, discarded by finalize(). The returned
       * mesh owns only resident arrays and small metadata, independently of the builder.
       */
      class Builder
      {
        public:
          /// @param context Context of the resulting mesh.
          explicit Builder(ContextType context = ContextType())
            : m_context(std::move(context))
          {}

          /// @param dimension Embedding dimension. @returns This builder.
          Builder& initialize(size_t dimension)
          {
            m_builder.initialize(dimension);
            return *this;
          }

          /// @param count Vertex count. @returns This builder.
          Builder& nodes(size_t count)
          {
            m_builder.nodes(count);
            return *this;
          }

          /// @param d Entity dimension. @param count Expected count. @returns This builder.
          Builder& reserve(size_t d, size_t count)
          {
            m_builder.reserve(d, count);
            return *this;
          }

          /// @param point Vertex coordinates. @returns This builder.
          Builder& vertex(std::initializer_list<Real> point)
          {
            m_builder.vertex(point);
            return *this;
          }

          /// @param point Vertex coordinates. @returns This builder.
          Builder& vertex(const ::Rodin::Math::SpatialPoint& point)
          {
            m_builder.vertex(point);
            return *this;
          }

          /// @param geometry Reference family. @param vertices Ordered vertices. @returns This builder.
          Builder& polytope(
            Polytope::Type geometry, std::initializer_list<Index> vertices)
          {
            m_builder.polytope(geometry, vertices);
            return *this;
          }

          /// @param geometry Reference family. @param vertices Ordered vertices. @returns This builder.
          Builder& polytope(Polytope::Type geometry, const IndexArray& vertices)
          {
            m_builder.polytope(geometry, vertices);
            return *this;
          }

          /// @param entity Dimension and index. @param attribute Optional label. @returns This builder.
          Builder& attribute(
            const std::pair<size_t, Index>& entity, Optional<Attribute> attribute)
          {
            m_builder.attribute(entity, attribute);
            return *this;
          }

          /// @returns Independently owned resident mesh.
          Mesh finalize()
          {
            return Mesh(m_context, m_builder.finalize());
          }

        private:
          ContextType m_context;
          typename Mesh<Rodin::Context::Local>::Builder m_builder;
      };

      /// @param context Execution association; Kokkos must already be initialized.
      explicit Mesh(ContextType context = ContextType())
        : m_context(std::move(context)),
          m_connectivity(m_context, [this] { connectivityChanged(); })
      {
        initializeCaches();
      }

      /**
       * @param context Execution association.
       * @param source Construction input; its lifetime is independent of this mesh.
       */
      Mesh(ContextType context, const MeshBase& source)
        : MeshBase(source),
          m_context(std::move(context)),
          m_connectivity(
            m_context, source.getConnectivity(), [this] { connectivityChanged(); }),
          m_sdim(source.getSpaceDimension())
      {
        if (m_sdim > 3 || getDimension() > m_sdim)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Invalid Kokkos mesh embedding dimension." << Alert::Raise;
        }
        std::vector<Real> coordinates;
        coordinates.reserve(source.getVertexCount() * m_sdim);
        std::vector<Attribute> attributes;
        std::vector<unsigned char> present;
        std::vector<GeometryKind> kinds;
        IndexVector controlOffsets;
        std::vector<Real> controls;
        for (Index vertex = 0; vertex < source.getVertexCount(); ++vertex)
        {
          const auto point = source.getVertexCoordinates(vertex);
          for (size_t s = 0; s < m_sdim; ++s)
          {
            requireFinite(point(s));
            coordinates.push_back(point(s));
          }
        }
        // A local mesh builds its missing transformations from the vertices, so
        // only the stored ones need inspecting. A derived mesh may override its
        // default transformations, hence the exact type.
        using LocalMesh = Geometry::Mesh<Rodin::Context::Local>;
        const auto* local = typeid(source) == typeid(LocalMesh)
          ? static_cast<const LocalMesh*>(&source)
          : nullptr;
        size_t entityCount = 0;
        for (size_t d = 0; d <= getDimension(); ++d)
          entityCount += getPolytopeCount(d);
        attributes.resize(entityCount);
        present.resize(entityCount);
        kinds.resize(entityCount, GeometryKind::VertexP1);
        controlOffsets.resize(entityCount + 1, 0);
        // The local queries below are concurrent reads. Few local entities store
        // a transformation, so only those take the serial pass.
        std::vector<unsigned char> mapped(entityCount, 1);
        for (size_t d = 0, first = 0; d <= getDimension(); first += getPolytopeCount(d++))
        {
          Rodin::Kokkos::Internal::forEachOnHost(
            local != nullptr, getPolytopeCount(d), [&](Index i) {
              const auto attribute = source.getAttribute(d, i);
              attributes[first + i] = attribute.value_or(Attribute{});
              present[first + i] = attribute.has_value();
              if (local)
              {
                mapped[first + i] =
                  local->getPolytopeTransformationIndex().find(d, i) != nullptr;
              }
            });
        }
        for (size_t d = 0, first = 0; d <= getDimension(); first += getPolytopeCount(d++))
        {
          for (Index i = 0; i < getPolytopeCount(d); ++i)
          {
            const size_t entity = first + i;
            controlOffsets[entity + 1] = controlOffsets[entity];
            if (!mapped[entity])
              continue;
            const PolytopeTransformation* stored =
              local ? local->getPolytopeTransformationIndex().find(d, i) : nullptr;
            const auto& map = stored ? *stored : source.getPolytopeTransformation(d, i);
            validateTransformation(d, source.getGeometry(d, i), map);
            const auto* parametric =
              dynamic_cast<const ParametricTransformation<Variational::RealP1Element>*>(
                &map);
            const auto& key = source.getConnectivity().getPolytope(d, i);
            bool vertexMap = parametric != nullptr;
            const size_t start = controls.size();
            for (Index a = 0; a < key.size(); ++a)
            {
              const auto point = source.getVertexCoordinates(key[a]);
              for (size_t s = 0; s < m_sdim; ++s)
              {
                const Real value =
                  parametric ? parametric->getPointMatrix()(s, a) : Real(0);
                requireFinite(value);
                controls.push_back(value);
                vertexMap = vertexMap && value == point(s);
              }
            }
            kinds[entity] = parametric
              ? (vertexMap ? GeometryKind::VertexP1 : GeometryKind::ParametricP1)
              : GeometryKind::Identity;
            if (!parametric || vertexMap)
              controls.resize(start);
            else
              controlOffsets[entity + 1] += key.size();
          }
        }
        m_coordinates = upload(coordinates, "mesh coordinates");
        m_attributes = upload(attributes, "mesh attributes");
        m_attributePresent = upload(present, "mesh attribute presence");
        m_geometryKinds = upload(kinds, "mesh geometry kinds");
        m_controlOffsets = upload(controlOffsets, "mesh control offsets");
        m_controls = upload(controls, "mesh controls");
        initializeCaches();
      }

      /// @param other Mesh to deep-copy, without retaining evaluation caches.
      Mesh(const Mesh& other)
        : MeshBase(other),
          m_context(other.m_context),
          m_connectivity(other.m_connectivity, [this] { connectivityChanged(); }),
          m_sdim(other.m_sdim)
      {
        const auto& execution = m_context.getExecutionSpace();
        m_coordinates = Rodin::Kokkos::Internal::clone(execution, other.m_coordinates);
        m_attributes = Rodin::Kokkos::Internal::clone(execution, other.m_attributes);
        m_attributePresent =
          Rodin::Kokkos::Internal::clone(execution, other.m_attributePresent);
        m_geometryKinds =
          Rodin::Kokkos::Internal::clone(execution, other.m_geometryKinds);
        m_controlOffsets =
          Rodin::Kokkos::Internal::clone(execution, other.m_controlOffsets);
        m_controls = Rodin::Kokkos::Internal::clone(execution, other.m_controls);
        initializeCaches();
      }

      /// @param other Mesh whose arrays are transferred; the source becomes empty.
      Mesh(Mesh&& other)
        : Mesh(other.m_context)
      {
        *this = std::move(other);
      }

      /// @param other Mesh to deep-copy. @returns This mesh.
      Mesh& operator=(const Mesh& other)
      {
        if (this != &other)
        {
          Mesh next(other);
          *this = std::move(next);
        }
        return *this;
      }

      /// @param other Mesh whose arrays are transferred; the source becomes empty. @returns This mesh.
      Mesh& operator=(Mesh&& other)
      {
        if (this != &other)
        {
          MeshBase::operator=(other);
          m_context.getExecutionSpace().fence("Rodin mesh replacement");
          m_context = other.m_context;
          m_sdim = other.m_sdim;
          m_coordinates = std::move(other.m_coordinates);
          m_attributes = std::move(other.m_attributes);
          m_attributePresent = std::move(other.m_attributePresent);
          m_geometryKinds = std::move(other.m_geometryKinds);
          m_controlOffsets = std::move(other.m_controlOffsets);
          m_controls = std::move(other.m_controls);
          m_layoutOffsets = other.m_layoutOffsets;
          m_connectivity = std::move(other.m_connectivity);
          other.m_layoutOffsets = {};
          other.m_connectivity = ConnectivityType(other.m_context);
          other.m_sdim = 0;
          m_shared.reset();
          other.m_shared.reset();
        }
        return *this;
      }

      /// @returns Associated execution context.
      const ContextType& getContext() const override
      {
        return m_context;
      }

      /// @returns Topological dimension.
      size_t getDimension() const override
      {
        return m_connectivity.getDimension();
      }

      /// @returns Embedding dimension.
      size_t getSpaceDimension() const override
      {
        return m_sdim;
      }

      /// @returns Resident connectivity owner, which the caller may change.
      ConnectivityType& getConnectivity() override
      {
        return m_connectivity;
      }

      /// @returns Resident connectivity owner.
      const ConnectivityType& getConnectivity() const override
      {
        return m_connectivity;
      }

      /**
       * @brief Gets the revision of the entities and of their attributes.
       *
       * Revisions are unique across meshes. A mesh gets a new one when it is
       * built or assigned, when an attribute is set and when its connectivity
       * changes. Discovery prepares attached entity slots before returning,
       * so that a cache computed from the entities can tell whether it
       * still holds. Coordinates and transformations do not change it.
       *
       * @returns Current revision, without preparing storage or changing state.
       */
      Revision getRevision() const
      {
        return m_revision;
      }

      /// @returns Borrowed resident data; kernels must finish before owner replacement.
      View getView() const
      {
        const auto topology = m_connectivity.getView();
        return {{getDimension(), m_sdim, topology.entityOffsets, topology.geometries,
          topology.vertexOffsets, topology.vertexIndices, m_coordinates.data(),
          m_attributes.data(), m_attributePresent.data(), m_geometryKinds.data(),
          m_controlOffsets.data(), m_controls.data(), topology.incidenceDescriptors,
          nullptr}};
      }

      /// @param d Entity dimension. @returns Entity count.
      size_t getPolytopeCount(size_t d) const override
      {
        return m_connectivity.getCount(d);
      }

      /// @param g Reference family. @returns Entity count.
      size_t getPolytopeCount(Polytope::Type g) const override
      {
        return m_connectivity.getCount(g);
      }

      /// @param d Entity dimension. @param i Entity index. @returns Reference family.
      Polytope::Type getGeometry(size_t d, Index i) const override
      {
        return m_connectivity.getGeometry(d, i);
      }

      /// @returns False; this specialization owns a complete local mesh.
      bool isSubMesh() const override
      {
        return false;
      }

      /// @returns No value; a complete mesh cannot be cast to a submesh. @throws Alert::Exception Always.
      SubMeshBase& asSubMesh() override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "This Kokkos mesh is not a submesh." << Alert::Raise;
        std::abort();
      }

      /// @returns No value; a complete mesh cannot be cast to a submesh. @throws Alert::Exception Always.
      const SubMeshBase& asSubMesh() const override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "This Kokkos mesh is not a submesh." << Alert::Raise;
        std::abort();
      }

      /// @param factor Coordinate scale. @returns This mesh after resident execution finishes.
      Mesh& scale(Real factor) override
      {
        requireFinite(factor);
        const auto coordinates = m_coordinates;
        ::Kokkos::parallel_for("Rodin mesh scale", policy(coordinates.extent(0)),
          ScaleCoordinates{coordinates, factor});
        flush();
        return *this;
      }

      /**
       * @brief Invalidates evaluation caches and restores vertex-based default maps.
       * Resident updates finish before returning, as for the local mesh's geometry edits.
       */
      void flush() override
      {
        ::Kokkos::deep_copy(
          m_context.getExecutionSpace(), m_geometryKinds, GeometryKind::VertexP1);
        ::Kokkos::deep_copy(m_context.getExecutionSpace(), m_controlOffsets, Index(0));
        m_context.getExecutionSpace().fence("Rodin geometry update");
        m_controls = Array<Real>();
        m_transformations.clear();
        m_quadratures.clear();
        m_shared.reset();
      }

      /// @param vertex Vertex index. @returns Coordinates copied from resident memory.
      ::Rodin::Math::SpatialPoint getVertexCoordinates(Index vertex) const override
      {
        assert(vertex < getVertexCount());
        const auto host = ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{},
          ::Kokkos::subview(
            m_coordinates, std::make_pair(vertex * m_sdim, (vertex + 1) * m_sdim)));
        ::Rodin::Math::SpatialPoint point(m_sdim);
        for (size_t s = 0; s < m_sdim; ++s)
          point(s) = host(s);
        return point;
      }

      /// @param vertex Vertex index. @param value Coordinate. @param component Coordinate index. @returns This mesh.
      Mesh& setVertexCoordinates(Index vertex, Real value, size_t component) override
      {
        assert(vertex < getVertexCount() && component < m_sdim);
        requireFinite(value);
        ::Kokkos::deep_copy(m_context.getExecutionSpace(),
          ::Kokkos::subview(m_coordinates, vertex * m_sdim + component), value);
        flush();
        return *this;
      }

      /// @param vertex Vertex index. @param point New coordinates. @returns This mesh.
      Mesh& setVertexCoordinates(
        Index vertex, const ::Rodin::Math::SpatialPoint& point) override
      {
        assert(vertex < getVertexCount() && point.size() == m_sdim);
        for (size_t s = 0; s < m_sdim; ++s)
          requireFinite(point(s));
        Rodin::Kokkos::Geometry::Vector value(m_sdim);
        for (size_t s = 0; s < m_sdim; ++s)
          value(s) = point(s);
        const auto coordinates = m_coordinates;
        const size_t sdim = m_sdim;
        ::Kokkos::parallel_for("Rodin vertex update", policy(sdim),
          SetVertexCoordinates{coordinates, vertex, sdim, value});
        flush();
        return *this;
      }

      /// @param d Entity dimension. @param i Entity index. @returns Optional resident label.
      Optional<Attribute> getAttribute(size_t d, Index i) const override
      {
        assert(i < getPolytopeCount(d));
        const auto entity = m_connectivity.getOffset(d) + i;
        if (!Rodin::Kokkos::Internal::read(
              m_context.getExecutionSpace(), m_attributePresent, entity))
          return {};
        return Rodin::Kokkos::Internal::read(
          m_context.getExecutionSpace(), m_attributes, entity);
      }

      /// @param entity Dimension and index. @param attribute Optional label. @returns This mesh.
      Mesh& setAttribute(const std::pair<size_t, Index>& entity,
        const Optional<Attribute>& attribute) override
      {
        assert(entity.second < getPolytopeCount(entity.first));
        const Index index = m_connectivity.getOffset(entity.first) + entity.second;
        const auto& execution = m_context.getExecutionSpace();
        ::Kokkos::deep_copy(execution, ::Kokkos::subview(m_attributes, index),
          attribute.value_or(Attribute{}));
        ::Kokkos::deep_copy(execution, ::Kokkos::subview(m_attributePresent, index),
          static_cast<unsigned char>(attribute.has_value()));
        execution.fence("Rodin attribute update");
        m_revision = getRevision().next();
        m_shared.reset();
        return *this;
      }

      /// @param entity Dimension and index. @param transformation Owned map, or null for the default map. @returns This mesh.
      Mesh& setPolytopeTransformation(const std::pair<size_t, Index> entity,
        PolytopeTransformation* transformation) override
      {
        m_shared.reset();
        std::unique_ptr<PolytopeTransformation> map(transformation);
        assert(entity.second < getPolytopeCount(entity.first));
        const Index index = m_connectivity.getOffset(entity.first) + entity.second;
        GeometryKind kind = GeometryKind::VertexP1;
        std::vector<Real> values;
        Index count = 0;
        if (map)
        {
          validateTransformation(
            entity.first, getGeometry(entity.first, entity.second), *map);
          if (const auto* parametric =
                dynamic_cast<const ParametricTransformation<Variational::RealP1Element>*>(
                  map.get()))
          {
            const auto& points = parametric->getPointMatrix();
            count = points.getCount();
            for (Index a = 0; a < count; ++a)
            {
              for (size_t s = 0; s < m_sdim; ++s)
              {
                requireFinite(points(s, a));
                values.push_back(points(s, a));
              }
            }
            kind = GeometryKind::ParametricP1;
          }
          else
            kind = GeometryKind::Identity;
        }
        const auto& execution = m_context.getExecutionSpace();
        const Index first =
          Rodin::Kokkos::Internal::read(execution, m_controlOffsets, index);
        const Index end =
          Rodin::Kokkos::Internal::read(execution, m_controlOffsets, index + 1);
        const Index oldCount = end - first;
        const Index total = Rodin::Kokkos::Internal::read(
          execution, m_controlOffsets, m_controlOffsets.extent(0) - 1);
        const auto temporary = upload(values, "new P1 controls");
        // The compact table stores independent maps only. Default maps borrow vertices.
        Array<Index> offsets(
          ::Kokkos::view_alloc(execution, std::string("mesh control offsets")),
          m_controlOffsets.extent(0));
        Array<Real> controls(
          ::Kokkos::view_alloc(execution, std::string("mesh controls")),
          (total - oldCount + count) * m_sdim);
        const auto previous = m_controlOffsets;
        ::Kokkos::parallel_for("Rodin control offsets", policy(offsets.extent(0)),
          ShiftControlOffsets{offsets, previous, index, oldCount, count});
        ::Kokkos::deep_copy(execution,
          ::Kokkos::subview(controls, std::make_pair(Index(0), first * m_sdim)),
          ::Kokkos::subview(m_controls, std::make_pair(Index(0), first * m_sdim)));
        ::Kokkos::deep_copy(execution,
          ::Kokkos::subview(
            controls, std::make_pair(first * m_sdim, (first + count) * m_sdim)),
          temporary);
        ::Kokkos::deep_copy(execution,
          ::Kokkos::subview(
            controls, std::make_pair((first + count) * m_sdim, controls.extent(0))),
          ::Kokkos::subview(
            m_controls, std::make_pair(end * m_sdim, m_controls.extent(0))));
        execution.fence("Rodin control table replacement");
        m_controlOffsets = std::move(offsets);
        m_controls = std::move(controls);
        ::Kokkos::deep_copy(execution, ::Kokkos::subview(m_geometryKinds, index), kind);
        execution.fence("Rodin transformation update");
        m_transformations.clear();
        m_quadratures.clear();
        return *this;
      }

      /// @param d Entity dimension. @param i Entity index. @returns Cached host adapter reconstructed from resident geometry.
      const PolytopeTransformation& getPolytopeTransformation(
        size_t d, Index i) const override
      {
        return m_transformations.get({d, i}, getPolytopeCount(d),
          [this](
            size_t dimension, Index index) -> std::unique_ptr<PolytopeTransformation> {
            const Index entity = m_connectivity.getOffset(dimension) + index;
            const auto& execution = m_context.getExecutionSpace();
            const auto kind =
              Rodin::Kokkos::Internal::read(execution, m_geometryKinds, entity);
            if (kind == GeometryKind::Identity)
              return std::make_unique<IdentityTransformation>(dimension);
            const auto& vertices = m_connectivity.getPolytope(dimension, index);
            const size_t sdim = m_sdim;
            ::Kokkos::View<Real*, ::Kokkos::HostSpace> host(
              "transformation points", vertices.size() * sdim);
            if (kind == GeometryKind::VertexP1)
            {
              for (Index a = 0; a < vertices.size(); ++a)
              {
                ::Kokkos::deep_copy(execution,
                  ::Kokkos::subview(host, std::make_pair(a * sdim, (a + 1) * sdim)),
                  ::Kokkos::subview(m_coordinates,
                    std::make_pair(vertices[a] * sdim, (vertices[a] + 1) * sdim)));
              }
            }
            else
            {
              const auto first =
                Rodin::Kokkos::Internal::read(execution, m_controlOffsets, entity) * sdim;
              ::Kokkos::deep_copy(execution, host,
                ::Kokkos::subview(
                  m_controls, std::make_pair(first, first + vertices.size() * sdim)));
            }
            execution.fence("Rodin host query");
            return makeTransformation(getGeometry(dimension, index), vertices.size(),
              [&](Index a, size_t s) { return host(a * sdim + s); });
          });
      }

      /// @param d Entity dimension. @param i Entity index. @param formula Persistent reference quadrature. @returns Host point cache attached to this mesh.
      const PolytopeQuadrature& getQuadrature(
        size_t d, Index i, const QF::QuadratureFormula& formula) const override
      {
        return m_quadratures.get(
          {d, i}, getPolytopeCount(d), formula, [this, d, i, &formula]() {
            return std::make_unique<PolytopeQuadrature>(Polytope(d, i, *this), formula);
          });
      }

      /// @param path Input path. @param format Existing Rodin file format. @returns This mesh, replaced only after successful construction.
      Mesh& load(const boost::filesystem::path& path, IO::FileFormat format) override
      {
        Mesh<Rodin::Context::Local> input;
        input.load(path, format);
        Mesh next(m_context, input);
        *this = std::move(next);
        return *this;
      }

      /**
       * @brief Replaces this backend mesh with an independent host snapshot.
       * @param source Host mesh, unchanged by this operation.
       * @returns This mesh, after all construction transfers complete.
       */
      Mesh& upload(const Mesh<Rodin::Context::Local>& source)
      {
        Mesh next(m_context, source);
        *this = std::move(next);
        return *this;
      }

      /**
       * @brief Copies the mesh back to the host, completing before returning.
       *
       * The copy carries the vertices, every polytope, the attributes, the
       * transformations, the prepared incidences and the name.
       * @returns Local mesh equal to this one.
       */
      Mesh<Rodin::Context::Local> download() const
      {
        // One transfer per resident table: reading entity by entity costs a
        // copy and a synchronization per value. The polytopes and the
        // incidences are not kept on the host by the connectivity.
        const auto mirror = [](const auto& source) {
          return ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace{}, source);
        };
        const auto coordinates = mirror(m_coordinates);
        const auto attributes = mirror(m_attributes);
        const auto present = mirror(m_attributePresent);
        const auto kinds = mirror(m_geometryKinds);
        const auto controlOffsets = mirror(m_controlOffsets);
        const auto controls = mirror(m_controls);
        const size_t sdim = m_sdim;

        typename Mesh<Rodin::Context::Local>::Builder builder;
        builder.initialize(sdim).nodes(getVertexCount());
        for (Index v = 0; v < getVertexCount(); ++v)
        {
          ::Rodin::Math::SpatialPoint point(sdim);
          for (size_t s = 0; s < sdim; ++s)
            point(s) = coordinates(v * sdim + s);
          builder.vertex(point);
        }
        for (size_t d = 1; d <= getDimension(); ++d)
        {
          m_connectivity.downloadPolytopes(
            d, [&](Index, Polytope::Type geometry, const Polytope::Key& key) {
              IndexArray vertices(key.size());
              for (Index a = 0; a < key.size(); ++a)
                vertices(a) = key[a];
              builder.polytope(geometry, vertices);
            });
        }
        auto output = builder.finalize();
        for (size_t d = 0; d <= getDimension(); ++d)
        {
          m_connectivity.downloadPolytopes(
            d, [&](Index i, Polytope::Type geometry, const Polytope::Key& vertices) {
              const Index entity = m_connectivity.getOffset(d) + i;
              output.setAttribute({d, i},
                present(entity) ? Optional<Attribute>(attributes(entity))
                                : Optional<Attribute>());
              std::unique_ptr<PolytopeTransformation> map;
              if (kinds(entity) == GeometryKind::Identity)
                map = std::make_unique<IdentityTransformation>(d);
              else if (kinds(entity) == GeometryKind::VertexP1)
              {
                map = makeTransformation(geometry, vertices.size(),
                  [&](Index a, size_t s) { return coordinates(vertices[a] * sdim + s); });
              }
              else
              {
                const Index first = controlOffsets(entity) * sdim;
                map = makeTransformation(geometry, vertices.size(),
                  [&](Index a, size_t s) { return controls(first + a * sdim + s); });
              }
              output.setPolytopeTransformation({d, i}, map.release());
            });
        }
        for (size_t d = 0; d <= getDimension(); ++d)
        {
          for (size_t dp = 0; dp <= getDimension(); ++dp)
          {
            if (!m_connectivity.isPrepared(d, dp))
              continue;
            auto relation = m_connectivity.downloadIncidence(d, dp);
            if (!relation.empty())
              output.getConnectivity().setIncidence({d, dp}, std::move(relation));
          }
        }
        if (const auto name = getName())
          output.setName(std::string(*name));
        return output;
      }

      /**
       * @brief Replaces a host mesh with an independent backend snapshot.
       * @param destination Host mesh, rebuilt with this mesh's numbering and data.
       */
      void download(Mesh<Rodin::Context::Local>& destination) const
      {
        destination = download();
      }

      /**
       * @brief Copies the mesh back to the host once for all its holders.
       *
       * The copy is downloaded again only when no holder keeps the previous
       * one or when this mesh changed since, the copies already handed out
       * being left as they are. The holders share one copy: one that
       * prepares an incidence on it prepares it for all of them. Not
       * thread safe.
       * @returns Host copy equal to download() when it was made.
       */
      std::shared_ptr<const Mesh<Rodin::Context::Local>> share() const
      {
        if (auto copy = m_shared.lock())
          return copy;
        auto copy = std::make_shared<Mesh<Rodin::Context::Local>>(download());
        m_shared = copy;
        return copy;
      }

      /// @param path Output path. @param format Existing Rodin file format.
      void save(const boost::filesystem::path& path, IO::FileFormat format) const override
      {
        download().save(path, format);
      }

      /**
       * @brief Traverses boundary faces.
       * @returns Host iterator attached to this mesh.
       */
      FaceIterator getBoundary() const override
      {
        std::vector<Index> indices;
        const size_t count = getDimension() ? getFaceCount() : 0;
        for (Index i = 0; i < count; i++)
        {
          if (isBoundary(i))
            indices.push_back(i);
        }
        if (indices.size() == 0)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Mesh has an empty boundary." << Alert::Raise;
        }
        return FaceIterator(*this, VectorIndexGenerator(std::move(indices)));
      }

      /**
       * @brief Traverses interface faces.
       * @returns Host iterator attached to this mesh.
       */
      FaceIterator getInterface() const override
      {
        std::vector<Index> indices;
        const size_t count = getDimension() ? getFaceCount() : 0;
        for (Index i = 0; i < count; i++)
        {
          if (isInterface(i))
            indices.push_back(i);
        }
        if (indices.size() == 0)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Mesh has an empty interface." << Alert::Raise;
        }
        return FaceIterator(*this, VectorIndexGenerator(std::move(indices)));
      }

      /**
       * @brief Traverses cells.
       * @returns Host iterator attached to this mesh.
       */
      CellIterator getCell() const override
      {
        return getCell(0);
      }

      /**
       * @brief Traverses faces.
       * @returns Host iterator attached to this mesh.
       */
      FaceIterator getFace() const override
      {
        return getFace(0);
      }

      /**
       * @brief Traverses vertices.
       * @returns Host iterator attached to this mesh.
       */
      VertexIterator getVertex() const override
      {
        return getVertex(0);
      }

      /**
       * @brief Traverses polytopes.
       * @param dimension Entity dimension.
       * @returns Host iterator attached to this mesh.
       */
      PolytopeIterator getPolytope(size_t dimension) const override
      {
        return getPolytope(dimension, 0);
      }

      /**
       * @brief Traverses cells.
       * @param idx First entity index.
       * @returns Host iterator attached to this mesh.
       */
      CellIterator getCell(Index idx) const override
      {
        return CellIterator(*this, BoundedIndexGenerator(idx, this->getCellCount()));
      }

      /**
       * @brief Traverses faces.
       * @param idx First entity index.
       * @returns Host iterator attached to this mesh.
       */
      FaceIterator getFace(Index idx) const override
      {
        return FaceIterator(*this, BoundedIndexGenerator(idx, this->getFaceCount()));
      }

      /**
       * @brief Traverses vertices.
       * @param idx First entity index.
       * @returns Host iterator attached to this mesh.
       */
      VertexIterator getVertex(Index idx) const override
      {
        return VertexIterator(*this, BoundedIndexGenerator(idx, this->getVertexCount()));
      }

      /**
       * @brief Traverses polytopes.
       * @param dimension Entity dimension.
       * @param idx First entity index.
       * @returns Host iterator attached to this mesh.
       */
      PolytopeIterator getPolytope(size_t dimension, Index idx) const override
      {
        return PolytopeIterator(dimension, *this,
          BoundedIndexGenerator(idx, this->getPolytopeCount(dimension)));
      }

      /// @param face Face index. @returns Whether it meets more than one cell.
      bool isInterface(Index face) const override
      {
        return getIncidentCellCount(face) > 1;
      }

      /// @param face Face index. @returns Whether it meets exactly one cell.
      bool isBoundary(Index face) const override
      {
        return getIncidentCellCount(face) == 1;
      }

      /**
       * @brief Computes the volume by resident quadrature reduction.
       * @returns Integrated geometric measure.
       */
      Real getVolume() const override
      {
        return measure(3, nullptr, false);
      }

      /**
       * @brief Computes the volume by resident quadrature reduction.
       * @param attribute Selected material label.
       * @returns Integrated geometric measure.
       */
      Real getVolume(Attribute attribute) const override
      {
        const FlatSet<Attribute> selected{attribute};
        return measure(3, &selected, false);
      }

      /**
       * @brief Computes the volume by resident quadrature reduction.
       * @param attributes Selected material labels.
       * @returns Integrated geometric measure.
       */
      Real getVolume(const FlatSet<Attribute>& attributes) const override
      {
        return measure(3, &attributes, false);
      }

      /**
       * @brief Computes the area by resident quadrature reduction.
       * @returns Integrated geometric measure.
       */
      Real getArea() const override
      {
        return measure(2, nullptr, false);
      }

      /**
       * @brief Computes the area by resident quadrature reduction.
       * @param attribute Selected material label.
       * @returns Integrated geometric measure.
       */
      Real getArea(Attribute attribute) const override
      {
        const FlatSet<Attribute> selected{attribute};
        return measure(2, &selected, false);
      }

      /**
       * @brief Computes the area by resident quadrature reduction.
       * @param attributes Selected material labels.
       * @returns Integrated geometric measure.
       */
      Real getArea(const FlatSet<Attribute>& attributes) const override
      {
        return measure(2, &attributes, false);
      }

      /**
       * @brief Computes the measure by resident quadrature reduction.
       * @param d Entity dimension.
       * @returns Integrated geometric measure.
       */
      Real getMeasure(size_t d) const override
      {
        return measure(d, nullptr, false);
      }

      /**
       * @brief Computes the measure by resident quadrature reduction.
       * @param d Entity dimension.
       * @param attribute Selected material label.
       * @returns Integrated geometric measure.
       */
      Real getMeasure(size_t d, Attribute attribute) const override
      {
        const FlatSet<Attribute> selected{attribute};
        return measure(d, &selected, false);
      }

      /**
       * @brief Computes the measure by resident quadrature reduction.
       * @param d Entity dimension.
       * @param attributes Selected material labels.
       * @returns Integrated geometric measure.
       */
      Real getMeasure(size_t d, const FlatSet<Attribute>& attributes) const override
      {
        return measure(d, &attributes, false);
      }

      /**
       * @brief Computes the perimeter by resident quadrature reduction.
       * @returns Integrated geometric measure.
       */
      Real getPerimeter() const override
      {
        return measure(getDimension() ? getDimension() - 1 : 0, nullptr, true);
      }

      /**
       * @brief Computes the perimeter by resident quadrature reduction.
       * @param attribute Selected material label.
       * @returns Integrated geometric measure.
       */
      Real getPerimeter(Attribute attribute) const override
      {
        const FlatSet<Attribute> selected{attribute};
        return measure(getDimension() ? getDimension() - 1 : 0, &selected, true);
      }

      /**
       * @brief Computes the perimeter by resident quadrature reduction.
       * @param attributes Selected material labels.
       * @returns Integrated geometric measure.
       */
      Real getPerimeter(const FlatSet<Attribute>& attributes) const override
      {
        return measure(getDimension() ? getDimension() - 1 : 0, &attributes, true);
      }

    public:
      // Kernel functors are public because NVCC's generated host launch stubs
      // name them outside the class scope. They are implementation details,
      // not part of the mesh API.
      /// @brief Device-supported geometric transformation representation.
      using GeometryKind = Rodin::Kokkos::Geometry::GeometryKind;

      /**
       * @brief One-dimensional resident array in the context memory space.
       * @tparam T Entry type.
       */
      template <class T>
      using Array = ::Kokkos::View<T*, MemorySpace>;

      /**
       * @brief One resident quadrature reduction over entities of a reference family.
       * NVCC rejects extended lambdas in private host methods; named functors do not.
       */
      struct Measure
      {
        View view; ///< Resident mesh data.
        Polytope::Type geometry; ///< Selected reference family.
        Array<Attribute> labels; ///< Selected labels, possibly empty.
        Array<Real> references; ///< Packed reference samples.
        Array<Real> quadratureWeights; ///< Reference weights.
        size_t dimension; ///< Entity dimension.
        bool filter; ///< Whether a label selection was requested.
        bool boundary; ///< Whether only boundary entities contribute.

        /// @param i Entity index. @param sum Reduction accumulator.
        KOKKOS_INLINE_FUNCTION void operator()(Index i, Real& sum) const
        {
          if (view.getConnectivity().getGeometry(dimension, i) != geometry)
            return;
          if (boundary &&
            view.getConnectivity().getIncidence(dimension, dimension + 1, i).size() !=
              1)
            return;
          const Index entity = view.entityOffsets[dimension] + i;
          if (filter)
          {
            bool selected = false;
            if (view.attributePresent[entity])
            {
              for (Index a = 0; a < labels.extent(0); ++a)
                selected = selected || labels(a) == view.attributes[entity];
            }
            if (!selected)
              return;
          }
          for (Index q = 0; q < quadratureWeights.extent(0); ++q)
          {
            Rodin::Kokkos::Geometry::Vector reference(dimension);
            for (size_t s = 0; s < dimension; ++s)
              reference(s) = references(q * dimension + s);
            sum += quadratureWeights(q) *
              view.getPolytope(dimension, i).getPoint(reference).getDistortion();
          }
        }
      };

      /// @brief Grows entity data after device discovery without changing existing maps.
      struct GrowEntities
      {
        /**
         * @var oldOffsets
         * Dimension offsets of the flattened entity numbering before discovery.
         * @var oldAttributes
         * Existing labels, indexed by the old flattened numbering.
         * @var oldPresent
         * Existing explicit label presence flags.
         * @var oldKinds
         * Existing geometric transformation representations.
         * @var oldControls
         * Existing control-point offsets, including the terminal offset.
         */
        ::Kokkos::Array<Index, 5> oldOffsets,
          newOffsets; ///< Dimension offsets before and after discovery.
        Array<Attribute> oldAttributes,
          attributes; ///< Existing and replacement labels.
        Array<unsigned char> oldPresent, present; ///< Explicit label presence.
        Array<GeometryKind> oldKinds, kinds; ///< Existing and replacement maps.
        Array<Index> oldControls,
          controls; ///< Existing and replacement control-point offsets.
        size_t dimension; ///< Topological dimension.

        /// @param i New flattened entity index, including the terminal control offset.
        KOKKOS_INLINE_FUNCTION void operator()(Index i) const
        {
          if (i == newOffsets[dimension + 1])
          {
            controls(i) =
              oldControls.extent(0) ? oldControls(oldOffsets[dimension + 1]) : 0;
            return;
          }
          size_t d = 0;
          while (i >= newOffsets[d + 1])
            ++d;
          const Index local = i - newOffsets[d];
          const bool existing = local < oldOffsets[d + 1] - oldOffsets[d];
          if (existing)
          {
            const Index old = oldOffsets[d] + local;
            attributes(i) = oldAttributes(old);
            present(i) = oldPresent(old);
            kinds(i) = oldKinds(old);
            controls(i) = oldControls(old);
          }
          else
          {
            present(i) = 0;
            kinds(i) = GeometryKind::VertexP1;
            controls(i) = oldControls.extent(0) ? oldControls(oldOffsets[d + 1]) : 0;
          }
        }
      };

      /// @brief Scales the resident coordinates.
      struct ScaleCoordinates
      {
        Array<Real> coordinates; ///< Packed vertex coordinates.
        Real factor; ///< Coordinate scale.

        /// @param i Flattened coordinate index.
        KOKKOS_INLINE_FUNCTION void operator()(Index i) const
        {
          coordinates(i) *= factor;
        }
      };

      /// @brief Writes the resident coordinates of one vertex.
      struct SetVertexCoordinates
      {
        Array<Real> coordinates; ///< Packed vertex coordinates.
        Index vertex; ///< Updated vertex.
        size_t sdim; ///< Embedding dimension.
        Rodin::Kokkos::Geometry::Vector value; ///< New coordinates.

        /// @param s Coordinate index.
        KOKKOS_INLINE_FUNCTION void operator()(Index s) const
        {
          coordinates(vertex * sdim + s) = value(s);
        }
      };

      /**
       * @brief Writes the control-point offsets after the control points of one
       * entity change count.
       */
      struct ShiftControlOffsets
      {
        Array<Index> offsets; ///< Replacement control-point offsets.
        Array<Index> previous; ///< Existing control-point offsets.
        Index index; ///< Flattened index of the updated entity.
        Index oldCount; ///< Previous control-point count of the entity.
        Index count; ///< New control-point count of the entity.

        /// @param i Flattened entity index, including the terminal control offset.
        KOKKOS_INLINE_FUNCTION void operator()(Index i) const
        {
          offsets(i) = i > index ? previous(i) - oldCount + count : previous(i);
        }
      };

    private:
      /**
       * @brief Builds the host P1 map of an entity from its control points.
       * @param geometry Geometry of the entity.
       * @param count Number of control points.
       * @param point Coordinate @p s of control point @p a, as `point(a, s)`.
       * @returns Owned parametric map.
       */
      template <class Point>
      std::unique_ptr<PolytopeTransformation> makeTransformation(
        Polytope::Type geometry, size_t count, const Point& point) const
      {
        PointCloud points(m_sdim, count);
        for (Index a = 0; a < count; ++a)
        {
          for (size_t s = 0; s < m_sdim; ++s)
            points(s, a) = point(a, s);
        }
        return std::make_unique<ParametricTransformation<Variational::RealP1Element>>(
          std::move(points), Variational::RealP1Element(geometry));
      }

      /**
       * @brief Prepares attached entity slots during connectivity mutation.
       * Existing attributes and maps remain resident and retain their entity IDs.
       * Mutation requires exclusive access; const accessors never call this stage.
       */
      void synchronize()
      {
        ::Kokkos::Array<Index, 5> offsets{};
        bool changed = false;
        for (size_t d = 0; d <= getDimension() + 1; ++d)
        {
          offsets[d] = m_connectivity.getOffset(d);
          changed = changed || offsets[d] != m_layoutOffsets[d];
        }
        if (!changed)
          return;
        const auto& execution = m_context.getExecutionSpace();
        const Index total = offsets[getDimension() + 1];
        GrowEntities work;
        work.oldOffsets = m_layoutOffsets;
        work.newOffsets = offsets;
        work.oldAttributes = m_attributes;
        work.oldPresent = m_attributePresent;
        work.oldKinds = m_geometryKinds;
        work.oldControls = m_controlOffsets;
        work.dimension = getDimension();
        work.attributes = Array<Attribute>(
          ::Kokkos::view_alloc(execution, std::string("mesh attributes")), total);
        work.present = Array<unsigned char>(
          ::Kokkos::view_alloc(execution, std::string("mesh attribute presence")), total);
        work.kinds = Array<GeometryKind>(
          ::Kokkos::view_alloc(execution, std::string("mesh geometry kinds")), total);
        work.controls = Array<Index>(
          ::Kokkos::view_alloc(execution, std::string("mesh control offsets")),
          total + 1);
        ::Kokkos::parallel_for("Rodin discovered entity slots", policy(total + 1), work);
        execution.fence("Rodin discovered mesh data");
        m_attributes = std::move(work.attributes);
        m_attributePresent = std::move(work.present);
        m_geometryKinds = std::move(work.kinds);
        m_controlOffsets = std::move(work.controls);
        m_layoutOffsets = offsets;
      }

      /// @brief Completes attached storage and invalidates host geometry after topology edits.
      void connectivityChanged()
      {
        synchronize();
        m_transformations.clear();
        m_quadratures.clear();
        initializeCaches();
      }

      /// @param count Iteration count. @returns Policy on this mesh's execution instance.
      auto policy(Index count) const
      {
        return ::Kokkos::RangePolicy<ExecutionSpace>(
          m_context.getExecutionSpace(), 0, count);
      }

      /**
       * @tparam T Entry type.
       * @param values Temporary construction values.
       * @param label Allocation label.
       * @returns Independent resident array.
       */
      template <class T>
      auto upload(const std::vector<T>& values, const char* label) const
      {
        return Rodin::Kokkos::Internal::upload(
          m_context.getExecutionSpace(), values, label);
      }

      /// @brief Initializes host compatibility cache buckets.
      void initializeCaches()
      {
        m_shared.reset();
        m_revision = getRevision().next();
        m_transformations.initialize(getDimension());
        m_quadratures.initialize(getDimension());
        m_layoutOffsets = {};
        for (size_t d = 0; d <= getDimension() + 1; ++d)
          m_layoutOffsets[d] = m_connectivity.getOffset(d);
      }

      /// @param value Coordinate or scale to validate.
      void requireFinite(Real value) const
      {
        if (!std::isfinite(value))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "A mesh coordinate or scale is nonfinite." << Alert::Raise;
        }
      }

      /**
       * @param d Reference dimension.
       * @param geometry Reference family.
       * @param map Transformation to validate before any device update.
       */
      void validateTransformation(
        size_t d, Polytope::Type geometry, const PolytopeTransformation& map) const
      {
        if (map.getReferenceDimension() != d || map.getPhysicalDimension() != m_sdim)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Inconsistent geometry-map dimensions." << Alert::Raise;
        }
        if (!dynamic_cast<const IdentityTransformation*>(&map) &&
          !dynamic_cast<const ParametricTransformation<Variational::RealP1Element>*>(
            &map))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Kokkos geometry supports identity and real P1 transformations."
            << Alert::Raise;
        }
        if (const auto* parametric =
              dynamic_cast<const ParametricTransformation<Variational::RealP1Element>*>(
                &map))
        {
          if (static_cast<size_t>(parametric->getPointMatrix().rows()) != m_sdim ||
            parametric->getPointMatrix().getCount() !=
              Polytope::Traits(geometry).getVertexCount())
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Invalid P1 geometry control points." << Alert::Raise;
          }
        }
      }

      /// @param face Face index. @returns Incident cell count for classification.
      size_t getIncidentCellCount(Index face) const
      {
        const size_t d = getDimension();
        if (!d)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "A zero-dimensional mesh has no faces." << Alert::Raise;
        }
        if (!m_connectivity.isPrepared(d - 1, d))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Prepare face-to-cell incidence with mesh.getConnectivity().compute("
            << d - 1 << ", " << d << ") before classifying faces." << Alert::Raise;
        }
        return m_connectivity.getIncidence({d - 1, d}, face).size();
      }

      /**
       * @param dimension Entity dimension.
       * @param attributes Optional label filter; null selects every label.
       * @param boundary Whether only boundary entities contribute.
       * @returns Resident quadrature sum copied to the host.
       */
      Real measure(
        size_t dimension, const FlatSet<Attribute>* attributes, bool boundary) const
      {
        if (dimension > getDimension() || (boundary && !getDimension()))
          return 0;
        if (boundary)
        {
          const size_t d = getDimension();
          if (!m_connectivity.isPrepared(d - 1, d))
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Prepare face-to-cell incidence with mesh.getConnectivity().compute("
              << d - 1 << ", " << d << ") before measuring the boundary." << Alert::Raise;
          }
        }
        const auto view = getView();
        const auto labels = upload(attributes
            ? std::vector<Attribute>(attributes->begin(), attributes->end())
            : std::vector<Attribute>{},
          "measure labels");
        const bool filter = attributes != nullptr;
        Real result = 0;
        for (size_t g = 0; g < 8; ++g)
        {
          const auto geometry = static_cast<Polytope::Type>(g);
          if (Polytope::Traits(geometry).getDimension() != dimension ||
            !getPolytopeCount(geometry))
            continue;
          const Polytope::Traits traits(geometry);
          // Resident maps are first order: match Polytope::getMeasure's
          // first-order policy, including its curved-map floor.
          constexpr size_t MinimumCurvedMeasureOrder = 8;
          size_t order = MinimumCurvedMeasureOrder;
          if (traits.isSimplex())
            order = 0;
          else if (dimension == m_sdim && geometry != Polytope::Type::Pyramid)
            order = dimension - 1;
          const auto& formula = QF::QuadratureFormula::get(order, geometry);
          std::vector<Real> points, weights;
          for (size_t q = 0; q < formula.getSize(); ++q)
          {
            const auto& point = formula.getPoint(q);
            for (size_t s = 0; s < dimension; ++s)
              points.push_back(point(s));
            weights.push_back(formula.getWeight(q));
          }
          const auto references = upload(points, "measure reference points");
          const auto quadratureWeights = upload(weights, "measure reference weights");
          Real subtotal = 0;
          ::Kokkos::parallel_reduce("Rodin mesh measure",
            policy(getPolytopeCount(dimension)),
            Measure{view, geometry, labels, references, quadratureWeights, dimension,
              filter, boundary},
            subtotal);
          result += subtotal;
        }
        return result;
      }

      ContextType m_context;
      ConnectivityType m_connectivity;
      size_t m_sdim = 0;
      Array<Real> m_coordinates, m_controls;
      Array<Attribute> m_attributes;
      Array<unsigned char> m_attributePresent;
      Array<GeometryKind> m_geometryKinds;
      Array<Index> m_controlOffsets;
      ::Kokkos::Array<Index, 5> m_layoutOffsets{};
      Revision m_revision;
      PolytopeTransformationIndex m_transformations;
      PolytopeQuadratureIndex m_quadratures;

      /// @brief Host copy handed out by share(), while some holder keeps it.
      mutable std::weak_ptr<Mesh<Rodin::Context::Local>> m_shared;
  };
}

#endif

/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_LOCATION_AABB_H
#define RODIN_LOCATION_AABB_H

#include <cmath>
#include <type_traits>
#include <array>
#include <atomic>
#include <mutex>
#include <cstdint>
#include <algorithm>
#include <limits>
#include <vector>
#include <map>
#include <utility>
#include <functional>
#include <Eigen/QR>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Context/ForwardDecls.h"

#include "Rodin/Types.h"
#include "Rodin/Geometry.h"

#include "ForwardDecls.h"

namespace Rodin::Location
{
  /**
   * @brief Bounding-volume-hierarchy point locator over axis-aligned boxes.
   *
   * | Specialization | Description |
   * |----------------|-------------|
   * | @ref AABB "AABB<MeshType>" | Local geometry, optionally restricted to supplied indices. |
   * | @ref AABB "AABB<MPIMesh>" (MPI header) | Owned shard entities with MPI-attached results; also derived MPI meshes. |
   * | Local Kokkos mesh (Rodin/Kokkos/Location/AABB.h) | Batched resident queries on affine simplices. |
   *
   * @section AABBArchitecture Architecture
   *
   * The locator answers the following geometric query. Given a physical point
   * @f$ x @f$, find a polytope @f$ K @f$ and a reference coordinate
   * @f$ \widehat x \in \widehat K @f$ such that
   * @f[
   *   x = T_K(\widehat x),
   * @f]
   * where @f$ T_K : \widehat K \to K @f$ is the polytope transformation. The
   * returned value is a Geometry::Point carrying the polytope, the recovered
   * reference coordinate and the physical coordinate.
   *
   * The implementation separates the query into two stages:
   *
   * - Broad phase. For each requested polytope dimension, a packed
   *   median-split bounding-volume hierarchy is built lazily over
   *   per-polytope axis-aligned boxes @f$ B_K @f$ satisfying
   *   @f[
   *     T_K(\widehat K) \subset B_K .
   *   @f]
   *   Tree nodes reject groups of polytopes, and leaf entries reject
   *   individual polytopes, using componentwise box containment. Optional
   *   control-hull projections reject further candidates before inversion.
   *
   * - Narrow phase. For each surviving candidate, the actual transformation
   *   is inverted by controlled Newton iteration, retrying from other
   *   reference points if the centroid attempt fails. A reference coordinate
   *   slightly outside the polytope is clipped back to it, then accepted only
   *   if the clipped point maps within physical tolerance of the query. The
   *   AABB never certifies membership; it only selects candidates to test.
   *
   * Boxes bound the whole curved image, not just sampled points on it. The
   * transformation is resampled on a unisolvent reference lattice and
   * converted into control points of a non-negative partition of unity
   * (Bernstein on simplices, tensor Bernstein on quadrilaterals, hexahedra
   * and wedges, the collapsed-coordinate basis on pyramids), whose extrema
   * bound the image in exact arithmetic. Numerical boxes include a conversion
   * roundoff allowance. Degree-one
   * factors need no conversion because the mapped vertices are already the control
   * points, so affine and multilinear cells keep the cheap vertex box. If a
   * box cannot be computed reliably, that entry remains unpruned. An
   * exhaustive narrow-phase fallback can also be enabled with
   * setExhaustiveFallback(). The degree is obtained from
   * PolytopeTransformation::getBounds(); unsupported maps remain unpruned.
   *
   * Physical tolerance is relative to the mesh bounding-box diagonal. The
   * reference tolerance only permits a small inversion overshoot before
   * clipping; physical residual is checked again after clipping. Queries are
   * thread-safe for concurrent queries on a fixed mesh and configuration.
   * Setters and mesh mutation must not overlap queries. The lazy build is
   * guarded by a mutex and
   * transformations are immutable after construction.
   */
  template <class MeshType>
  class AABB
  {
    public:
      /// Candidate local indices grouped by topological dimension.
      using Candidates = std::vector<std::vector<Index>>;

      /**
       * @brief Builds an index over an explicit candidate subset.
       *
       * Entries retain their original mesh indices. Omitted dimensions and
       * empty lists have no candidates, including in exhaustive fallback.
       * Ownership and other selection policies belong to the caller.
       * The tolerance scale still uses all mesh vertices. The candidate lists
       * are a snapshot. Reconstruct after topology, geometry or selection changes.
       * Empty lists above the mesh dimension are permitted for empty shards.
       * @param mesh Mesh whose original entity indices are retained.
       * @param candidates Local entity indices grouped by topological dimension.
       * @throws Alert::Exception For duplicate or out-of-range indices.
       */
      AABB(const MeshType& mesh, Candidates candidates)
        : AABB(mesh)
      {
        for (size_t d = 0; d < candidates.size(); ++d)
        {
          if (candidates[d].empty())
            continue;
          if (d > mesh.getDimension())
          {
            Alert::MemberFunctionException(*this, __func__)
              << "AABB candidate dimension exceeds the mesh dimension." << Alert::Raise;
          }
          auto sorted = candidates[d];
          std::sort(sorted.begin(), sorted.end());
          if (sorted.back() >= mesh.getPolytopeCount(d) ||
            std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
          {
            Alert::MemberFunctionException(*this, __func__)
              << "AABB candidate indices must be distinct and in range." << Alert::Raise;
          }
        }
        if (candidates.size() > m_index.size())
          m_index = std::vector<DimensionIndex>(candidates.size());
        m_candidates = std::move(candidates);
      }

      /**
       * @brief Builds a locator bound to a fixed mesh.
       * @param mesh Mesh on which the object is defined.
       */
      explicit AABB(const MeshType& mesh)
        : m_mesh(mesh),
          m_tolerance(DefaultPhysicalTolerance),
          m_referenceTolerance(DefaultReferenceTolerance),
          m_maxNewtonIterations(DefaultMaxNewtonIterations),
          m_exhaustiveFallback(false),
          m_projectionPruning(false),
          m_index(mesh.getDimension() + 1)
      {
        // A missing backend specialization must not silently select host queries.
        if constexpr (requires { mesh.getContext(); })
        {
          using MeshContext = std::remove_cvref_t<decltype(mesh.getContext())>;
          static_assert(!std::is_same_v<MeshContext, Context::MPI>,
            "Include Rodin/MPI/Location.h to locate points in an MPI mesh.");
          static_assert(!Context::IsKokkos<MeshContext>::value,
            "Kokkos meshes require a resident locator. For a local Kokkos mesh "
            "include Rodin/Kokkos/Location/AABB.h.");
        }
        computeScale();
      }

      /**
       * Relative physical tolerance (scaled by the mesh diagonal).
       * @returns The tolerance.
       */
      Real getTolerance() const
      {
        return m_tolerance;
      }

      /**
       * Sets the relative physical tolerance and invalidates the index.
       * @param tolerance Tolerance used by the operation.
       * @returns Reference to this object after the operation.
       */
      AABB& setTolerance(Real tolerance)
      {
        if (!std::isfinite(tolerance) || tolerance < Real(0))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "AABB physical tolerance must be finite and nonnegative." << Alert::Raise;
        }
        m_tolerance = tolerance;
        invalidate();
        return *this;
      }

      /**
       * Maximum reference-space overshoot before clipping and residual check.
       * @returns The reference tolerance.
       */
      Real getReferenceTolerance() const
      {
        return m_referenceTolerance;
      }

      /**
       * @brief Sets the maximum reference-space overshoot before clipping.
       * @param tolerance Tolerance used by the operation.
       * @returns Reference to this object after the operation.
       */
      AABB& setReferenceTolerance(Real tolerance)
      {
        if (!std::isfinite(tolerance) || tolerance < Real(0))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "AABB reference tolerance must be finite and nonnegative." << Alert::Raise;
        }
        m_referenceTolerance = tolerance;
        return *this;
      }

      /**
       * @brief Enables the exhaustive narrow-phase fallback on broad-phase
       * miss.
       *
       * Useful as a diagnostic when a transformation's degree metadata does
       * not describe its image. Unreliable control-point conversions already
       * leave their entries unpruned. Costs one full narrow-phase sweep per miss.
       * @returns Reference to this object after the operation.
       * @param fallback Whether to enable the exhaustive fallback search.
       */
      AABB& setExhaustiveFallback(bool fallback)
      {
        m_exhaustiveFallback = fallback;
        return *this;
      }

      /**
       * @brief Enables control-hull projections in addition to axis-aligned boxes.
       *
       * Disabled by default because construction and storage costs depend on
       * geometry and query reuse. Enable to reduce Newton retries on overlapping
       * boxes during repeated point location. Membership checks and
       * Newton seed retries are unchanged. Invalidates the existing index.
       * @returns Reference to this object after the operation.
       * @param enabled Whether to enable projection-based pruning.
       */
      AABB& setProjectionPruning(bool enabled)
      {
        m_projectionPruning = enabled;
        invalidate(false);
        return *this;
      }

      /**
       * @brief Locates a physical point on a polytope of the requested dimension.
       *
       * Returns an empty optional when the point is outside every candidate
       * polytope, when the coordinate dimension is incompatible with the mesh,
       * or when the inverse transformation does not pass the residual checks.
       * @param x Point at which the operation is evaluated.
       * @param dimension Topological dimension of the entities to search.
       * @returns Located mesh point, or an empty optional when the query cannot be certified.
       */
      Optional<Geometry::Point> locate(
        size_t dimension, const Math::SpatialPoint& x) const
      {
        if (dimension >= m_index.size())
          return {};
        if (static_cast<size_t>(x.size()) != m_mesh.get().getSpaceDimension())
          return {};
        if (!isFinite(x))
          return {};

        const DimensionIndex& index = ensureBuilt(dimension);
        if (auto p = traverse(index, dimension, x))
          return p;
        if (m_exhaustiveFallback)
          return exhaustive(index, dimension, x);
        return {};
      }

      /**
       * @brief Locates a physical point on a cell of the mesh dimension.
       * @param x Point at which the operation is evaluated.
       * @returns Located mesh point, or an empty optional when the query cannot be certified.
       */
      Optional<Geometry::Point> locate(const Math::SpatialPoint& x) const
      {
        return locate(m_mesh.get().getDimension(), x);
      }

    private:
      /// Ambient dimension supported by the spatial coordinate storage.
      static constexpr size_t MaxSpaceDimension = 3;

      /// Leaf capacity balancing tree traversal and candidate scans.
      static constexpr size_t LeafSize = 8;

      /**
       * Median splits give logarithmic depth; this capacity accommodates the
       * supported 32-bit entry range with spare traversal slots.
       */
      static constexpr int32_t StackDepth = 64;

      /// Default physical residual tolerance, relative to the mesh diagonal.
      static constexpr Real DefaultPhysicalTolerance = Real(1e-10);

      /// Default permitted reference-space overshoot before clipping.
      static constexpr Real DefaultReferenceTolerance = Real(1e-10);

      /// Work limit per Newton seed; it does not guarantee convergence.
      static constexpr size_t DefaultMaxNewtonIterations = 16;

      /**
       * Roundoff allowance in reference coordinates, measured in machine epsilons.
       * This is a numerical policy margin, not an error bound for the inverse map.
       */
      static constexpr Real ReferenceRoundoffFactor = Real(16);

      /**
       * The divergence guard uses the order-one scale of reference-cell coordinates.
       * The generous radius permits intermediate overshoot without accepting it.
       */
      static constexpr Real MaxReferenceNorm = Real(1e3);

      /// Squared divergence radius, derived for squared-length comparisons.
      static constexpr Real MaxReferenceNormSquared = MaxReferenceNorm * MaxReferenceNorm;

      /// Try a vertex and its midpoint with the centroid after the centroid seed.
      static constexpr size_t SeedsPerVertex = 2;

      /// Equal weights place the second seed exactly at that midpoint.
      static constexpr Real SeedCentroidWeight = Real(0.5);

      /// Halve a rejected step to search toward the current iterate.
      static constexpr Real BacktrackingContraction = Real(0.5);

      /**
       * Work limit including the full-step trial; the last scale is 2^-23.
       * Exhausting this budget rejects the seed, rather than certifying a miss.
       */
      static constexpr size_t MaxBacktrackingTrials = 24;

      /**
       * Require the estimated correction to fit within one quarter of the
       * reference accuracy before skipping another Jacobian evaluation.
       * This conservative policy margin is heuristic, not a convergence proof.
       */
      static constexpr Real CorrectionEstimateMargin = Real(0.25);

      /**
       * Conversion roundoff allowance in machine epsilons per basis entry.
       * This heuristic accounts for conditioning; it is not an interval proof.
       */
      static constexpr Real ControlRoundoffFactor = Real(32);

      /**
       * Cubic and higher tensor factors use line conversions. Small dense
       * products avoid the line-loop overhead on quadratic factors.
       */
      static constexpr size_t MinSeparableTensorDegree = 3;

      /**
       * Euclidean norm with the cheap squared-norm path at ordinary scales.
       * Scaling avoids overflow and avoids classifying nonzero tiny vectors as zero.
       * @param v Vector whose norm or finiteness is tested.
       * @returns Euclidean norm evaluated with scaling when needed to avoid overflow or underflow.
       */
      static Real stableNorm(const Math::SpatialPoint& v)
      {
        const Real squared = v.squaredNorm();
        if (std::isnormal(squared))
          return std::sqrt(squared);
        Real norm = 0;
        for (Eigen::Index i = 0; i < v.size(); ++i)
          norm = std::hypot(norm, v[i]);
        return norm;
      }

      /**
       * @brief Tests whether every coordinate is finite.
       * @param v Vector whose norm or finiteness is tested.
       * @returns True if all entries are finite.
       */

      static bool isFinite(const Math::SpatialPoint& v)
      {
        for (Eigen::Index i = 0; i < v.size(); ++i)
        {
          if (!std::isfinite(v[i]))
            return false;
        }
        return true;
      }

      /**
       * @brief Tests whether every coordinate is finite.
       * @param m Matrix whose entries are tested for finiteness.
       * @returns True if all entries are finite.
       */

      static bool isFinite(const Math::SpatialMatrix<Real>& m)
      {
        for (Eigen::Index i = 0; i < m.rows(); ++i)
        {
          for (Eigen::Index j = 0; j < m.cols(); ++j)
          {
            if (!std::isfinite(m(i, j)))
              return false;
          }
        }
        return true;
      }

      using Bound = std::array<Real, MaxSpaceDimension>;

      struct Node
      {
        Bound lo;
        Bound hi;
        int32_t left; ///< Left child, or -1 for a leaf
        int32_t right; ///< Right child (valid when left >= 0)
        uint32_t begin; ///< First entry (valid for leaves)
        uint32_t end; ///< One past last entry (valid for leaves)
      };

      struct ProjectionBound
      {
        Bound normal;
        Real upper;
      };

      struct ProjectionRange
      {
        size_t begin = 0;
        size_t end = 0;
      };

      struct DimensionIndex
      {
        std::vector<Node> nodes;
        std::vector<Index> entries; ///< Polytope indices, leaf-ordered
        std::vector<Bound> entryLo; ///< Per-entry box, leaf-ordered
        std::vector<Bound> entryHi;
        std::vector<ProjectionBound> projections;
        std::vector<ProjectionRange> projectionRanges;
        std::atomic<bool> built{false};
        mutable std::mutex mutex;
      };

      /**
       * @brief Invalidates the spatial indexes and optionally updates the mesh scale.
       * @param updateScale Whether to recompute the mesh scale used by relative tolerances.
       */

      void invalidate(bool updateScale = true)
      {
        for (auto& index : m_index)
        {
          std::lock_guard lock(index.mutex);
          index.nodes.clear();
          index.entries.clear();
          index.entryLo.clear();
          index.entryHi.clear();
          index.projections.clear();
          index.projectionRanges.clear();
          index.built.store(false, std::memory_order_release);
        }
        if (updateScale)
          computeScale();
      }

      void computeScale()
      {
        const auto& mesh = m_mesh.get();
        const size_t sdim = mesh.getSpaceDimension();
        Bound lo, hi;
        lo.fill(std::numeric_limits<Real>::infinity());
        hi.fill(-std::numeric_limits<Real>::infinity());
        for (Index v = 0; v < mesh.getVertexCount(); ++v)
        {
          const auto& x = mesh.getVertexCoordinates(v);
          for (size_t i = 0; i < sdim; ++i)
          {
            lo[i] = std::min(lo[i], x[static_cast<Eigen::Index>(i)]);
            hi[i] = std::max(hi[i], x[static_cast<Eigen::Index>(i)]);
          }
        }
        Real diag = 0;
        for (size_t i = 0; i < sdim; ++i)
        {
          const Real e = hi[i] - lo[i];
          if (std::isfinite(e))
            diag = std::hypot(diag, e);
          else if (lo[i] <= hi[i])
            diag = std::numeric_limits<Real>::max();
        }
        m_scale =
          diag > Real(0) ? std::min(diag, std::numeric_limits<Real>::max()) : Real(1);
      }

      /**
       * Effective physical tolerance in mesh units.
       * @returns Configured tolerance multiplied by the mesh scale and capped at the largest finite scalar.
       */
      Real physicalTolerance() const
      {
        return std::min(m_tolerance * m_scale, std::numeric_limits<Real>::max());
      }

      /**
       * @brief Builds the entity-dimension index on demand.
       * @param dimension Topological dimension of the indexed entities.
       * @returns Reference to the current spatial index for the requested dimension.
       */

      const DimensionIndex& ensureBuilt(size_t dimension) const
      {
        DimensionIndex& index = m_index[dimension];
        if (!index.built.load(std::memory_order_acquire))
        {
          std::lock_guard lock(index.mutex);
          if (!index.built.load(std::memory_order_relaxed))
          {
            build(index, dimension);
            index.built.store(true, std::memory_order_release);
          }
        }
        return index;
      }

      /**
       * @brief Builds the spatial index for an entity dimension.
       * @param index Spatial index for the selected entity dimension.
       * @param dimension Topological dimension of the indexed entities.
       */

      void build(DimensionIndex& index, size_t dimension) const
      {
        // Select the traversal policy once, so ordinary mesh builds retain
        // their original loop without a per-entry subset branch or callback.
        if (m_candidates)
          build<true>(index, dimension);
        else
          build<false>(index, dimension);
      }

      /**
       * @brief Builds bounds and the tree for the selected traversal policy.
       * @tparam Restricted Whether to traverse only the supplied candidate indices.
       * @param index Spatial index receiving the entity bounds and tree.
       * @param dimension Topological dimension of the indexed entities.
       */
      template <bool Restricted>
      void build(DimensionIndex& index, size_t dimension) const
      {
        const auto& mesh = m_mesh.get();
        const size_t sdim = mesh.getSpaceDimension();
        const std::vector<Index>* selected = nullptr;
        if constexpr (Restricted)
        {
          selected =
            dimension < m_candidates->size() ? &(*m_candidates)[dimension] : nullptr;
        }
        const size_t count = Restricted ? (selected ? selected->size() : 0)
                                        : mesh.getPolytopeCount(dimension);
        const bool projectionsEnabled =
          m_projectionPruning && dimension == sdim && dimension > 1;

        index.entries.clear();
        index.nodes.clear();
        index.entryLo.clear();
        index.entryHi.clear();
        index.projections.clear();
        index.projectionRanges.clear();
        if (count == 0)
          return;

        // Per-entry boxes and centroids in flat storage.
        std::vector<Bound> lo(count), hi(count);
        std::vector<Bound> mid(count);
        index.entries.reserve(count);
        std::vector<ProjectionRange> ranges(projectionsEnabled ? count : 0);
        auto it = mesh.getPolytope(dimension);
        Geometry::Polytope candidate(dimension, 0, mesh);
        for (size_t n = 0; n < count; ++n)
        {
          const Geometry::Polytope& polytope = [&]() -> const Geometry::Polytope& {
            if constexpr (Restricted)
            {
              // Sparse indices are mesh-local handles, so no iterator allocation
              // is needed for an individual candidate.
              candidate = Geometry::Polytope(dimension, (*selected)[n], mesh);
              return candidate;
            }
            else
              return *it;
          }();
          if (projectionsEnabled)
            ranges[n].begin = index.projections.size();
          makeBox(polytope, lo[n], hi[n], index.projections);
          if (projectionsEnabled)
            ranges[n].end = index.projections.size();
          for (size_t i = 0; i < sdim; ++i)
          {
            mid[n][i] = std::isfinite(lo[n][i]) && std::isfinite(hi[n][i])
              ? Real(0.5) * lo[n][i] + Real(0.5) * hi[n][i]
              : Real(0);
          }
          index.entries.push_back(polytope.getIndex());
          if constexpr (!Restricted)
            ++it;
        }

        std::vector<uint32_t> order(count);
        for (uint32_t i = 0; i < count; ++i)
          order[i] = i;

        index.nodes.reserve(2 * count / LeafSize + 2);
        buildNode(index, order, 0, static_cast<uint32_t>(count), lo, hi, mid, sdim);

        // Reorder entries to leaf order so leaves are contiguous. The boxes
        // follow, so that a leaf can reject a candidate before inverting it.
        std::vector<Index> reordered(count);
        index.entryLo.resize(count);
        index.entryHi.resize(count);
        index.projectionRanges.resize(projectionsEnabled ? count : 0);
        for (size_t i = 0; i < count; ++i)
        {
          reordered[i] = index.entries[order[i]];
          index.entryLo[i] = lo[order[i]];
          index.entryHi[i] = hi[order[i]];
          if (projectionsEnabled)
            index.projectionRanges[i] = ranges[order[i]];
        }
        index.entries = std::move(reordered);
        if (index.projections.empty())
          std::vector<ProjectionRange>().swap(index.projectionRanges);
      }

      /**
       * @brief Partitions an entity range and builds a bounding-volume tree node.
       * @param index Spatial index for the selected entity dimension.
       * @param order Entity permutation partitioned during tree construction.
       * @param begin Beginning of the entity range to partition.
       * @param end End of the entity range to partition.
       * @param lo Lower bounding coordinates.
       * @param hi Upper bounding coordinates.
       * @param mid Entity bounding-box centers used for splitting.
       * @param sdim Physical coordinate dimension.
       * @returns Index of the newly built node in the dimension index.
       */

      int32_t buildNode(DimensionIndex& index, std::vector<uint32_t>& order,
        uint32_t begin, uint32_t end, const std::vector<Bound>& lo,
        const std::vector<Bound>& hi, const std::vector<Bound>& mid, size_t sdim) const
      {
        const int32_t self = static_cast<int32_t>(index.nodes.size());
        index.nodes.emplace_back();
        {
          Node& node = index.nodes.back();
          node.lo.fill(std::numeric_limits<Real>::infinity());
          node.hi.fill(-std::numeric_limits<Real>::infinity());
          for (uint32_t k = begin; k < end; ++k)
          {
            for (size_t i = 0; i < sdim; ++i)
            {
              node.lo[i] = std::min(node.lo[i], lo[order[k]][i]);
              node.hi[i] = std::max(node.hi[i], hi[order[k]][i]);
            }
          }
          node.left = -1;
          node.right = -1;
          node.begin = begin;
          node.end = end;
        }

        if (end - begin <= LeafSize)
          return self;

        // Split on the widest centroid axis; fall back to a leaf when the
        // centroids are degenerate (all identical).
        Bound clo, chi;
        clo.fill(std::numeric_limits<Real>::infinity());
        chi.fill(-std::numeric_limits<Real>::infinity());
        for (uint32_t k = begin; k < end; ++k)
        {
          for (size_t i = 0; i < sdim; ++i)
          {
            clo[i] = std::min(clo[i], mid[order[k]][i]);
            chi[i] = std::max(chi[i], mid[order[k]][i]);
          }
        }
        size_t axis = 0;
        Real extent = Real(0);
        for (size_t i = 0; i < sdim; ++i)
        {
          const Real e = chi[i] - clo[i];
          if (e > extent)
          {
            extent = e;
            axis = i;
          }
        }
        if (!(extent > Real(0)))
          return self;

        const uint32_t midIdx = (begin + end) / 2;
        std::nth_element(order.begin() + begin, order.begin() + midIdx,
          order.begin() + end,
          [&](uint32_t a, uint32_t b) { return mid[a][axis] < mid[b][axis]; });

        const int32_t left = buildNode(index, order, begin, midIdx, lo, hi, mid, sdim);
        const int32_t right = buildNode(index, order, midIdx, end, lo, hi, mid, sdim);
        index.nodes[self].left = left;
        index.nodes[self].right = right;
        return self;
      }

      /**
       * @brief Expands a bounding box by the physical padding.
       * @param lo Lower bounding coordinates.
       * @param hi Upper bounding coordinates.
       * @param pad Physical padding added to the box.
       * @param sdim Physical coordinate dimension.
       */

      void padBox(Bound& lo, Bound& hi, Real pad, size_t sdim) const
      {
        for (size_t i = 0; i < sdim; ++i)
        {
          lo[i] = std::nextafter(lo[i] - pad, -std::numeric_limits<Real>::infinity());
          hi[i] = std::nextafter(hi[i] + pad, std::numeric_limits<Real>::infinity());
        }
      }

      /**
       * @brief Adds conservative hull projections along mapped reference-face normals.
       *
       * Every image point is a convex combination of the control points, so its
       * projection cannot exceed their maximum. Axis-aligned directions are
       * already covered by the AABB. Normals select useful directions only;
       * they do not assert that curved faces themselves are planar.
       * @param polytope Mesh entity whose physical image is bounded.
       * @param enclosure Conservative enclosure of the mapped entity.
       * @param projections Output directional projection bounds.
       */
      void makeProjections(const Geometry::Polytope& polytope,
        const Geometry::Bounds& enclosure,
        std::vector<ProjectionBound>& projections) const
      {
        const Geometry::Polytope::Traits traits(polytope.getGeometry());
        const size_t dimension = polytope.getDimension();
        const size_t sdim = m_mesh.get().getSpaceDimension();
        if (!m_projectionPruning || dimension != sdim || dimension < 2)
          return;
        Math::SpatialMatrix<Real> jac;
        polytope.getTransformation().jacobian(jac, traits.getCentroid());
        if (!isFinite(jac) || !std::isnormal(jac.determinant()))
          return;
        const auto& hs = traits.getHalfSpace();
        for (Eigen::Index face = 0; face < hs.vector.size(); ++face)
        {
          Math::SpatialPoint refNormal(dimension);
          for (size_t i = 0; i < dimension; ++i)
            refNormal[i] = hs.matrix(face, i);
          auto normal = jac.transpose().solve(refNormal);
          const Real norm = stableNorm(normal);
          if (!(norm > Real(0)) || !std::isfinite(norm))
            continue;
          normal /= norm;
          size_t nonzero = 0;
          for (size_t i = 0; i < sdim; ++i)
            nonzero += normal[i] != Real(0);
          if (nonzero <= 1)
            continue;
          const Real upper =
            std::nextafter(enclosure.getSupport(normal) + physicalTolerance(),
              std::numeric_limits<Real>::infinity());
          if (!std::isfinite(upper))
            continue;
          ProjectionBound bound{};
          for (size_t i = 0; i < sdim; ++i)
            bound.normal[i] = normal[i];
          bound.upper = upper;
          projections.push_back(bound);
        }
      }

      /**
       * @brief Bounds the physical image of a mesh entity.
       * @param polytope Mesh entity whose physical image is bounded.
       * @param lo Lower bounding coordinates.
       * @param hi Upper bounding coordinates.
       * @param projections Output directional projection bounds.
       */

      void makeBox(const Geometry::Polytope& polytope, Bound& lo, Bound& hi,
        std::vector<ProjectionBound>& projections) const
      {
        const auto& mesh = m_mesh.get();
        const size_t sdim = mesh.getSpaceDimension();
        lo.fill(std::numeric_limits<Real>::infinity());
        hi.fill(-std::numeric_limits<Real>::infinity());

        const Real physTol = physicalTolerance();
        if (polytope.getDimension() == 0)
        {
          const auto& x = mesh.getVertexCoordinates(polytope.getIndex());
          for (size_t i = 0; i < sdim; ++i)
          {
            lo[i] = hi[i] = x[static_cast<Eigen::Index>(i)];
          }
          padBox(lo, hi, physTol, sdim);
          return;
        }

        const auto& transformation = polytope.getTransformation();
        auto enclosure = transformation.getBounds();
        if (!enclosure)
        {
          if (const auto degree = transformation.getDegree())
            enclosure.emplace(transformation, polytope.getGeometry(), *degree);
        }
        if (enclosure)
        {
          Math::SpatialVector<Real> direction(sdim);
          direction.setZero();
          for (size_t i = 0; i < sdim; ++i)
          {
            direction[i] = 1;
            hi[i] = enclosure->getSupport(direction);
            direction[i] = -1;
            lo[i] = -enclosure->getSupport(direction);
            direction[i] = 0;
          }
          makeProjections(polytope, *enclosure, projections);
          padBox(lo, hi, physTol, sdim);
          return;
        }
        lo.fill(-std::numeric_limits<Real>::infinity());
        hi.fill(std::numeric_limits<Real>::infinity());
      }

      /**
       * @brief Tests whether a physical point is inside an axis-aligned box.
       * @param lo Lower bounding coordinates.
       * @param hi Upper bounding coordinates.
       * @param x Evaluation coordinate or physical query point.
       * @param sdim Physical coordinate dimension.
       * @returns True when every coordinate lies within the box bounds.
       */

      bool boxContains(
        const Bound& lo, const Bound& hi, const Math::SpatialPoint& x, size_t sdim) const
      {
        for (size_t i = 0; i < sdim; ++i)
        {
          const Real xi = x[static_cast<Eigen::Index>(i)];
          if (xi < lo[i] || xi > hi[i])
            return false;
        }
        return true;
      }

      /**
       * @brief Tests whether a physical point is inside an axis-aligned box.
       * @param node Tree node whose box is tested.
       * @param x Evaluation coordinate or physical query point.
       * @param sdim Physical coordinate dimension.
       * @returns True when every coordinate lies within the box bounds.
       */

      bool boxContains(const Node& node, const Math::SpatialPoint& x, size_t sdim) const
      {
        return boxContains(node.lo, node.hi, x, sdim);
      }

      /**
       * @brief Tests reference-cell containment with the configured tolerance.
       * @param traits Reference-cell geometry traits.
       * @param rc Reference coordinates, updated when inversion or clipping is requested.
       * @param needsClip Output flag indicating whether accepted reference coordinates require clipping.
       * @returns True when the point is accepted; the clipping flag reports whether it needs projection onto the reference boundary.
       */

      bool containsReference(const Geometry::Polytope::Traits& traits,
        const Math::SpatialPoint& rc, bool& needsClip) const
      {
        needsClip = false;
        if (traits.getDimension() == 0)
          return rc.size() == 0;
        if (!isFinite(rc))
          return false;

        const auto& hs = traits.getHalfSpace();
        for (Eigen::Index i = 0; i < hs.vector.size(); ++i)
        {
          const Real margin = hs.vector[i] - rc.dot(hs.matrix.row(i).transpose());
          if (!(margin >= -m_referenceTolerance))
            return false;
          needsClip |= margin < Real(0);
        }
        return true;
      }

      /**
       * @brief Projects reference coordinates onto the reference-cell boundary.
       * @param geometry Reference-cell geometry.
       * @param rc Reference coordinates, updated when inversion or clipping is requested.
       */

      void clipReference(Geometry::Polytope::Type geometry, Math::SpatialPoint& rc) const
      {
        using G = Geometry::Polytope::Type;
        auto clipSimplex = [&](size_t dimension) {
          Real sum = 0;
          for (size_t i = 0; i < dimension; ++i)
          {
            rc[i] = std::max(Real(0), rc[i]);
            sum += rc[i];
          }
          if (sum > Real(1))
          {
            for (size_t i = 0; i < dimension; ++i)
              rc[i] /= sum;
          }
        };

        switch (geometry)
        {
          case G::Point:
            break;
          case G::Segment:
            rc[0] = std::clamp(rc[0], Real(0), Real(1));
            break;
          case G::Triangle:
            clipSimplex(2);
            break;
          case G::Tetrahedron:
            clipSimplex(3);
            break;
          case G::Quadrilateral:
            rc[0] = std::clamp(rc[0], Real(0), Real(1));
            rc[1] = std::clamp(rc[1], Real(0), Real(1));
            break;
          case G::Hexahedron:
            for (size_t i = 0; i < 3; ++i)
              rc[i] = std::clamp(rc[i], Real(0), Real(1));
            break;
          case G::Wedge:
            clipSimplex(2);
            rc[2] = std::clamp(rc[2], Real(0), Real(1));
            break;
          case G::Pyramid:
            rc[2] = std::clamp(rc[2], Real(0), Real(1));
            rc[0] = std::clamp(rc[0], Real(0), Real(1) - rc[2]);
            rc[1] = std::clamp(rc[1], Real(0), Real(1) - rc[2]);
            break;
        }
      }

      /**
       * @brief Inverts a valid, injective map from several seeds with controlled steps.
       * @param transformation Map from reference to physical coordinates.
       * @param geometry Reference-cell geometry.
       * @param traits Reference-cell geometry traits.
       * @param x Evaluation coordinate or physical query point.
       * @param rc Reference coordinates, updated when inversion or clipping is requested.
       * @returns True when an accepted inverse-map iterate is found; false when inversion fails.
       */
      bool invert(const Geometry::PolytopeTransformation& transformation,
        Geometry::Polytope::Type geometry, const Geometry::Polytope::Traits& traits,
        const Math::SpatialPoint& x, Math::SpatialPoint& rc) const
      {
        const Real physTol = physicalTolerance();

        const Real referenceAccuracy = std::max(
          m_tolerance, ReferenceRoundoffFactor * std::numeric_limits<Real>::epsilon());

        const size_t rdim = traits.getDimension();
        const size_t pdim = static_cast<size_t>(x.size());
        using G = Geometry::Polytope::Type;
        const bool affineSimplex = transformation.getDegree() &&
          *transformation.getDegree() <= 1 &&
          (geometry == G::Segment || geometry == G::Triangle ||
            geometry == G::Tetrahedron);
        Math::SpatialPoint mapped;
        Math::SpatialMatrix<Real> jac;
        Math::SpatialPoint residual;
        Math::SpatialPoint step;
        Math::SpatialPoint candidate;
        Math::SpatialPoint candidateMapped;
        auto accept = [&]() {
          bool needsClip;
          if (!containsReference(traits, rc, needsClip))
            return false;
          if (!needsClip)
            return true;
          clipReference(geometry, rc);
          Math::SpatialPoint clippedMapped;
          transformation.transform(clippedMapped, rc);
          return isFinite(clippedMapped) && stableNorm(x - clippedMapped) <= physTol;
        };

        for (size_t seed = 0;
             seed == 0 || seed < 1 + SeedsPerVertex * traits.getVertexCount(); ++seed)
        {
          if (seed == 0)
            rc = traits.getCentroid();
          else if (seed % SeedsPerVertex == 1)
            rc = traits.getVertex((seed - 1) / SeedsPerVertex);
          else
          {
            rc = SeedCentroidWeight *
              (traits.getCentroid() +
                traits.getVertex((seed - SeedsPerVertex) / SeedsPerVertex));
          }
          transformation.transform(mapped, rc);
          if (!isFinite(mapped))
            continue;
          residual = x - mapped;
          Real residualNorm = stableNorm(residual);
          for (size_t iteration = 0; iteration < m_maxNewtonIterations; ++iteration)
          {
            if (residualNorm == Real(0))
            {
              if (accept())
                return true;
              // Injectivity inside the reference cell says nothing about the
              // polynomial extension outside it. Try the next seed.
              break;
            }
            transformation.jacobian(jac, rc);
            if (!isFinite(jac))
              break;

            if (rdim == pdim)
            {
              Real determinant = jac.determinant();
              if (!std::isnormal(determinant))
              {
                // Rescale the system before the determinant test: small valid
                // cells can have determinants that underflow, and large ones
                // can overflow. The solution is unchanged by common scaling.
                Real scale = 0;
                for (size_t i = 0; i < pdim; ++i)
                {
                  for (size_t j = 0; j < rdim; ++j)
                    scale = std::max(scale, std::abs(jac(i, j)));
                }
                if (!(scale > Real(0)))
                  break;
                for (size_t i = 0; i < pdim; ++i)
                {
                  residual[i] /= scale;
                  for (size_t j = 0; j < rdim; ++j)
                    jac(i, j) /= scale;
                }
                determinant = jac.determinant();
                if (!std::isfinite(determinant) || determinant == Real(0))
                  break;
              }
              if (rdim == 1)
              {
                step.resize(1);
                step[0] = residual[0] / determinant;
              }
              else
              {
                step = jac.solve(residual);
              }
            }
            else
            {
              // Bounded storage keeps these <=3-dimensional QR solves off the heap.
              using Dense = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic,
                Eigen::ColMajor, MaxSpaceDimension, MaxSpaceDimension>;
              using Vector = Eigen::Matrix<Real, Eigen::Dynamic, 1, Eigen::ColMajor,
                MaxSpaceDimension, 1>;
              Dense dense(pdim, rdim);
              Vector rhs(pdim);
              for (size_t i = 0; i < pdim; ++i)
              {
                rhs[i] = residual[i];
                for (size_t j = 0; j < rdim; ++j)
                  dense(i, j) = jac(i, j);
              }
              const Real scale = dense.cwiseAbs().maxCoeff();
              if (scale > Real(0) && !std::isnormal(scale * scale))
              {
                dense /= scale;
                rhs /= scale;
              }
              Eigen::ColPivHouseholderQR<Dense> qr(dense);
              if (qr.rank() < static_cast<Eigen::Index>(rdim))
                break;
              step = qr.solve(rhs);
            }
            if (!isFinite(step))
              break;
            if (affineSimplex)
            {
              rc += step;
              if (rc.squaredNorm() > MaxReferenceNormSquared)
                return false;
              bool needsClip;
              if (!containsReference(traits, rc, needsClip))
                return false;
              if (needsClip)
                clipReference(geometry, rc);
              transformation.transform(mapped, rc);
              return isFinite(mapped) && stableNorm(x - mapped) <= physTol;
            }
            const Real stepNorm = stableNorm(step);
            // A small physical residual alone can hide a large coordinate
            // error on a thin element. Also require a small reference update.
            if (residualNorm <= physTol && stepNorm <= referenceAccuracy)
            {
              if (accept())
                return true;
              break;
            }
            if (stepNorm == Real(0))
              break;

            Real alpha = 1;
            bool advanced = false;
            bool retrySeed = false;
            candidate = rc + step;
            for (size_t trial = 0; trial < MaxBacktrackingTrials; ++trial)
            {
              if (candidate.squaredNorm() <= MaxReferenceNormSquared)
              {
                transformation.transform(candidateMapped, candidate);
                residual = x - candidateMapped;
                const Real candidateResidualNorm = stableNorm(residual);
                // Strict decrease also rejects NaN and infinite trial residuals.
                if (candidateResidualNorm < residualNorm)
                {
                  rc = candidate;
                  if (candidateResidualNorm == Real(0))
                  {
                    if (accept())
                      return true;
                    retrySeed = true;
                    break;
                  }
                  // Estimate the remaining reference correction using
                  // this step's residual ratio. Skip the next Jacobian
                  // only when the estimate is well below tolerance.
                  if (candidateResidualNorm <= physTol && alpha == Real(1) &&
                    candidateResidualNorm / residualNorm * stepNorm <=
                      CorrectionEstimateMargin * referenceAccuracy)
                  {
                    if (accept())
                      return true;
                    retrySeed = true;
                    break;
                  }
                  residualNorm = candidateResidualNorm;
                  advanced = true;
                  break;
                }
              }
              alpha *= BacktrackingContraction;
              candidate = rc + alpha * step;
            }
            if (retrySeed)
              break;
            if (!advanced)
            {
              // A floating-point stationary point can have a small residual
              // even when another Newton correction cannot reduce it.
              if (residualNorm <= physTol && accept())
                return true;
              if (residualNorm <= physTol)
                break;
              break;
            }
          }
          if (affineSimplex)
            return false;
        }
        return false;
      }

      /**
       * @brief Certifies containment in one candidate mesh entity.
       * @param dimension Topological dimension of the indexed entities.
       * @param polytopeIndex Index of the candidate mesh entity.
       * @param x Evaluation coordinate or physical query point.
       * @returns Located reference/physical point, or an empty optional when certification fails.
       */

      Optional<Geometry::Point> narrowPhase(
        size_t dimension, Index polytopeIndex, const Math::SpatialPoint& x) const
      {
        const auto& mesh = m_mesh.get();
        const Geometry::Polytope polytope = *mesh.getPolytope(dimension, polytopeIndex);

        if (dimension == 0)
        {
          if (stableNorm(mesh.getVertexCoordinates(polytopeIndex) - x) <=
            physicalTolerance())
            return Geometry::Point(polytope, Math::SpatialPoint(0), x);
          return {};
        }

        const auto geometry = polytope.getGeometry();
        const Geometry::Polytope::Traits traits(geometry);
        Math::SpatialPoint rc;
        if (!invert(polytope.getTransformation(), geometry, traits, x, rc))
          return {};
        return Geometry::Point(polytope, rc, x);
      }

      /**
       * @brief Traverses the spatial index and certifies candidate entities.
       * @param index Spatial index for the selected entity dimension.
       * @param dimension Topological dimension of the indexed entities.
       * @param x Evaluation coordinate or physical query point.
       * @returns First certified containing point, or an empty optional when no candidate contains the query.
       */

      Optional<Geometry::Point> traverse(
        const DimensionIndex& index, size_t dimension, const Math::SpatialPoint& x) const
      {
        if (index.nodes.empty())
          return {};

        const size_t sdim = m_mesh.get().getSpaceDimension();
        std::array<int32_t, StackDepth> stack;
        int32_t top = 0;
        stack[top++] = 0;
        while (top > 0)
        {
          const Node& node = index.nodes[stack[--top]];
          if (!boxContains(node, x, sdim))
            continue;
          if (node.left < 0)
          {
            for (uint32_t k = node.begin; k < node.end; ++k)
            {
              // The entry box bounds the polytope, curvature included, so a
              // miss here rules the candidate out without a Newton inversion.
              if (!boxContains(index.entryLo[k], index.entryHi[k], x, sdim))
                continue;
              bool outsideHull = false;
              const auto range = index.projectionRanges.empty()
                ? ProjectionRange{}
                : index.projectionRanges[k];
              for (size_t j = range.begin; j < range.end; ++j)
              {
                const auto& projection = index.projections[j];
                Real value = 0;
                for (size_t i = 0; i < sdim; ++i)
                  value += projection.normal[i] * x[i];
                if (value > projection.upper)
                {
                  outsideHull = true;
                  break;
                }
              }
              if (outsideHull)
                continue;
              if (auto p = narrowPhase(dimension, index.entries[k], x))
                return p;
            }
            continue;
          }
          assert(top + 2 <= StackDepth);
          stack[top++] = node.left;
          stack[top++] = node.right;
        }
        return {};
      }

      /**
       * @brief Tests every indexed entity when tree traversal does not locate the point.
       * @param index Spatial index for the selected entity dimension.
       * @param dimension Topological dimension of the indexed entities.
       * @param x Evaluation coordinate or physical query point.
       * @returns First certified containing point, or an empty optional when none is found.
       */

      Optional<Geometry::Point> exhaustive(
        const DimensionIndex& index, size_t dimension, const Math::SpatialPoint& x) const
      {
        for (const Index polytopeIndex : index.entries)
        {
          if (auto p = narrowPhase(dimension, polytopeIndex, x))
            return p;
        }
        return {};
      }

      std::reference_wrapper<const MeshType> m_mesh;
      Real m_tolerance;
      Real m_referenceTolerance;
      size_t m_maxNewtonIterations;
      bool m_exhaustiveFallback;
      bool m_projectionPruning;
      Real m_scale;
      mutable std::vector<DimensionIndex> m_index;
      Optional<Candidates> m_candidates;
  };
}

#endif

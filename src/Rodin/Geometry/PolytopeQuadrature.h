/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_GEOMETRY_POLYTOPEQUADRATURE_H
#define RODIN_GEOMETRY_POLYTOPEQUADRATURE_H

/**
 * @file
 * @brief Cached quadrature data attached to mesh polytopes.
 *
 * This file defines:
 * - @ref Rodin::Geometry::PolytopeQuadrature, which stores the mapped
 *   quadrature points associated with a specific quadrature formula on a
 *   specific polytope.
 * - @ref Rodin::Geometry::PolytopeQuadratureIndex, a mesh-owned, thread-safe
 *   cache indexed by polytope dimension, polytope index, and quadrature
 *   persistent formula.
 *
 * # Purpose
 *
 * Reference quadrature formulas belong to the @ref Rodin::QF module and live on
 * reference polytopes. In contrast, this file provides a geometry-side cache of
 * their realization on concrete mesh polytopes.
 *
 * For a polytope @f$ \tau @f$ and a reference quadrature formula
 * @f$ \{ (\hat x_q, w_q) \}_{q=1}^{n_q} @f$, the realized quadrature consists
 * of the mapped geometric points.
 *
 * @f[
 *   p_q = x_\tau(\hat x_q), \qquad q = 1, \dots, n_q,
 * @f]
 *
 * where @f$ x_\tau @f$ is the polytope transformation.
 *
 * # Cache organization
 *
 * The cache maps each dimension/index pair to its slot.
 *
 * @f[
 *   (d, i) \mapsto \text{Slot}_{d,i}
 * @f]
 *
 * Here,
 * - @f$ d @f$ is the polytope dimension,
 * - @f$ i @f$ is the polytope index within that dimension.
 *
 * Each dimension stores formula-version entries, each owning a dense array of
 * polytope slots. A hot formula pointer and a bounded formula lookup accelerate
 * access; the complete formula index retains every published version.
 *
 * Lookup order is:
 * - hot entry,
 * - bounded formula lookup and complete formula index,
 * - lazy construction on miss.
 *
 * Hits are promoted to the hot formula pointer. New versions are appended to
 * stable owned storage; previously borrowed quadratures are not replaced.
 *
 * # Key
 *
 * The formula key is the address of a persistent immutable
 * @ref Rodin::QF::QuadratureFormula. Its samples and address remain valid until
 * process termination. Earlier mapped samples remain alive until mesh geometry
 * flush; changing integrator order selects a different published formula.
 */

#include <algorithm>
#include <atomic>
#include <array>
#include <cassert>
#include <deque>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include <boost/serialization/split_member.hpp>

#include "Rodin/Alert/Exception.h"
#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Types.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "Point.h"

namespace Rodin::Geometry
{
  /**
   * @brief Cached quadrature attached to one specific polytope.
   *
   * A PolytopeQuadrature stores the mapped quadrature points corresponding to a
   * single quadrature formula on a single concrete polytope. It is:
   * - not a reference quadrature formula,
   * - not a variational quadrature rule,
   * - not a container of weights.
   *
   * Its purpose is to cache the geometric realization of a quadrature formula
   * on a polytope so that repeated integration passes can reuse mapped
   * @ref Rodin::Geometry::Point objects.
   *
   * # Architecture
   *
   * Construction evaluates the transformation's quadrature Jacobians in one
   * bulk call and places each matrix in its point's existing owned cache.
   * Parametric transformations can therefore reuse reference derivatives
   * without retaining mapped geometry for previously traversed cells. Physical
   * coordinates and derived inverse, determinant and distortion remain lazy.
   * No point borrows a formula or element table. The Jacobian storage and
   * the retained points are both bounded by the current formula's size.
   */
  class PolytopeQuadrature
  {
    public:
      /**
       * @brief Constructs the realized quadrature on a polytope.
       *
       * The formula remains immutable throughout construction. After bulk
       * Jacobian evaluation, the returned array supplies point-storage size
       * and logical sample order. Debug builds independently assert agreement
       * with the formula size; release construction does not query size again.
       * No additional retained cache or collective operation is introduced.
       * Sample order, reference coordinates and owned Jacobians are unchanged.
       *
       * @param[in] polytope Concrete mesh polytope
       * @param[in] qf Reference quadrature formula
       */
      PolytopeQuadrature(const Polytope& polytope, const QF::QuadratureFormula& qf);

      /**
       * @brief Realizes a formula on the next polytope of a loop.
       *
       * It gives the same object as a new construction, in the storage of the
       * previous one. References to the previous points are no longer valid.
       *
       * @param[in,out] quadrature Quadrature of the previous polytope, or null.
       * @param[in] polytope Concrete mesh polytope
       * @param[in] qf Reference quadrature formula
       */
      static void bind(std::unique_ptr<PolytopeQuadrature>& quadrature,
        const Polytope& polytope, const QF::QuadratureFormula& qf);

      /**
       * @brief Gets the reference quadrature formula used to build this object.
       * @returns Reference to the quadrature formula
       */
      const QF::QuadratureFormula& getQuadratureFormula() const
      {
        assert(m_qf);
        return *m_qf;
      }

      /**
       * @brief Gets the number of mapped quadrature points.
       * @returns Number of quadrature points
       */
      size_t getSize() const
      {
        return m_ps.size();
      }

      /**
       * @brief Gets a mapped quadrature point by index.
       * @param[in] i Quadrature point index
       * @returns Reference to the mapped point
       * @throws Alert::Exception If the point index is outside the realized rule.
       */
      const Point& getPoint(size_t i) const
      {
        if (i >= m_ps.size())
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Quadrature point index " << i << " is outside rule size " << m_ps.size()
            << '.' << Alert::Raise;
        }
        return m_ps[i];
      }

    private:
      /**
       * @brief Replaces the points by those of a polytope.
       *
       * The points with equal Jacobians, as on an affine cell, share its
       * inverse and its distortion, which are computed once.
       *
       * @param[in] polytope Concrete mesh polytope
       * @param[in] qf Reference quadrature formula
       */
      void assign(const Polytope& polytope, const QF::QuadratureFormula& qf);

      const QF::QuadratureFormula* m_qf; ///< Source quadrature formula

      std::vector<Math::SpatialMatrix<Real>> m_jacobians; ///< Working storage of assign()
      std::vector<Point> m_ps; ///< Mapped quadrature points
  };

  /**
   * @brief Thread-safe cache of polytope quadratures.
   *
   * This class maintains a mesh-owned cache of @ref PolytopeQuadrature objects.
   * Within each dimension, it first resolves a quadrature formula and then
   * indexes a dense array by polytope index.
   *
   * # Cache design
   *
   * A formula cache owns one stable slot per polytope. Repeated assembly with a
   * fixed formula therefore resolves one atomically published formula pointer
   * and one atomically published quadrature pointer. Cached objects remain valid
   * until the mesh geometry is flushed.
   *
   * # Thread safety
   *
   * - Repeated cache hits are lock-free.
   * - Formula creation and storage growth are serialized per dimension.
   * - First quadrature construction is serialized through striped locks.
   *
   * # Lifecycle
   *
   * This cache is derived state. It should be cleared whenever the mesh
   * geometry changes.
   *
   * @note This cache is intentionally transient and is not serializable.
   */
  class PolytopeQuadratureIndex
  {
    public:
      friend class boost::serialization::access;

      /// @brief Default constructor.
      PolytopeQuadratureIndex() = default;

      /// @brief Destructor.
      ~PolytopeQuadratureIndex() = default;

      /**
       * @brief Copy constructor (deleted).
       * @param other Object whose copying or moving is disabled.
       */
      PolytopeQuadratureIndex(const PolytopeQuadratureIndex& other) = delete;

      /**
       * @brief Copy assignment operator (deleted).
       * @param other Object to copy from.
       */
      PolytopeQuadratureIndex& operator=(const PolytopeQuadratureIndex& other) = delete;

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      PolytopeQuadratureIndex(PolytopeQuadratureIndex&& other) noexcept
        : m_dimensions(std::move(other.m_dimensions))
      {}

      /**
       * @brief Move assignment operator.
       * @param other Object to move from.
       * @returns Reference to this object after the operation.
       */
      PolytopeQuadratureIndex& operator=(PolytopeQuadratureIndex&& other) noexcept
      {
        m_dimensions = std::move(other.m_dimensions);
        return *this;
      }

      /**
       * @brief Initializes the index for a mesh of given topological dimension.
       * @param[in] meshDim Topological mesh dimension
       *
       * Allocates dimension buckets for dimensions
       * @f$ 0, \dots, \texttt{meshDim} @f$.
       */
      void initialize(size_t meshDim)
      {
        m_dimensions.resize(meshDim + 1);
      }

      /**
       * @brief Resizes storage for polytopes of dimension @p d.
       * @param[in] d Polytope dimension
       * @param[in] count Number of polytope slots to reserve
       *
       * Ensures that the cache can store entries for at least @p count
       * polytopes of dimension @p d.
       *
       * @note The dimension bucket must already have been initialized.
       */
      void resize(size_t d, size_t count)
      {
        assert(d < m_dimensions.size());
        auto& dim = m_dimensions[d];
        std::lock_guard<std::mutex> lock(dim.mutex);
        for (auto& formula : dim.formulas)
          formula->resize(count);
      }

      /**
       * @brief Clears all cached quadratures.
       *
       * Releases all cached quadratures in all dimensions. The index remains
       * initialized, but contains no entries afterwards.
       */
      void clear()
      {
        for (auto& dim : m_dimensions)
        {
          std::lock_guard<std::mutex> lock(dim.mutex);
          dim.hot.store(nullptr, std::memory_order_relaxed);
          for (auto& entry : dim.lookup)
            entry.store(nullptr, std::memory_order_relaxed);
          dim.formulas.clear();
        }
      }

      /**
       * @brief Gets or creates a cached quadrature for a given polytope and formula.
       *
       * @tparam Factory Callable returning `std::unique_ptr<PolytopeQuadrature>`
       * @param[in] p Pair `(dimension, index)` identifying the polytope
       * @param[in] count Expected number of polytopes in that dimension
       * @param[in] qf Quadrature formula used as cache key
       * @param[in] factory Nullary factory called only on cache miss
       * @returns Reference to the cached polytope quadrature
       *
       * Formula and quadrature pointers are resolved atomically on repeated
       * accesses. A miss creates stable owned storage under a narrow lock.
       * Different persistent formula addresses select different entries; earlier
       * mapped samples remain alive until clear().
       *
       * @note Clearing or restructuring the index must not overlap use of a
       *       returned reference. Mesh geometry must remain unchanged during evaluation.
       *
       * @throws Rodin::Alert::Exception if:
       * - the dimension is outside the initialized range,
       * - the polytope index exceeds the supplied count.
       */
      template <class Factory>
      const PolytopeQuadrature& get(const std::pair<size_t, Index>& p, size_t count,
        const QF::QuadratureFormula& qf, const Factory& factory) const
      {
        const size_t d = p.first;
        const Index idx = p.second;

        if (m_dimensions.size() <= d)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Requested dimension " << d
            << " is out of range for an index initialized with " << m_dimensions.size()
            << " dimension buckets." << Alert::Raise;
        }

        if (idx >= count)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Polytope index " << idx << " is out of range for dimension " << d
            << " with expected count " << count << "." << Alert::Raise;
        }

        const auto* pointer = std::addressof(qf);
        auto& dim = m_dimensions[d];
        Formula* formula = dim.hot.load(std::memory_order_acquire);
        if (!formula || formula->pointer != pointer)
        {
          formula = nullptr;
          for (const auto& entry : dim.lookup)
          {
            Formula* candidate = entry.load(std::memory_order_acquire);
            if (candidate && candidate->pointer == pointer)
            {
              formula = candidate;
              break;
            }
          }

          if (!formula)
          {
            std::lock_guard<std::mutex> lock(dim.mutex);
            for (const auto& candidate : dim.formulas)
            {
              if (candidate->pointer == pointer)
              {
                formula = candidate.get();
                break;
              }
            }

            if (!formula)
            {
              dim.formulas.emplace_back(std::make_unique<Formula>(pointer, count));
              formula = dim.formulas.back().get();
              for (auto& entry : dim.lookup)
              {
                if (!entry.load(std::memory_order_relaxed))
                {
                  entry.store(formula, std::memory_order_release);
                  break;
                }
              }
            }
          }
          dim.hot.store(formula, std::memory_order_release);
        }

        if (idx >= formula->publishedSize.load(std::memory_order_acquire))
          formula->resize(count);

        auto& slot = formula->slots[idx];
        if (auto* quadrature = slot.ptr.load(std::memory_order_acquire))
          return *quadrature;

        std::lock_guard<std::mutex> lock(
          formula->mutexes[static_cast<size_t>(idx) % formula->mutexes.size()]);
        PolytopeQuadrature* quadrature = slot.ptr.load(std::memory_order_relaxed);
        if (!quadrature)
        {
          slot.owner = factory();
          quadrature = slot.owner.get();
          slot.ptr.store(quadrature, std::memory_order_release);
        }
        return *quadrature;
      }

      /**
       * @brief Gets the number of initialized dimension buckets.
       * @returns Number of dimension buckets
       */
      size_t dimensions() const
      {
        return m_dimensions.size();
      }

    private:
      struct Slot
      {
        std::atomic<PolytopeQuadrature*> ptr{nullptr};
        std::unique_ptr<PolytopeQuadrature> owner;
      };

      struct Formula
      {
        // Heuristic lock-striping budget: shares locks among slots to bound storage.
        static constexpr size_t MutexCount = 64;

        /**
         * @brief Initializes the quadrature formula cache.
         * @param pointer Persistent formula selecting the cache entry.
         * @param count Required number of cache slots.
         */
        Formula(const QF::QuadratureFormula* pointer, size_t count)
          : pointer(pointer),
            slots(count),
            publishedSize(count)
        {}

        /**
         * @brief Ensures that the quadrature formula has enough cache slots.
         * @param count Required number of cache slots.
         */
        void resize(size_t count)
        {
          if (count <= publishedSize.load(std::memory_order_acquire))
            return;
          std::lock_guard<std::mutex> lock(resizeMutex);
          if (slots.size() < count)
            slots.resize(count);
          publishedSize.store(slots.size(), std::memory_order_release);
        }

        const QF::QuadratureFormula* pointer;
        std::deque<Slot> slots;
        std::atomic<size_t> publishedSize;
        std::mutex resizeMutex;
        std::array<std::mutex, MutexCount> mutexes;
      };

      struct Dimension
      {
        // Heuristic fast-lookup slot budget; larger formula sets use the full index.
        static constexpr size_t LookupCapacity = 16;

        Dimension() = default;

        /**
         * @brief Constructs an entity-dimension cache from another cache.
         * @param other Object whose copying or moving is disabled.
         */
        Dimension(const Dimension& other) = delete;

        /**
         * @brief Assigns the state of another object.
         * @param other Object to copy from.
         */
        Dimension& operator=(const Dimension& other) = delete;

        /**
         * @brief Constructs an entity-dimension cache from another cache.
         * @param other Object to move from.
         */

        Dimension(Dimension&& other) noexcept
          : formulas(std::move(other.formulas))
        {
          rebuildLookup();
        }

        /**
         * @brief Assigns the state of another object.
         * @param other Object to move from.
         * @returns Reference to this object after assignment.
         */

        Dimension& operator=(Dimension&& other) noexcept
        {
          formulas = std::move(other.formulas);
          rebuildLookup();
          return *this;
        }

        void rebuildLookup()
        {
          hot.store(nullptr, std::memory_order_relaxed);
          for (auto& entry : lookup)
            entry.store(nullptr, std::memory_order_relaxed);
          const size_t count = std::min(formulas.size(), lookup.size());
          for (size_t i = 0; i < count; ++i)
            lookup[i].store(formulas[i].get(), std::memory_order_relaxed);
        }

        std::vector<std::unique_ptr<Formula>> formulas;
        std::array<std::atomic<Formula*>, LookupCapacity> lookup{};
        std::atomic<Formula*> hot{nullptr};
        mutable std::mutex mutex;
      };

      /**
       * @brief Serializes the cached state.
       * @param ar Archive storing or restoring the cached state.
       * @param version Boost.Serialization class version; unused by this implementation.
       */

      template <class Archive>
      void save(
        [[maybe_unused]] Archive& ar, [[maybe_unused]] const unsigned int version) const
      {}

      /**
       * @brief Restores the cached state from an archive.
       * @param ar Archive storing or restoring the cached state.
       * @param version Boost.Serialization class version; unused by this implementation.
       */

      template <class Archive>
      void load([[maybe_unused]] Archive& ar, [[maybe_unused]] const unsigned int version)
      {
        clear();
      }

      BOOST_SERIALIZATION_SPLIT_MEMBER()

      mutable std::vector<Dimension> m_dimensions; ///< Dimension-partitioned storage
  };
}

#endif

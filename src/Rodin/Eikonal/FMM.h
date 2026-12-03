/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2025.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EIKONAL_FMM_H
#define RODIN_EIKONAL_FMM_H

/**
 * @file FMM.h
 * @brief Fast marching method on simplicial meshes
 */

#include <queue>
#include <type_traits>
#include <utility>

#include "Metric.h"
#include <limits>
#include <algorithm>
#include <functional>
#include <vector>
#include <cmath>
#include <cassert>

#include "Rodin/Context/Local.h"
#include "Rodin/Geometry/Mesh.h"
#include "Rodin/Geometry/Point.h"
#include "Rodin/Geometry/PolytopeIterator.h"
#include "Rodin/Variational/P1/P1.h"
#include "Rodin/Variational/GridFunction.h"

namespace Rodin::Eikonal
{
  /**
   * @brief Fast marching method for solving the Eikonal equation.
   *
   * The Fast Marching Method (FMM) is an efficient algorithm for solving
   * the Eikonal equation @f$ F(x)|\nabla u| = 1 @f$ for positive propagation
   * speed @f$F@f$ on unstructured meshes.
   * It propagates a wavefront from initial seed points, updating arrival
   * times in a manner that ensures causality.
   *
   * Matrix-valued coefficients supply an ambient SPD squared-velocity tensor
   * @f$M@f$ for @f$\sqrt{\nabla T^T M\nabla T}=1@f$. This overload freezes
   * the tensor at each cell centroid and requires affine simplices nonobtuse
   * in @f$M^{-1}@f$; unsupported cells raise instead of applying a noncausal
   * acceptance order. Scalar coefficient behavior is unchanged. Tensor sampling
   * is a piecewise-constant approximation for spatially varying coefficients.
   *
   * @tparam Solution Solution type (typically a GridFunction)
   * @tparam SpeedFunction Type of the speed function @f$ F(x) @f$
   *
   * | Specialization | Description |
   * |----------------|-------------|
   * | @ref FMM "FMM<GridFunction<P1<Real, Mesh<Context::Local>>, Data>, SpeedFunction>" | Fast marching method for scalar P1 grid functions on local simplicial meshes. |
   * | @ref FMM "FMM<Solution, SpeedFunction>" | Primary template for supported fast marching method implementations. |
   */
  template <class Solution, class SpeedFunction>
  class FMM;

  /**
   * @brief FMM specialization for P1 finite elements on local meshes.
   *
   * This specialization implements the Fast Marching Method for piecewise
   * linear (P1) finite elements on local (non-distributed) meshes.
   *
   * @tparam Data Data storage type for the solution
   * @tparam SpeedFunction Type of the speed function
   */
  template <class Data, class SpeedFunction>
  class FMM<Variational::GridFunction<
              Variational::P1<Real, Geometry::Mesh<Context::Local>>, Data>,
    SpeedFunction>
  {
    public:
      /// Scalar type for computations
      using ScalarType = Real;

      /// Computation context (local, non-distributed)
      using Context = Context::Local;

      /// Mesh type
      using Mesh = Geometry::Mesh<Context>;

      /// Finite element space type (P1)
      using FES = Variational::P1<ScalarType, Mesh>;

      /// Grid function storing the arrival times.
      using SolutionType = Variational::GridFunction<FES, Math::Vector<ScalarType>>;

      /// Speed function type
      using SpeedFunctionType = SpeedFunction;

      /**
       * @brief Label for mesh vertices during FMM propagation.
       *
       * Vertices are classified into three states:
       * - Far: Not yet visited
       * - Considered: In priority queue, being considered
       * - Accepted: Finalized arrival time
       */
      enum class Label : uint8_t
      {
        Far,         ///< Vertex not yet visited
        Considered,  ///< Vertex in priority queue
        Accepted     ///< Vertex with finalized arrival time
      };

    private:
      struct PQItem
      {
        Index nodeIndex;
        Real value;

        /**
         * @brief Compares priority-queue arrival values.
         * @param other Object compared with this object.
         * @returns True when this item has a larger arrival value than the other item.
         */
        bool operator>(const PQItem& other) const
        {
          return value > other.value;
        }
      };

      using PriorityQueue =
        std::priority_queue<PQItem, std::vector<PQItem>, std::greater<PQItem>>;

    public:
      /**
       * @brief Constructs a Fast Marching Method solver.
       *
       * @tparam Callable Type of the speed function (deduced)
       * @param[in,out] u Grid function to store the solution (arrival times)
       * @param[in] speed Scalar speed function or ambient SPD squared-velocity tensor function.
       */
      template <class Callable>
      FMM(SolutionType& u, Callable&& speed)
        : m_u(u),
          m_speed(std::forward<Callable>(speed))
      {}

      /**
       * @brief Seeds the FMM with initial points.
       *
       * Seeds are the starting vertices where the arrival time is set to zero.
       * The method will propagate from these points throughout the domain.
       * All valid seeds are accepted before neighboring trial values are
       * computed, so seed ordering and duplicate indices do not affect the
       * initialized interface.
       *
       * @tparam Seed Type of seed container (e.g., std::vector<Index>)
       * @param[in] seed Container of vertex indices to use as seeds
       * @return Reference to this FMM object for method chaining
       *
       * @note This method must be called before solve().
       */
      template <class Seed>
      FMM& seed(Seed&& seed)
      {
        m_pq = PriorityQueue{};
        auto& u = m_u.get();
        const auto& fes = u.getFiniteElementSpace();
        const auto& mesh = fes.getMesh();
        RODIN_GEOMETRY_REQUIRE_INCIDENCE(mesh, 0, 0);
        const auto& conn = mesh.getConnectivity();
        const Index nV = fes.getSize();
        m_labels.assign(nV, Label::Far);
        u = std::numeric_limits<Real>::infinity();
        for (Index s : seed)
        {
          if (s >= nV)
            continue;
          assert(s < m_labels.size());
          m_labels[s] = Label::Accepted;
          u[s] = 0.0;
          assert(!std::isnan(u[s]));
        }

        for (Index s = 0; s < nV; ++s)
        {
          if (m_labels[s] != Label::Accepted)
            continue;
          assert(s < conn.getIncidence(0, 0).size());
          const auto& N = conn.getIncidence(0, 0).at(s);
          for (Index nb : N)
          {
            assert(nb < m_labels.size());
            if (m_labels[nb] != Label::Far)
              continue;
            const Real arr = local(nb, u, mesh);
            if (std::isnan(arr))
              continue;
            assert(!std::isnan(arr));
            if (arr < u[nb])
            {
              u[nb] = arr;
              assert(!std::isnan(u[nb]));
              assert(nb < m_labels.size());
              m_labels[nb] = Label::Considered;
              m_pq.push({nb, arr});
            }
          }
        }
        return *this;
      }

      /**
       * @brief Solves the Eikonal equation using the Fast Marching Method.
       *
       * Propagates the solution from seed points throughout the domain by
       * repeatedly accepting the vertex with the smallest arrival time from
       * the priority queue and updating its neighbors.
       *
       * # Algorithm
       * 1. Initialize: seed points have time 0, all others have time ∞
       * 2. Extract vertex with minimum arrival time from priority queue
       * 3. Mark it as Accepted
       * 4. Update arrival times of neighboring vertices
       * 5. Repeat until priority queue is empty
       *
       * @note The seed() method must be called before solve().
       */
      void solve()
      {
        auto& u = m_u.get();
        const auto& fes = u.getFiniteElementSpace();
        const auto& mesh = fes.getMesh();
        const int D = mesh.getDimension();
        const auto& conn = mesh.getConnectivity();
        const Index nV = fes.getSize();

        RODIN_GEOMETRY_REQUIRE_INCIDENCE(mesh, 0, 0);
        RODIN_GEOMETRY_REQUIRE_INCIDENCE(mesh, 0, D);
        RODIN_GEOMETRY_REQUIRE_INCIDENCE(mesh, D, 0);

        // March
        while (!m_pq.empty())
        {
          const auto cur = m_pq.top();
          m_pq.pop();
          const Index i = cur.nodeIndex;

          if (i >= nV)
            continue;
          if (std::isnan(cur.value))
            continue;
          if (cur.value != u[i])
            continue; // stale-key skip
          if (m_labels[i] == Label::Accepted)
            continue;

          m_labels[i] = Label::Accepted;

          const auto& N = conn.getIncidence(0, 0).at(i);
          for (Index j : N)
          {
            if (m_labels[j] == Label::Accepted)
              continue;
            const Real arr = local(j, u, mesh);
            if (std::isnan(arr))
              continue;
            assert(!std::isnan(arr));
            if (arr < u[j])
            {
              u[j] = arr;
              assert(!std::isnan(u[j]));
              if (m_labels[j] == Label::Far)
                m_labels[j] = Label::Considered;
              m_pq.push({j, arr});
            }
          }
        }
      }

    private:
      /**
       * @brief Computes the best local arrival-time update at a vertex.
       * @param p Vertex being updated or physical point being assigned.
       * @param u Current arrival-time solution.
       * @param mesh Mesh carrying the arrival-time solution.
       * @returns Minimum candidate arrival time from the incident accepted configurations.
       *
       * The local simplex update minimizes linearly interpolated accepted
       * arrival time plus travel distance over the accepted face. An interior
       * admissible minimizer also minimizes over every boundary subset. If it
       * is rejected, the minimizing subset may instead be a face, edge or
       * vertex, especially on obtuse cells. All pairs and uncovered vertices
       * are therefore considered after a rejected full-face update. At most
       * three accepted vertices are involved, with no dynamic workspace.
       */
      Real local(Index p, const SolutionType& u, const Mesh& mesh) const
      {
        const int D = mesh.getDimension();
        const auto& conn = mesh.getConnectivity();
        const auto& v2c = conn.getIncidence(0, D);
        const auto& c2v = conn.getIncidence(D, 0);

        using Value =
          std::remove_cvref_t<decltype(m_speed(std::declval<const Geometry::Point&>()))>;
        Real F = 1;
        if constexpr (std::is_arithmetic_v<Value>)
        {
          Math::SpatialPoint dummy(mesh.getSpaceDimension());
          const Geometry::VertexIterator vertex = mesh.getVertex(p);
          const Real s =
            m_speed(Geometry::Point(*vertex, dummy, vertex->getCoordinates()));
          F = std::isnan(s) ? std::numeric_limits<Real>::infinity()
                            : std::max(std::numeric_limits<Real>::min(), s);
          if (!(F > 0) || std::isnan(F))
            return std::numeric_limits<Real>::infinity();
        }

        Real best = std::numeric_limits<Real>::infinity();

        for (Index cid : v2c.at(p))
        {
          const auto& verts = c2v.at(cid);
          const auto metric = [&]() {
            if constexpr (std::is_arithmetic_v<Value>)
              return F;
            else
              return getMetric(cid, mesh);
          }();

          Index A[3];
          int k = 0;
          for (Index q : verts)
          {
            if (q == p)
              continue;

            if (m_labels[q] == Label::Accepted)
              A[k++] = q;

            if (k == D)
              break;
          }

          if (k == 0)
            continue;

          // An admissible interior minimizer dominates its boundary subsets.
          // Rejecting it on an obtuse stencil still requires those subsets.
          if (D == 3 && k == 3)
          {
            const Real candidate =
              volumeTetrahedronUpdate(p, A[0], A[1], A[2], u, mesh, metric);
            if (std::isfinite(candidate))
            {
              best = std::min(best, candidate);
              continue;
            }
          }
          bool covered[3] = {};
          for (int first = 0; first < k; ++first)
          {
            for (int second = first + 1; second < k; ++second)
            {
              const Real candidate = D == 2
                ? surfaceTriangleUpdate(p, A[first], A[second], u, mesh, metric)
                : volumeTetrahedronUpdate(p, A[first], A[second], u, mesh, metric);
              if (std::isfinite(candidate))
              {
                best = std::min(best, candidate);
                covered[first] = covered[second] = true;
              }
            }
          }
          for (int neighbor = 0; neighbor < k; ++neighbor)
          {
            if (!covered[neighbor])
            {
              Real travel;
              if constexpr (std::is_arithmetic_v<Value>)
                travel = computeEdgeDistance(p, A[neighbor], mesh) / F;
              else
              {
                const Math::SpatialVector<Real> direction =
                  mesh.getVertexCoordinates(p) - mesh.getVertexCoordinates(A[neighbor]);
                travel = std::sqrt(metric.dot(direction, direction));
              }
              if (!std::isnan(travel))
                best = std::min(best, u[A[neighbor]] + travel);
            }
          }
        }
        assert(!std::isnan(best));
        return best;
      }

      /**
       * @brief Builds the frozen tensor metric and checks the causal simplex stencil.
       * @param index Cell whose tensor is sampled at its reference centroid.
       * @param mesh Mesh carrying the affine simplex.
       * @returns Validated travel metric.
       */
      Internal::Metric getMetric(Index index, const Mesh& mesh) const
      {
        const auto cell = mesh.getCell(index);
        const Geometry::Polytope::Traits traits(cell->getGeometry());
        if (traits.getVertexCount() != mesh.getDimension() + 1 ||
          !cell->getTransformation().isFirstOrder())
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Tensor FMM requires affine simplices. "
            << "Use FIM for supported native first-order cells." << Alert::Raise;
        }
        const Geometry::Point point(*cell, traits.getCentroid());
        const Internal::Metric metric(m_speed(point), mesh.getSpaceDimension());
        const auto& vertices = cell->getVertices();
        // Nonnegative Gram entries imply t-u = G*mu >= 0 for an upwind
        // minimizer with mu >= 0, so supporting times precede acceptance.
        static constexpr Real RoundoffFactor = Real(64);
        for (Index origin : vertices)
        {
          for (Index first : vertices)
          {
            if (first == origin)
              continue;
            const Math::SpatialVector<Real> a =
              mesh.getVertexCoordinates(first) - mesh.getVertexCoordinates(origin);
            for (Index second : vertices)
            {
              if (second == origin || second <= first)
                continue;
              const Math::SpatialVector<Real> b =
                mesh.getVertexCoordinates(second) - mesh.getVertexCoordinates(origin);
              const Real scale = std::sqrt(metric.dot(a, a) * metric.dot(b, b));
              const Real tolerance =
                RoundoffFactor * std::numeric_limits<Real>::epsilon() * scale;
              if (metric.dot(a, b) < -tolerance)
              {
                Alert::MemberFunctionException(*this, __func__)
                  << "Tensor FMM requires metric-nonobtuse simplices; cell " << index
                  << " violates the causal stencil condition. Use FIM or a suitable mesh."
                  << Alert::Raise;
              }
            }
          }
        }
        return metric;
      }

      /**
       * @brief Contracts stencil directions, retaining scalar Euclidean arithmetic.
       * @tparam LocalMetric Scalar speed or travel metric.
       * @param lhs First stencil direction.
       * @param rhs Second stencil direction.
       * @param metric Scalar speed or travel metric.
       * @returns Euclidean or inverse-velocity Gram entry.
       */
      template <class LocalMetric>
      static Real gram(const Math::SpatialVector<Real>& lhs,
        const Math::SpatialVector<Real>& rhs, const LocalMetric& metric)
      {
        if constexpr (std::is_arithmetic_v<LocalMetric>)
          return lhs.dot(rhs);
        else
          return metric.dot(lhs, rhs);
      }

      /**
       * @brief Supplies the level of the local squared eikonal equation.
       * @tparam LocalMetric Scalar speed or travel metric.
       * @param metric Scalar speed or a metric already containing inverse squared speed.
       * @returns Inverse squared scalar speed, or one for metric-normalized geometry.
       */
      template <class LocalMetric>
      static Real squaredSlowness(const LocalMetric& metric)
      {
        if constexpr (std::is_arithmetic_v<LocalMetric>)
          return 1.0 / (metric * metric);
        else
          return 1.0;
      }

      /**
       * @brief Measures distance between mesh vertices.
       * @param a First vertex index.
       * @param b Second vertex index.
       * @param mesh Mesh carrying the arrival-time solution.
       * @returns Euclidean distance between the vertex coordinates.
       */

      static Real computeGeometricDistance(Index a, Index b, const Mesh& mesh)
      {
        // For basic geometric distance, use the existing vertex coordinates approach
        // but let the mesh handle any embedding properly
        const auto xa = mesh.getVertexCoordinates(a);
        const auto xb = mesh.getVertexCoordinates(b);

        // This automatically handles surface meshes and embedded coordinates
        const Real distance = (xa - xb).norm();
        assert(!std::isnan(distance));
        return distance;
      }

      /**
       * @brief Measures the geometric length between edge vertices.
       * @param a First vertex index.
       * @param b Second vertex index.
       * @param mesh Mesh carrying the arrival-time solution.
       * @returns Edge distance evaluated with the available geometric transformation.
       */

      static Real computeEdgeDistance(Index a, Index b, const Mesh& mesh)
      {
        return computeGeometricDistance(a, b, mesh);
        // // Check if there's a direct edge between vertices a and b
        // // If so, compute the geodesic distance along the edge
        // const auto& conn = mesh.getConnectivity();
        // const auto& v2e = conn.getIncidence(0, 1); // vertex to edge

        // // Find common edge between vertices a and b
        // if (v2e.size() > a && v2e.size() > b)
        // {
        //   const auto& edges_a = v2e.at(a);
        //   const auto& edges_b = v2e.at(b);

        //   for (Index edge_a : edges_a)
        //   {
        //     for (Index edge_b : edges_b)
        //     {
        //       if (edge_a == edge_b)
        //       {
        //         // Found common edge, compute geodesic distance along it
        //         return computeEdgeGeodesicDistance(a, b, edge_a, mesh);
        //       }
        //     }
        //   }
        // }
        // // No direct edge, fallback to geometric distance
        // return computeGeometricDistance(a, b, mesh);
      }

      /**
       * @brief Measures the physical length of a mapped mesh edge.
       * @param a First vertex index.
       * @param b Second vertex index.
       * @param edgeIdx Index of the mesh edge.
       * @param mesh Mesh carrying the arrival-time solution.
       * @returns Edge length obtained by quadrature along the mapped edge.
       */

      static Real computeEdgeGeodesicDistance(
        Index a, Index b, Index edgeIdx, const Mesh& mesh)
      {
        // For now, use geometric distance as approximation
        // In the future, this could integrate along curved edges using PolytopeTransformation
        return computeGeometricDistance(a, b, mesh);
      }

      /**
       * @brief Computes an arrival-time update on a surface triangle.
       *
       * The update applies to two-dimensional triangles embedded in any dimension.
       *
       * @param p Vertex being updated or physical point being assigned.
       * @param i Index of a supporting accepted vertex.
       * @param j Index of a supporting accepted vertex.
       * @param u Current arrival-time solution.
       * @param mesh Mesh carrying the arrival-time solution.
       * @tparam LocalMetric Scalar speed or inverse-velocity metric.
       * @param metric Scalar speed or validated travel metric.
       * @returns Candidate arrival time obtained from the accepted supporting vertices.
       */
      template <class LocalMetric>
      Real surfaceTriangleUpdate(Index p, Index i, Index j, const SolutionType& u,
        const Mesh& mesh, const LocalMetric& metric) const
      {
        const auto xp = mesh.getVertexCoordinates(p);
        const auto xi = mesh.getVertexCoordinates(i);
        const auto xj = mesh.getVertexCoordinates(j);

        const auto d1 = xi - xp;
        const auto d2 = xj - xp;

        const Real g11 = gram(d1, d1, metric);
        const Real g22 = gram(d2, d2, metric);
        const Real g12 = gram(d1, d2, metric);

        if (!(g11 > 0 && g22 > 0))
          return std::numeric_limits<Real>::infinity();

        const Real det = g11 * g22 - g12 * g12;
        if (!(det > 0) || std::isnan(det))
          return std::numeric_limits<Real>::infinity();

        const Real inv11 = g22 / det;
        const Real inv22 = g11 / det;
        const Real inv12 = -g12 / det;

        const Real ui = u[i], uj = u[j];
        if (std::isnan(ui) || std::isnan(uj))
          return std::numeric_limits<Real>::infinity();

        // Same structure as the 2-neighbor tetra update
        const Real alpha = inv11 + inv22 + 2 * inv12;
        const Real beta = (inv11 + inv12) * ui + (inv12 + inv22) * uj;
        const Real gamma = inv11 * ui * ui + 2 * inv12 * ui * uj + inv22 * uj * uj;

        if (!(alpha > 0) || std::isnan(alpha) || std::isnan(beta) || std::isnan(gamma))
          return std::numeric_limits<Real>::infinity();

        const Real A = alpha;
        const Real B = -2 * beta;
        const Real C = gamma - squaredSlowness(metric);

        const Real disc = B * B - 4 * A * C;
        if (!(disc >= 0) || std::isnan(disc))
          return std::numeric_limits<Real>::infinity();

        Real t = (-B + std::sqrt(disc)) / (2 * A);
        if (std::isnan(t))
          return std::numeric_limits<Real>::infinity();

        // Causality
        const Real umax = std::max(ui, uj);
        if (t < umax)
          return std::numeric_limits<Real>::infinity();

        // Upwind/inside-triangle check
        const Real s1 = t - ui;
        const Real s2 = t - uj;

        const Real mu1 = inv11 * s1 + inv12 * s2;
        const Real mu2 = inv12 * s1 + inv22 * s2;

        const Real eps = Real(0); // or small tolerance
        if (std::isnan(mu1) || std::isnan(mu2) || mu1 < -eps || mu2 < -eps)
          return std::numeric_limits<Real>::infinity();

        return t;
      }

      /**
       * @brief Computes an arrival-time update in a volume cell.
       *
       * The update uses two accepted neighbors in a three-dimensional volume cell.
       *
       * @param p Vertex being updated or physical point being assigned.
       * @param i Index of a supporting accepted vertex.
       * @param j Index of a supporting accepted vertex.
       * @param u Current arrival-time solution.
       * @param mesh Mesh carrying the arrival-time solution.
       * @tparam LocalMetric Scalar speed or inverse-velocity metric.
       * @param metric Scalar speed or validated travel metric.
       * @returns Candidate arrival time obtained from the accepted supporting vertices.
       */
      template <class LocalMetric>
      Real volumeTetrahedronUpdate(Index p, Index i, Index j, const SolutionType& u,
        const Mesh& mesh, const LocalMetric& metric) const
      {
        const auto xp = mesh.getVertexCoordinates(p);
        const auto xi = mesh.getVertexCoordinates(i);
        const auto xj = mesh.getVertexCoordinates(j);

        const auto d1 = xi - xp;
        const auto d2 = xj - xp;

        const Real g11 = gram(d1, d1, metric);
        const Real g22 = gram(d2, d2, metric);
        const Real g12 = gram(d1, d2, metric);

        if (!(g11 > 0 && g22 > 0))
          return std::numeric_limits<Real>::infinity();

        const Real det = g11 * g22 - g12 * g12;
        if (!(det > 0) || std::isnan(det))
          return std::numeric_limits<Real>::infinity();

        const Real inv11 = g22 / det;
        const Real inv22 = g11 / det;
        const Real inv12 = -g12 / det;

        const Real ui = u[i], uj = u[j];
        if (std::isnan(ui) || std::isnan(uj))
          return std::numeric_limits<Real>::infinity();

        // Quadratic in t: alpha t^2 - 2 beta t + (gamma - 1/F^2) = 0
        const Real alpha = inv11 + inv22 + 2 * inv12;
        const Real beta = (inv11 + inv12) * ui + (inv12 + inv22) * uj;
        const Real gamma = inv11 * ui * ui + 2 * inv12 * ui * uj + inv22 * uj * uj;

        if (!(alpha > 0) || std::isnan(alpha) || std::isnan(beta) || std::isnan(gamma))
          return std::numeric_limits<Real>::infinity();

        const Real A = alpha;
        const Real B = -2 * beta;
        const Real C = gamma - squaredSlowness(metric);

        const Real disc = B * B - 4 * A * C;
        if (!(disc >= 0) || std::isnan(disc))
          return std::numeric_limits<Real>::infinity();

        Real t = (-B + std::sqrt(disc)) / (2 * A);
        if (std::isnan(t))
          return std::numeric_limits<Real>::infinity();

        // Causality
        const Real umax = std::max(ui, uj);
        if (t < umax)
          return std::numeric_limits<Real>::infinity();

        // Inside-face / upwind check: mu = invG * (t*1 - u) must be >= 0
        const Real s1 = t - ui;
        const Real s2 = t - uj;

        const Real mu1 = inv11 * s1 + inv12 * s2;
        const Real mu2 = inv12 * s1 + inv22 * s2;

        // Strict upwind admissibility: no negative barycentric contribution
        // is accepted, even when its magnitude could arise from roundoff.
        const Real eps = Real(0);
        if (std::isnan(mu1) || std::isnan(mu2) || mu1 < -eps || mu2 < -eps)
          return std::numeric_limits<Real>::infinity();

        return t;
      }

      /**
       * @brief Computes an arrival-time update in a volume cell.
       *
       * The update uses three accepted neighbors in a tetrahedron and checks the
       * upwind condition using barycentric coordinates.
       *
       * @note A minimizer outside the tetrahedron yields positive infinity,
       * allowing the caller to use a two-neighbor or one-neighbor update.
       *
       * @param p Vertex being updated or physical point being assigned.
       * @param i Index of a supporting accepted vertex.
       * @param j Index of a supporting accepted vertex.
       * @param k Index of a supporting accepted vertex.
       * @param u Current arrival-time solution.
       * @param mesh Mesh carrying the arrival-time solution.
       * @tparam LocalMetric Scalar speed or inverse-velocity metric.
       * @param metric Scalar speed or validated travel metric.
       * @returns Candidate arrival time obtained from the accepted supporting vertices.
       */
      template <class LocalMetric>
      Real volumeTetrahedronUpdate(Index p, Index i, Index j, Index k,
        const SolutionType& u, const Mesh& mesh, const LocalMetric& metric) const
      {
        const auto xp = mesh.getVertexCoordinates(p);
        const auto xi = mesh.getVertexCoordinates(i);
        const auto xj = mesh.getVertexCoordinates(j);
        const auto xk = mesh.getVertexCoordinates(k);

        const auto d1 = xi - xp;
        const auto d2 = xj - xp;
        const auto d3 = xk - xp;

        const Real g11 = gram(d1, d1, metric);
        const Real g22 = gram(d2, d2, metric);
        const Real g33 = gram(d3, d3, metric);
        const Real g12 = gram(d1, d2, metric);
        const Real g13 = gram(d1, d3, metric);
        const Real g23 = gram(d2, d3, metric);

        if (!(g11 > 0 && g22 > 0 && g33 > 0))
          return std::numeric_limits<Real>::infinity();

        const Real det = g11 * (g22 * g33 - g23 * g23) - g12 * (g12 * g33 - g13 * g23) +
          g13 * (g12 * g23 - g13 * g22);

        if (!(det > 0) || std::isnan(det))
          return std::numeric_limits<Real>::infinity();

        const Real c11 = (g22 * g33 - g23 * g23);
        const Real c22 = (g11 * g33 - g13 * g13);
        const Real c33 = (g11 * g22 - g12 * g12);
        const Real c12 = -(g12 * g33 - g13 * g23);
        const Real c13 = (g12 * g23 - g13 * g22);
        const Real c23 = -(g11 * g23 - g12 * g13);

        const Real inv11 = c11 / det, inv22 = c22 / det, inv33 = c33 / det;
        const Real inv12 = c12 / det, inv13 = c13 / det, inv23 = c23 / det;

        const Real ui = u[i], uj = u[j], uk = u[k];
        if (std::isnan(ui) || std::isnan(uj) || std::isnan(uk))
          return std::numeric_limits<Real>::infinity();

        // Quadratic in t:
        // alpha t^2 - 2 beta t + (gamma - 1/F^2) = 0
        const Real alpha = inv11 + inv22 + inv33 + 2 * (inv12 + inv13 + inv23);
        const Real beta = (inv11 * ui + inv12 * uj + inv13 * uk) +
          (inv12 * ui + inv22 * uj + inv23 * uk) + (inv13 * ui + inv23 * uj + inv33 * uk);
        const Real gamma = inv11 * ui * ui + inv22 * uj * uj + inv33 * uk * uk +
          2 * (inv12 * ui * uj + inv13 * ui * uk + inv23 * uj * uk);

        if (std::isnan(alpha) || std::isnan(beta) || std::isnan(gamma))
          return std::numeric_limits<Real>::infinity();
        if (!(alpha > 0))
          return std::numeric_limits<Real>::infinity();

        const Real A = alpha;
        const Real B = -2 * beta;
        const Real C = gamma - squaredSlowness(metric);

        const Real disc = B * B - 4 * A * C;
        if (!(disc >= 0) || std::isnan(disc))
          return std::numeric_limits<Real>::infinity();

        Real t = (-B + std::sqrt(disc)) / (2 * A);
        if (std::isnan(t))
          return std::numeric_limits<Real>::infinity();

        // Causality
        const Real umax = std::max(ui, std::max(uj, uk));
        if (t < umax)
          return std::numeric_limits<Real>::infinity();

        // Upwind / inside-simplex check:
        // mu = invG * (t*1 - u), require mu >= 0 componentwise.
        const Real s1 = t - ui;
        const Real s2 = t - uj;
        const Real s3 = t - uk;

        const Real mu1 = inv11 * s1 + inv12 * s2 + inv13 * s3;
        const Real mu2 = inv12 * s1 + inv22 * s2 + inv23 * s3;
        const Real mu3 = inv13 * s1 + inv23 * s2 + inv33 * s3;

        // Small negative due to roundoff: allow tiny tolerance.
        const Real eps = Real(0);

        if (std::isnan(mu1) || std::isnan(mu2) || std::isnan(mu3))
          return std::numeric_limits<Real>::infinity();

        if (mu1 < -eps || mu2 < -eps || mu3 < -eps)
          return std::numeric_limits<Real>::infinity();

        return t;
      }

    private:
      std::reference_wrapper<SolutionType> m_u;
      SpeedFunctionType m_speed;

      PriorityQueue m_pq;
      std::vector<Label> m_labels;
  };

  /**
   * @brief Deduction guide for FMM constructor.
   *
   * Allows template argument deduction when constructing FMM objects.
   * @param speed Function operand.
   * @param u Solution field updated by the fast marching method.
   */
  template <class Solution, class SpeedFunction>
  FMM(Solution& u, SpeedFunction&& speed) -> FMM<Solution, SpeedFunction>;
}

#endif

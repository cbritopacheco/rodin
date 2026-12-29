/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2022.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_GEOMETRY_POINT_H
#define RODIN_GEOMETRY_POINT_H

/**
 * @file
 * @brief Spatial points on mesh polytopes with reference and physical coordinates.
 */

#include <set>
#include <iostream>
#include <array>
#include <optional>
#include <variant>

#include "Rodin/Configure.h"

#include "Rodin/Array.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/Math/Matrix.h"
#include "Rodin/QF/ForwardDecls.h"

#include "Polytope.h"
#include "ForwardDecls.h"

#include "Types.h"

namespace Rodin::Geometry
{
  /**
   * @brief Base class for spatial points on a discrete mesh.
   *
   * This class represents a point in the computational domain, maintaining
   * both reference and physical coordinates along with the associated polytope.
   *
   * # Mathematical Foundation
   *
   * A Point represents the tuple @f$ (x, r, p, \tau) @f$ Here,
   * - @f$ \tau @f$ is a polytope in the mesh @f$ \mathcal{T}_h @f$
   * - @f$ x : K \rightarrow \tau @f$ is the geometric transformation
   * - @f$ r \in K @f$ are the reference coordinates
   * - @f$ p = x(r) \in \tau @f$ are the physical coordinates
   *
   * The transformation satisfies the following relation.
   * @f[
   *  p = x(r)
   * @f]
   *
   * # Coordinate Systems
   *
   * Points maintain two coordinate systems:
   * - **Reference coordinates** @f$ r @f$: coordinates in the reference element @f$ K @f$
   * - **Physical coordinates** @f$ p @f$: coordinates in the physical element @f$ \tau @f$
   *
   * # Jacobian Information
   *
   * The class provides access to:
   * - Jacobian matrix @f$ \mathbf{J}_x(r) = \frac{\partial x}{\partial r} @f$
   * - Jacobian determinant @f$ |\mathbf{J}_x(r)| @f$
   * - Inverse Jacobian @f$ \mathbf{J}_x^{-1}(r) @f$
   * - Distortion measure
   *
   * ## Architecture
   *
   * Unevaluated physical coordinates optionally carry the persistent formula and
   * index of an owned reference sample. Evaluation replaces this state with
   * owned physical coordinates. The formula remains valid until process
   * termination; no reference table is borrowed. A missing table uses direct evaluation;
   * rebinding clears both the provenance and the geometric caches.
   *
   * # Thread Safety
   * This class is **not** thread-safe. Each thread should use its own Point instances.
   *
   * @see <a href="class_rodin_1_1_geometry_1_1_polytope_transformation.html">PolytopeTransformation</a>
   * @see <a href="class_rodin_1_1_geometry_1_1_polytope.html">Polytope</a>
   * @see <a href="class_rodin_1_1_geometry_1_1_point.html">Point</a>
   */
  class PointBase
  {
    public:
      /// @brief Enumeration of coordinate types.
      enum class Coordinates
      {
        Reference, ///< Reference coordinates @f$ r \in K @f$
        Physical   ///< Physical coordinates @f$ p \in \tau @f$
      };

      /**
       * @brief Constructs a point on a polytope.
       * @param[in] polytope The polytope containing this point
       */
      explicit PointBase(const Polytope& polytope);

      /**
       * @brief Constructs a point with physical coordinates.
       * @param[in] polytope The polytope containing this point
       * @param[in] pc Physical coordinates
       */
      explicit PointBase(const Polytope& polytope, const Math::SpatialPoint& pc);

      /**
       * @brief Constructs a point with its geometric Jacobian already evaluated.
       *
       * The matrix is owned by the point, just as after lazy evaluation.
       * Physical coordinates, inverse, determinant and distortion remain lazy.
       * Rebinding the point invalidates this matrix with the other geometric data.
       *
       * @param[in] jacobian Geometric Jacobian at the point's reference coordinates.
       * @param[in] polytope Polytope whose transformation produced the matrix.
       */
      PointBase(const Math::SpatialMatrix<Real>& jacobian, const Polytope& polytope);

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      PointBase(const PointBase& other);

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      PointBase(PointBase&& other);

      /**
       * @brief Gets the dimension of coordinates.
       *
       * For a bound entity @f$K^k\subset\mathbb{R}^s@f$, reference
       * coordinates have dimension @f$k@f$ and physical coordinates have
       * dimension @f$s@f$. The containing mesh dimension does not determine
       * the reference dimension of a lower-dimensional entity.
       *
       * @param[in] coords Type of coordinates (Reference or Physical)
       * @returns Dimension of the specified coordinate system
       */
      size_t getDimension(Coordinates coords = Coordinates::Physical) const;

      /**
       * @brief Accesses the i-th physical coordinate.
       * @param[in] i Coordinate index
       * @returns i-th physical coordinate value
       */
      Real operator()(size_t i) const
      {
        return getPhysicalCoordinates()(i);
      }

      /**
       * @brief Gets physical coordinates as a vector.
       * @returns Reference to physical coordinate vector
       */
      const auto& vector() const
      {
        return getPhysicalCoordinates();
      }

      /**
       * @brief Gets the x-coordinate (first component).
       * @returns x-coordinate value
       */
      Real x() const
      {
        return operator()(0);
      }

      /**
       * @brief Gets the y-coordinate (second component).
       * @returns y-coordinate value
       */
      Real y() const
      {
        return operator()(1);
      }

      /**
       * @brief Gets the z-coordinate (third component).
       * @returns z-coordinate value
       */
      Real z() const
      {
        return operator()(2);
      }

      /**
       * @brief Computes the Euclidean norm.
       * @returns Euclidean norm @f$ \|p\|_2 @f$
       */
      Real norm() const
      {
        return vector().norm();
      }

      /**
       * @brief Computes the stable norm (avoids overflow).
       * @returns Stable norm
       */
      Real stableNorm() const
      {
        return vector().stableNorm();
      }

      /**
       * @brief Computes the Blue norm.
       * @returns Blue norm
       */
      Real blueNorm() const
      {
        return vector().blueNorm();
      }

      /**
       * @brief Computes the Lp norm.
       * @tparam P Norm order
       * @returns Lp norm @f$ \|p\|_p @f$
       */
      template <size_t P>
      Real lpNorm() const
      {
        return vector().lpNorm<P>();
      }

      /**
       * @brief Computes the squared Euclidean norm.
       * @returns Squared norm @f$ \|p\|_2^2 @f$
       */
      Real squaredNorm() const
      {
        return vector().squaredNorm();
      }

      /**
       * @brief Lexicographical comparison of physical coordinates.
       * @pre Both points have the same physical dimension.
       * @param[in] p Point to compare with
       * @returns True if this point is lexicographically less than p
       */
      bool operator<(const PointBase& p) const;

      /**
       * @brief Gets the associated polytope.
       * @returns Reference to the polytope containing this point
       */
      const Polytope& getPolytope() const;

      /**
       * @brief Gets the physical coordinates.
       * @returns Reference to physical coordinate vector
       */
      const Math::SpatialVector<Real>& getPhysicalCoordinates() const;

      /**
       * @brief Gets coordinates of specified type.
       * @param[in] coords Type of coordinates to retrieve
       * @returns Reference to coordinate vector
       */
      const Math::SpatialVector<Real>& getCoordinates(
        Coordinates coords = Coordinates::Physical) const;

      /**
       * @brief Computes the Jacobian matrix at this point.
       * @returns Jacobian matrix @f$ \mathbf{J}_x(r) @f$
       *
       * The Jacobian is computed and cached on first access.
       */
      virtual const Math::SpatialMatrix<Real>& getJacobian() const;

      /**
       * @brief Gets the Jacobian determinant at this point.
       * @returns Determinant @f$ |\mathbf{J}_x(r)| @f$
       *
       * The determinant is cached on first access.
       */
      Real getJacobianDeterminant() const;

      /**
       * @brief Computes the inverse Jacobian matrix.
       * @returns Inverse Jacobian @f$ \mathbf{J}_x^{-1}(r) @f$
       *
       * The inverse is computed and cached on first access.
       */
      const Math::SpatialMatrix<Real>& getJacobianInverse() const;

      /**
       * @brief Computes the distortion measure at this point.
       * @returns Distortion value
       *
       * Measures how much the transformation distorts space at this point.
       */
      Real getDistortion() const;

      /**
       * @brief Sets the polytope for this point.
       * @param[in] polytope New polytope
       * @returns Reference to this point for method chaining
       */
      PointBase& setPolytope(const Polytope& polytope);

      /**
       * @brief Gets the reference coordinates (pure virtual).
       * @returns Reference coordinate vector
       *
       * Must be implemented by derived classes.
       */
      virtual const Math::SpatialVector<Real>& getReferenceCoordinates() const = 0;

    protected:
      /**
       * @brief Constructs lazy coordinates with owned quadrature-sample provenance.
       *
       * The derived point must own the reference coordinates of sample @p qp.
       * Only a persistent formula pointer and index are retained; no table is borrowed.
       *
       * @param jacobian Geometric Jacobian evaluated at the sample.
       * @param polytope Polytope whose map defines the point.
       * @param qf Formula supplying the reference sample.
       * @param qp Sample index in the formula.
       */
      PointBase(const Math::SpatialMatrix<Real>& jacobian, const Polytope& polytope,
        const QF::QuadratureFormula& qf, size_t qp);

    private:
      friend class PolytopeQuadrature;

      /**
       * @brief Copies what depends only on the Jacobian from another point.
       *
       * Both points must have the same Jacobian. The inverse, the determinant
       * and the distortion that the other point has not computed yet stay
       * lazy.
       *
       * @param[in] other Point with the same Jacobian.
       */
      void copyJacobianCache(const PointBase& other);

      /// @brief Logical provenance of an owned reference sample.
      struct ReferenceSample
      {
        /**
         * @brief Records the persistent formula and sample index.
         * @param formula Persistent immutable reference formula.
         * @param index Reference sample index.
         */
        ReferenceSample(const QF::QuadratureFormula& formula, size_t index)
          : formula(&formula),
            index(index)
        {}

        const QF::QuadratureFormula* formula; ///< Persistent reference formula.
        size_t index; ///< Logical reference-sample index.
      };

      // The unevaluated state either has logical sample provenance or requests
      // direct pointwise evaluation. Evaluated coordinates replace that state.
      using PhysicalCoordinateState =
        std::variant<Optional<ReferenceSample>, Math::SpatialPoint>;

      Polytope m_polytope;

      mutable PhysicalCoordinateState m_pc;
      mutable Optional<Math::SpatialMatrix<Real>> m_jacobian;
      mutable Optional<Math::SpatialMatrix<Real>> m_jacobianInverse;
      mutable Optional<Real> m_jacobianDeterminant;
      mutable Optional<Real> m_distortion;
  };

  /**
   * @brief Concrete implementation of a spatial point on a mesh.
   *
   * This class provides a complete implementation of PointBase with storage
   * for reference coordinates. Points can be constructed with various
   * combinations of reference and physical coordinates.
   *
   * # Usage Examples
   *
   * @code{.cpp}
   * // Create a point at the centroid of a cell in reference coordinates
   * Math::SpatialPoint rc(3);
   * rc << 0.25, 0.25, 0.25;  // Barycentric coords for tetrahedron
   * Point p(cell, rc);
   *
   * // Access physical coordinates
   * std::cout << "x = " << p.x() << ", y = " << p.y() << ", z = " << p.z() << std::endl;
   *
   * // Compute Jacobian information
   * const auto& J = p.getJacobian();
   * Real detJ = p.getJacobianDeterminant();
   * @endcode
   *
   * # Thread Safety
   * Not thread-safe. Each thread should use separate Point instances.
   *
   * @see <a href="class_rodin_1_1_geometry_1_1_point_base.html">PointBase</a>
   * @see <a href="class_rodin_1_1_geometry_1_1_polytope.html">Polytope</a>
   * @see <a href="class_rodin_1_1_geometry_1_1_polytope_transformation.html">PolytopeTransformation</a>
   */
  class Point final : public PointBase
  {
    public:
      /// @brief Parent class type.
      using Parent = PointBase;

      /**
       * @brief Constructs a point with reference coordinates.
       * @param[in] polytope Polytope containing the point
       * @param[in] rc Reference coordinates
       */
      explicit Point(const Polytope& polytope, const Math::SpatialPoint& rc);

      /**
       * @brief Constructs with both reference and physical coordinates.
       * @param[in] polytope Polytope containing the point
       * @param[in] rc Reference coordinates
       * @param[in] pc Physical coordinates
       */
      explicit Point(const Polytope& polytope, const Math::SpatialPoint& rc,
        const Math::SpatialPoint& pc);

      /**
       * @brief Constructs a reference point with a precomputed geometric Jacobian.
       *
       * No reference to a formula or reference tabulation is retained. Copies
       * and moves preserve the owned geometric data independently of the
       * quadrature object that constructed the point.
       * The distinct Jacobian-first signature preserves existing construction
       * from Eigen coordinate expressions without conversion ambiguity.
       *
       * @param[in] jacobian Jacobian of the polytope transformation at @p rc.
       * @param[in] polytope Polytope containing the point.
       * @param[in] rc Reference coordinates at which the Jacobian was evaluated.
       */
      Point(const Math::SpatialMatrix<Real>& jacobian, const Polytope& polytope,
        const Math::SpatialPoint& rc);

      /**
       * @brief Constructs an owned reference sample with lazy physical coordinates.
       *
       * Reference coordinates are copied from the formula, so their logical
       * provenance is established by construction. A retained point remains
       * valid after formula destruction or reference-table eviction.
       *
       * @param jacobian Geometric Jacobian at sample @p qp.
       * @param polytope Polytope containing the mapped sample.
       * @param qf Formula supplying the reference coordinates.
       * @param qp Sample index in the formula.
       */
      Point(const Math::SpatialMatrix<Real>& jacobian, const Polytope& polytope,
        const QF::QuadratureFormula& qf, size_t qp);

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      Point(const Point& other);

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      Point(Point&& other);

      /**
       * @brief Gets the reference coordinates.
       * @returns Reference coordinate vector
       */
      const Math::SpatialPoint& getReferenceCoordinates() const override;

    private:
      Math::SpatialPoint m_rc;
  };

  /**
   * @brief Addition operator for Point and Eigen vector.
   * @tparam EigenDerived Eigen vector type
   * @param[in] p Point
   * @param[in] q Vector
   * @returns Result vector
   */
  template <class EigenDerived>
  auto operator+(const Geometry::Point& p, const Eigen::MatrixBase<EigenDerived>& q)
  {
    return p.vector() + q;
  }

  /**
   * @brief Addition operator for Eigen vector and Point.
   * @tparam EigenDerived Eigen vector type
   * @param[in] p Vector
   * @param[in] q Point
   * @returns Result vector
   */
  template <class EigenDerived>
  auto operator+(const Eigen::MatrixBase<EigenDerived>& p, const Geometry::Point& q)
  {
    return p + q.vector();
  }

  /**
   * @brief Subtraction operator for Point and Eigen vector.
   * @tparam EigenDerived Eigen vector type
   * @param[in] p Point
   * @param[in] q Vector
   * @returns Result vector
   */
  template <class EigenDerived>
  auto operator-(const Geometry::Point& p, const Eigen::MatrixBase<EigenDerived>& q)
  {
    return p.vector() - q;
  }

  /**
   * @brief Subtraction operator for Eigen vector and Point.
   * @tparam EigenDerived Eigen vector type
   * @param[in] p Vector
   * @param[in] q Point
   * @returns Result vector
   */
  template <class EigenDerived>
  auto operator-(const Eigen::MatrixBase<EigenDerived>& p, const Geometry::Point& q)
  {
    return p - q.vector();
  }

  /**
   * @brief Addition operator for two Points.
   * @param[in] p First point
   * @param[in] q Second point
   * @returns Result vector (sum of physical coordinates)
   */
  inline auto operator+(const Geometry::Point& p, const Geometry::Point& q)
  {
    return p.vector() + q.vector();
  }

  /**
   * @brief Subtraction operator for two Points.
   * @param[in] p First point
   * @param[in] q Second point
   * @returns Result vector (difference of physical coordinates)
   */
  inline auto operator-(const Geometry::Point& p, const Geometry::Point& q)
  {
    return p.vector() - q.vector();
  }

  /**
   * @brief Scalar multiplication (scalar * Point).
   * @param[in] s Scalar value
   * @param[in] p Point
   * @returns Scaled vector
   */
  inline auto operator*(Real s, const Geometry::Point& p)
  {
    return s * p.vector();
  }

  /**
   * @brief Scalar multiplication (Point * scalar).
   * @param[in] p Point
   * @param[in] s Scalar value
   * @returns Scaled vector
   */
  inline auto operator*(const Geometry::Point& p, Real s)
  {
    return p.vector() * s;
  }

  /**
   * @brief Adds a spatial vector to a point.
   * @param v Vector operand.
   * @param p Point at which the operation is evaluated.
   * @returns Sum of the operands.
   */
  template <class Scalar>
  auto operator+(const Math::SpatialVector<Scalar>& v, const Geometry::Point& p)
  {
    return v + p.vector();
  }

  /**
   * @brief Adds a point to a spatial vector.
   * @param p Point at which the operation is evaluated.
   * @param v Vector operand.
   * @returns Sum of the operands.
   */
  template <class Scalar>
  auto operator+(const Geometry::Point& p, const Math::SpatialVector<Scalar>& v)
  {
    return p.vector() + v;
  }

  /**
   * @brief Subtracts a point's coordinates from a spatial vector.
   * @param v Vector operand.
   * @param p Point at which the operation is evaluated.
   * @returns Difference of the operands, or the negated operand for the unary overload.
   */
  template <class Scalar>
  auto operator-(const Math::SpatialVector<Scalar>& v, const Geometry::Point& p)
  {
    return v - p.vector();
  }

  /**
   * @brief Subtracts a spatial vector from a point's coordinates.
   * @param p Point at which the operation is evaluated.
   * @param v Vector operand.
   * @returns Difference of the operands, or the negated operand for the unary overload.
   */
  template <class Scalar>
  auto operator-(const Geometry::Point& p, const Math::SpatialVector<Scalar>& v)
  {
    return p.vector() - v;
  }
}
#endif

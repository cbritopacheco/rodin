/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2022.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_VARIATIONAL_H1_H1ELEMENT_H
#define RODIN_VARIATIONAL_H1_H1ELEMENT_H

/**
 * @file
 * @brief Defines the H1Element class for H1-conforming Lagrange finite elements.
 *
 * This file provides the implementation of high-order H1-conforming Lagrange
 * finite elements. These elements are characterized by:
 * - Continuous basis functions (H¹-conforming)
 * - Lagrange nodal property: @f$ \phi_i(x_j) = \delta_{ij} @f$
 * - Arbitrary polynomial degree K
 * - Support for scalar and vector-valued fields
 *
 * @see <a href="_h1_element_8h.html">H1Element</a>
 * @see <a href="_h1_element_8h.html">RealH1Element</a>
 * @see <a href="_h1_element_8h.html">VectorH1Element</a>
 */

#include <cstddef>
#include <functional>
#include <array>
#include <span>
#include <vector>
#include <utility>

#include <boost/serialization/access.hpp>

#include "Rodin/Types.h"
#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Math/Matrix.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/Math/SpatialVector.h"
#include "Rodin/Math/SpatialMatrix.h"
#include "Rodin/Geometry/Polytope.h"
#include "Rodin/QF/QuadratureFormula.h"

#include "Rodin/Variational/ForwardDecls.h"
#include "Rodin/Variational/LagrangeFiniteElement.h"
#include "Rodin/Variational/ReferenceTabulation.h"
#include "Rodin/Variational/H1/Fekete.h"
#include "Rodin/Variational/H1/GLL.h"
#include "Rodin/Math/Traits.h"

#include "ForwardDecls.h"

/// @brief Indicates the maximum vector dimension a H1Element can support.
#define RODIN_VARIATIONAL_H1ELEMENT_MAX_VECTOR_DIMENSION 16

namespace Rodin::FormLanguage
{
  /**
   * @brief Type traits for @c H1Element, exposing the scalar type and the
   * range type of the element.
   */
  template <size_t K, class Range>
  struct Traits<Variational::H1Element<K, Range>>
  {
    /// @brief Scalar value type.
    using ScalarType = typename FormLanguage::Traits<Range>::ScalarType;

    /// @brief Range (evaluation value) type.
    using RangeType = Range;
  };
}

namespace Rodin::Variational
{
  /**
   * @defgroup H1ElementSpecializations H1Element Template Specializations
   * @brief Template specializations of the H1Element class.
   * @see H1Element
   *
   * | Specialization | Description |
   * |----------------|-------------|
   * | @ref H1Element "H1Element<K, Scalar>" | Scalar-valued continuous Lagrange element of degree @f$K@f$. |
   * | @ref H1Element "H1Element<K, SpatialVector<Scalar>>" | Vector-valued continuous Lagrange element of degree @f$K@f$. |
   * | @ref H1Element "H1Element<K, SpatialMatrix<Scalar>>" | Full rectangular matrix range with this family's componentwise basis. |
   */

  /**
   * @ingroup FiniteElements
   * @ingroup H1ElementSpecializations
   * @brief Continuous H1-conforming piecewise polynomial (degree k) scalar Lagrange element.
   *
   * The H1Element provides a k-th order finite element with Lagrange basis functions.
   * This is a high-order-stable H1-conforming element family.
   *
   * # Mathematical Properties
   * - **DOF count**: Depends on geometry and polynomial degree K
   *   - Segment: K+1
   *   - Triangle: (K+1)(K+2)/2
   *   - Quadrilateral: (K+1)²
   *   - Tetrahedron: (K+1)(K+2)(K+3)/6
   *   - Wedge: (K+1)·(K+1)(K+2)/2
   * - **Basis functions**: Lagrange polynomials of degree K satisfying the Lagrange property:
   *   @f$ \phi_i(x_j) = \delta_{ij} @f$ where @f$ x_j @f$ are the Lagrange nodes
   * - **Gradient**: Polynomial of degree K-1
   * - **Partition of unity**: @f$ \sum_{i=1}^{n} \phi_i(x) = 1 @f$ for all @f$ x @f$
   * - **Continuity**: Global C⁰ continuity across element interfaces (H¹-conforming)
   *
   * # Convergence Rates
   * For smooth solutions, H1 elements of degree k provide k-th order convergence:
   * - **L² norm**: @f$ \|u - u_h\|_{L^2} = O(h^{k+1}) @f$
   * - **H¹ norm (energy)**: @f$ \|u - u_h\|_{H^1} = O(h^k) @f$
   *
   * # Basis Function Construction
   * - **1D (Segment)**: Classical Lagrange interpolation @f$ L_i^K(x) = \prod_{j \neq i} \frac{x - x_j}{x_i - x_j} @f$
   * - **2D/3D Simplices**: Barycentric Lagrange polynomials @f$ L_n^K(\lambda) = \prod_{m=0}^{n-1} \frac{K\lambda - m}{m+1} @f$
   * - **Tensor Products**: For quadrilaterals and wedges, tensor product of lower-dimensional bases
   *
   * # Usage Example
   * ```cpp
   * // H1 element of degree 3 on triangle - 10 DOFs
   * RealH1Element<3> h1_tri(Polytope::Type::Triangle);
   * std::cout << h1_tri.getCount() << std::endl;  // Output: 10
   *
   * // Evaluate basis function at a point
   * Math::SpatialVector<Real> pt{{0.25, 0.25}};
   * Real value = h1_tri.getBasis(0)(pt);
   *
   * // Get gradient of basis function
   * auto grad = h1_tri.getBasis(0).getGradient()(pt);
   * ```
   *
   * @tparam K Polynomial degree (0, 1, 2, 3, ...). Higher degrees provide better approximation
   *           for smooth functions but increase computational cost.
   * @tparam Scalar Type of scalar range (e.g., Real, Complex<Real>)
   *
   * @see H1Element<K, Math::SpatialVector<Scalar>> for vector-valued version
   * @see P0Element for piecewise constant elements
   * @see P1Element for piecewise linear elements
   *
   * @see @ref H1ElementSpecializations "H1Element Template Specializations"
   */
  template <size_t K, class Scalar>
  class H1Element final : public LagrangeFiniteElementBase<H1Element<K, Scalar>>
  {
    using G = Geometry::Polytope::Type;

    public:
      static_assert(K > 0, "Family order K must be greater than 0.");

      /// @brief Largest number of degrees of freedom among the geometries, that of the hexahedron.
      static constexpr size_t MaxCount = (K + 1) * (K + 1) * (K + 1);

      /// @brief Basis values and derivatives tabulated on the reference element.
      using Tabulation = ReferenceTabulation<Scalar>;

      /// Parent class
      using Parent = LagrangeFiniteElementBase<H1Element<K, Scalar>>;

      /// @brief Scalar value type.
      using ScalarType = Scalar;

      /// Type of range
      using RangeType = ScalarType;

      /**
       * @brief Evaluates linear form at a given function/vector field.
       *
       * A linear form represents the evaluation functional at a Lagrange node.
       * For a scalar function v, this returns v(x_i) where x_i is the i-th Lagrange node.
       *
       * The linear form is used in assembling the right-hand side of finite element systems.
       */
      class LinearForm
      {
        public:
          /**
           * @brief Constructs a linear form for the i-th degree of freedom.
           * @param i Index of the degree of freedom (0 to getCount()-1)
           * @param g Geometry type of the element
           */
          constexpr LinearForm(size_t i, Geometry::Polytope::Type g)
            : m_i(i),
              m_g(g)
          {}

          /**
           * @brief Copy constructor.
           * @param other Object to copy from.
           */
          constexpr LinearForm(const LinearForm& other) = default;

          /**
           * @brief Evaluates the linear form on a function/vector field.
           * @tparam T Type of the function/field to evaluate
           * @param v Function or vector field to evaluate at the node
           * @return Value of v at the i-th Lagrange node
           */
          template <class T>
          ScalarType operator()(const T& v) const
          {
            return v(H1Element<K, Scalar>::getNodes(m_g)[m_i]);
          }

        private:
          const size_t m_i;              ///< Index of the degree of freedom
          const Geometry::Polytope::Type m_g;  ///< Geometry type
      };

      /**
       * @brief Represents a Lagrange basis function of degree K.
       *
       * A basis function φ_i satisfies the Lagrange property.
       * @f$ \phi_i(x_j) = \delta_{ij} @f$ where x_j are the Lagrange nodes.
       *
       * The basis functions form a partition of unity with @f$ \sum_i \phi_i(x) = 1 @f$.
       *
       * # Evaluation Methods
       * - `operator()(point)`: Evaluates the basis function at a spatial point
       * - `getDerivative<Order>(i)`: Gets the partial derivative of order `Order` w.r.t. coordinate i
       * - `getGradient()`: Gets the gradient function (vector of first-order partial derivatives)
       *
       * # Implementation
       * The basis functions are constructed using:
       * - **Segments**: Classical Lagrange interpolation
       * - **Triangles/Tetrahedra**: Barycentric Lagrange polynomials
       * - **Quadrilaterals/Wedges**: Tensor product of lower-dimensional bases
       */
      class BasisFunction
      {
        public:
          using ReturnType = ScalarType; ///< Type returned by basis function evaluation

          /**
           * @brief Represents a partial derivative of a basis function.
           *
           * Computes @f$ \frac{\partial^{Order} \phi}{\partial x_i^{Order}} @f$ where
           * φ is the basis function and x_i is a spatial coordinate.
           *
           * @tparam Order Order of differentiation.
           * @note Higher derivatives use the degree-one formulas or return a known
           * zero. Other higher derivatives raise Alert::Exception on evaluation.
           */
          template <size_t Order>
          class DerivativeFunction
          {
            public:
              /**
               * @brief Constructs a derivative function.
               * @param i Coordinate index for differentiation (0 for x, 1 for y, 2 for z)
               * @param local Local index of the basis function
               * @param g Geometry type
               */
              constexpr DerivativeFunction(
                size_t i, size_t local, Geometry::Polytope::Type g)
                : m_i(i),
                  m_local(local),
                  m_g(g)
              {}

              /**
               * @brief Copy constructor.
               * @param other Object to copy from.
               */
              constexpr DerivativeFunction(const DerivativeFunction& other) = default;

              /**
               * @brief Evaluates the derivative at a spatial point.
               * @param r Reference coordinates at which to evaluate the basis.
               * @return Value of the derivative at point r
               */
              ReturnType operator()(const Math::SpatialPoint& r) const;

            private:
              const size_t m_i; ///< Coordinate index for differentiation
              const size_t m_local; ///< Local basis function index
              const Geometry::Polytope::Type m_g; ///< Geometry type
          };

          /**
           * @brief Represents the gradient of a basis function.
           *
           * The gradient is the vector of first-order partial derivatives.
           * @f$ \nabla \phi = \left( \frac{\partial \phi}{\partial x}, \frac{\partial \phi}{\partial y}, \frac{\partial \phi}{\partial z} \right) @f$
           */
          class GradientFunction
          {
            public:
              using ReturnType =
                Math::SpatialVector<ScalarType>; ///< Gradient vector type

              /**
               * @brief Constructs a gradient function.
               * @param local Local index of the basis function
               * @param g Geometry type
               */
              constexpr GradientFunction(size_t local, Geometry::Polytope::Type g)
                : m_local(local),
                  m_g(g)
              {}

              /**
               * @brief Copy constructor.
               * @param other Object to copy from.
               */
              constexpr GradientFunction(const GradientFunction& other) = default;

              /**
               * @brief Evaluates the gradient at a spatial point.
               * @param r Reference coordinates at which to evaluate the basis.
               * @return Gradient vector at point r
               */
              ReturnType operator()(const Math::SpatialPoint& r) const
              {
                const size_t dim = Geometry::Polytope::Traits(m_g).getDimension();
                ReturnType out(static_cast<std::uint8_t>(dim));
                for (size_t i = 0; i < dim; ++i)
                  out(i) = DerivativeFunction<1>(i, m_local, m_g)(r);
                return out;
              }

            private:
              const size_t m_local; ///< Local basis function index
              const Geometry::Polytope::Type m_g; ///< Geometry type
          };

          /**
           * @brief Constructs a basis function.
           * @param local Local index of the basis function (0 to getCount()-1)
           * @param g Geometry type
           */
          constexpr BasisFunction(size_t local, Geometry::Polytope::Type g)
            : m_local(local),
              m_g(g)
          {}

          /**
           * @brief Copy constructor.
           * @param other Object to copy from.
           */
          constexpr BasisFunction(const BasisFunction& other) = default;

          /**
           * @brief Evaluates the basis function at a spatial point.
           * @param r Reference coordinates at which to evaluate the basis.
           * @return Value of basis function at point r
           */
          ReturnType operator()(const Math::SpatialPoint& r) const;

          /**
           * @brief Gets the derivative function of specified order.
           * @tparam Order Order of differentiation.
           * @note Higher derivatives use the degree-one formulas or return a known
           * zero. Other higher derivatives raise Alert::Exception on evaluation.
           * @param i Coordinate index (0=x, 1=y, 2=z)
           * @return Derivative function object
           */
          template <size_t Order>
          constexpr DerivativeFunction<Order> getDerivative(size_t i) const
          {
            return DerivativeFunction<Order>(i, m_local, m_g);
          }

          /**
           * @brief Gets the gradient function.
           * @return Gradient function object
           */
          constexpr GradientFunction getGradient() const
          {
            return GradientFunction(m_local, m_g);
          }

        private:
          const size_t m_local; ///< Local basis function index
          const Geometry::Polytope::Type m_g; ///< Geometry type
      };

      /**
       * @brief Tabulates the basis on a quadrature formula.
       *
       * Thread-local entries are identified by the reference geometry and the
       * persistent quadrature formula's address. Its immutable samples remain
       * valid until process termination.
       *
       * @returns The tabulation for the current formula contents.
       * @param qf Quadrature formula defining the evaluation points.
       */
      const Tabulation& getTabulation(const QF::QuadratureFormula& qf) const;

      using Parent::evaluate;

      /**
       * @brief Contracts current coefficients with tabulated reference basis values.
       * @param out Reference expansion value.
       * @param coefficient Local coefficient accessor in element basis order.
       * @param formula Immutable formula defining the reference samples.
       * @param quadratureIndex Index of the reference sample.
       */
      template <class Coefficient>
      void evaluate(RangeType& out, Coefficient&& coefficient,
        const QF::QuadratureFormula& formula, size_t quadratureIndex) const
      {
        assert(quadratureIndex < formula.getSize());
        const size_t count = getCount();
        // A coefficient callback can evict reference tables. Borrow after all of them.
        std::array<std::decay_t<decltype(coefficient(size_t(0)))>, MaxCount> values;
        for (size_t local = 0; local < count; ++local)
          values[local] = coefficient(local);
        const Tabulation& table = getTabulation(formula);
        out = values[0] * table.getBasis(quadratureIndex, 0);
        for (size_t local = 1; local < count; ++local)
          out += values[local] * table.getBasis(quadratureIndex, local);
      }

      /**
       * @brief Borrows an existing reference table for a persistent formula.
       *
       * This lookup neither creates a table nor dereferences a formula. An
       * absent or evicted table, including on another thread, returns no value.
       * The borrowed result must not escape the immediate evaluation call.
       *
       * @param formula Persistent formula defining the samples.
       * @returns The matching table in this thread, or no value.
       */
      Optional<std::reference_wrapper<const Tabulation>> findTabulation(
        const QF::QuadratureFormula& formula) const;

      /**
       * @brief Builds the high-order stable nodes for the element geometry.
       *
       * Constructs the positions of DOF nodes based on the geometry type and
       * polynomial degree. Uses:
       * - Segment: Gauss-Lobatto-Legendre (GLL) nodes on [0,1]
       * - Quadrilateral: Tensor product of 1D GLL nodes
       * - Triangle: Fekete nodes on reference triangle
       * - Tetrahedron: Fekete nodes on reference tetrahedron
       * - Wedge: Tensor product of triangle Fekete nodes with 1D GLL nodes
       * @param g Mesh entity used by this operation.
       * @returns The nodes.
       */
      static const std::vector<Math::SpatialPoint>& getNodes(Geometry::Polytope::Type g)
      {
        switch (g)
        {
          case Geometry::Polytope::Type::Point:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> n;
              n.emplace_back(Math::SpatialPoint{0});
              return n;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Segment:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& xi = GLL01<K>::getNodes();
              nodes.reserve(K + 1);
              for (size_t i = 0; i <= K; ++i)
                nodes.emplace_back(Math::SpatialPoint{{xi[i]}});
              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Triangle:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& tri = FeketeTriangle<K>::getNodes();
              nodes.assign(tri.begin(), tri.end());
              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Quadrilateral:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& xi = GLL01<K>::getNodes();
              nodes.reserve((K + 1) * (K + 1));
              for (size_t j = 0; j <= K; ++j)
              {
                for (size_t i = 0; i <= K; ++i)
                  nodes.emplace_back(Math::SpatialPoint{{xi[i], xi[j]}});
              }
              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Tetrahedron:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& tet = FeketeTetrahedron<K>::getNodes();
              nodes.assign(tet.begin(), tet.end());
              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Pyramid:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              constexpr size_t count = (K + 1) * (K + 2) * (2 * K + 3) / 6;

              auto offset = [](size_t layer) {
                size_t out = 0;
                for (size_t k = 0; k < layer; ++k)
                {
                  const size_t n = K - k + 1;
                  out += n * n;
                }
                return out;
              };

              auto idx = [&](size_t i, size_t j, size_t k) {
                const size_t n = K - k + 1;
                return offset(k) + j * n + i;
              };

              auto triLattice = [](size_t alpha) {
                struct IJ
                {
                  size_t i, j;
                };
                size_t pos = 0;
                for (size_t j = 0; j <= K; ++j)
                {
                  for (size_t i = 0; i <= K - j; ++i, ++pos)
                  {
                    if (pos == alpha)
                      return IJ{i, j};
                  }
                }
                return IJ{0, 0};
              };

              std::vector<Math::SpatialPoint> nodes(count);
              std::vector<char> assigned(count, 0);
              const auto& xi = GLL01<K>::getNodes();
              const auto& tri = FeketeTriangle<K>::getNodes();

              auto set = [&](size_t node, Real x, Real y, Real z) {
                nodes[node] = Math::SpatialPoint{{x, y, z}};
                assigned[node] = 1;
              };

              for (size_t j = 0; j <= K; ++j)
              {
                for (size_t i = 0; i <= K; ++i)
                  set(idx(i, j, 0), xi[i], xi[j], Real(0));
              }

              for (size_t alpha = 0; alpha < tri.size(); ++alpha)
              {
                const auto ij = triLattice(alpha);
                const size_t i = ij.i;
                const size_t k = ij.j;
                const size_t n = K - k;
                const Real u = tri[alpha].x();
                const Real v = tri[alpha].y();

                set(idx(i, 0, k), u, Real(0), v);
                set(idx(n, i, k), Real(1) - v, u, v);
                set(idx(n - i, n, k), Real(1) - u - v, Real(1) - v, v);
                set(idx(0, n - i, k), Real(0), Real(1) - u - v, v);
              }

              for (size_t k = 1; k < K; ++k)
              {
                const size_t n = K - k;
                const Real z = static_cast<Real>(k) / static_cast<Real>(K);
                const Real q = Real(1) - z;
                for (size_t j = 1; j < n; ++j)
                {
                  for (size_t i = 1; i < n; ++i)
                  {
                    const size_t node = idx(i, j, k);
                    if (!assigned[node])
                    {
                      set(node, q * static_cast<Real>(i) / static_cast<Real>(n),
                        q * static_cast<Real>(j) / static_cast<Real>(n), z);
                    }
                  }
                }
              }

              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Hexahedron:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& xi = GLL01<K>::getNodes();
              nodes.reserve((K + 1) * (K + 1) * (K + 1));
              for (size_t k = 0; k <= K; ++k)
              {
                for (size_t j = 0; j <= K; ++j)
                {
                  for (size_t i = 0; i <= K; ++i)
                  {
                    nodes.emplace_back(Math::SpatialPoint{{xi[i], xi[j], xi[k]}});
                  }
                }
              }
              return nodes;
            }();
            return s_nodes;
          }

          case Geometry::Polytope::Type::Wedge:
          {
            static const std::vector<Math::SpatialPoint> s_nodes = [] {
              std::vector<Math::SpatialPoint> nodes;
              const auto& tri = FeketeTriangle<K>::getNodes();
              const auto& z = GLL01<K>::getNodes();

              nodes.reserve(tri.size() * (K + 1));
              for (size_t k = 0; k <= K; ++k)
              {
                for (const auto& p : tri)
                  nodes.emplace_back(Math::SpatialPoint{{p.x(), p.y(), z[k]}});
              }
              return nodes;
            }();
            return s_nodes;
          }
        }

        // Should be unreachable if all enum values are handled
        assert(false && "Unsupported Polytope type.");
        static const std::vector<Math::SpatialPoint> s_empty;
        return s_empty;
      }

      /// @brief Default constructor. Creates an H1 element on a Point geometry.
      H1Element()
        : Parent(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Constructs an H1 element for the specified geometry.
       * @param geometry Type of element geometry (Segment, Triangle, Quadrilateral, etc.)
       *
       * Initializes the element and builds the Lagrange nodes for the specified geometry.
       * The number and positions of nodes depend on both the geometry and polynomial degree K.
       */
      H1Element(Geometry::Polytope::Type geometry)
        : Parent(geometry)
      {}

      /**
       * @brief Copy constructor.
       * @param other Element to copy from
       */
      constexpr H1Element(const H1Element& other)
        : Parent(other)
      {}

      /**
       * @brief Move constructor.
       * @param other Element to move from
       */
      constexpr H1Element(H1Element&& other)
        : Parent(std::move(other))
      {}

      /**
       * @brief Copy assignment operator.
       * @param other Element to copy from
       * @return Reference to this element
       */
      constexpr H1Element& operator=(const H1Element& other)
      {
        Parent::operator=(other);
        return *this;
      }

      /**
       * @brief Move assignment operator.
       * @param other Element to move from
       * @return Reference to this element
       */
      constexpr H1Element& operator=(H1Element&& other)
      {
        Parent::operator=(std::move(other));
        return *this;
      }

      /**
       * @brief Gets the number of degrees of freedom in the finite element.
       *
       * The DOF count depends on geometry and polynomial degree K:
       * - Segment: K+1
       * - Triangle: (K+1)(K+2)/2
       * - Quadrilateral: (K+1)²
       * - Tetrahedron: (K+1)(K+2)(K+3)/6
       * - Wedge: (K+1)·(K+1)(K+2)/2
       *
       * @return Number of degrees of freedom
       */
      constexpr size_t getCount() const
      {
        switch (this->getGeometry())
        {
          case Geometry::Polytope::Type::Point:
            return 1;
          case Geometry::Polytope::Type::Segment:
            return K + 1;
          case Geometry::Polytope::Type::Triangle:
            return (K + 1) * (K + 2) / 2;
          case Geometry::Polytope::Type::Quadrilateral:
            return (K + 1) * (K + 1);
          case Geometry::Polytope::Type::Tetrahedron:
            return (K + 1) * (K + 2) * (K + 3) / 6;
          case Geometry::Polytope::Type::Pyramid:
            return (K + 1) * (K + 2) * (2 * K + 3) / 6;
          case Geometry::Polytope::Type::Wedge:
            return (K + 1) * (K + 1) * (K + 2) / 2;
          case Geometry::Polytope::Type::Hexahedron:
            return (K + 1) * (K + 1) * (K + 1);
        }
        return 0;
      }

      /**
       * @brief Gets the spatial coordinates of the i-th Lagrange node.
       * @param i Node index (0 to getCount()-1)
       * @return Reference coordinates of the node (typically in [0,1]^d)
       *
       * Lagrange nodes are the interpolation points where the basis functions
       * satisfy φ_i(x_j) = δ_ij. Their positions are determined by the polynomial
       * degree and geometry type.
       */
      constexpr const Math::SpatialPoint& getNode(size_t i) const;

      /**
       * @brief Finds a reference point among the interpolation nodes.
       *
       * Matching uses exact reference coordinates, without a distance tolerance.
       * This permits pointwise nodal evaluation to retain the exact cardinal
       * identity without discarding small values at nearby nonnodal points.
       * @param point Reference coordinates; trailing padding is ignored.
       * @returns Node index, or an empty optional for a nonnodal or undersized point.
       */
      Optional<size_t> getNodeIndex(const Math::SpatialPoint& point) const
      {
        const size_t dimension =
          Geometry::Polytope::Traits(this->getGeometry()).getDimension();
        if (static_cast<size_t>(point.size()) < dimension)
          return {};
        const auto& nodes = getNodes(this->getGeometry());
        for (size_t node = 0; node < nodes.size(); ++node)
        {
          bool matches = true;
          for (size_t direction = 0; direction < dimension; ++direction)
          {
            if (point(direction) != nodes[node](direction))
            {
              matches = false;
              break;
            }
          }
          if (matches)
            return node;
        }
        return {};
      }

      /**
       * @brief Gets the linear form (evaluation functional) for the i-th DOF.
       * @param i DOF index (0 to getCount()-1)
       * @return Linear form object that evaluates functions at the i-th node
       */
      const LinearForm& getLinearForm(size_t i) const;

      /**
       * @brief Gets the i-th basis function.
       * @param i Local basis-function index.
       * @return Basis function object
       *
       * The basis functions satisfy the Lagrange property and form a partition of unity.
       */
      const BasisFunction& getBasis(size_t i) const;

      /**
       * @brief Returns a total polynomial degree bound for the reference basis.
       * @return A total polynomial degree bound, or no value for rational pyramid bases.
       */
      constexpr Optional<size_t> getDegree() const
      {
        using G = Geometry::Polytope::Type;
        switch (this->getGeometry())
        {
          case G::Point:
            // No actual polynomial variation
            return 0;

          case G::Segment:
          case G::Triangle:
          case G::Tetrahedron:
            return K;

          case G::Quadrilateral:
          case G::Wedge:
            // Tensor-product type: max total degree is 2K
            return 2 * K;

          case G::Pyramid:
            return std::nullopt;

          case G::Hexahedron:
            // 3D tensor product: max total degree is 3K
            return 3 * K;
        }

        assert(false && "Unsupported geometry.");
        return 0;
      }

      /**
       * @brief Returns a degree bound in selected reference coordinates.
       * @param directions Reference-coordinate indices; duplicates are ignored.
       * @returns The bound, or no value for invalid or unsupported selections.
       */
      Optional<size_t> getDegree(std::initializer_list<size_t> directions) const
      {
        return this->getLagrangeDegree(K, directions);
      }

      /**
       * @brief Returns the finite-element family index.
       * @returns The family index, independently of the reference geometry.
       */
      constexpr size_t getOrder() const
      {
        return K;
      }

      /**
       * @brief Serializes the element (for boost::serialization).
       * @param ar Archive to serialize to/from
       * @param version Serialization version
       */
      template <class Archive>
      void serialize(Archive& ar, const unsigned int version)
      {
        ar& boost::serialization::base_object<typename Parent::Parent>(*this);
      }

      /**
       * @brief Owned modal derivatives for nodal gradient evaluation at one point.
       * @tparam ReferenceGeometry Tetrahedron or pyramid reference geometry.
       */
      template <G ReferenceGeometry>
      class Evaluation;

      /**
       * @brief Prepares shared modal work for immediate per-basis gradient consumption.
       * @tparam ReferenceGeometry Tetrahedron or pyramid reference geometry.
       * @param point Reference coordinates; optional trailing padding is ignored.
       * @returns An owned evaluation with a lifetime independent of the input point.
       * @throws Alert::Exception If the geometry or coordinates are incompatible.
       */
      template <G ReferenceGeometry>
      Evaluation<ReferenceGeometry> tabulate(const Math::SpatialPoint& point) const;

      /// @brief Caller-owned scalar reference values at one point.
      using Values = typename Tabulation::Values;

      /// @brief Caller-owned scalar reference gradients at one point.
      using Gradients = typename Tabulation::Gradients;

      /**
       * @brief Tabulates nodal values at one reference point.
       * @param values Output with one entry per basis function.
       * @param point Reference coordinates; padding beyond the dimension is ignored.
       * @throws Alert::Exception If coordinates or output dimensions are invalid.
       */
      void tabulate(Values values, const Math::SpatialPoint& point) const;

      /**
       * @brief Tabulates nodal reference gradients at one point.
       * @param gradients Basis-major output with the reference dimension.
       * @param point Reference coordinates; padding beyond the dimension is ignored.
       * @throws Alert::Exception If coordinates or output dimensions are invalid.
       */
      void tabulate(Gradients gradients, const Math::SpatialPoint& point) const;

      /**
       * @brief Tabulates values and gradients with shared point-local modal work.
       *
       * The modal basis owns differentiation; this element owns its inverse
       * Vandermonde contraction. Scratch belongs to this invocation, with no
       * retained borrow or cache state. For modal values @f$\psi_m@f$,
       * @f[
       *   \phi_a = \sum_m (V^{-1})_{ma} \psi_m, \qquad
       *   \partial_i\phi_a = \sum_m (V^{-1})_{ma} \partial_i\psi_m.
       * @f]
       * Mode order, real derivative accumulation,
       * scalar promotion and historical singular-vertex conventions are retained.
       * @pre Outputs are disjoint and do not overlap the input coordinates.
       * @param values Output with one entry per basis function.
       * @param gradients Basis-major reference gradients.
       * @param point Reference coordinates.
       * @throws Alert::Exception If coordinates or output dimensions are invalid.
       */
      void tabulate(
        Values values, Gradients gradients, const Math::SpatialPoint& point) const;

      /**
       * @brief Sizes and fills caller-owned values and gradients at reference samples.
       *
       * This operation does not inspect formula identity or access a cache.
       * Existing output capacity is reused. Modal formulas obtain the inverse
       * and prepare their shared workspace once, outside the sample loop.
       * Empty formulas do not evaluate a basis or initialize an inverse.
       * @param table Numerical output in sample-major order.
       * @param formula Reference sample collection.
       */
      void tabulate(Tabulation& table, const QF::QuadratureFormulaBase& formula) const;

    private:
      /**
       * @brief Implements the requested nodal quantities using invocation-owned scratch.
       * @tparam Output Requested nodal quantities, individually or paired.
       * @param output Requested caller-owned quantities.
       * @param point Reference coordinates.
       */
      template <class Output>
      void tabulate(Output output, const Math::SpatialPoint& point) const;
  };

  /**
   * @ingroup FiniteElements
   * @ingroup H1ElementSpecializations
   * @brief Continuous H1-conforming piecewise polynomial (degree k) vector Lagrange element.
   *
   * Vector-valued H1 element for approximating vector fields (e.g., displacement, velocity).
   *
   * # Mathematical Properties
   * - **DOF count**: @f$ d \times n_s @f$ Here,
   *   - @f$ d @f$ is the vector dimension (vdim)
   *   - @f$ n_s @f$ is the number of scalar DOFs for the underlying H1 element
   * - **Basis functions**: @f$ \boldsymbol{\phi}_{i,c}(x) = \phi_i(x) \mathbf{e}_c @f$ Here,
   *   - @f$ \phi_i(x) @f$ is the scalar H1 basis function
   *   - @f$ \mathbf{e}_c @f$ is the unit vector in direction c
   * - **Jacobian**: @f$ J_{ij} = \frac{\partial u_i}{\partial x_j} @f$ where @f$ \mathbf{u} @f$ is the vector field
   * - **Continuity**: C⁰ continuous vector field (each component is C⁰ continuous, H¹-conforming)
   *
   * # Component Structure
   * Each vector basis function is non-zero in only one component:
   * - Basis function `i*vdim + c` has value @f$ \phi_i(x) @f$ in component c, zero elsewhere
   * - This allows efficient assembly and clear physical interpretation
   *
   * # Applications
   * - **Linear elasticity**: Displacement field @f$ \mathbf{u}(x) @f$
   * - **Fluid mechanics**: Velocity field @f$ \mathbf{v}(x) @f$
   * - **Electromagnetics**: Electric field @f$ \mathbf{E}(x) @f$
   * - **General vector PDEs**: Any vector-valued unknown
   *
   * # Usage Example
   * ```cpp
   * // 2D vector H1 element of degree 2 on triangle - 6 nodes × 2 components = 12 DOFs
   * VectorH1Element<2> vec_h1(2, Polytope::Type::Triangle);
   * std::cout << vec_h1.getCount() << std::endl;  // Output: 12
   *
   * // Evaluate vector basis function
   * Math::SpatialVector<Real> pt{{0.25, 0.25}};
   * auto vec_value = vec_h1.getBasis(0)(pt);  // Returns a 2D vector
   *
   * // Get Jacobian matrix
   * auto jac = vec_h1.getBasis(0).getJacobian()(pt);  // Returns 2×2 matrix
   * ```
   *
   * @tparam K Polynomial degree
   * @tparam Scalar Type of scalar components (e.g., Real, Complex<Real>)
   *
   * @see H1Element<K, Scalar> for scalar-valued version
   */
  template <size_t K, class Scalar>
  class H1Element<K, Math::SpatialVector<Scalar>> final
    : public LagrangeFiniteElementBase<H1Element<K, Math::SpatialVector<Scalar>>>
  {
    using G = Geometry::Polytope::Type;

    public:
      static_assert(K > 0, "Family order K must be greater than 0.");

      /// Parent class
      using Parent = LagrangeFiniteElementBase<H1Element<K, Math::SpatialVector<Scalar>>>;

      /// @brief Scalar value type.
      using ScalarType = Scalar;

      /// Type of range
      using RangeType = Math::SpatialVector<Scalar>;

      /// @brief Degree-of-freedom functional of the vector-valued H1 element.
      class LinearForm
      {
        /**
         * @brief Constructs the functional of a local degree of freedom.
         * @param vdim Number of components in the value range.
         * @param local Index in the local numbering.
         * @param g Mesh entity used by this operation.
         */

        public:
          constexpr LinearForm(size_t vdim, size_t local, Geometry::Polytope::Type g)
            : m_vdim(vdim),
              m_local(local),
              m_g(g)
          {}

          /**
           * @brief Copy constructor.
           * @param other Object to copy from.
           */
          constexpr LinearForm(const LinearForm& other) = default;

          /**
           * @brief Move constructor.
           * @param other Object to move from.
           */
          constexpr LinearForm(LinearForm&& other) = default;

          /**
           * @brief Applies the functional to a callable.
           * @returns Value of the nodal functional applied to the selected component of the callable.
           * @param v Callable evaluated at the degree-of-freedom node, with the selected value component used for vector ranges.
           */
          template <class T>
          ScalarType operator()(const T& v) const
          {
            const auto value =
              v(H1Element<K, ScalarType>::getNodes(m_g)[m_local / m_vdim]);
            // `DirichletBC(u, scalar_func)` on a vector-valued space evaluates
            // to a scalar at each DOF node and must broadcast that scalar to
            // every vector component.  `DirichletBC(u, vector_func)` evaluates
            // to a vector and we extract the component corresponding to
            // `m_local % m_vdim`.  Without this branch the scalar case
            // would attempt to call the scalar result as a function, causing
            // a compile error.
            if constexpr (std::is_convertible_v<std::decay_t<decltype(value)>,
                            ScalarType>)
              return static_cast<ScalarType>(value);
            else
              return value(static_cast<std::uint8_t>(m_local % m_vdim));
          }

        private:
          const size_t m_vdim;
          const size_t m_local;
          const Geometry::Polytope::Type m_g;
      };

      /// @brief Basis function of the vector-valued H1 element.
      class BasisFunction
      {
        public:
          /// @brief Type returned by the callable.
          using ReturnType = Math::SpatialVector<ScalarType>;

          /**
           * @brief Represents a derivative function of a Pk vector element.
           * @tparam Order Order of the derivative.
           * @note Higher derivatives follow the scalar basis contract.
           */
          template <size_t Order>
          class DerivativeFunction
          {
            public:
              /**
               * @brief Constructs the derivative of a local basis function.
               * @param i Index of the requested entry.
               * @param j Index of the second coordinate.
               * @param vdim Number of components in the value range.
               * @param local Index in the local numbering.
               * @param g Mesh entity used by this operation.
               */
              constexpr DerivativeFunction(
                size_t i, size_t j, size_t vdim, size_t local, Geometry::Polytope::Type g)
                : m_i(i),
                  m_j(j),
                  m_vdim(vdim),
                  m_local(local),
                  m_g(g)
              {}

              /**
               * @brief Copy constructor.
               * @param other Object to copy from.
               */
              constexpr DerivativeFunction(const DerivativeFunction& other) = default;

              /**
               * @brief Evaluates into the output argument at a reference point.
               * @param out Storage for the computed result.
               * @param r Reference coordinates at which to evaluate the basis.
               */

              constexpr void operator()(Scalar& out, const Math::SpatialPoint& r) const
              {
                out = this->operator()(r);
              }

              /**
               * @brief Evaluates at a point on the reference element.
               * @param rc Coordinates in the reference element.
               * @returns Basis or reference-coordinate derivative value at the supplied reference point.
               */
              constexpr Scalar operator()(const Math::SpatialPoint& rc) const
              {
                if constexpr (Order == 0)
                {
                  if (m_i == m_local % m_vdim)
                  {
                    return H1Element<K, ScalarType>(m_g).getBasis(m_local / m_vdim)(rc);
                  }
                  else
                  {
                    return 0;
                  }
                }
                else
                {
                  if (m_i == m_local % m_vdim)
                  {
                    return H1Element<K, ScalarType>(m_g)
                      .getBasis(m_local / m_vdim)
                      .template getDerivative<Order>(m_j)(rc);
                  }
                  else
                  {
                    return 0;
                  }
                }
              }

            private:
              const size_t m_i, m_j;
              const size_t m_vdim;
              const size_t m_local;
              const Geometry::Polytope::Type m_g;
          };

          /// @brief Jacobian of a vector-valued H1 basis function.
          class JacobianFunction
          {
            public:
              /// @brief Type returned by the callable.
              using ReturnType = Math::SpatialMatrix<ScalarType>;

              /**
               * @brief Constructs the Jacobian of a local basis function.
               * @param vdim Number of components in the value range.
               * @param local Index in the local numbering.
               * @param g Mesh entity used by this operation.
               */

              constexpr JacobianFunction(
                size_t vdim, size_t local, Geometry::Polytope::Type g)
                : m_vdim(vdim),
                  m_local(local),
                  m_g(g)
              {}

              /**
               * @brief Copy constructor.
               * @param other Object to copy from.
               */
              constexpr JacobianFunction(const JacobianFunction& other) = default;

              /**
               * @brief Move constructor.
               * @param other Object to move from.
               */
              constexpr JacobianFunction(JacobianFunction&& other) = default;

              /**
               * @brief Evaluates at a point on the reference element.
               * @param r Reference coordinates at which to evaluate the basis.
               * @returns Basis or reference-coordinate derivative value at the supplied reference point.
               */
              ReturnType operator()(const Math::SpatialPoint& r) const
              {
                const size_t dim = Geometry::Polytope::Traits(m_g).getDimension();
                ReturnType out(
                  static_cast<std::uint8_t>(m_vdim), static_cast<std::uint8_t>(dim));
                for (size_t i = 0; i < m_vdim; ++i)
                {
                  for (size_t j = 0; j < dim; ++j)
                    out(i, j) = DerivativeFunction<1>(i, j, m_vdim, m_local, m_g)(r);
                }
                return out;
              }

              /**
               * @brief Evaluates the reference basis Jacobian at a formula sample.
               * @param formula Immutable formula defining the reference coordinates.
               * @param sample Index of the formula sample.
               * @returns Owned reference Jacobian of this vector basis.
               */
              ReturnType operator()(
                const QF::QuadratureFormula& formula, size_t sample) const
              {
                const size_t dimension = Geometry::Polytope::Traits(m_g).getDimension();
                ReturnType out(m_vdim, dimension);
                out.setZero();
                const H1Element<K, ScalarType> scalar(m_g);
                const auto gradient =
                  scalar.getTabulation(formula).getGradient(sample, m_local / m_vdim);
                for (size_t axis = 0; axis < dimension; ++axis)
                  out(m_local % m_vdim, axis) = gradient[axis];
                return out;
              }

            private:
              const size_t m_vdim;
              const size_t m_local;
              const Geometry::Polytope::Type m_g;
          };

          /**
           * @brief Constructs the basis function of a local degree of freedom.
           * @param vdim Number of components in the value range.
           * @param local Index in the local numbering.
           * @param g Mesh entity used by this operation.
           */

          constexpr BasisFunction(size_t vdim, size_t local, Geometry::Polytope::Type g)
            : m_vdim(vdim),
              m_local(local),
              m_g(g),
              m_jac(vdim, local, g)
          {}

          /**
           * @brief Copy constructor.
           * @param other Object to copy from.
           */
          constexpr BasisFunction(const BasisFunction& other) = default;

          /**
           * @brief Move constructor.
           * @param other Object to move from.
           */
          constexpr BasisFunction(BasisFunction&& other) = default;

          /**
           * @brief Evaluates at a point on the reference element.
           * @param rc Coordinates in the reference element.
           * @returns Basis or reference-coordinate derivative value at the supplied reference point.
           */
          ReturnType operator()(const Math::SpatialPoint& rc) const
          {
            ReturnType out(static_cast<std::uint8_t>(m_vdim));
            out.setZero();
            out[static_cast<std::uint8_t>(m_local % m_vdim)] =
              H1Element<K, ScalarType>(m_g).getBasis(m_local / m_vdim)(rc);
            return out;
          }

          /**
           * @brief Gets the derivative of the basis function.
           * @param i Index of the requested entry.
           * @param j Index of the second coordinate.
           * @returns Reference-coordinate derivative function for the basis.
           */
          template <size_t Order>
          constexpr DerivativeFunction<Order> getDerivative(size_t i, size_t j) const
          {
            return DerivativeFunction<Order>(i, j, m_vdim, m_local, m_g);
          }

          /**
           * @brief Gets the Jacobian of the basis function.
           * @returns Derivative evaluated at the supplied point.
           */
          constexpr const JacobianFunction& getJacobian() const
          {
            return m_jac;
          }

        private:
          const size_t m_vdim;
          const size_t m_local;
          const Geometry::Polytope::Type m_g;
          const JacobianFunction m_jac;
      };

      H1Element()
        : Parent(Geometry::Polytope::Type::Point),
          m_vdim(0)
      {}

      /**
       * @brief Constructs the H1Element from the given arguments.
       * @param geometry Reference geometry.
       * @param vdim Number of components in the value range.
       */
      constexpr H1Element(Geometry::Polytope::Type geometry, size_t vdim)
        : Parent(geometry),
          m_vdim(vdim)
      {
        const size_t count = this->getCount();
        m_lfs.reserve(count);
        m_bs.reserve(count);
        for (size_t i = 0; i < count; ++i)
        {
          m_lfs.emplace_back(vdim, i, geometry);
          m_bs.emplace_back(vdim, i, geometry);
        }
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      constexpr H1Element(const H1Element& other)
        : Parent(other),
          m_vdim(other.m_vdim),
          m_lfs(other.m_lfs),
          m_bs(other.m_bs)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      constexpr H1Element(H1Element&& other)
        : Parent(std::move(other)),
          m_vdim(std::move(other.m_vdim)),
          m_lfs(std::move(other.m_lfs)),
          m_bs(std::move(other.m_bs))
      {}

      /**
       * @brief Copy assignment.
       * @param other Object to copy from.
       * @returns Reference to this object after the operation.
       */
      constexpr H1Element& operator=(const H1Element& other)
      {
        if (this != &other)
          *this = H1Element(other);
        return *this;
      }

      /**
       * @brief Move assignment.
       * @param other Object to move from.
       * @returns Reference to this object after the operation.
       */
      constexpr H1Element& operator=(H1Element&& other)
      {
        Parent::operator=(std::move(other));
        m_vdim = std::exchange(other.m_vdim, 0);
        m_lfs = std::move(other.m_lfs);
        m_bs = std::move(other.m_bs);
        return *this;
      }

      /**
       * @brief Gets the number of degrees of freedom of the element.
       * @returns The number of degrees of freedom of the element.
       */
      constexpr size_t getCount() const
      {
        switch (this->getGeometry())
        {
          case Geometry::Polytope::Type::Point:
            return m_vdim * 1;
          case Geometry::Polytope::Type::Segment:
            return m_vdim * (K + 1);
          case Geometry::Polytope::Type::Triangle:
            return m_vdim * ((K + 1) * (K + 2) / 2);
          case Geometry::Polytope::Type::Quadrilateral:
            return m_vdim * ((K + 1) * (K + 1));
          case Geometry::Polytope::Type::Tetrahedron:
            return m_vdim * ((K + 1) * (K + 2) * (K + 3) / 6);
          case Geometry::Polytope::Type::Pyramid:
            return m_vdim * ((K + 1) * (K + 2) * (2 * K + 3) / 6);
          case Geometry::Polytope::Type::Wedge:
            return m_vdim * ((K + 1) * (K + 1) * (K + 2) / 2);
          case Geometry::Polytope::Type::Hexahedron:
            return m_vdim * ((K + 1) * (K + 1) * (K + 1));
        }
        assert(false);
        return 0;
      }

      /**
       * @brief Gets the degree-of-freedom functional of a local degree of freedom.
       * @param local Index in the local numbering.
       * @returns The degree-of-freedom functional of a local degree of freedom.
       */
      constexpr const LinearForm& getLinearForm(size_t local) const
      {
        return m_lfs[local];
      }

      /**
       * @brief Gets the basis function of a local degree of freedom.
       * @param local Index in the local numbering.
       * @returns Value of the selected local basis function at the evaluation point.
       */
      constexpr const BasisFunction& getBasis(size_t local) const
      {
        return m_bs[local];
      }

      /**
       * @brief Gets the node of a local degree of freedom.
       * @param local Index in the local numbering.
       * @returns The node of a local degree of freedom.
       */
      constexpr const Math::SpatialPoint& getNode(size_t local) const
      {
        return H1Element<K, ScalarType>::getNodes(this->getGeometry())[local / m_vdim];
      }

      /**
       * @brief Contracts the component basis using the scalar reference table.
       * @param out Reference vector expansion value.
       * @param coefficient Local coefficient accessor in this element's ordering.
       * @param formula Immutable reference formula.
       * @param quadratureIndex Reference sample index.
       */
      template <class Coefficient>
      void evaluate(RangeType& out, Coefficient&& coefficient,
        const QF::QuadratureFormula& formula, size_t quadratureIndex) const
      {
        out.resize(m_vdim);
        out.setZero();
        if (m_vdim == 0)
          return;
        const H1Element<K, ScalarType> scalar(this->getGeometry());
        assert(quadratureIndex < formula.getSize());
        // A coefficient callback can evict reference tables. Borrow after all of them.
        std::array<std::decay_t<decltype(coefficient(size_t(0)))>,
          H1Element<K, ScalarType>::MaxCount * RODIN_MAXIMAL_SPACE_DIMENSION>
          values;
        const size_t count = scalar.getCount();
        for (size_t local = 0; local < count * m_vdim; ++local)
          values[local] = coefficient(local);
        const auto& table = scalar.getTabulation(formula);
        for (size_t basis = 0; basis < count; ++basis)
        {
          const auto phi = table.getBasis(quadratureIndex, basis);
          for (size_t component = 0; component < m_vdim; ++component)
            out(component) += values[basis * m_vdim + component] * phi;
        }
      }

      /**
       * @brief Evaluates the integrand into the output argument.
       * @param out Storage for the computed result.
       * @param coefficient Coefficient multiplying the expression.
       * @param rc Coordinates in the reference element.
       */
      template <class Coefficient>
      constexpr void evaluate(
        RangeType& out, Coefficient&& coefficient, const Math::SpatialPoint& rc) const
      {
        assert(m_vdim > 0);
        out.resize(m_vdim);
        out.setZero();

        const H1Element<K, ScalarType> scalarfe(this->getGeometry());
        const size_t count = scalarfe.getCount();
        for (size_t node = 0; node < count; ++node)
        {
          const ScalarType phi = scalarfe.getBasis(node)(rc);
          for (size_t component = 0; component < m_vdim; ++component)
          {
            const size_t local = node * m_vdim + component;
            out(component) += coefficient(local) * phi;
          }
        }
      }

      /**
       * @brief Returns a total polynomial degree bound for the reference basis.
       * @returns A total degree bound, or no polynomial bound for rational pyramids.
       */
      constexpr Optional<size_t> getDegree() const
      {
        using G = Geometry::Polytope::Type;
        switch (this->getGeometry())
        {
          case G::Point:
            // No actual polynomial variation
            return 0;

          case G::Segment:
          case G::Triangle:
          case G::Tetrahedron:
            return K;

          case G::Quadrilateral:
          case G::Wedge:
            // Tensor-product type: max total degree is 2K
            return 2 * K;

          case G::Pyramid:
            return std::nullopt;

          case G::Hexahedron:
            // 3D tensor product: max total degree is 3K
            return 3 * K;
        }
        assert(false);
        return 0;
      }

      /**
       * @brief Returns a degree bound in selected reference coordinates.
       * @param directions Reference-coordinate indices; duplicates are ignored.
       * @returns The bound, or no value for invalid or unsupported selections.
       */
      Optional<size_t> getDegree(std::initializer_list<size_t> directions) const
      {
        return this->getLagrangeDegree(K, directions);
      }

      /**
       * @brief Returns the finite-element family index.
       * @returns The family index, independently of the reference geometry.
       */
      constexpr size_t getOrder() const
      {
        return K;
      }

      /**
       * @brief Serializes the element (for boost::serialization).
       * @param ar Archive to serialize to/from
       * @param version Serialization version
       */
      template <class Archive>
      void serialize(Archive& ar, const unsigned int version)
      {
        ar& boost::serialization::base_object<typename Parent::Parent>(*this);
        ar & m_vdim;
        if constexpr (Archive::is_loading::value)
          *this = H1Element(this->getGeometry(), m_vdim);
      }

    private:
      size_t m_vdim;

      std::vector<LinearForm> m_lfs;
      std::vector<BasisFunction> m_bs;
  };
}

#include "H1Element.hpp"

namespace Rodin::Variational
{
  /// @brief Matrix-valued reference element built from scalar nodal functionals.
  template <size_t K, class Scalar>
  class H1Element<K, Math::SpatialMatrix<Scalar>> final
    : public LagrangeFiniteElementBase<H1Element<K, Math::SpatialMatrix<Scalar>>>
  {
    public:
      /// @brief Scalar reference element for this family.
      using ScalarElement = H1Element<K, Scalar>;

      /// @brief Scalar type of matrix or tensor entries.
      using ScalarType = typename FormLanguage::Traits<ScalarElement>::ScalarType;

      /// @brief Evaluated matrix, tensor, or scalar range type.
      using RangeType = Math::SpatialMatrix<ScalarType>;

      /// @brief CRTP or finite element base class.
      using Parent = LagrangeFiniteElementBase<H1Element<K, Math::SpatialMatrix<Scalar>>>;

      /// @brief Basis type of the underlying scalar element.
      using ScalarBasis = decltype(std::declval<ScalarElement>().getBasis(0));

      /// @brief Nodal functional type of the underlying scalar element.
      using ScalarLinearForm = decltype(std::declval<ScalarElement>().getLinearForm(0));

      /**
       * @brief Replicates a scalar reference element for a rectangular matrix range.
       * @param geometry Reference polytope geometry.
       * @param rows Number of rows in the matrix-valued range.
       * @param cols Number of columns in the matrix-valued range.
       */
      H1Element(Geometry::Polytope::Type geometry, size_t rows, size_t cols)
        : H1Element(ScalarElement(geometry), rows, cols)
      {}

      /**
       * @brief Replicates a scalar reference element for a rectangular matrix range.
       * @param scalar Scalar finite element used for the componentwise construction.
       * @param rows Number of rows in the matrix-valued range.
       * @param cols Number of columns in the matrix-valued range.
       */
      H1Element(const ScalarElement& scalar, size_t rows, size_t cols)
        : Parent(scalar.getGeometry()),
          m_scalar(scalar),
          m_rows(rows),
          m_cols(cols)
      {
        if (rows == 0 || cols == 0 || rows > RODIN_MAXIMAL_SPACE_DIMENSION ||
          cols > RODIN_MAXIMAL_SPACE_DIMENSION)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "SpatialMatrix ranges require 1 to 3 rows and columns." << Alert::Raise;
        }
      }

      /**
       * @brief Copies the element and its component extents.
       * @param other Source object to copy or move from.
       */
      H1Element([[maybe_unused]] const H1Element& other) = default;

      /**
       * @brief Moves the element and its component extents.
       * @param other Source object to copy or move from.
       */
      H1Element([[maybe_unused]] H1Element&& other) = default;

      /**
       * @brief Copies the element and its component extents.
       * @param other Source object to copy or move from.
       * @returns Reference to this object after assignment.
       */
      H1Element& operator=([[maybe_unused]] const H1Element& other) = default;

      /**
       * @brief Moves the element and its component extents.
       * @param other Source object to copy or move from.
       * @returns Reference to this object after assignment.
       */
      H1Element& operator=([[maybe_unused]] H1Element&& other) = default;

      /// @brief Matrix basis with one nonzero entry.
      class BasisFunction
      {
        public:
          /**
           * @brief Selects a matrix unit multiplied by a scalar basis function.
           * @param basis Basis used by the operation.
           * @param rows Number of rows.
           * @param cols Number of columns.
           * @param component Component of the value range.
           */
          BasisFunction(ScalarBasis basis, size_t rows, size_t cols, size_t component)
            : m_basis(std::move(basis)),
              m_rows(rows),
              m_cols(cols),
              m_component(component)
          {}

          /**
           * @brief Evaluates the selected matrix basis or its component nodal functional.
           * @param point Point at which the operation is evaluated.
           * @returns Matrix basis value with only the selected component nonzero.
           */
          RangeType operator()(const Math::SpatialPoint& point) const
          {
            RangeType value(m_rows, m_cols);
            value.setZero();
            value(m_component / m_cols, m_component % m_cols) = m_basis(point);
            return value;
          }

          /**
           * @brief Returns a reference-coordinate derivative of the basis.
           * @param direction Direction in which the derivative is evaluated.
           * @returns Reference-coordinate derivative function for the basis.
           */
          template <size_t Order>
          auto getDerivative(size_t direction) const
          {
            return [derivative = m_basis.template getDerivative<Order>(direction),
                     rows = m_rows, cols = m_cols, component = m_component](
                     const Math::SpatialPoint& point) -> RangeType {
              RangeType value(rows, cols);
              value.setZero();
              value(component / cols, component % cols) = derivative(point);
              return value;
            };
          }

        private:
          ScalarBasis m_basis;
          size_t m_rows, m_cols, m_component;
      };

      /// @brief Matrix-range finite element or expression specialization.
      class LinearForm
      {
        public:
          /**
           * @brief Selects a matrix entry for the scalar nodal functional.
           * @param rows Number of rows.
           * @param cols Number of columns.
           * @param component Component of the value range.
           * @param form Scalar linear form used to construct the component form.
           */
          LinearForm(ScalarLinearForm form, size_t rows, size_t cols, size_t component)
            : m_form(std::move(form)),
              m_rows(rows),
              m_cols(cols),
              m_component(component)
          {}

          /**
           * @brief Evaluates the selected matrix basis or its component nodal functional.
           * @param function Function to evaluate.
           * @returns Value of the nodal functional applied to the selected component of the callable.
           */
          template <class Callable>
          ScalarType operator()(const Callable& function) const
          {
            return m_form([&](const Math::SpatialPoint& point) -> ScalarType {
              const auto value = function(point);
              if (value.rows() != m_rows || value.cols() != m_cols)
              {
                Alert::MemberFunctionException(*this, __func__)
                  << "Matrix value does not match the finite element range."
                  << Alert::Raise;
              }
              return value(m_component / m_cols, m_component % m_cols);
            });
          }

        private:
          ScalarLinearForm m_form;
          size_t m_rows, m_cols, m_component;
      };

      /**
       * @brief Contracts the matrix basis using the scalar reference table.
       * @param out Reference matrix expansion value.
       * @param coefficient Local coefficient accessor in this element's ordering.
       * @param formula Immutable reference formula.
       * @param quadratureIndex Reference sample index.
       */
      template <class Coefficient>
      void evaluate(RangeType& out, Coefficient&& coefficient,
        const QF::QuadratureFormula& formula, size_t quadratureIndex) const
      {
        out.resize(m_rows, m_cols);
        const size_t components = m_rows * m_cols;
        for (size_t component = 0; component < components; ++component)
        {
          m_scalar.evaluate(
            out(component / m_cols, component % m_cols),
            [&](size_t basis) { return coefficient(basis * components + component); },
            formula, quadratureIndex);
        }
      }

      /**
       * @brief Contracts each matrix entry with the scalar reference element.
       * @param out Output value receiving the basis-coefficient contraction.
       * @param coefficient Callable returning the coefficient associated with a local basis index.
       * @param point Reference coordinates of the evaluation point.
       */
      template <class Coefficient>
      void evaluate(
        RangeType& out, Coefficient&& coefficient, const Math::SpatialPoint& point) const
      {
        out.resize(m_rows, m_cols);
        const size_t components = m_rows * m_cols;
        for (size_t c = 0; c < components; ++c)
        {
          m_scalar.evaluate(
            out(c / m_cols, c % m_cols),
            [&](size_t a) { return coefficient(a * components + c); }, point);
        }
      }

      /**
       * @brief Returns the number of local matrix basis functions.
       * @returns Number of degrees of freedom for the requested entity or element.
       */
      size_t getCount() const
      {
        return m_scalar.getCount() * m_rows * m_cols;
      }

      /**
       * @brief Returns the polynomial order when it is known.
       * @returns Polynomial order on the requested polytope, or no value when unavailable.
       */
      constexpr Optional<size_t> getDegree() const
      {
        return m_scalar.getDegree();
      }

      /**
       * @brief Returns a degree bound in selected reference coordinates.
       * @param directions Reference-coordinate indices; duplicates are ignored.
       * @returns The bound, or no value for invalid or unsupported selections.
       */
      Optional<size_t> getDegree(std::initializer_list<size_t> directions) const
      {
        return this->getLagrangeDegree(K, directions);
      }

      /**
       * @brief Returns the finite-element family index.
       * @returns The family index, independently of the reference geometry.
       */
      size_t getOrder() const
      {
        return m_scalar.getOrder();
      }

      /**
       * @brief Returns the number of matrix rows.
       * @returns Number of rows in the matrix-valued range.
       */
      size_t getRows() const
      {
        return m_rows;
      }

      /**
       * @brief Returns the number of matrix columns.
       * @returns Number of columns in the matrix-valued range.
       */
      size_t getColumns() const
      {
        return m_cols;
      }

      /**
       * @brief Returns the scalar element whose basis is replicated for matrix entries.
       * @returns Underlying scalar finite element.
       */
      const ScalarElement& getScalarElement() const
      {
        return m_scalar;
      }

      /**
       * @brief Returns the scalar reference node for the selected component DOF.
       * @param local Local degree-of-freedom index.
       * @returns Reference node associated with the local degree of freedom.
       */
      decltype(auto) getNode(size_t local) const
      {
        assert(local < getCount());
        return m_scalar.getNode(local / (m_rows * m_cols));
      }

      /**
       * @brief Returns a basis value at the bound integration point.
       * @param local Local degree-of-freedom index.
       * @returns Basis function associated with the local degree of freedom.
       */
      BasisFunction getBasis(size_t local) const
      {
        assert(local < getCount());
        return {m_scalar.getBasis(local / (m_rows * m_cols)), m_rows, m_cols,
          local % (m_rows * m_cols)};
      }

      /**
       * @brief Returns the scalar nodal functional applied to the selected matrix entry.
       * @param local Local degree-of-freedom index.
       * @returns Degree-of-freedom functional associated with the local index.
       */
      LinearForm getLinearForm(size_t local) const
      {
        assert(local < getCount());
        return {m_scalar.getLinearForm(local / (m_rows * m_cols)), m_rows, m_cols,
          local % (m_rows * m_cols)};
      }

    private:
      ScalarElement m_scalar;
      size_t m_rows, m_cols;
  };
}

#endif

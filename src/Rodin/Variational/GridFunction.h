/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2022.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file GridFunction.h
 * @brief Grid function class for representing FEM solutions.
 *
 * This file defines the GridFunction class, which represents functions defined
 * on a finite element mesh by their degrees of freedom. Grid functions are the
 * discrete representation of solutions in finite element analysis.
 *
 * # Mathematical Foundation
 * A grid function represents a function @f$ u_h \in V_h @f$ by its coefficients.
 * @f[
 *   u_h(x) = \sum_{i=1}^N u_i \phi_i(x)
 * @f]
 * Here,
 * - @f$ u_i @f$ are the degrees of freedom (stored in the grid function)
 * - @f$ \phi_i @f$ are the basis functions from the finite element space
 * - @f$ N @f$ is the number of DOFs
 *
 * # Features
 * - **Storage**: Manages coefficient vector for FEM solutions
 * - **Evaluation**: Point-wise evaluation using basis function interpolation
 * - **I/O**: Export to visualization formats (XDMF, HDF5, MEDIT, etc.)
 * - **Operations**: Arithmetic operations, norms, projections
 * - **Assignment**: Can be set from functions or expressions
 *
 * # Usage Examples
 * ```cpp
 * P1 Vh(mesh);
 * GridFunction<P1> u(Vh);  // Create grid function
 * 
 * // Set from analytical function
 * u = [](const Point& p) { return sin(p.x()) * cos(p.y()); };
 * 
 * // Evaluate at a point
 * Real value = u(point);
 * 
 * // Export for visualization
 * u.save("solution.vtu");
 * ```
 *
 * @see <a href="_variational_2_trial_function_8h.html">TrialFunction</a>
 * @see <a href="_variational_2_finite_element_space_8h.html">FiniteElementSpace</a>
 */
#ifndef RODIN_VARIATIONAL_GRIDFUNCTION_H
#define RODIN_VARIATIONAL_GRIDFUNCTION_H

#include <array>
#include <atomic>
#include <algorithm>
#include <concepts>
#include <utility>
#include <fstream>
#include <functional>
#include <vector>
#include <variant>
#include "Rodin/Variational/H1/ForwardDecls.h"
#include "Rodin/Variational/P1/ForwardDecls.h"
#include <boost/filesystem.hpp>
#include <type_traits>

#include "Rodin/Geometry/Types.h"
#include "Rodin/Geometry/Point.h"
#include "Rodin/Geometry/Region.h"
#include "Rodin/Geometry/Polytope.h"
#include "Rodin/Geometry/PolytopeIterator.h"

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Context/ForwardDecls.h"

#include "Rodin/IO/ForwardDecls.h"
#include "Rodin/IO/MEDIT.h"
#include "Rodin/IO/MFEM.h"
#include "Rodin/IO/HDF5.h"

#include "ForwardDecls.h"

#include "Function.h"
#include "Rodin/Math/Traits.h"

namespace Rodin::FormLanguage
{
  /// @brief Traits for GridFunctionBase, exposing the space and data types.
  template <class Derived, class FES, class Data>
  struct Traits<Variational::GridFunctionBase<Derived, FES, Data>>
  {
    /// @brief Finite element space type.
    using FESType = FES;

    /// @brief Coefficient data storage type.
    using DataType = Data;
  };

  /// @brief Traits for GridFunction, exposing the space and data types.
  template <class FES, class Data>
  struct Traits<Variational::GridFunction<FES, Data>>
  {
    /// @brief Finite element space type.
    using FESType = FES;

    /// @brief Coefficient data storage type.
    using DataType = Data;
  };
}

namespace Rodin::Variational
{
  /**
   * @brief Projection of a source on a grid function of a device space.
   *
   * Specialized by the device backend owning the mesh context. Grid
   * functions of a device space project through it, since the host
   * interpolation path is not instantiated for them.
   *
   * @tparam Context Mesh context of the space.
   */
  template <class Context>
  struct ContextProjection;

  /**
   * @brief Tells whether a callable is a predicate of the device projection
   * of a mesh context.
   *
   * A named concept defers the lookup of the projection to the satisfaction
   * check: a requires clause naming `ContextProjection<Context>` directly is
   * rejected by NVCC 12 for host contexts, whose projection is incomplete.
   *
   * @tparam Context Mesh context, whose projection must be complete.
   * @tparam Pred Callable type.
   */
  template <class Context, class Pred>
  concept IsDeviceProjectionPredicate =
    ContextProjection<Context>::template IsPredicate<Pred>;

  /**
   * @defgroup GridFunctionSpecializations GridFunction Template Specializations
   * @brief Template specializations of the GridFunction class.
   * @see <a href="_variational_2_grid_function_8h.html">GridFunction</a>
   *
   * | Specialization | Description |
   * |----------------|-------------|
   * | @ref GridFunction "GridFunction<FES, Math::Vector<Scalar>>" | Grid function backed by a dense local vector. |
   * | @ref GridFunction "GridFunction<FES, Vec>" | Grid function backed by a PETSc vector for distributed assembly. |
   */

  /**
   * @ingroup RodinVariational
   * @brief Base class for discrete finite element functions.
   *
   * GridFunctionBase represents discrete functions defined on finite element
   * spaces, where the function is represented as a linear combination of basis
   * functions with scalar coefficients stored in a data vector.
   *
   * # Mathematical Foundation
   * A grid function represents a discrete finite element approximation.
   * @f[
   *   u_h(x) = \sum_{i=1}^N u_i \phi_i(x)
   * @f]
   * Here,
   * - @f$ u_h @f$ is the discrete function
   * - @f$ u_i @f$ are the degrees of freedom (coefficients)
   * - @f$ \phi_i @f$ are the finite element basis functions
   * - @f$ N @f$ is the number of degrees of freedom
   *
   * # Key Features
   * - **DOF Management**: Automatic handling of degrees of freedom storage
   * - **Function Evaluation**: Point-wise evaluation via finite element interpolation
   * - **I/O Support**: Export to various visualization formats (MEDIT, MFEM)
   * - **Space Association**: Strong association with underlying finite element space
   */

  template <class Derived>
  class GridFunctionBaseReference
    : public FunctionBase<GridFunctionBaseReference<Derived>>
  {
    public:
      /// @brief Parent class type.
      using Parent = FunctionBase<GridFunctionBaseReference<Derived>>;

      /**
       * @brief R-Values are not allowed.
       * @param other Object whose copying or moving is disabled.
       */
      GridFunctionBaseReference(Derived&& other) = delete;

      /**
       * @brief Prevent implicit copies.
       * @param ref Grid-function object being referenced.
       */
      GridFunctionBaseReference(const Derived& ref) = delete;

      /**
       * @brief Constructs the LazyEvaluator object from a constant reference
       * the data-full object.
       * @param ref Reference to the wrapped grid function.
       */
      explicit constexpr GridFunctionBaseReference(
        std::reference_wrapper<const Derived> ref)
        : m_ref(&ref.get())
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      constexpr GridFunctionBaseReference(const GridFunctionBaseReference& other)
        : Parent(other),
          m_ref(other.m_ref)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      constexpr GridFunctionBaseReference(GridFunctionBaseReference&& other)
        : Parent(std::move(other)),
          m_ref(std::move(other.m_ref))
      {}

      /**
       * @brief Assigns the state of another object.
       * @param other Object to copy from.
       */

      GridFunctionBaseReference& operator=(
        const GridFunctionBaseReference& other) = delete;

      /**
       * @brief Assigns the state of another object.
       * @param other Object to move from.
       */

      GridFunctionBaseReference& operator=(GridFunctionBaseReference&& other) = delete;

      /**
       * @brief Evaluates at a geometric point.
       * @param p Point at which the operation is evaluated.
       * @returns Value of the expression at the supplied evaluation point.
       */
      constexpr auto operator()(const Geometry::Point& p) const
      {
        return getReferencedGridFunction().getValue(p);
      }

      /**
       * @brief Evaluates at an integration point.
       * @param ip Integration point at which the expression is evaluated.
       * @returns Value of the expression at the supplied evaluation point.
       */
      constexpr auto operator()(const IntegrationPoint& ip) const
      {
        return getReferencedGridFunction().getValue(ip);
      }

      /**
       * @brief Evaluates the expression at a geometric point.
       * @param p Point at which the operation is evaluated.
       * @returns Value of the expression at the supplied evaluation point.
       */
      constexpr auto getValue(const Geometry::Point& p) const
      {
        return getReferencedGridFunction().getValue(p);
      }

      /**
       * @brief Evaluates the expression at an integration point.
       * @param ip Integration point at which the expression is evaluated.
       * @returns Value of the expression at the supplied evaluation point.
       */
      constexpr auto getValue(const IntegrationPoint& ip) const
      {
        return getReferencedGridFunction().getValue(ip);
      }

      /**
       * @brief Gets the first component.
       * @returns The first component.
       */
      constexpr auto x() const
      {
        return getReferencedGridFunction().x();
      }

      /**
       * @brief Gets the second component.
       * @returns The second component.
       */
      constexpr auto y() const
      {
        return getReferencedGridFunction().y();
      }

      /**
       * @brief Gets the third component.
       * @returns The third component.
       */
      constexpr auto z() const
      {
        return getReferencedGridFunction().z();
      }

      /**
       * @brief Sets the degree-of-freedom data.
       * @param data Data used by the operation.
       * @param offset Offset in the indexed data.
       * @returns Reference to this grid function after replacing its coefficient data.
       */
      template <class DataType>
      constexpr decltype(auto) setData(const DataType& data, size_t offset = 0)
      {
        return getReferencedGridFunction().setData(data, offset);
      }

      /**
       * @brief Returns a constant reference to the GridFunction data.
       * @returns A constant reference to the GridFunction data.
       */
      constexpr const auto& getData() const
      {
        return getReferencedGridFunction().getData();
      }

      /**
       * @brief Gets the finite element space.
       * @returns The finite element space.
       */
      constexpr const auto& getFiniteElementSpace() const
      {
        return getReferencedGridFunction().getFiniteElementSpace();
      }

      /**
       * @brief Gets the number of degrees of freedom.
       * @returns The number of degrees of freedom.
       */
      constexpr size_t getSize() const
      {
        return getReferencedGridFunction().getSize();
      }

      /**
       * @brief Returns the polynomial order used on a mesh entity.
       * @param geom Reference geometry.
       * @returns Polynomial order on the entity, or an empty optional when no order is available.
       */
      Optional<size_t> getOrder(const Geometry::Polytope& geom) const
      {
        return getReferencedGridFunction().getOrder(geom);
      }

      /**
       * @brief Creates a polymorphic copy.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      GridFunctionBaseReference* copy() const noexcept final override
      {
        return new GridFunctionBaseReference(*this);
      }

    protected:
      /**
       * @brief Binds the reference to the grid function under construction.
       *
       * Store the base subobject without downcasting during construction.
       * Evaluation resolves the derived object after construction finishes.
       */
      GridFunctionBaseReference()
        : m_ref(this)
      {}

    private:
      /**
       * @brief Resolves the fully constructed grid function being referenced.
       * @returns Reference to the bound grid function.
       */
      constexpr const Derived& getReferencedGridFunction() const
      {
        if constexpr (std::is_base_of_v<GridFunctionBaseReference, Derived>)
        {
          if (const auto* derived = std::get_if<const Derived*>(&m_ref))
            return **derived;
          return static_cast<const Derived&>(
            *std::get<const GridFunctionBaseReference*>(m_ref));
        }
        else
        {
          return *std::get<const Derived*>(m_ref);
        }
      }

      std::variant<const Derived*, const GridFunctionBaseReference*> m_ref;
  };

  /**
   * @brief Abstract base class for GridFunction objects.
   *
   * This class contains the common routines for the behaviour of a
   * GridFunction object. It provides a common interface for the manipulation
   * of its data and weights, as well as projection utilities and convenience
   * functions.
   *
   * @par Projection semantics
   * Assigning an expression to a grid function computes the
   * @e interpolant by applying the space's degree-of-freedom functionals
   * to the expression, @f$ u_h = \sum_i \sigma_i(f)\, \phi_i @f$. This is
   * @e not the @f$ L^2 @f$-orthogonal projection — the two coincide only
   * when the expression already lies in the space. When the
   * @f$ L^2 @f$ projection is required (e.g. for optimal-order transfer of
   * rough data), solve the mass-matrix problem explicitly.
   * @code{.cpp}
   * TrialFunction u(vh);
   * TestFunction  v(vh);
   * Problem l2(u, v);
   * l2 = Integral(u, v) - Integral(f, v);
   * Solver::CG(l2).solve();
   * @endcode
   *
   * @par Coefficients vs values
   * For nodal spaces of degree one (@ref P1 "P1") the coefficient vector
   * holds vertex values. For higher-order spaces
   * (<a href="_variational_2_h1_8h.html">H1&lt;K&gt;</a>,
   * @f$ K \ge 2 @f$) the underlying basis is not plain nodal Lagrange, and
   * @b coefficients @b are @b not @b nodal @b values. Always evaluate
   * through getValue() (or the element basis) instead of reading the data
   * vector positionally.
   *
   * @par Thread safety
   * Concurrent reads (getValue() from multiple threads) on a fully
   * constructed grid function are safe; any mutation (assignment,
   * setData(), load()) requires exclusive access. See the
   * @ref guides-thread-safety "thread safety guide".
   */
  template <class Derived, class FES = typename FormLanguage::Traits<Derived>::FESType,
    class Data = typename FormLanguage::Traits<Derived>::DataType>
  class GridFunctionBase : public GridFunctionBaseReference<Derived>
  {
    public:
      /// @brief Finite element space type.
      using FESType = FES;

      /// @brief Coefficient data storage type.
      using DataType = Data;

      /// @brief Range type returned by point evaluation.
      using RangeType = typename FormLanguage::Traits<FESType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<RangeType>::ScalarType;

      /// @brief Type of mesh on which the finite element space is built.
      using MeshType = Geometry::Mesh<Context::Local>;

      /// @brief Execution context type for local grid functions.
      using ContextType = Context::Local;

      /// @brief Finite element type used by the finite element space.
      using ElementType = typename FormLanguage::Traits<FESType>::ElementType;

      /// @brief Parent CRTP reference type.
      using Parent = GridFunctionBaseReference<Derived>;

      /**
       * @brief Whether the space lives on a Kokkos device mesh.
       *
       * Device grid functions are evaluated through Kokkos device views, so
       * the host interpolation path is not instantiated for them.
       */
      static constexpr bool IsDevice = Context::IsKokkos<
        typename FormLanguage::Traits<typename FESType::MeshType>::ContextType>::value;

      static_assert(std::is_same_v<RangeType, ScalarType> ||
        FormLanguage::IsVectorRange<RangeType>::Value ||
        FormLanguage::IsMatrixRange<RangeType>::Value);

      /**
       * @brief Constructs a grid function on the given finite element space.
       * @param[in] fes Finite element space
       *
       * Creates a grid function associated with the given FE space. The DOF
       * vector is sized according to the space dimension.
       */
      GridFunctionBase(const FES& fes)
        : Parent(),
          m_fes(std::cref(fes)),
          m_identity(s_nextCacheIdentity.fetch_add(1, std::memory_order_relaxed))
      {}

      /**
       * @brief Copy constructor.
       * @param[in] other Grid function to copy
       */
      GridFunctionBase(const GridFunctionBase& other)
        : Parent(),
          m_name(other.m_name),
          m_fes(other.m_fes),
          m_identity(s_nextCacheIdentity.fetch_add(1, std::memory_order_relaxed))
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Grid function to move from
       */
      GridFunctionBase(GridFunctionBase&& other)
        : Parent(),
          m_name(std::move(other.m_name)),
          m_fes(std::move(other.m_fes)),
          m_identity(s_nextCacheIdentity.fetch_add(1, std::memory_order_relaxed))
      {}

      virtual ~GridFunctionBase() = default;

      /**
       * @brief Move assignment operator.
       * @param[in] other Grid function to move from
       * @return Reference to this grid function
       */
      GridFunctionBase& operator=(GridFunctionBase&& other)
      {
        m_name = std::move(other.m_name);
        m_fes = std::move(other.m_fes);
        return *this;
      }

      /**
       * @brief Copy assignment operator.
       * @param[in] other Grid function to copy
       * @return Reference to this grid function
       */
      GridFunctionBase& operator=(const GridFunctionBase& other)
      {
        if (this != &other)
        {
          m_name = other.m_name;
          m_fes = other.m_fes;
        }
        return *this;
      }

      /**
       * @brief Extracts the x-component of a vector-valued grid function.
       * @return Component operator for the first component
       *
       * For vector-valued functions @f$ \mathbf{u} = (u_x, u_y, u_z) @f$,
       * returns @f$ u_x @f$.
       */
      constexpr auto x() const
      {
        static_assert(FormLanguage::IsVectorRange<RangeType>::Value);
        assert(m_fes.get().getVectorDimension() >= 1);
        return Component(static_cast<const Derived&>(*this), 0);
      }

      /**
       * @brief Extracts the y-component of a vector-valued grid function.
       * @return Component operator for the second component
       *
       * For vector-valued functions @f$ \mathbf{u} = (u_x, u_y, u_z) @f$,
       * returns @f$ u_y @f$.
       */
      constexpr auto y() const
      {
        static_assert(FormLanguage::IsVectorRange<RangeType>::Value);
        assert(m_fes.get().getVectorDimension() >= 2);
        return Component(static_cast<const Derived&>(*this), 1);
      }

      /**
       * @brief Extracts the z-component of a vector-valued grid function.
       * @return Component operator for the third component
       *
       * For vector-valued functions @f$ \mathbf{u} = (u_x, u_y, u_z) @f$,
       * returns @f$ u_z @f$.
       */
      constexpr auto z() const
      {
        static_assert(FormLanguage::IsVectorRange<RangeType>::Value);
        assert(m_fes.get().getVectorDimension() >= 3);
        return Component(static_cast<const Derived&>(*this), 2);
      }

      /**
       * @brief Sets the DOF data vector.
       * @param[in] data DOF data to set
       * @param[in] offset Starting offset in the data vector
       * @return Reference to this grid function
       *
       * Copies the provided data into the internal DOF vector starting at
       * the specified offset.
       */
      constexpr Derived& setData(const DataType& data, size_t offset = 0)
      {
        return static_cast<Derived&>(*this).setData(data, offset);
      }

      /**
       * @brief Gets the DOF data vector.
       * @return Reference to the DOF data
       *
       * Provides access to the coefficient vector @f$ \mathbf{u} @f$ containing
       * the degrees of freedom.
       */
      constexpr auto& getData()
      {
        return static_cast<Derived&>(*this).getData();
      }

      /**
       * @brief Gets the DOF data vector (const version).
       * @return Const reference to the DOF data
       */
      constexpr const DataType& getData() const
      {
        return static_cast<const Derived&>(*this).getData();
      }

      /**
       * @brief Gets the associated finite element space.
       * @return Reference to the finite element space
       */
      constexpr const FES& getFiniteElementSpace() const
      {
        return m_fes.get();
      }

      /**
       * @brief Gets the number of degrees of freedom.
       * @return Total number of DOFs
       */
      constexpr size_t getSize() const
      {
        return m_fes.get().getSize();
      }

      /**
       * @brief Gets the vector dimension of the grid function.
       * @return Number of components (1 for scalar, d for vector-valued)
       *
       * For scalar functions, returns 1. For vector-valued functions,
       * returns the space dimension.
       */
      constexpr size_t getDimension() const
      {
        return m_fes.get().getVectorDimension();
      }

      /**
       * @brief Returns the number of matrix rows.
       * @returns The number of matrix rows.
       */
      size_t getRows() const
        requires FormLanguage::IsMatrixRange<RangeType>::Value
      {
        return m_fes.get().getRows();
      }

      /**
       * @brief Returns the number of matrix columns.
       * @returns The number of matrix columns.
       */
      size_t getColumns() const
        requires FormLanguage::IsMatrixRange<RangeType>::Value
      {
        return m_fes.get().getColumns();
      }

      /**
       * @brief Loads grid function data from a file.
       * @param[in] filename Path to the file to load
       * @param[in] fmt File format (default MFEM)
       * @return Reference to this grid function
       *
       * Reads DOF data from a file in the specified format. Supported formats
       * include MFEM, and MEDIT.
       */
      Derived& load(const boost::filesystem::path& filename, IO::FileFormat fmt)
      {
        switch (fmt)
        {
          case IO::FileFormat::MFEM:
          {
            std::ifstream input(filename.c_str());
            if (!input)
            {
              Alert::MemberFunctionException(*this, __func__)
                << "Failed to open input file stream." << Alert::NewLine << "Filename: \""
                << filename << "\"" << Alert::NewLine
                << "Please check if the file exists and is accessible." << Alert::Raise;
            }
            IO::GridFunctionLoader<IO::FileFormat::MFEM, FESType, DataType>(
              static_cast<Derived&>(*this))
              .load(input);
            break;
          }
          case IO::FileFormat::MEDIT:
          {
            std::ifstream input(filename.c_str());
            if (!input)
            {
              Alert::MemberFunctionException(*this, __func__)
                << "Failed to open input file stream." << Alert::NewLine << "Filename: \""
                << filename << "\"" << Alert::NewLine
                << "Please check if the file exists and is accessible." << Alert::Raise;
            }
            IO::GridFunctionLoader<IO::FileFormat::MEDIT, FES, DataType>(
              static_cast<Derived&>(*this))
              .load(input);
            break;
          }
          case IO::FileFormat::HDF5:
          {
            IO::GridFunctionLoader<IO::FileFormat::HDF5, FESType, DataType>(
              static_cast<Derived&>(*this))
              .load(filename);
            break;
          }
          default:
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Unsupported file format for loading GridFunction." << Alert::NewLine
              << "Format: \"" << fmt << "\"" << Alert::Raise;
          }
        }
        return static_cast<Derived&>(*this);
      }

      /**
       * @brief Saves grid function data to a file.
       * @param[in] filename Path to the output file
       * @param[in] fmt File format to write
       */
      void save(const boost::filesystem::path& filename, IO::FileFormat fmt) const
      {
        switch (fmt)
        {
          case IO::FileFormat::MFEM:
          {
            std::ofstream output(filename.c_str());
            if (!output)
            {
              Alert::MemberFunctionException(*this, __func__)
                << "Failed to open output file stream." << Alert::NewLine
                << "Filename: \"" << filename << "\"" << Alert::NewLine
                << "Please check if the path is valid and writable." << Alert::Raise;
            }
            IO::GridFunctionPrinter<IO::FileFormat::MFEM, FESType, DataType>(
              static_cast<const Derived&>(*this))
              .print(output);
            break;
          }
          case IO::FileFormat::MEDIT:
          {
            std::ofstream output(filename.c_str());
            if (!output)
            {
              Alert::MemberFunctionException(*this, __func__)
                << "Failed to open output file stream." << Alert::NewLine
                << "Filename: \"" << filename << "\"" << Alert::NewLine
                << "Please check if the path is valid and writable." << Alert::Raise;
            }
            IO::GridFunctionPrinter<IO::FileFormat::MEDIT, FESType, DataType>(
              static_cast<const Derived&>(*this))
              .print(output);
            break;
          }
          case IO::FileFormat::HDF5:
          {
            IO::GridFunctionPrinter<IO::FileFormat::HDF5, FESType, DataType>(
              static_cast<const Derived&>(*this))
              .print(filename);
            break;
          }
          default:
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Unsupported file format for saving GridFunction." << Alert::NewLine
              << "Format: \"" << fmt << "\"" << Alert::Raise;
          }
        }
      }

      /**
       * @brief Gets the interpolated value at a geometric point.
       * @param[in] p Point at which to evaluate the grid function
       * @returns Interpolated value @f$ u_h(p) @f$
       */
      RangeType getValue(const Geometry::Point& p) const
      {
        RangeType out{};
        const auto& fes = m_fes.get();
        const auto& fesMesh = fes.getMesh();

        if (fesMesh.isLocalPoint(p))
        {
          static_cast<const Derived&>(*this).interpolate(out, p);
        }
        else if (const auto inclusion = fesMesh.inclusion(p))
        {
          static_cast<const Derived&>(*this).interpolate(out, *inclusion);
        }
        else if (fesMesh.isSubMesh())
        {
          const auto& submesh = fesMesh.asSubMesh();
          const auto restriction = submesh.restriction(p);

          if (restriction)
          {
            static_cast<const Derived&>(*this).interpolate(out, *restriction);
          }
          else
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Point is not contained in the finite element space mesh."
              << Alert::Raise;
          }
        }
        else
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Point is not contained in the finite element space mesh." << Alert::Raise;
        }
        return out;
      }

      /**
       * @brief Gets the interpolated value at an integration point.
       * @param[in] ip Integration point carrying a physical point and quadrature context
       * @returns Interpolated value @f$ u_h(x_q) @f$
       */
      RangeType getValue(const IntegrationPoint& ip) const
      {
        RangeType out{};
        const auto& p = ip.getPoint();
        const auto& fes = m_fes.get();
        const auto& fesMesh = fes.getMesh();

        if (fesMesh.isLocalPoint(p))
        {
          static_cast<const Derived&>(*this).interpolate(out, ip);
        }
        else
        {
          return static_cast<const Derived&>(*this).getValue(p);
        }
        return out;
      }

      /**
       * @brief Interpolates the grid function at a geometric point.
       * @param[out] res Storage for the interpolated value
       * @param[in] p Point at which to evaluate the basis expansion
       */
      constexpr void interpolate(RangeType& res, const Geometry::Point& p) const
      {
        if constexpr (IsDevice)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Device grid functions are evaluated on Kokkos devices only."
            << Alert::Raise;
        }
        else
        {
          const auto& fes = this->getFiniteElementSpace();
          const auto& polytope = p.getPolytope();
          const size_t d = polytope.getDimension();
          const Index i = polytope.getIndex();

          const auto& cache = getEvaluationCache(d, i);
          const auto coefficient = [&](size_t local) -> decltype(auto) {
            return this->operator[](cache.dofs[local]);
          };
          const auto& element = *cache.element;
          const auto expansion = [&](const Math::SpatialPoint& coordinates) {
            RangeType value;
            element.evaluate(value, coefficient, coordinates);
            return value;
          };
          const auto mapping = fes.getPushforward({d, i}, expansion);
          res = mapping(p);
        }
      }

      /**
       * @brief Interpolates the grid function at an integration point.
       * @param[out] res Storage for the interpolated value
       * @param[in] ip Integration point used for cached basis evaluation
       */
      constexpr void interpolate(RangeType& res, const IntegrationPoint& ip) const
      {
        if constexpr (IsDevice)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Device grid functions are evaluated on Kokkos devices only."
            << Alert::Raise;
        }
        else
        {
          if (ip.getReferenceQuadratureFormula() == nullptr)
          {
            static_cast<const Derived&>(*this).interpolate(res, ip.getPoint());
            return;
          }
          const auto& p = ip.getPoint();
          const auto& polytope = p.getPolytope();
          const size_t d = polytope.getDimension();
          const Index i = polytope.getIndex();

          const auto& cache = getEvaluationCache(d, i);
          const auto& fes = this->getFiniteElementSpace();
          const auto& element = *cache.element;
          const auto coefficient = [&](size_t local) -> decltype(auto) {
            return this->operator[](cache.dofs[local]);
          };
          const auto expansion = [&](const auto& sample) {
            RangeType value;
            if constexpr (std::is_same_v<std::decay_t<decltype(sample)>,
                            IntegrationPoint>)
            {
              const auto* formula = sample.getReferenceQuadratureFormula();
              if constexpr (requires {
                              element.evaluate(
                                value, coefficient, *formula, sample.getIndex());
                            })
              {
                if (formula)
                {
                  element.evaluate(value, coefficient, *formula, sample.getIndex());
                  return value;
                }
              }
              element.evaluate(
                value, coefficient, sample.getPoint().getReferenceCoordinates());
            }
            else
              element.evaluate(value, coefficient, sample);
            return value;
          };
          const auto mapping = fes.getPushforward({d, i}, expansion);
          if constexpr (requires { mapping(ip); })
            res = mapping(ip);
          else
            res = mapping(p);
        }
      }

      /**
       * @brief Projects a function on one mesh entity.
       * @tparam Function Function or expression accepted by the FE pullback
       *
       * The source function @p fn is interpolated on the entity identified by
       * the `(dimension, index)` pair @p p.
       *
       * @returns Reference to this grid function
       * @param fn Function to evaluate.
       * @param p Entity identified by its dimension and local index.
       */
      template <class Function>
      Derived& project(const std::pair<size_t, Index>& p, const Function& fn)
      {
        const auto& fes = this->getFiniteElementSpace();
        const auto& [d, i] = p;
        const auto& fe = fes.getFiniteElement(d, i);
        const auto mapping = fes.getPullback({d, i}, fn);
        for (Index local = 0; local < fe.getCount(); local++)
        {
          const Index global = fes.getGlobalIndex({d, i}, local);
          this->operator[](global) = fe.getLinearForm(local)(mapping);
        }
        return static_cast<Derived&>(*this);
      }

      /**
       * @brief Sets all DOFs attached to one mesh entity from a constant value.
       *
       * The constant value @p v is interpolated on the entity identified by
       * the `(dimension, index)` pair @p p.
       *
       * @returns Reference to this grid function
       * @param p Entity identified by its dimension and local index.
       * @param v Function or value to transform or project.
       */
      Derived& project(const std::pair<size_t, Index>& p, const RangeType& v)
      {
        return static_cast<Derived&>(*this).project(
          p, [&](const Geometry::Point&) { return v; });
      }

      /**
       * @brief Assigns this grid function from a function or expression.
       * @tparam T Function, expression, or constant accepted by project()
       *
       * The source object @p v is forwarded to project().
       *
       * @returns Reference to this grid function
       * @param v Value to assign.
       */
      template <class T>
      Derived& operator=(const T& v)
      {
        return static_cast<Derived&>(*this).project(v);
      }

      /**
       * @brief Projects a source on all cells.
       * @tparam T Function, expression, or constant source type
       *
       * The source object @p fn is interpolated on every cell.
       *
       * @returns Reference to this grid function
       * @param fn Function to evaluate.
       */
      template <class T>
      Derived& project(const T& fn)
      {
        if constexpr (IsDevice)
          return projectOnDevice(Geometry::Region::Cells, fn, {});
        else
        {
          return static_cast<Derived&>(*this).project(
            Geometry::Region::Cells, fn, [](const Geometry::Polytope&) { return true; });
        }
      }

      /**
       * @brief Projects a source on a geometric region.
       * @tparam T Function, expression, or constant source type
       *
       * The source object @p fn is interpolated over @p region.
       *
       * @returns Reference to this grid function
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       */
      template <class T>
      Derived& project(const Geometry::Region& region, const T& fn)
      {
        if constexpr (IsDevice)
          return projectOnDevice(region, fn, {});
        else
        {
          return static_cast<Derived&>(*this).project(
            region, fn, [](const Geometry::Polytope&) { return true; });
        }
      }

      /**
       * @brief Projects a source on entities of a region with one attribute.
       * @tparam T Function, expression, or constant source type
       *
       * The source object @p fn is interpolated over entities of @p region
       * whose attribute equals @p attr.
       *
       * @returns Reference to this grid function
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       * @param attr Mesh attribute selecting the region.
       */
      template <class T>
      Derived& project(
        const Geometry::Region& region, const T& fn, const Geometry::Attribute& attr)
      {
        if constexpr (IsDevice)
          return projectOnDevice(region, fn, {attr});
        else
        {
          return static_cast<Derived&>(*this).project(
            region, fn, [&](const Geometry::Polytope& polytope) {
              return polytope.getAttribute() == attr;
            });
        }
      }

      /**
       * @brief Projects a source on entities of a region with selected attributes.
       * @tparam T Function, expression, or constant source type
       *
       * The source object @p fn is interpolated over entities of @p region
       * whose attribute belongs to @p attrs. An empty attribute set accepts all
       * entities in the region.
       *
       * @returns Reference to this grid function
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       * @param attrs Mesh attributes selecting the region.
       */
      template <class T>
      Derived& project(const Geometry::Region& region, const T& fn,
        const FlatSet<Geometry::Attribute>& attrs)
      {
        if constexpr (IsDevice)
          return projectOnDevice(region, fn, attrs);
        else
        {
          return static_cast<Derived&>(*this).project(
            region, fn, [&](const Geometry::Polytope& polytope) {
              const auto attribute = polytope.getAttribute();
              return attrs.empty() || (attribute && attrs.count(*attribute));
            });
        }
      }

      /**
       * @brief Projects a source on entities of a region selected by a device
       * predicate.
       * @tparam T Function, expression, or constant source type
       * @tparam Pred Device predicate type
       *
       * The predicate is evaluated on the device on each polytope of
       * @p region, as given by the device projection of the mesh context, for
       * instance a `KOKKOS_LAMBDA` taking a
       * `const ::Rodin::Kokkos::View<::Rodin::Geometry::Polytope>&`.
       *
       * @returns Reference to this grid function
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       * @param pred Device predicate selecting the entities on which to project.
       */
      template <class T, class Pred>
        requires IsDevice &&
        (!std::is_invocable_r_v<bool, const Pred&, const Geometry::Polytope&>) &&
        IsDeviceProjectionPredicate<
          typename FormLanguage::Traits<typename FESType::MeshType>::ContextType, Pred>
      Derived& project(const Geometry::Region& region, const T& fn, const Pred& pred)
      {
        ContextProjection<typename FormLanguage::Traits<
          typename FESType::MeshType>::ContextType>::project(static_cast<Derived&>(*this),
          region, fn, {}, pred);
        return static_cast<Derived&>(*this);
      }

      /**
       * @brief Projects a constant value over a filtered region.
       * @tparam Pred Predicate type selecting mesh entities
       *
       * The constant value @p fn is interpolated over entities of @p region
       * accepted by @p pred.
       *
       * @returns Reference to this grid function
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       * @param pred Predicate selecting the entities on which to project.
       */
      template <class Pred>
        requires std::is_invocable_r_v<bool, const Pred&, const Geometry::Polytope&>
      Derived& project(
        const Geometry::Region& region, const RangeType& fn, const Pred& pred)
      {
        return static_cast<Derived&>(*this).project(
          region, [&](const Geometry::Point&) -> RangeType { return fn; }, pred);
      }

      /**
       * @note CRTP function to be overriden in Derived class.
       * @param region Region on which to apply the operation.
       * @param fn Function to evaluate.
       * @param pred Predicate selecting the entities on which to project.
       * @returns Reference to this object after the operation.
       */
      template <class Function, class Pred>
        requires std::is_invocable_r_v<bool, const Pred&, const Geometry::Polytope&>
      Derived& project(
        const Geometry::Region& region, const Function& fn, const Pred& pred)
      {
        return static_cast<Derived&>(*this).project(region, fn, pred);
      }

      /**
       * @brief Searches the minimum value in the grid function data.
       * @returns Minimum value in grid function.
       *
       * This function will compute the minimum value in the grid function
       * data array.
       *
       * @par Complexity
       * The operation is linear in the size of the number of entries in the
       * underlying matrix.
       */
      constexpr ScalarType min() const
      {
        Index unused;
        return static_cast<const Derived&>(*this).min(unused);
      }

      /**
       * @brief Searches for the maximum value in the grid function data.
       * @returns Maximum value in grid function.
       *
       * This function will compute the maximum value in the grid function
       * data array.
       *
       * @par Complexity
       * The operation is linear in the size of the number of entries in the
       * underlying matrix.
       */
      constexpr ScalarType max() const
      {
        Index unused;
        return static_cast<const Derived&>(*this).max(unused);
      }

      /**
       * @brief Returns the index of the smallest coefficient.
       * @returns Global DOF index attaining min()
       */
      constexpr Index argmin() const
      {
        Index idx = 0;
        static_cast<const Derived&>(*this).min(idx);
        return idx;
      }

      /**
       * @brief Returns the index of the largest coefficient.
       * @returns Global DOF index attaining max()
       */
      constexpr Index argmax() const
      {
        Index idx;
        static_cast<const Derived&>(*this).max(idx);
        return idx;
      }

      /**
       * @brief Computes the minimum coefficient and its index.
       * @param[out] idx Global DOF index attaining the minimum
       * @returns Minimum coefficient value
       * @note CRTP function to be overriden in Derived class.
       */
      constexpr ScalarType min(Index& idx) const
      {
        return static_cast<const Derived&>(*this).min(idx);
      }

      /**
       * @brief Computes the maximum coefficient and its index.
       * @param[out] idx Global DOF index attaining the maximum
       * @returns Maximum coefficient value
       * @note CRTP function to be overriden in Derived class.
       */
      constexpr ScalarType max(Index& idx) const
      {
        return static_cast<const Derived&>(*this).max(idx);
      }

      /**
       * @brief Accesses a coefficient by global DOF index.
       * @param[in] global Global DOF index
       * @returns Mutable reference to the coefficient
       * @note CRTP function to be overriden in Derived class.
       */
      decltype(auto) operator[](Index global)
      {
        return static_cast<Derived&>(*this).operator[](global);
      }

      /**
       * @brief Accesses a coefficient by global DOF index.
       * @param[in] global Global DOF index
       * @returns Const reference to the coefficient
       * @note CRTP function to be overriden in Derived class.
       */
      decltype(auto) operator[](Index global) const
      {
        return static_cast<const Derived&>(*this).operator[](global);
      }

      /**
       * @brief Adds a scalar to every scalar coefficient.
       * @param[in] rhs Scalar increment
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator+=(const ScalarType& rhs)
      {
        return static_cast<Derived&>(*this).operator+=(rhs);
      }

      /**
       * @brief Subtracts a scalar from every scalar coefficient.
       * @param[in] rhs Scalar decrement
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator-=(const ScalarType& rhs)
      {
        return static_cast<Derived&>(*this).operator-=(rhs);
      }

      /**
       * @brief Multiplies every coefficient by a scalar.
       * @param[in] rhs Scalar factor
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator*=(const ScalarType& rhs)
      {
        return static_cast<Derived&>(*this).operator*=(rhs);
      }

      /**
       * @brief Divides every coefficient by a scalar.
       * @param[in] rhs Scalar divisor
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator/=(const ScalarType& rhs)
      {
        return static_cast<Derived&>(*this).operator/=(rhs);
      }

      /**
       * @brief Adds another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator+=(const GridFunctionBase& rhs)
      {
        return static_cast<Derived&>(*this).operator+=(rhs);
      }

      /**
       * @brief Subtracts another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator-=(const GridFunctionBase& rhs)
      {
        return static_cast<Derived&>(*this).operator-=(rhs);
      }

      /**
       * @brief Multiplies by another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator*=(const GridFunctionBase& rhs)
      {
        return static_cast<Derived&>(*this).operator*=(rhs);
      }

      /**
       * @brief Divides by another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       * @note CRTP function to be overriden in Derived class.
       */
      Derived& operator/=(const GridFunctionBase& rhs)
      {
        return static_cast<Derived&>(*this).operator/=(rhs);
      }

      /**
       * @brief Returns the polynomial order used on a mesh entity.
       * @param[in] geom Entity whose finite element order is requested
       * @returns Polynomial order when available
       */
      Optional<size_t> getOrder(const Geometry::Polytope& geom) const
      {
        const auto& fe = this->getFiniteElementSpace().getFiniteElement(
          geom.getDimension(), geom.getIndex());
        return getElementOrder(fe);
      }

      /**
       * @brief Gets the optional display name.
       * @returns Name when one has been assigned
       */
      Optional<StringView> getName() const override
      {
        if (m_name)
          return StringView(m_name->c_str(), m_name->size());
        else
          return std::nullopt;
      }

      /**
       * @brief Sets the optional display name.
       * @param[in] name New grid function name
       * @returns Reference to this grid function base
       */
      GridFunctionBase& setName(const std::string& name)
      {
        m_name = name;
        return *this;
      }

    private:
      /**
       * @brief Projects a source through the device backend of the space.
       * @param region Region on which to project.
       * @param fn Function, expression, or constant to evaluate.
       * @param attrs Mesh attributes selecting the region; empty selects it
       * all.
       * @returns Reference to this grid function.
       */
      template <class T>
      Derived& projectOnDevice(const Geometry::Region& region, const T& fn,
        const FlatSet<Geometry::Attribute>& attrs)
      {
        ContextProjection<typename FormLanguage::Traits<
          typename FESType::MeshType>::ContextType>::project(static_cast<Derived&>(*this),
          region, fn, attrs);
        return static_cast<Derived&>(*this);
      }

      /**
       * @brief Uses a generic element's established polynomial information.
       * @param element Reference element, with no required family index.
       * @returns Its degree bound, or no automatic estimate.
       */
      template <class Element>
      static Optional<size_t> getElementOrder(const Element& element)
      {
        return element.getDegree();
      }

      /**
       * @brief Retains the native P1 rational-pyramid accuracy estimate.
       * @param element Reference element.
       * @returns A polynomial bound or the established pyramid estimate.
       */
      template <class Range>
      static Optional<size_t> getElementOrder(const P1Element<Range>& element)
      {
        return element.getDegree().value_or(2);
      }

      /**
       * @brief Retains the H1 rational-pyramid accuracy estimate.
       * @param element Reference element of family index K.
       * @returns A polynomial bound or the established pyramid estimate.
       */
      template <size_t K, class Range>
      static Optional<size_t> getElementOrder(const H1Element<K, Range>& element)
      {
        return element.getDegree().value_or(2 * K);
      }

      /**
       * @brief Per-thread cache of the DOFs of the polytope
       * last evaluated.
       *
       * The cache outlives the grid functions that fill it, so it cannot be
       * keyed on their address. A grid function destroyed and another built
       * in the same storage, as happens to any local in a loop or in
       * consecutive scopes, would find the previous one's entry and read
       * DOFs of a different mesh. It is keyed instead on an identity no two
       * grid functions ever share. Explicit topology revisions also invalidate
       * retained DOFs when a mesh is edited or replaced at the same address.
       */
      struct EvaluationCache
      {
        EvaluationCache()
          : owner(nullptr),
            ownerIdentity(0),
            revision(0),
            fes(nullptr),
            mesh(nullptr),
            element(nullptr),
            d(0),
            i(0)
        {}

        const GridFunctionBase* owner;
        size_t ownerIdentity;
        size_t revision;
        const FES* fes;
        const Geometry::MeshBase* mesh;
        // Space assignments can change the element even with fixed connectivity.
        const ElementType* element;
        size_t d;
        Index i;
        std::vector<Index> dofs;
      };

      /**
       * @brief Gets the element and the degrees of freedom of a polytope.
       *
       * An integrand often evaluates several functions of one space at each
       * point. The identity of the function selects one of a few caches of the
       * thread, so that these functions keep their entries between points.
       *
       * @param d Topological dimension of the evaluation entity.
       * @param i Index of the evaluation entity.
       * @returns Reference to the entry of this grid function.
       */
      const EvaluationCache& getEvaluationCache(size_t d, Index i) const
      {
        thread_local std::array<EvaluationCache, 8> caches;
        auto& cache = caches[m_identity % caches.size()];
        const auto* fes = &this->getFiniteElementSpace();
        const auto* mesh = &fes->getMesh();
        const auto* element = &fes->getFiniteElement(d, i);
        const auto revision = mesh->getConnectivity().getRevision();
        if (cache.owner != this || cache.ownerIdentity != m_identity ||
          cache.revision != revision || cache.fes != fes || cache.mesh != mesh ||
          cache.element != element || cache.d != d || cache.i != i)
        {
          const auto& dofs = fes->getDOFs(d, i);
          cache.owner = this;
          cache.ownerIdentity = m_identity;
          cache.revision = revision;
          cache.fes = fes;
          cache.mesh = mesh;
          cache.element = element;
          cache.d = d;
          cache.i = i;
          const size_t count = static_cast<size_t>(dofs.size());
          cache.dofs.resize(count);
          for (size_t local = 0; local < count; ++local)
            cache.dofs[local] = dofs[local];
        }
        return cache;
      }

      Optional<std::string> m_name;
      std::reference_wrapper<const FESType> m_fes;
      inline static std::atomic<size_t> s_nextCacheIdentity{0};
      const size_t m_identity;
  };

  /**
   * @ingroup GridFunctionSpecializations
   * @brief Grid function owning its coefficients in the selected data container.
   * @tparam FES Finite element space.
   * @tparam Data Coefficient owner, selected by the algebra backend.
   */
  template <class FES, class Data>
  class GridFunction final : public GridFunctionBase<GridFunction<FES, Data>>
  {
    public:
      /// @brief Finite element space type.
      using FESType = FES;

      /// @brief Range (evaluation value) type.
      using RangeType = typename FormLanguage::Traits<FESType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<FESType>::ScalarType;

      /// @brief Coefficient data storage type.
      using DataType = Data;

      /// @brief Parent class type.
      using Parent = GridFunctionBase<GridFunction<FESType, DataType>>;

      using Parent::operator=;
      using Parent::project;
      using Parent::min;
      using Parent::max;

      /**
       * @brief Constructs a zero grid function on a finite element space.
       * @param[in] fes Finite element space that owns the DOF layout
       */
      GridFunction(const FESType& fes)
        : Parent(fes)
      {
        auto& data = this->getData();
        data.resize(fes.getSize());
        data.setZero();
      }

      /**
       * @brief Copy constructor.
       * @param[in] other Grid function to copy
       */
      GridFunction(const GridFunction& other)
        : Parent(other),
          m_data(other.m_data)
      {}

      /**
       * @brief Move constructor.
       * @param[in] other Grid function to move from
       */
      GridFunction(GridFunction&& other)
        : Parent(std::move(other)),
          m_data(std::move(other.m_data))
      {}

      /**
       * @brief Move assignment operator.
       * @param[in] other Grid function to move from
       * @returns Reference to this grid function
       */
      GridFunction& operator=(GridFunction&& other)
      {
        Parent::operator=(static_cast<Parent&&>(other));
        m_data = std::move(other.m_data);
        return *this;
      }

      /**
       * @brief Copy assignment operator.
       * @param[in] other Grid function to copy
       * @returns Reference to this grid function
       */
      GridFunction& operator=(const GridFunction& other)
      {
        if (this != &other)
        {
          if (&this->getFiniteElementSpace() == &other.getFiniteElementSpace())
          {
            // Assignment updates the field in its existing space and preserves
            // its display name. Identical bases permit a direct coefficient copy.
            m_data = other.m_data;
          }
          else
          {
            // Different spaces: the coefficients are not comparable, so the
            // source has to be interpolated onto this space.
            this->project(other);
          }
        }
        return *this;
      }

      virtual ~GridFunction() = default;

      /**
       * @brief Computes the minimum coefficient and its index.
       * @param[out] idx Global DOF index attaining the minimum
       * @returns Minimum coefficient value
       */
      constexpr ScalarType min(Index& idx) const
      {
        return this->getData().minCoeff(&idx);
      }

      /**
       * @brief Computes the maximum coefficient and its index.
       * @param[out] idx Global DOF index attaining the maximum
       * @returns Maximum coefficient value
       */
      constexpr ScalarType max(Index& idx) const
      {
        return this->getData().maxCoeff(&idx);
      }

      /**
       * @brief Accesses a coefficient by global DOF index.
       * @param[in] global Global DOF index
       * @returns Mutable reference to the coefficient
       */
      decltype(auto) operator[](Index global)
      {
        return this->getData()[global];
      }

      /**
       * @brief Accesses a coefficient by global DOF index.
       * @param[in] global Global DOF index
       * @returns Const reference to the coefficient
       */
      decltype(auto) operator[](Index global) const
      {
        return this->getData()[global];
      }

      /**
       * @brief Adds a scalar to every scalar coefficient.
       * @param[in] rhs Scalar increment
       * @returns Reference to this grid function
       */
      GridFunction& operator+=(const ScalarType& rhs)
      {
        static_assert(std::is_same_v<RangeType, ScalarType>);
        this->getData().array() += rhs;
        return *this;
      }

      /**
       * @brief Subtracts a scalar from every scalar coefficient.
       * @param[in] rhs Scalar decrement
       * @returns Reference to this grid function
       */
      GridFunction& operator-=(const ScalarType& rhs)
      {
        static_assert(std::is_same_v<RangeType, ScalarType>);
        this->getData().array() -= rhs;
        return *this;
      }

      /**
       * @brief Multiplies every coefficient by a scalar.
       * @param[in] rhs Scalar factor
       * @returns Reference to this grid function
       */
      GridFunction& operator*=(const ScalarType& rhs)
      {
        this->getData() *= rhs;
        return *this;
      }

      /**
       * @brief Divides every coefficient by a scalar.
       * @param[in] rhs Scalar divisor
       * @returns Reference to this grid function
       */
      GridFunction& operator/=(const ScalarType& rhs)
      {
        auto& data = this->getData();
        data = data.array() / rhs;
        return *this;
      }

      /**
       * @brief Adds another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       */
      GridFunction& operator+=(const GridFunction& rhs)
      {
        assert(&this->getFiniteElementSpace() == &rhs.getFiniteElementSpace());
        this->getData().array() += rhs.getData().array();
        return *this;
      }

      /**
       * @brief Subtracts another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       */
      GridFunction& operator-=(const GridFunction& rhs)
      {
        assert(&this->getFiniteElementSpace() == &rhs.getFiniteElementSpace());
        this->getData().array() -= rhs.getData().array();
        return *this;
      }

      /**
       * @brief Multiplies by another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       */
      GridFunction& operator*=(const GridFunction& rhs)
      {
        this->getData().array() *= rhs.getData().array();
        return *this;
      }

      /**
       * @brief Divides by another grid function coefficient-wise.
       * @param[in] rhs Grid function defined on the same finite element space
       * @returns Reference to this grid function
       */
      GridFunction& operator/=(const GridFunction& rhs)
      {
        this->getData().array() /= rhs.getData().array();
        return *this;
      }

      /**
       * @brief Projects a source over a filtered region.
       * @tparam Function Function, expression, or constant source type
       * @tparam Pred Predicate type selecting mesh entities
       * @param[in] region Region over which to interpolate
       * @param[in] v Source to interpolate
       * @param[in] pred Predicate deciding whether an entity is included
       * @returns Reference to this grid function
       */
      template <class Function, class Pred>
        requires std::is_invocable_r_v<bool, const Pred&, const Geometry::Polytope&>
      GridFunction& project(
        const Geometry::Region& region, const Function& v, const Pred& pred)
      {
        const auto& fes = this->getFiniteElementSpace();
        const auto& mesh = fes.getMesh();

        Geometry::PolytopeIterator it;
        switch (region)
        {
          case Geometry::Region::Cells:
          {
            it = mesh.getCell();
            break;
          }
          case Geometry::Region::Faces:
          {
            it = mesh.getFace();
            break;
          }
          case Geometry::Region::Boundary:
          {
            it = mesh.getBoundary();
            break;
          }
          case Geometry::Region::Interface:
          {
            it = mesh.getInterface();
            break;
          }
        }

        while (it)
        {
          const auto& polytope = *it;
          if (pred(polytope))
            this->project({polytope.getDimension(), polytope.getIndex()}, v);
          ++it;
        }

        return *this;
      }

      /**
       * @brief Copies DOF data from a coefficient vector.
       * @param[in] data Source coefficient vector
       * @param[in] offset Starting offset in the source vector
       * @returns Reference to this grid function
       */
      GridFunction& setData(const DataType& data, size_t offset = 0)
      {
        const auto sz = this->getFiniteElementSpace().getSize();
        assert(offset + static_cast<size_t>(sz) <= static_cast<size_t>(data.size()));
        if constexpr (requires { this->getData().assign(data, offset, sz); })
          this->getData().assign(data, offset, sz);
        else
          this->getData() = data.segment(offset, sz);
        return *this;
      }

      /**
       * @brief Copies a slice from coefficient storage on another backend.
       * @tparam Source Source vector type.
       * @param data Source coefficients.
       * @param offset Starting offset in the source vector.
       * @returns This grid function.
       */
      template <class Source>
        requires requires(DataType& destination, const Source& source) {
          destination.upload(source.segment(size_t{}, size_t{}));
        } || requires(const Source& source) {
          { source.download() } -> std::same_as<DataType>;
        }
      GridFunction& setData(const Source& data, size_t offset = 0)
      {
        const size_t size = this->getFiniteElementSpace().getSize();
        if constexpr (requires { this->getData().upload(data.segment(offset, size)); })
        {
          assert(offset <= static_cast<size_t>(data.size()) &&
            size <= static_cast<size_t>(data.size()) - offset);
          this->getData().upload(data.segment(offset, size));
          return *this;
        }
        else
          return setData(data.download(), offset);
      }

      /**
       * @brief Gets the mutable coefficient vector.
       * @returns Reference to the dense coefficient vector
       */
      constexpr auto& getData()
      {
        return m_data;
      }

      /**
       * @brief Gets the coefficient vector.
       * @returns Const reference to the dense coefficient vector
       */
      constexpr const DataType& getData() const
      {
        return m_data;
      }

    private:
      DataType m_data;
  };

  /**
   * @brief Deduces the default dense-vector grid function type.
   * @param fes Finite element space.
   */
  template <class FES>
  GridFunction(const FES& fes)
    -> GridFunction<FES, Math::Vector<typename FormLanguage::Traits<FES>::ScalarType>>;

  /**
   * @brief Deduces a grid function type from a finite element space and data object.
   * @param fes Finite element space.
   * @param data Data used by the operation.
   */
  template <class FES, class Data>
  GridFunction(const FES& fes, Data&& data) -> GridFunction<FES, Data>;
}

#endif

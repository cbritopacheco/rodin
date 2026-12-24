/*
 *          Copyright Jean-Baptiste KECK 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_KOKKOS_VARIATIONAL_INTERNALVIRTUALWORK_H
#define RODIN_KOKKOS_VARIATIONAL_INTERNALVIRTUALWORK_H

/**
 * @file InternalVirtualWork.h
 * @brief Device internal virtual work of hyperelastic laws.
 *
 * Specializes Solid::InternalVirtualWorkTangent and
 * Solid::InternalVirtualWorkResidual on vector device spaces for the laws of
 * Kokkos::View, through their stresses and elasticity tensors, or the closed
 * form entries of the Neo-Hookean tangent, so that
 * Solid::InternalVirtualWork assembles Newton problems of resident Kokkos
 * meshes on the device.
 */

#include <algorithm>
#include <cmath>
#include <functional>
#include <type_traits>

#include "Rodin/Solid/Integrators/InternalVirtualWork.h"

#include "HyperElasticLaw.h"
#include "Integral.h"

namespace Rodin::Kokkos::Variational
{
  /**
   * @brief Selects the automatic quadrature order of a hyperelastic integrand.
   * @param polytope Integrated cell.
   * @param degree Largest polynomial order of the displacement, trial and
   * test functions on the cell.
   * @return Zero, a single point, on a simplex for a degree of at most one,
   * twice the degree otherwise.
   *
   * The map of a simplex is affine, so the gradients of functions of degree
   * one are constant, as are the deformation gradient, the stress, the
   * elasticity tensor and the integrand. One point then integrates exactly
   * what the host integrates with the rule of order two.
   */
  inline size_t getConstitutiveOrder(
    const ::Rodin::Geometry::Polytope& polytope, size_t degree)
  {
    const ::Rodin::Geometry::Polytope::Traits traits(polytope.getGeometry());
    return traits.isSimplex() && degree <= 1 ? 0 : 2 * degree;
  }

  /**
   * @brief Dimension of the space filled by the polytopes of a kernel.
   * @tparam Shape Geometry tag of the kernel.
   * @param dimension Dimension known at run time.
   * @return Dimension of a static geometry, @p dimension for a dynamic one.
   */
  template <class Shape>
  KOKKOS_INLINE_FUNCTION constexpr Index getKernelDimension(
    [[maybe_unused]] Index dimension)
  {
    if constexpr (std::is_same_v<Shape, DynamicGeometry>)
      return dimension;
    else
      return Geometry::StaticBasis<Shape::Value>::Dimension;
  }

  /**
   * @brief Selects the kernel size from the vertex count of the polytopes.
   * @param vertices Maximum vertex count of the integrated polytopes.
   * @param f Callable taking a std::integral_constant of the vertex
   * capacity, returning false when the capacity is unsupported.
   * @return Whether a kernel ran.
   */
  template <class F>
  bool visitVertexCapacity(Index vertices, const F& f)
  {
    if (vertices <= 4)
      return f(std::integral_constant<Index, 4>{});
    return f(std::integral_constant<Index, IntegrationPointView::Capacity>{});
  }
}

namespace Rodin::Solid
{
  /**
   * @brief Device tangent of the internal virtual work of a hyperelastic
   * law of Kokkos::View.
   *
   * Represents
   * @f[
   *   \int_\Omega \mathbb{A}(F(u)) : \nabla \delta u : \nabla v \ dx,
   *   \quad \mathbb{A}_{iJkL} = \frac{\partial P_{iJ}}{\partial F_{kL}},
   * @f]
   * for vector device spaces. For the vector Lagrange bases
   * @f$ \phi_a e_s @f$ and @f$ \phi_b e_t @f$, the entry is
   * @f$ \sum_{J, L} \partial_J \phi_b \ \mathbb{A}_{tJsL} \ \partial_L \phi_a @f$,
   * the contraction of the host dense tangent. The elasticity tensor is
   * evaluated once per quadrature point, except for the Neo-Hookean law,
   * whose entries are contracted in closed form.
   *
   * Unless set by setQuadratureOrder(), the quadrature order is that of the
   * host, @f$ 2 \max(k_{\delta u}, k_v, k_u) @f$, except on simplices of
   * degree one, whose constant integrand takes a single point, as selected
   * by Kokkos::Variational::getConstitutiveOrder(). The displacement is
   * copied to the device at every assembly. Constitutive inputs are not
   * available on the device.
   */
  template <Kokkos::Variational::HyperElasticLaw Law, class Solution,
    Kokkos::Variational::VectorSpace TrialFES, Kokkos::Variational::VectorSpace TestFES,
    Kokkos::Variational::VectorSpace StateFES, class Data>
  class InternalVirtualWorkTangent<Law, Variational::TrialFunction<Solution, TrialFES>,
    Variational::TestFunction<TestFES>, Variational::GridFunction<StateFES, Data>>
    final : public Kokkos::Variational::LocalBilinearFormIntegrator<
              Kokkos::Variational::Internal::BackendOf<TrialFES>>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Constitutive law type.
      using LawType = Law;

      /// @brief Device law type.
      using LawViewType = ::Rodin::Kokkos::View<Law>;

      /// @brief Trial function type.
      using TrialType = Variational::TrialFunction<Solution, TrialFES>;

      /// @brief Test function type.
      using TestType = Variational::TestFunction<TestFES>;

      /// @brief Current displacement state type.
      using StateType = Variational::GridFunction<StateFES, Data>;

      /// @brief Trial finite element space type.
      using TrialFESType = TrialFES;

      /// @brief Test finite element space type.
      using TestFESType = TestFES;

      /// @brief Displacement state finite element space type.
      using StateFESType = StateFES;

      /// @brief Kokkos integrator base.
      using Parent = Kokkos::Variational::LocalBilinearFormIntegrator<
        Kokkos::Variational::Internal::BackendOf<TrialFES>>;

      /// @brief Bulk integration interface.
      using ViewParent = Kokkos::Variational::BilinearFormIntegrator<
        Kokkos::Variational::Internal::BackendOf<TrialFES>>;

      /// @brief Mesh type.
      using MeshType = typename TrialFESType::MeshType;

      /// @brief Kokkos memory space.
      using MemorySpace = typename MeshType::MemorySpace;

      /// @brief Device degrees of freedom of the trial space.
      using TrialDOFsType = typename TrialFESType::DOFsType;

      /// @brief Device degrees of freedom of the test space.
      using TestDOFsType = typename TestFESType::DOFsType;

      /// @brief Device quadrature tables.
      using QuadratureType = Kokkos::Variational::Quadrature<MeshType>;

      /// @brief Integrated polytopes.
      using PolytopesType = Assembly::Polytopes<MeshType>;

      /// @brief Device coefficients of the displacement.
      using StateViewType = Kokkos::Variational::GridFunctionView<StateFESType>;

      static_assert(std::is_trivially_copyable_v<LawViewType>);

      /**
       * @brief Constructs the tangent at a displacement.
       * @param law Hyperelastic law.
       * @param u Trial displacement increment.
       * @param v Test displacement.
       * @param displacement Current displacement.
       */
      InternalVirtualWorkTangent(const LawType& law, const TrialType& u,
        const TestType& v, const StateType& displacement)
        : Parent(u, v),
          m_law(law),
          m_trial(u),
          m_test(v),
          m_displacement(displacement),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /// @brief Copy constructor. @param other Tangent to copy.
      InternalVirtualWorkTangent(const InternalVirtualWorkTangent& other)
        : Parent(other),
          m_law(other.m_law),
          m_trial(other.m_trial),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_quadOrder(other.m_quadOrder)
      {}

      /// @brief Sets the displacement. @param gf Current displacement. @return Reference to this.
      InternalVirtualWorkTangent& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        return *this;
      }

      /// @brief Sets the quadrature order. @param order Order. @return Reference to this.
      InternalVirtualWorkTangent& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Unavailable on the device.
       * @param input Constitutive input, ignored.
       * @return Reference to this, not reached since the call raises.
       * @throws Alert::Exception Always.
       */
      InternalVirtualWorkTangent& setInput([[maybe_unused]] InputFunction input)
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Constitutive inputs are not available on Kokkos devices." << Alert::Raise;
        return *this;
      }

      /// @brief Gets the law. @return Hyperelastic law.
      const LawType& getLaw() const
      {
        return m_law;
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      const Geometry::Polytope& getPolytope() const override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @param polytope Polytope that would be integrated, ignored.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      InternalVirtualWorkTangent& setPolytope(
        [[maybe_unused]] const Geometry::Polytope& polytope) override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @param tr Local trial index, ignored.
       * @param te Local test index, ignored.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      Real integrate([[maybe_unused]] size_t tr, [[maybe_unused]] size_t te) override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /// @brief Gets the arrangement of the entries. @return Entry layout.
      Kokkos::Variational::Layout getLayout() const override
      {
        const auto& trialfes = m_trial.get().getFiniteElementSpace();
        const auto& testfes = m_test.get().getFiniteElementSpace();
        const auto& attributes = this->getAttributes();
        return {&trialfes.getMesh(), static_cast<Index>(trialfes.getVectorDimension()),
          static_cast<Index>(testfes.getVectorDimension()),
          {attributes.begin(), attributes.end()}, this->getRegion(),
          trialfes.getDOFsView().getStride(), testfes.getDOFsView().getStride(),
          TrialDOFsType::getCapacity(RODIN_MAXIMUM_POLYTOPE_VERTICES),
          TestDOFsType::getCapacity(RODIN_MAXIMUM_POLYTOPE_VERTICES)};
      }

      /**
       * @brief Locates the entries of every cell.
       * @param diagonal Whether to list only the diagonals of the component
       * blocks, ignored since the tangent couples every pair of components.
       * @return Number of entries, laid out as by the device integrals.
       */
      size_t prepare([[maybe_unused]] bool diagonal) override
      {
        const auto& trialfes = m_trial.get().getFiniteElementSpace();
        const auto& testfes = m_test.get().getFiniteElementSpace();
        return m_polytopes.prepare(trialfes.getMesh(), this->getRegion(),
          this->getAttributes(), trialfes.getDOFsView(), trialfes.getVectorDimension(),
          testfes.getDOFsView(), testfes.getVectorDimension(),
          [&](const Geometry::Polytope& polytope) { return getOrder(polytope); });
      }

      /// @brief Gets the spacing of the entries. @return Spacing of the last integration.
      size_t getSpacing() const override
      {
        return m_polytopes.getSpacing();
      }

      /**
       * @brief Integrates every cell on the device.
       * @param values Entry values, the entry of rank r being written at
       * offset + getEntryPosition(r, count, getSpacing()).
       * @param offset Position of the first entry.
       * @param sign Factor of the contributions.
       * @param accumulate Whether the contributions are added to the values
       * instead of replacing them.
       * @param rows Row indices, test degrees of freedom, written as the
       * values unless empty.
       * @param cols Column indices, trial degrees of freedom, written as the
       * values unless empty.
       */
      void fill(const ::Kokkos::View<Real*, MemorySpace>& values, size_t offset,
        Real sign, bool accumulate, const ::Kokkos::View<Index*, MemorySpace>& rows,
        const ::Kokkos::View<Index*, MemorySpace>& cols) const override
      {
        const auto& trialfes = m_trial.get().getFiniteElementSpace();
        const auto& testfes = m_test.get().getFiniteElementSpace();
        const auto& displacement = m_displacement.get();
        const StateViewType state(
          displacement.getFiniteElementSpace(), displacement.getData());
        const LawViewType law = ::Rodin::Kokkos::View<Law>(m_law);
        const auto& mesh = trialfes.getMesh();
        const auto& quadrature = m_polytopes.getQuadrature();
        // Cells of one geometry take kernels of static dimensions.
        if (quadrature.visitStaticGeometry(mesh.getSpaceDimension(), [&](auto shape) {
              using Shape = decltype(shape);
              constexpr Index Vertices =
                Kokkos::Geometry::StaticBasis<Shape::Value>::Count;
              constexpr Index Capacity =
                Kokkos::Variational::IntegrationPointView::Capacity;
              if constexpr (TrialDOFsType::getCapacity(Vertices) <= Capacity &&
                TestDOFsType::getCapacity(Vertices) <= Capacity)
              {
                integratePolytopes<Vertices, Shape>(mesh, m_polytopes,
                  trialfes.getDOFsView(), testfes.getDOFsView(),
                  testfes.getVectorDimension(), state, law, values, offset, sign,
                  accumulate, rows, cols);
                return true;
              }
              return false;
            }))
          return;
        const Index vertices = quadrature.getMaximumVertexCount();
        Kokkos::Variational::visitVertexCapacity(vertices, [&](auto n) {
          constexpr Index Vertices = decltype(n)::value;
          // Larger local matrices take one team per cell.
          if constexpr (getLocalSize<Vertices>() <= LocalCapacity)
          {
            integratePolytopes<Vertices>(mesh, m_polytopes, trialfes.getDOFsView(),
              testfes.getDOFsView(), testfes.getVectorDimension(), state, law, values,
              offset, sign, accumulate, rows, cols);
          }
          else
          {
            integrateTeams<Vertices>(mesh, m_polytopes, trialfes.getDOFsView(),
              testfes.getDOFsView(), testfes.getVectorDimension(), state, law, values,
              offset, sign, accumulate, rows, cols);
          }
          return true;
        });
      }

      /// @brief Gets the integration region. @return Cells.
      Geometry::Region getRegion() const override
      {
        return Geometry::Region::Cells;
      }

      /// @brief Copies the integrator. @return Heap allocated copy.
      InternalVirtualWorkTangent* copy() const noexcept override
      {
        return new InternalVirtualWorkTangent(*this);
      }

      /**
       * @brief Gets the number of entries of the local matrix of a cell.
       * @tparam Vertices Maximum vertex count of the cells.
       * @return Entry count of the local matrix in the kernel.
       */
      template <Index Vertices>
      static constexpr Index getLocalSize()
      {
        return TrialDOFsType::getCapacity(Vertices) * RODIN_MAXIMAL_SPACE_DIMENSION *
          TestDOFsType::getCapacity(Vertices) * RODIN_MAXIMAL_SPACE_DIMENSION;
      }

      /**
       * @brief Integrates the cells of at most Vertices vertices.
       * @tparam Vertices Maximum vertex count of the cells.
       * @tparam Shape Geometry tag of the cells, static when they all have
       * one geometry.
       * @param mesh Mesh of the spaces.
       * @param polytopes Integrated polytopes, located by prepare().
       * @param trialDOFs Device degrees of freedom of the trial space.
       * @param testDOFs Device degrees of freedom of the test space.
       * @param vdim Vector dimension of the trial and test spaces.
       * @param state Device coefficients of the current displacement.
       * @param law Device evaluation of the hyperelastic law.
       * @param values Entry values.
       * @param offset Position of the first entry.
       * @param sign Factor of the contributions.
       * @param accumulate Whether the contributions are added to the values instead
       * of replacing them.
       * @param rows Row indices, test degrees of freedom, written as the values
       * unless empty.
       * @param cols Column indices, trial degrees of freedom, written as the values
       * unless empty.
       *
       * The entry of local test index te and local trial index tr has rank
       * te * ntr + tr among the entries of the cell, the local index
       * a * vdim + r being component r of the scalar degree of freedom a.
       * At each quadrature point, the thread evaluates the elasticity
       * tensor, contracts it with @f$ \nabla \phi_a @f$ for each trial
       * function, then with @f$ \nabla \phi_b @f$ for each test function.
       */
      template <Index Vertices, class Shape = Kokkos::Variational::DynamicGeometry>
      static void integratePolytopes(const MeshType& mesh, const PolytopesType& polytopes,
        const TrialDOFsType& trialDOFs, const TestDOFsType& testDOFs, Index vdim,
        const StateViewType& state, const LawViewType& law,
        const ::Kokkos::View<Real*, MemorySpace>& values, size_t offset, Real sign,
        bool accumulate, const ::Kokkos::View<Index*, MemorySpace>& rows,
        const ::Kokkos::View<Index*, MemorySpace>& cols)
      {
        const auto& execution = mesh.getContext().getExecutionSpace();
        using Kernel = std::conditional_t<std::is_same_v<Law, NeoHookean>,
          NeoHookeanPolytopeKernel<Vertices, Shape>, PolytopeKernel<Vertices, Shape>>;
        const Kernel kernel{mesh.getView(), polytopes.getQuadrature(),
          polytopes.getAttributes(), polytopes.getOffsets(), polytopes.getSpacing(),
          polytopes.getRegion(), polytopes.getDimension(), trialDOFs, testDOFs, vdim,
          state, law, values, offset, sign, accumulate, rows.extent(0) > 0, rows, cols};
        ::Kokkos::parallel_for("Rodin hyperelastic law tangent integration",
          QuadratureType::policy(execution, polytopes.getPolytopeCount()), kernel);
      }

      /**
       * @brief Integrates the cells of at most Vertices vertices with one
       * team per cell.
       * @tparam Vertices Maximum vertex count of the cells.
       * @param mesh Mesh of the spaces.
       * @param polytopes Integrated polytopes, located by prepare().
       * @param trialDOFs Device degrees of freedom of the trial space.
       * @param testDOFs Device degrees of freedom of the test space.
       * @param vdim Vector dimension of the trial and test spaces.
       * @param state Device coefficients of the current displacement.
       * @param law Device evaluation of the hyperelastic law.
       * @param values Entry values.
       * @param offset Position of the first entry.
       * @param sign Factor of the contributions.
       * @param accumulate Whether the contributions are added to the values instead
       * of replacing them.
       * @param rows Row indices, test degrees of freedom, written as the values
       * unless empty.
       * @param cols Column indices, trial degrees of freedom, written as the values
       * unless empty.
       *
       * The quadrature points are taken by groups of P points. The threads
       * of the team build the integration points of a group in team scratch
       * memory, one point per thread, then the gradients
       * @f$ \nabla \phi_a @f$, one pair of a point and a scalar basis
       * function per thread, which the test and state spaces share when
       * they have the type of the trial space. They then sum the
       * displacement gradients, one pair of a point and a basis function
       * of the state per thread, and evaluate the elasticity tensors, one
       * pair of a point and a row of the tensor per thread. These values are
       * kept between the passes over the slots when a cell has one group.
       * Each thread
       * then takes a slot, a trial function and a block of TeamPairs test
       * functions, and accumulates in registers the vdim by vdim entries of
       * each of its pairs over the group, contracting each row of the
       * tensor with the trial gradient once for the whole block. The
       * entries are laid out as by integratePolytopes().
       */
      template <Index Vertices>
      static void integrateTeams(const MeshType& mesh, const PolytopesType& polytopes,
        const TrialDOFsType& trialDOFs, const TestDOFsType& testDOFs, Index vdim,
        const StateViewType& state, const LawViewType& law,
        const ::Kokkos::View<Real*, MemorySpace>& values, size_t offset, Real sign,
        bool accumulate, const ::Kokkos::View<Index*, MemorySpace>& rows,
        const ::Kokkos::View<Index*, MemorySpace>& cols)
      {
        using Kernel = std::conditional_t<std::is_same_v<Law, NeoHookean>,
          NeoHookeanTeamKernel<Vertices>, TeamKernel<Vertices>>;
        using Policy = typename Kernel::Policy;
        static_assert(std::is_trivially_destructible_v<typename Kernel::Point> &&
          std::is_trivially_copyable_v<typename Kernel::Vector>);
        constexpr Index TrialCapacity = Kernel::TrialCapacity;
        constexpr Index TestCapacity = Kernel::TestCapacity;
        constexpr Index E = Kernel::E;
        const auto& execution = mesh.getContext().getExecutionSpace();
        const size_t scratch = Kernel::P * Kernel::PointBytes + 8 * Kernel::Alignment;
        const int level = scratch <= size_t(Policy::scratch_size_max(0)) ? 0 : 1;
        const Kernel kernel{mesh.getView(), polytopes.getQuadrature(),
          polytopes.getAttributes(), polytopes.getOffsets(), polytopes.getSpacing(),
          polytopes.getRegion(), polytopes.getDimension(), trialDOFs, testDOFs, vdim,
          state, law, values, offset, sign, accumulate, rows.extent(0) > 0, rows, cols,
          level};
        Policy policy(execution, polytopes.getPolytopeCount(), ::Kokkos::AUTO);
        policy.set_scratch_size(level, ::Kokkos::PerTeam(scratch));
        // One slot per thread, the fewest passes over the quadrature.
        constexpr Index Slots = TrialCapacity * ((TestCapacity + E - 1) / E);
        const Index wanted = (Slots + 31) / 32 * 32;
        const int maximum = policy.team_size_max(kernel, ::Kokkos::ParallelForTag());
        const int threads =
          std::max(1, std::min(maximum, int(std::min<Index>(wanted, TeamThreads))));
        Policy launch(execution, polytopes.getPolytopeCount(), threads);
        launch.set_scratch_size(level, ::Kokkos::PerTeam(scratch));
        ::Kokkos::parallel_for(
          "Rodin hyperelastic law tangent team integration", launch, kernel);
      }

    private:
      /// @brief Whether the kernels run on the host.
      static constexpr bool OnHost =
        ::Kokkos::SpaceAccessibility<typename MeshType::ExecutionSpace,
          ::Kokkos::HostSpace>::accessible;

      /**
       * @brief Maximum number of entries of the local matrix of a thread,
       * so larger local matrices take one team per cell.
       *
       * The stack of a host thread holds larger matrices than the registers
       * of a device thread. A host team has few threads, which would evaluate
       * the points again for every block of entries.
       */
      static constexpr Index LocalCapacity = OnHost ? 8192 : 1024;

      /// @brief Largest group of quadrature points of a team.
      static constexpr Index TeamPoints = 32;

      /// @brief Bytes of team scratch memory of a group in the fast level.
      static constexpr size_t TeamScratch = 47104;

      /// @brief Fewest points of a group in the fast scratch level.
      static constexpr Index TeamMinimumPoints = 4;

      /**
       * @brief Number of points of a group whose values exceed TeamScratch,
       * in the slower scratch level.
       */
      static constexpr Index TeamSlowPoints = 8;

      /// @brief Largest team, whose register bound the kernel is compiled for.
      static constexpr unsigned int TeamThreads = 512;

      /**
       * @brief Test functions of the block of a thread, whose entries
       * with one trial function it accumulates per pass over the quadrature.
       */
      static constexpr Index TeamPairs = 4;

      /**
       * @brief Selects the quadrature order of a cell.
       * @param polytope Mesh cell.
       * @return The order set by setQuadratureOrder(), otherwise that of
       * Kokkos::Variational::getConstitutiveOrder() for the largest
       * polynomial order of the operators on @p polytope.
       */
      size_t getOrder(const Geometry::Polytope& polytope) const
      {
        if (m_quadOrder > 0)
          return m_quadOrder;
        const auto trialOrder = m_trial.get().getOrder(polytope);
        const auto testOrder = m_test.get().getOrder(polytope);
        const auto stateOrder = m_displacement.get().getOrder(polytope);
        if (!trialOrder || !testOrder || !stateOrder)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "No automatic constitutive quadrature order is established. "
            << "Specify it with setQuadratureOrder()." << Alert::Raise;
        }
        return Kokkos::Variational::getConstitutiveOrder(
          polytope, std::max({*trialOrder, *testOrder, *stateOrder}));
      }

      /**
       * @brief Checks that the trial, test and displacement spaces are vector
       * spaces of the space dimension on one mesh of full dimension.
       * @param displacement Displacement grid function.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& trialfes = m_trial.get().getFiniteElementSpace();
        const auto& testfes = m_test.get().getFiniteElementSpace();
        const auto& statefes = displacement.getFiniteElementSpace();
        const size_t d = trialfes.getMesh().getSpaceDimension();
        if (&trialfes.getMesh() != &testfes.getMesh() ||
          &statefes.getMesh() != &testfes.getMesh() ||
          trialfes.getVectorDimension() != d || testfes.getVectorDimension() != d ||
          statefes.getVectorDimension() != d || trialfes.getMesh().getDimension() != d)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Kokkos hyperelastic tangents require displacement spaces of the "
            << "space dimension on one mesh of full dimension." << Alert::Raise;
        }
      }

      LawType m_law;
      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      size_t m_quadOrder;
      PolytopesType m_polytopes;

    public:
      /**
       * @brief Kernel of integratePolytopes(), the local matrix of one cell
       * per thread.
       */
      template <Index Vertices, class Shape>
      struct PolytopeKernel
      {
        /// @brief Maximum number of scalar trial degrees of freedom of a cell.
        static constexpr Index TrialCapacity = TrialDOFsType::getCapacity(Vertices);

        /// @brief Maximum number of scalar test degrees of freedom of a cell.
        static constexpr Index TestCapacity = TestDOFsType::getCapacity(Vertices);

        /// @brief Device vector of the basis gradients.
        using Vector = Kokkos::Geometry::Vector;

        /// @brief Whether the test space shares the basis gradients of the trial space.
        static constexpr bool SharedTest = std::is_same_v<TrialDOFsType, TestDOFsType>;

        /// @brief Number of test gradients stored, one unused when they are shared.
        static constexpr Index TestStorage = SharedTest ? 1 : TestCapacity;

        /// @brief Stride of the indices of an elasticity tensor.
        static constexpr Index D = Kokkos::Variational::ElasticityStride;

        /// @brief Number of entries of a row of an elasticity tensor.
        static constexpr Index Row = Kokkos::Variational::ElasticityRow;

        /// @brief Device view of the mesh.
        ::Rodin::Kokkos::View<::Rodin::Geometry::MeshBase> view;

        /// @brief Quadrature tables of the integrated polytopes.
        QuadratureType quadrature;

        /// @brief Selected attributes; empty selects every polytope of the region.
        typename PolytopesType::AttributesType attributes;

        /// @brief Position of the first entry of every polytope, relative to offset.
        ::Kokkos::View<Index*, MemorySpace> offsets;

        /// @brief Distance between consecutive entries of one polytope.
        size_t spacing;

        /// @brief Integration region.
        Geometry::Region region;

        /// @brief Dimension of the integrated polytopes.
        Index dimension;

        /// @brief Device degrees of freedom of the trial space.
        TrialDOFsType trialDOFs;

        /// @brief Device degrees of freedom of the test space.
        TestDOFsType testDOFs;

        /// @brief Vector dimension of the trial and test spaces.
        Index vdim;

        /// @brief Device coefficients of the current displacement.
        StateViewType state;

        /// @brief Device evaluation of the hyperelastic law.
        LawViewType law;

        /// @brief Entry values.
        ::Kokkos::View<Real*, MemorySpace> values;

        /// @brief Position of the first entry of the integration.
        size_t offset;

        /// @brief Factor of the contributions.
        Real sign;

        /**
         * @brief Whether the contributions are added to the values instead of
         * replacing them.
         */
        bool accumulate;

        /// @brief Whether the row and column indices are written.
        bool index;

        /// @brief Row indices, test degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> rows;

        /// @brief Column indices, trial degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> cols;

        /**
         * @brief Integrates one cell and writes the entries of its local matrix.
         * @param p Index of the cell among the polytopes of the integrated
         * dimension.
         */
        KOKKOS_INLINE_FUNCTION void operator()(Index p) const
        {
          const auto polytope = view.getPolytope(dimension, p);
          if (!Rodin::Kokkos::Geometry::isIntegrated(
                view, region, polytope, attributes))
            return;
          const Index d = Rodin::Kokkos::Variational::getKernelDimension<Shape>(vdim);
          KOKKOS_ASSERT(polytope.getVertices().size() <= Vertices);
          const auto trialIndices = trialDOFs.bind(polytope);
          const auto testIndices = testDOFs.bind(polytope);
          const Index na = trialIndices.size();
          const Index nb = testIndices.size();
          const Index ntr = na * d;
          const Index nte = nb * d;
          const Index g = static_cast<Index>(polytope.getGeometry());
          ::Kokkos::Array<Real,
            TrialCapacity * RODIN_MAXIMAL_SPACE_DIMENSION * TestCapacity *
              RODIN_MAXIMAL_SPACE_DIMENSION>
            local{};
          Vector ga[TrialCapacity];
          Vector testGradients[TestStorage];
          const Vector* const gb = SharedTest ? ga : testGradients;
          Real elasticity[D * Row];
          const Index begin = quadrature.begin(g);
          const Index end = quadrature.end(g);
          if (begin < end)
          {
            Rodin::Kokkos::Variational::CellIntegrationPointView ip(
              polytope, quadrature.getReference(polytope, begin), Shape{});
            for (Index q = begin; q < end; ++q)
            {
              // A simplex keeps its Jacobian and P1 gradients.
              if (q > begin)
              {
                ip.setPoint(quadrature.getReference(polytope, q), Shape{});
              }
              const Real wdet = quadrature.getWeight(q) * ip.getDistortion();
              {
                const auto point = law.getPoint(state.interpolateJacobian(ip));
                for (Index t = 0; t < d; ++t)
                  law.getElasticity(point, t, wdet, elasticity + t * Row);
              }
              for (Index a = 0; a < na; ++a)
                ga[a] = trialDOFs.getGradient(ip, a);
              if constexpr (!SharedTest)
              {
                for (Index b = 0; b < nb; ++b)
                  testGradients[b] = testDOFs.getGradient(ip, b);
              }
              for (Index a = 0; a < na; ++a)
              {
                // m(t, J, s) = sum_L A(t, J, s, L) d_L phi_a
                Real m[D * D * D];
                for (Index t = 0; t < d; ++t)
                {
                  for (Index J = 0; J < d; ++J)
                  {
                    for (Index s = 0; s < d; ++s)
                    {
                      const Real* const A = elasticity + t * Row +
                        Rodin::Kokkos::Variational::getElasticityIndex(J, s, 0);
                      Real v = 0;
                      for (Index L = 0; L < d; ++L)
                        v += A[L] * ga[a](L);
                      m[(t * D + J) * D + s] = v;
                    }
                  }
                }
                for (Index b = 0; b < nb; ++b)
                {
                  for (Index t = 0; t < d; ++t)
                  {
                    for (Index s = 0; s < d; ++s)
                    {
                      Real v = 0;
                      for (Index J = 0; J < d; ++J)
                        v += gb[b](J) * m[(t * D + J) * D + s];
                      local[(b * d + t) * ntr + a * d + s] += v;
                    }
                  }
                }
              }
            }
          }
          const size_t base = offset + offsets(p);
          for (Index te = 0; te < nte; ++te)
          {
            const Index row = testIndices[te / d] + (te % d) * testDOFs.getStride();
            for (Index tr = 0; tr < ntr; ++tr)
            {
              const size_t e = base + size_t(te * ntr + tr) * spacing;
              const Real v = sign * local[te * ntr + tr];
              if (accumulate)
                values(e) += v;
              else
                values(e) = v;
              if (index)
              {
                rows(e) = row;
                cols(e) = trialIndices[tr / d] + (tr % d) * trialDOFs.getStride();
              }
            }
          }
        }
      };

      /**
       * @brief Kernel of integrateTeams(), the local matrix of one cell per
       * team.
       */
      template <Index Vertices>
      struct TeamKernel
      {
        /// @brief Integration point at a quadrature node of the cell.
        using Point = Kokkos::Variational::CellIntegrationPointView;

        /// @brief Device vector of the basis gradients.
        using Vector = Kokkos::Geometry::Vector;

        /// @brief Kokkos execution space of the mesh.
        using ExecutionSpace = typename MeshType::ExecutionSpace;
        // The register bound keeps enough threads for one pass over the
        // quadrature, at the price of a few spills.
        /// @brief Team policy, compiled for at most TeamThreads threads per team.
        using Policy = ::Kokkos::TeamPolicy<ExecutionSpace, ::Kokkos::IndexType<Index>,
          ::Kokkos::LaunchBounds<TeamThreads, 1>>;

        /// @brief Team handle of the policy.
        using Member = typename Policy::member_type;

        /// @brief Device degrees of freedom of the displacement space.
        using StateDOFsType =
          std::decay_t<decltype(std::declval<const StateViewType&>().getDOFs())>;

        /// @brief Maximum number of scalar trial degrees of freedom of a cell.
        static constexpr Index TrialCapacity = TrialDOFsType::getCapacity(Vertices);

        /// @brief Maximum number of scalar test degrees of freedom of a cell.
        static constexpr Index TestCapacity = TestDOFsType::getCapacity(Vertices);

        /// @brief Stride of the indices of an elasticity tensor.
        static constexpr Index D = Kokkos::Variational::ElasticityStride;

        /// @brief Number of entries of a row of an elasticity tensor.
        static constexpr Index Row = Kokkos::Variational::ElasticityRow;

        /// @brief Number of entries of a displacement gradient.
        static constexpr Index Square = D * D;

        /// @brief Number of entries of an elasticity tensor.
        static constexpr Index Tensor = D * Row;
        // Spaces of one type share their basis gradients.
        /// @brief Whether the test space shares the basis gradients of the trial space.
        static constexpr bool SharedTest = std::is_same_v<TrialDOFsType, TestDOFsType>;

        /**
         * @brief Whether the displacement space shares the basis gradients of the
         * trial space.
         */
        static constexpr bool SharedState =
          std::is_same_v<TrialDOFsType, StateDOFsType>;

        /**
         * @brief Number of test gradients stored per point, zero when the test space
         * shares the trial gradients.
         */
        static constexpr Index TestStorage = SharedTest ? 0 : TestCapacity;

        /**
         * @brief Bytes of team scratch memory per quadrature point, for the
         * integration point, the displacement gradient, the elasticity tensor and the
         * gradients.
         */
        static constexpr size_t PointBytes = sizeof(Point) +
          (Square + Tensor) * sizeof(Real) +
          (TrialCapacity + TestStorage) * sizeof(Vector);
        // Groups that do not fit TeamScratch go to the slower scratch level.
        /// @brief Number of quadrature points whose values fit TeamScratch.
        static constexpr Index Fit = TeamScratch / PointBytes;

        /// @brief Number of quadrature points of a group.
        static constexpr Index P = Fit < TeamMinimumPoints ? TeamSlowPoints
          : Fit > TeamPoints                               ? TeamPoints
                                                           : Fit;

        /// @brief Number of test functions of the block of a thread.
        static constexpr Index E = TeamPairs;

        /// @brief Alignment of the arrays in team scratch memory.
        static constexpr size_t Alignment =
          std::max({alignof(Point), alignof(Vector), alignof(Real)});

        /// @brief Device view of the mesh.
        ::Rodin::Kokkos::View<::Rodin::Geometry::MeshBase> view;

        /// @brief Quadrature tables of the integrated polytopes.
        QuadratureType quadrature;

        /// @brief Selected attributes; empty selects every polytope of the region.
        typename PolytopesType::AttributesType attributes;

        /// @brief Position of the first entry of every polytope, relative to offset.
        ::Kokkos::View<Index*, MemorySpace> offsets;

        /// @brief Distance between consecutive entries of one polytope.
        size_t spacing;

        /// @brief Integration region.
        Geometry::Region region;

        /// @brief Dimension of the integrated polytopes.
        Index dimension;

        /// @brief Device degrees of freedom of the trial space.
        TrialDOFsType trialDOFs;

        /// @brief Device degrees of freedom of the test space.
        TestDOFsType testDOFs;

        /// @brief Vector dimension of the trial and test spaces.
        Index vdim;

        /// @brief Device coefficients of the current displacement.
        StateViewType state;

        /// @brief Device evaluation of the hyperelastic law.
        LawViewType law;

        /// @brief Entry values.
        ::Kokkos::View<Real*, MemorySpace> values;

        /// @brief Position of the first entry of the integration.
        size_t offset;

        /// @brief Factor of the contributions.
        Real sign;

        /**
         * @brief Whether the contributions are added to the values instead of
         * replacing them.
         */
        bool accumulate;

        /// @brief Whether the row and column indices are written.
        bool index;

        /// @brief Row indices, test degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> rows;

        /// @brief Column indices, trial degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> cols;

        /// @brief Team scratch memory level of the groups of points.
        int level;

        /**
         * @brief Integrates the cell of the league rank of the team and writes
         * the entries of its local matrix.
         * @param team Team handle, whose league rank is the index of the cell.
         */
        KOKKOS_INLINE_FUNCTION void operator()(const Member& team) const
        {
          const Index p = team.league_rank();
          const auto polytope = view.getPolytope(dimension, p);
          if (!Rodin::Kokkos::Geometry::isIntegrated(
                view, region, polytope, attributes))
            return;
          KOKKOS_ASSERT(polytope.getVertices().size() <= Vertices);
          const auto trialIndices = trialDOFs.bind(polytope);
          const auto testIndices = testDOFs.bind(polytope);
          const auto& stateDOFs = state.getDOFs();
          const auto& data = state.getData();
          const auto stateIndices = stateDOFs.bind(polytope);
          const Index ns = stateIndices.size();
          const Index na = trialIndices.size();
          const Index nb = testIndices.size();
          const Index ntr = na * vdim;
          const Index g = static_cast<Index>(polytope.getGeometry());
          const Index rank = team.team_rank();
          const Index threads = team.team_size();
          auto& memory = team.team_scratch(level);
          auto* const points =
            static_cast<Point*>(memory.get_shmem_aligned(P * sizeof(Point), Alignment));
          auto* const jacobians = static_cast<Real*>(
            memory.get_shmem_aligned(Square * P * sizeof(Real), Alignment));
          auto* const tensors = static_cast<Real*>(
            memory.get_shmem_aligned(Tensor * P * sizeof(Real), Alignment));
          auto* const ga = static_cast<Vector*>(
            memory.get_shmem_aligned(P * TrialCapacity * sizeof(Vector), Alignment));
          Vector* gb = ga;
          if (!SharedTest)
          {
            gb = static_cast<Vector*>(
              memory.get_shmem_aligned(P * TestCapacity * sizeof(Vector), Alignment));
          }
          // A slot is a trial function and a block of E test functions.
          const Index slots = na * ((nb + E - 1) / E);
          const Index begin = quadrature.begin(g);
          const Index end = quadrature.end(g);
          const size_t base = offset + offsets(p);
          // Groups of balanced sizes, at most P points each.
          const Index groups = (end - begin + P - 1) / P;
          const Index size = groups > 0 ? (end - begin + groups - 1) / groups : 0;
          for (Index first = 0; first < slots; first += threads)
          {
            const Index slot = first + rank;
            const Index a = slot % na;
            const Index b0 = (slot / na) * E;
            Real local[E][D][D] = {};
            for (Index q0 = begin; q0 < end; q0 += size)
            {
              const Index count = end - q0 < size ? end - q0 : size;
              // A single group keeps its values for the later passes.
              if (first == 0 || groups > 1)
              {
                // The values of the previous group are no longer read.
                team.team_barrier();
                for (Index c = rank; c < count; c += threads)
                {
                  new (points + c)
                    Point(polytope, quadrature.getReference(polytope, q0 + c),
                      Rodin::Kokkos::Variational::DynamicGeometry{});
                }
                team.team_barrier();
                for (Index i = rank; i < count * na; i += threads)
                {
                  const Index c = i / na;
                  const Index a = i - c * na;
                  ga[c * TrialCapacity + a] = trialDOFs.getGradient(points[c], a);
                }
                if (!SharedTest)
                {
                  for (Index i = rank; i < count * nb; i += threads)
                  {
                    const Index c = i / nb;
                    const Index b = i - c * nb;
                    gb[c * TestCapacity + b] = testDOFs.getGradient(points[c], b);
                  }
                }
                // Each row of a displacement gradient sums the basis functions
                // of the state in registers, after the trial gradients when the
                // state shares them.
                const auto sum = [&](Index i) {
                  const Index c = i / vdim;
                  const Index r = i - c * vdim;
                  Real row[D] = {};
                  for (Index q = 0; q < ns; ++q)
                  {
                    Vector gradient;
                    if (SharedState)
                      gradient = ga[c * TrialCapacity + q];
                    else
                      gradient = stateDOFs.getGradient(points[c], q);
                    const Real value =
                      data(stateIndices[q] + r * stateDOFs.getStride());
                    RODIN_KOKKOS_UNROLL
                    for (Index k = 0; k < D; ++k)
                    {
                      if (k < vdim)
                        row[k] += gradient(k) * value;
                    }
                  }
                  RODIN_KOKKOS_UNROLL
                  for (Index k = 0; k < D; ++k)
                  {
                    if (k < vdim)
                      jacobians[c * Square + r * vdim + k] = row[k];
                  }
                };
                if (!SharedState)
                {
                  for (Index i = rank; i < count * vdim; i += threads)
                    sum(i);
                }
                team.team_barrier();
                if (SharedState)
                {
                  for (Index i = rank; i < count * vdim; i += threads)
                    sum(i);
                  team.team_barrier();
                }
                // Each row of an elasticity tensor rebuilds the kinematics of
                // its point.
                for (Index i = rank; i < count * vdim; i += threads)
                {
                  const Index c = i / vdim;
                  const Index t = i - c * vdim;
                  Kokkos::Geometry::Matrix h(vdim, vdim);
                  for (Index r = 0; r < vdim; ++r)
                  {
                    for (Index k = 0; k < vdim; ++k)
                      h(r, k) = jacobians[c * Square + r * vdim + k];
                  }
                  const Real wdet =
                    quadrature.getWeight(q0 + c) * points[c].getDistortion();
                  law.getElasticity(
                    law.getPoint(h), t, wdet, tensors + c * Tensor + t * Row);
                }
                team.team_barrier();
              }
              if (slot < slots)
              {
                for (Index c = 0; c < count; ++c)
                {
                  Real alpha[D] = {};
                  {
                    const Vector& gradient = ga[c * TrialCapacity + a];
                    RODIN_KOKKOS_UNROLL
                    for (Index L = 0; L < D; ++L)
                    {
                      if (L < vdim)
                        alpha[L] = gradient(L);
                    }
                  }
                  Real beta[E][D] = {};
                  RODIN_KOKKOS_UNROLL
                  for (Index j = 0; j < E; ++j)
                  {
                    if (b0 + j < nb)
                    {
                      const Vector& gradient = gb[c * TestCapacity + b0 + j];
                      RODIN_KOKKOS_UNROLL
                      for (Index J = 0; J < D; ++J)
                      {
                        if (J < vdim)
                          beta[j][J] = gradient(J);
                      }
                    }
                  }
                  const Real* const A = tensors + c * Tensor;
                  // Row t of the tensor contracted with the trial gradient,
                  // shared by the block. Unused components are zero.
                  RODIN_KOKKOS_UNROLL
                  for (Index t = 0; t < D; ++t)
                  {
                    if (t < vdim)
                    {
                      Real m[D][D] = {};
                      RODIN_KOKKOS_UNROLL
                      for (Index J = 0; J < D; ++J)
                      {
                        RODIN_KOKKOS_UNROLL
                        for (Index s = 0; s < D; ++s)
                        {
                          const Real* const AJ = A + t * Row +
                            Rodin::Kokkos::Variational::getElasticityIndex(J, s, 0);
                          RODIN_KOKKOS_UNROLL
                          for (Index L = 0; L < D; ++L)
                          {
                            if (J < vdim && s < vdim && L < vdim)
                              m[J][s] += AJ[L] * alpha[L];
                          }
                        }
                      }
                      RODIN_KOKKOS_UNROLL
                      for (Index j = 0; j < E; ++j)
                      {
                        RODIN_KOKKOS_UNROLL
                        for (Index J = 0; J < D; ++J)
                        {
                          RODIN_KOKKOS_UNROLL
                          for (Index s = 0; s < D; ++s)
                            local[j][t][s] += beta[j][J] * m[J][s];
                        }
                      }
                    }
                  }
                }
              }
            }
            RODIN_KOKKOS_UNROLL
            for (Index j = 0; j < E; ++j)
            {
              const Index b = b0 + j;
              if (slot >= slots || b >= nb)
                continue;
              RODIN_KOKKOS_UNROLL
              for (Index t = 0; t < D; ++t)
              {
                RODIN_KOKKOS_UNROLL
                for (Index s = 0; s < D; ++s)
                {
                  if (t >= vdim || s >= vdim)
                    continue;
                  const size_t e =
                    base + size_t((b * vdim + t) * ntr + a * vdim + s) * spacing;
                  const Real v = sign * local[j][t][s];
                  if (accumulate)
                    values(e) += v;
                  else
                    values(e) = v;
                  if (index)
                  {
                    rows(e) = testIndices[b] + t * testDOFs.getStride();
                    cols(e) = trialIndices[a] + s * trialDOFs.getStride();
                  }
                }
              }
            }
          }
        }
      };

      /**
       * @brief Closed form kernel of integratePolytopes() for the Neo-Hookean
       * law, the local matrix of one cell per thread.
       *
       * Contracting the elasticity tensor with the basis gradients leaves
       * products of @f$ \nabla \phi @f$ and of the pullbacks
       * @f$ F^{-T} \nabla \phi @f$, cheaper than the tensor.
       */
      template <Index Vertices, class Shape>
      struct NeoHookeanPolytopeKernel
      {
        /// @brief Maximum number of scalar trial degrees of freedom of a cell.
        static constexpr Index TrialCapacity = TrialDOFsType::getCapacity(Vertices);

        /// @brief Maximum number of scalar test degrees of freedom of a cell.
        static constexpr Index TestCapacity = TestDOFsType::getCapacity(Vertices);

        /// @brief Device vector of the basis gradients.
        using Vector = Kokkos::Geometry::Vector;

        /// @brief Whether the test space shares the basis gradients of the trial space.
        static constexpr bool SharedTest = std::is_same_v<TrialDOFsType, TestDOFsType>;

        /// @brief Number of test gradients stored, one unused when they are shared.
        static constexpr Index TestStorage = SharedTest ? 1 : TestCapacity;

        /// @brief Device view of the mesh.
        ::Rodin::Kokkos::View<::Rodin::Geometry::MeshBase> view;

        /// @brief Quadrature tables of the integrated polytopes.
        QuadratureType quadrature;

        /// @brief Selected attributes; empty selects every polytope of the region.
        typename PolytopesType::AttributesType attributes;

        /// @brief Position of the first entry of every polytope, relative to offset.
        ::Kokkos::View<Index*, MemorySpace> offsets;

        /// @brief Distance between consecutive entries of one polytope.
        size_t spacing;

        /// @brief Integration region.
        Geometry::Region region;

        /// @brief Dimension of the integrated polytopes.
        Index dimension;

        /// @brief Device degrees of freedom of the trial space.
        TrialDOFsType trialDOFs;

        /// @brief Device degrees of freedom of the test space.
        TestDOFsType testDOFs;

        /// @brief Vector dimension of the trial and test spaces.
        Index vdim;

        /// @brief Device coefficients of the current displacement.
        StateViewType state;

        /// @brief Device evaluation of the Neo-Hookean law.
        LawViewType law;

        /// @brief Entry values.
        ::Kokkos::View<Real*, MemorySpace> values;

        /// @brief Position of the first entry of the integration.
        size_t offset;

        /// @brief Factor of the contributions.
        Real sign;

        /**
         * @brief Whether the contributions are added to the values instead of
         * replacing them.
         */
        bool accumulate;

        /// @brief Whether the row and column indices are written.
        bool index;

        /// @brief Row indices, test degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> rows;

        /// @brief Column indices, trial degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> cols;

        /**
         * @brief Integrates one cell and writes the entries of its local matrix.
         * @param p Index of the cell among the polytopes of the integrated
         * dimension.
         */
        KOKKOS_INLINE_FUNCTION void operator()(Index p) const
        {
          const auto polytope = view.getPolytope(dimension, p);
          if (!Rodin::Kokkos::Geometry::isIntegrated(
                view, region, polytope, attributes))
            return;
          const Index d = Rodin::Kokkos::Variational::getKernelDimension<Shape>(vdim);
          KOKKOS_ASSERT(polytope.getVertices().size() <= Vertices);
          const auto trialIndices = trialDOFs.bind(polytope);
          const auto testIndices = testDOFs.bind(polytope);
          const Index na = trialIndices.size();
          const Index nb = testIndices.size();
          const Index ntr = na * d;
          const Index nte = nb * d;
          const Index g = static_cast<Index>(polytope.getGeometry());
          ::Kokkos::Array<Real,
            TrialCapacity * RODIN_MAXIMAL_SPACE_DIMENSION * TestCapacity *
              RODIN_MAXIMAL_SPACE_DIMENSION>
            local{};
          Vector ga[TrialCapacity];
          Vector aa[TrialCapacity];
          Vector testGradients[TestStorage];
          Vector testPullbacks[TestStorage];
          const Vector* const gb = SharedTest ? ga : testGradients;
          const Vector* const ab = SharedTest ? aa : testPullbacks;
          const Index begin = quadrature.begin(g);
          const Index end = quadrature.end(g);
          if (begin < end)
          {
            Rodin::Kokkos::Variational::CellIntegrationPointView ip(
              polytope, quadrature.getReference(polytope, begin), Shape{});
            for (Index q = begin; q < end; ++q)
            {
              // A simplex keeps its Jacobian and P1 gradients.
              if (q > begin)
              {
                ip.setPoint(quadrature.getReference(polytope, q), Shape{});
              }
              const Real wdet = quadrature.getWeight(q) * ip.getDistortion();
              const Rodin::Kokkos::Variational::NeoHookeanPoint point(
                state.interpolateJacobian(ip));
              for (Index a = 0; a < na; ++a)
              {
                ga[a] = trialDOFs.getGradient(ip, a);
                aa[a] = point.pullBack(ga[a]);
              }
              if constexpr (!SharedTest)
              {
                for (Index b = 0; b < nb; ++b)
                {
                  testGradients[b] = testDOFs.getGradient(ip, b);
                  testPullbacks[b] = point.pullBack(testGradients[b]);
                }
              }
              const Real c1 = wdet * law.mu;
              const Real c2 = wdet * law.lambda;
              const Real c3 = wdet * (law.mu - law.lambda * point.logJ);
              for (Index b = 0; b < nb; ++b)
              {
                for (Index a = 0; a < na; ++a)
                {
                  const Real shear = c1 * Rodin::Kokkos::Variational::dot(ga[a], gb[b]);
                  for (Index c = 0; c < d; ++c)
                  {
                    for (Index s = 0; s < d; ++s)
                    {
                      Real v = c2 * aa[a](s) * ab[b](c) + c3 * aa[a](c) * ab[b](s);
                      if (c == s)
                        v += shear;
                      local[(b * d + c) * ntr + a * d + s] += v;
                    }
                  }
                }
              }
            }
          }
          const size_t base = offset + offsets(p);
          for (Index te = 0; te < nte; ++te)
          {
            const Index row = testIndices[te / d] + (te % d) * testDOFs.getStride();
            for (Index tr = 0; tr < ntr; ++tr)
            {
              const size_t e = base + size_t(te * ntr + tr) * spacing;
              const Real v = sign * local[te * ntr + tr];
              if (accumulate)
                values(e) += v;
              else
                values(e) = v;
              if (index)
              {
                rows(e) = row;
                cols(e) = trialIndices[tr / d] + (tr % d) * trialDOFs.getStride();
              }
            }
          }
        }
      };

      /**
       * @brief Closed form kernel of integrateTeams() for the Neo-Hookean law,
       * the local matrix of one cell per team.
       */
      template <Index Vertices>
      struct NeoHookeanTeamKernel
      {
        /// @brief Integration point at a quadrature node of the cell.
        using Point = Kokkos::Variational::CellIntegrationPointView;

        /// @brief Neo-Hookean kinematics at a quadrature point.
        using Kinematics = Kokkos::Variational::NeoHookeanPoint;

        /// @brief Device vector of the basis gradients.
        using Vector = Kokkos::Geometry::Vector;

        /// @brief Kokkos execution space of the mesh.
        using ExecutionSpace = typename MeshType::ExecutionSpace;
        // The register bound keeps enough threads for one pass over the
        // quadrature, at the price of a few spills.
        /// @brief Team policy, compiled for at most TeamThreads threads per team.
        using Policy = ::Kokkos::TeamPolicy<ExecutionSpace, ::Kokkos::IndexType<Index>,
          ::Kokkos::LaunchBounds<TeamThreads, 1>>;

        /// @brief Team handle of the policy.
        using Member = typename Policy::member_type;

        /// @brief Device degrees of freedom of the displacement space.
        using StateDOFsType =
          std::decay_t<decltype(std::declval<const StateViewType&>().getDOFs())>;

        /// @brief Maximum number of scalar trial degrees of freedom of a cell.
        static constexpr Index TrialCapacity = TrialDOFsType::getCapacity(Vertices);

        /// @brief Maximum number of scalar test degrees of freedom of a cell.
        static constexpr Index TestCapacity = TestDOFsType::getCapacity(Vertices);

        /// @brief Maximal space dimension, which bounds the vector dimension.
        static constexpr Index D = RODIN_MAXIMAL_SPACE_DIMENSION;

        /// @brief Number of entries of a displacement gradient.
        static constexpr Index Square = D * D;
        // Spaces of one type share their basis gradients.
        /// @brief Whether the test space shares the basis gradients of the trial space.
        static constexpr bool SharedTest = std::is_same_v<TrialDOFsType, TestDOFsType>;

        /**
         * @brief Whether the displacement space shares the basis gradients of the
         * trial space.
         */
        static constexpr bool SharedState =
          std::is_same_v<TrialDOFsType, StateDOFsType>;

        /**
         * @brief Number of test gradients stored per point, zero when the test space
         * shares the trial gradients.
         */
        static constexpr Index TestStorage = SharedTest ? 0 : TestCapacity;

        /**
         * @brief Bytes of team scratch memory per quadrature point, for the
         * integration point, the kinematics, the coefficients, the displacement
         * gradient, the gradients and the pullbacks.
         */
        static constexpr size_t PointBytes = sizeof(Point) + sizeof(Kinematics) +
          (3 + Square) * sizeof(Real) +
          2 * (TrialCapacity + TestStorage) * sizeof(Vector);
        // Groups that do not fit TeamScratch go to the slower scratch level.
        /// @brief Number of quadrature points whose values fit TeamScratch.
        static constexpr Index Fit = TeamScratch / PointBytes;

        /// @brief Number of quadrature points of a group.
        static constexpr Index P = Fit < TeamMinimumPoints ? TeamSlowPoints
          : Fit > TeamPoints                               ? TeamPoints
                                                           : Fit;

        /// @brief Number of test functions of the block of a thread.
        static constexpr Index E = TeamPairs;

        /// @brief Alignment of the arrays in team scratch memory.
        static constexpr size_t Alignment = std::max(
          {alignof(Point), alignof(Kinematics), alignof(Vector), alignof(Real)});

        /// @brief Device view of the mesh.
        ::Rodin::Kokkos::View<::Rodin::Geometry::MeshBase> view;

        /// @brief Quadrature tables of the integrated polytopes.
        QuadratureType quadrature;

        /// @brief Selected attributes; empty selects every polytope of the region.
        typename PolytopesType::AttributesType attributes;

        /// @brief Position of the first entry of every polytope, relative to offset.
        ::Kokkos::View<Index*, MemorySpace> offsets;

        /// @brief Distance between consecutive entries of one polytope.
        size_t spacing;

        /// @brief Integration region.
        Geometry::Region region;

        /// @brief Dimension of the integrated polytopes.
        Index dimension;

        /// @brief Device degrees of freedom of the trial space.
        TrialDOFsType trialDOFs;

        /// @brief Device degrees of freedom of the test space.
        TestDOFsType testDOFs;

        /// @brief Vector dimension of the trial and test spaces.
        Index vdim;

        /// @brief Device coefficients of the current displacement.
        StateViewType state;

        /// @brief Device evaluation of the Neo-Hookean law.
        LawViewType law;

        /// @brief Entry values.
        ::Kokkos::View<Real*, MemorySpace> values;

        /// @brief Position of the first entry of the integration.
        size_t offset;

        /// @brief Factor of the contributions.
        Real sign;

        /**
         * @brief Whether the contributions are added to the values instead of
         * replacing them.
         */
        bool accumulate;

        /// @brief Whether the row and column indices are written.
        bool index;

        /// @brief Row indices, test degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> rows;

        /// @brief Column indices, trial degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> cols;

        /// @brief Team scratch memory level of the groups of points.
        int level;

        /**
         * @brief Integrates the cell of the league rank of the team and writes
         * the entries of its local matrix.
         * @param team Team handle, whose league rank is the index of the cell.
         */
        KOKKOS_INLINE_FUNCTION void operator()(const Member& team) const
        {
          const Index p = team.league_rank();
          const auto polytope = view.getPolytope(dimension, p);
          if (!Rodin::Kokkos::Geometry::isIntegrated(
                view, region, polytope, attributes))
            return;
          KOKKOS_ASSERT(polytope.getVertices().size() <= Vertices);
          const auto trialIndices = trialDOFs.bind(polytope);
          const auto testIndices = testDOFs.bind(polytope);
          const auto& stateDOFs = state.getDOFs();
          const auto& data = state.getData();
          const auto stateIndices = stateDOFs.bind(polytope);
          const Index ns = stateIndices.size();
          const Index na = trialIndices.size();
          const Index nb = testIndices.size();
          const Index ntr = na * vdim;
          const Index g = static_cast<Index>(polytope.getGeometry());
          const Index rank = team.team_rank();
          const Index threads = team.team_size();
          auto& memory = team.team_scratch(level);
          auto* const points =
            static_cast<Point*>(memory.get_shmem_aligned(P * sizeof(Point), Alignment));
          auto* const kinematics = static_cast<Kinematics*>(
            memory.get_shmem_aligned(P * sizeof(Kinematics), Alignment));
          auto* const coefficients = static_cast<Real*>(
            memory.get_shmem_aligned(3 * P * sizeof(Real), Alignment));
          auto* const jacobians = static_cast<Real*>(
            memory.get_shmem_aligned(Square * P * sizeof(Real), Alignment));
          auto* const ga = static_cast<Vector*>(
            memory.get_shmem_aligned(P * TrialCapacity * sizeof(Vector), Alignment));
          auto* const aa = static_cast<Vector*>(
            memory.get_shmem_aligned(P * TrialCapacity * sizeof(Vector), Alignment));
          Vector* gb = ga;
          Vector* ab = aa;
          if (!SharedTest)
          {
            gb = static_cast<Vector*>(
              memory.get_shmem_aligned(P * TestCapacity * sizeof(Vector), Alignment));
            ab = static_cast<Vector*>(
              memory.get_shmem_aligned(P * TestCapacity * sizeof(Vector), Alignment));
          }
          // A slot is a trial function and a block of E test functions.
          const Index slots = na * ((nb + E - 1) / E);
          const Index begin = quadrature.begin(g);
          const Index end = quadrature.end(g);
          const size_t base = offset + offsets(p);
          // Groups of balanced sizes, at most P points each.
          const Index groups = (end - begin + P - 1) / P;
          const Index size = groups > 0 ? (end - begin + groups - 1) / groups : 0;
          for (Index first = 0; first < slots; first += threads)
          {
            const Index slot = first + rank;
            const Index a = slot % na;
            const Index b0 = (slot / na) * E;
            Real local[E][D][D] = {};
            for (Index q0 = begin; q0 < end; q0 += size)
            {
              const Index count = end - q0 < size ? end - q0 : size;
              // A single group keeps its values for the later passes.
              if (first == 0 || groups > 1)
              {
                // The values of the previous group are no longer read.
                team.team_barrier();
                for (Index c = rank; c < count; c += threads)
                {
                  new (points + c)
                    Point(polytope, quadrature.getReference(polytope, q0 + c),
                      Rodin::Kokkos::Variational::DynamicGeometry{});
                }
                team.team_barrier();
                for (Index i = rank; i < count * na; i += threads)
                {
                  const Index c = i / na;
                  const Index a = i - c * na;
                  ga[c * TrialCapacity + a] = trialDOFs.getGradient(points[c], a);
                }
                if (!SharedTest)
                {
                  for (Index i = rank; i < count * nb; i += threads)
                  {
                    const Index c = i / nb;
                    const Index b = i - c * nb;
                    gb[c * TestCapacity + b] = testDOFs.getGradient(points[c], b);
                  }
                }
                // Each row of a displacement gradient sums the basis functions
                // of the state in registers, after the trial gradients when the
                // state shares them.
                const auto sum = [&](Index i) {
                  const Index c = i / vdim;
                  const Index r = i - c * vdim;
                  Real row[D] = {};
                  for (Index q = 0; q < ns; ++q)
                  {
                    Vector gradient;
                    if (SharedState)
                      gradient = ga[c * TrialCapacity + q];
                    else
                      gradient = stateDOFs.getGradient(points[c], q);
                    const Real value =
                      data(stateIndices[q] + r * stateDOFs.getStride());
                    RODIN_KOKKOS_UNROLL
                    for (Index k = 0; k < D; ++k)
                    {
                      if (k < vdim)
                        row[k] += gradient(k) * value;
                    }
                  }
                  RODIN_KOKKOS_UNROLL
                  for (Index k = 0; k < D; ++k)
                  {
                    if (k < vdim)
                      jacobians[c * Square + r * vdim + k] = row[k];
                  }
                };
                if (!SharedState)
                {
                  for (Index i = rank; i < count * vdim; i += threads)
                    sum(i);
                }
                team.team_barrier();
                if (SharedState)
                {
                  for (Index i = rank; i < count * vdim; i += threads)
                    sum(i);
                  team.team_barrier();
                }
                for (Index c = rank; c < count; c += threads)
                {
                  Kokkos::Geometry::Matrix h(vdim, vdim);
                  for (Index r = 0; r < vdim; ++r)
                  {
                    for (Index k = 0; k < vdim; ++k)
                      h(r, k) = jacobians[c * Square + r * vdim + k];
                  }
                  new (kinematics + c) Kinematics(h);
                  const Real wdet =
                    quadrature.getWeight(q0 + c) * points[c].getDistortion();
                  coefficients[3 * c] = wdet * law.mu;
                  coefficients[3 * c + 1] = wdet * law.lambda;
                  coefficients[3 * c + 2] =
                    wdet * (law.mu - law.lambda * kinematics[c].logJ);
                }
                team.team_barrier();
                for (Index i = rank; i < count * na; i += threads)
                {
                  const Index c = i / na;
                  const Index a = i - c * na;
                  aa[c * TrialCapacity + a] =
                    kinematics[c].pullBack(ga[c * TrialCapacity + a]);
                }
                if (!SharedTest)
                {
                  for (Index i = rank; i < count * nb; i += threads)
                  {
                    const Index c = i / nb;
                    const Index b = i - c * nb;
                    ab[c * TestCapacity + b] =
                      kinematics[c].pullBack(gb[c * TestCapacity + b]);
                  }
                }
                team.team_barrier();
              }
              if (slot < slots)
              {
                for (Index c = 0; c < count; ++c)
                {
                  // The products of the trial function, shared by the block.
                  Real va[D] = {};
                  Real ta[D] = {};
                  Real sa[D] = {};
                  {
                    const Vector& alpha = aa[c * TrialCapacity + a];
                    const Vector& gradient = ga[c * TrialCapacity + a];
                    const Real volume = coefficients[3 * c + 1];
                    const Real twist = coefficients[3 * c + 2];
                    const Real shear = coefficients[3 * c];
                    RODIN_KOKKOS_UNROLL
                    for (Index s = 0; s < D; ++s)
                    {
                      if (s < vdim)
                      {
                        va[s] = volume * alpha(s);
                        ta[s] = twist * alpha(s);
                        sa[s] = shear * gradient(s);
                      }
                    }
                  }
                  RODIN_KOKKOS_UNROLL
                  for (Index j = 0; j < E; ++j)
                  {
                    const Index b = b0 + j;
                    if (b < nb)
                    {
                      const Vector& beta = ab[c * TestCapacity + b];
                      const Vector& gradient = gb[c * TestCapacity + b];
                      Real bt[D] = {};
                      Real shear = 0;
                      RODIN_KOKKOS_UNROLL
                      for (Index t = 0; t < D; ++t)
                      {
                        if (t < vdim)
                        {
                          bt[t] = beta(t);
                          shear += sa[t] * gradient(t);
                        }
                      }
                      RODIN_KOKKOS_UNROLL
                      for (Index t = 0; t < D; ++t)
                      {
                        RODIN_KOKKOS_UNROLL
                        for (Index s = 0; s < D; ++s)
                          local[j][t][s] += va[s] * bt[t] + ta[t] * bt[s];
                        local[j][t][t] += shear;
                      }
                    }
                  }
                }
              }
            }
            RODIN_KOKKOS_UNROLL
            for (Index j = 0; j < E; ++j)
            {
              const Index b = b0 + j;
              if (slot >= slots || b >= nb)
                continue;
              RODIN_KOKKOS_UNROLL
              for (Index t = 0; t < D; ++t)
              {
                RODIN_KOKKOS_UNROLL
                for (Index s = 0; s < D; ++s)
                {
                  if (t >= vdim || s >= vdim)
                    continue;
                  const size_t e =
                    base + size_t((b * vdim + t) * ntr + a * vdim + s) * spacing;
                  const Real v = sign * local[j][t][s];
                  if (accumulate)
                    values(e) += v;
                  else
                    values(e) = v;
                  if (index)
                  {
                    rows(e) = testIndices[b] + t * testDOFs.getStride();
                    cols(e) = trialIndices[a] + s * trialDOFs.getStride();
                  }
                }
              }
            }
          }
        }
      };
  };

  /**
   * @brief Device residual of the internal virtual work of a hyperelastic
   * law of Kokkos::View.
   *
   * Represents
   * @f[
   *   \int_\Omega P(F(u)) : \nabla v \ dx
   * @f]
   * for vector device spaces, with the first Piola-Kirchhoff stress of the
   * device law. Unless set by setQuadratureOrder(), the quadrature order is
   * that of the host, @f$ 2 \max(k_v, k_u) @f$, except on simplices of
   * degree one, whose constant integrand takes a single point, as selected
   * by Kokkos::Variational::getConstitutiveOrder().
   */
  template <Kokkos::Variational::HyperElasticLaw Law,
    Kokkos::Variational::VectorSpace TestFES, Kokkos::Variational::VectorSpace StateFES,
    class Data>
  class InternalVirtualWorkResidual<Law, Variational::TestFunction<TestFES>,
    Variational::GridFunction<StateFES, Data>>
    final : public Kokkos::Variational::LinearFormIntegrator<
              Kokkos::Variational::Internal::BackendOf<TestFES>>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Constitutive law type.
      using LawType = Law;

      /// @brief Device law type.
      using LawViewType = ::Rodin::Kokkos::View<Law>;

      /// @brief Test function type.
      using TestType = Variational::TestFunction<TestFES>;

      /// @brief Current displacement state type.
      using StateType = Variational::GridFunction<StateFES, Data>;

      /// @brief Test finite element space type.
      using TestFESType = TestFES;

      /// @brief Displacement state finite element space type.
      using StateFESType = StateFES;

      /// @brief Kokkos integrator base.
      using Parent = Kokkos::Variational::LinearFormIntegrator<
        Kokkos::Variational::Internal::BackendOf<TestFES>>;

      /// @brief Bulk integration interface.
      using ViewParent = Kokkos::Variational::LinearFormIntegrator<
        Kokkos::Variational::Internal::BackendOf<TestFES>>;

      /// @brief Mesh type.
      using MeshType = typename TestFESType::MeshType;

      /// @brief Kokkos memory space.
      using MemorySpace = typename MeshType::MemorySpace;

      /// @brief Device degrees of freedom of the test space.
      using DOFsType = typename TestFESType::DOFsType;

      /// @brief Device quadrature tables.
      using QuadratureType = Kokkos::Variational::Quadrature<MeshType>;

      /// @brief Integrated polytopes.
      using PolytopesType = Assembly::Polytopes<MeshType>;

      /// @brief Device coefficients of the displacement.
      using StateViewType = Kokkos::Variational::GridFunctionView<StateFESType>;

      static_assert(std::is_trivially_copyable_v<LawViewType>);

      /**
       * @brief Constructs the residual at a displacement.
       * @param law Hyperelastic law.
       * @param v Test displacement.
       * @param displacement Current displacement.
       */
      InternalVirtualWorkResidual(
        const LawType& law, const TestType& v, const StateType& displacement)
        : Parent(v),
          m_law(law),
          m_test(v),
          m_displacement(displacement),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /// @brief Copy constructor. @param other Residual to copy.
      InternalVirtualWorkResidual(const InternalVirtualWorkResidual& other)
        : Parent(other),
          m_law(other.m_law),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_quadOrder(other.m_quadOrder)
      {}

      /// @brief Sets the displacement. @param gf Current displacement. @return Reference to this.
      InternalVirtualWorkResidual& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        return *this;
      }

      /// @brief Sets the quadrature order. @param order Order. @return Reference to this.
      InternalVirtualWorkResidual& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Unavailable on the device.
       * @param input Constitutive input, ignored.
       * @return Reference to this, not reached since the call raises.
       * @throws Alert::Exception Always.
       */
      InternalVirtualWorkResidual& setInput([[maybe_unused]] InputFunction input)
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Constitutive inputs are not available on Kokkos devices." << Alert::Raise;
        return *this;
      }

      /// @brief Gets the law. @return Hyperelastic law.
      const LawType& getLaw() const
      {
        return m_law;
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      const Geometry::Polytope& getPolytope() const override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @param polytope Polytope that would be integrated, ignored.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      InternalVirtualWorkResidual& setPolytope(
        [[maybe_unused]] const Geometry::Polytope& polytope) override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /**
       * @brief Unavailable; the integrator has no host evaluation.
       * @param local Local test index, ignored.
       * @return Never returns; the call aborts after raising.
       * @throws Alert::Exception Always.
       */
      Real integrate([[maybe_unused]] size_t local) override
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Kokkos integrals are evaluated on the device by Assembly::Kokkos."
          << Alert::Raise;
        std::abort();
      }

      /// @brief Gets the arrangement of the entries. @return Entry layout.
      Kokkos::Variational::Layout getLayout() const override
      {
        const auto& fes = m_test.get().getFiniteElementSpace();
        const auto& attributes = this->getAttributes();
        return {&fes.getMesh(), 0, static_cast<Index>(fes.getVectorDimension()),
          {attributes.begin(), attributes.end()}, this->getRegion(), 0,
          fes.getDOFsView().getStride(), 0,
          DOFsType::getCapacity(RODIN_MAXIMUM_POLYTOPE_VERTICES)};
      }

      /// @brief Locates the entries of every cell. @return Number of entries.
      size_t prepare() override
      {
        const auto& fes = m_test.get().getFiniteElementSpace();
        return m_polytopes.prepare(fes.getMesh(), this->getRegion(),
          this->getAttributes(), Kokkos::Variational::ConstantDOFs{}, 1,
          fes.getDOFsView(), fes.getVectorDimension(),
          [&](const Geometry::Polytope& polytope) { return getOrder(polytope); });
      }

      /// @brief Gets the spacing of the entries. @return Spacing of the last integration.
      size_t getSpacing() const override
      {
        return m_polytopes.getSpacing();
      }

      /**
       * @brief Integrates every cell on the device.
       * @param values Entry values, the entry of rank r being written at
       * offset + getEntryPosition(r, count, getSpacing()).
       * @param offset Position of the first entry.
       * @param sign Factor of the contributions.
       * @param accumulate Whether the contributions are added to the values
       * instead of replacing them.
       * @param indices Entry indices, test degrees of freedom, written as the
       * values unless empty.
       */
      void fill(const ::Kokkos::View<Real*, MemorySpace>& values, size_t offset,
        Real sign, bool accumulate,
        const ::Kokkos::View<Index*, MemorySpace>& indices) const override
      {
        const auto& fes = m_test.get().getFiniteElementSpace();
        const auto& displacement = m_displacement.get();
        const StateViewType state(
          displacement.getFiniteElementSpace(), displacement.getData());
        const LawViewType law = ::Rodin::Kokkos::View<Law>(m_law);
        const auto& mesh = fes.getMesh();
        const auto& quadrature = m_polytopes.getQuadrature();
        // Cells of one geometry take kernels of static dimensions.
        if (quadrature.visitStaticGeometry(mesh.getSpaceDimension(), [&](auto shape) {
              using Shape = decltype(shape);
              constexpr Index Vertices =
                Kokkos::Geometry::StaticBasis<Shape::Value>::Count;
              if constexpr (DOFsType::getCapacity(Vertices) <=
                Kokkos::Variational::IntegrationPointView::Capacity)
              {
                integratePolytopes<Vertices, Shape>(mesh, m_polytopes, fes.getDOFsView(),
                  fes.getVectorDimension(), state, law, values, offset, sign, accumulate,
                  indices);
                return true;
              }
              return false;
            }))
          return;
        const Index vertices = quadrature.getMaximumVertexCount();
        Kokkos::Variational::visitVertexCapacity(vertices, [&](auto n) {
          integratePolytopes<decltype(n)::value>(mesh, m_polytopes, fes.getDOFsView(),
            fes.getVectorDimension(), state, law, values, offset, sign, accumulate,
            indices);
          return true;
        });
      }

      /// @brief Gets the integration region. @return Cells.
      Geometry::Region getRegion() const override
      {
        return Geometry::Region::Cells;
      }

      /// @brief Copies the integrator. @return Heap allocated copy.
      InternalVirtualWorkResidual* copy() const noexcept override
      {
        return new InternalVirtualWorkResidual(*this);
      }

      /**
       * @brief Integrates the cells of at most Vertices vertices.
       * @tparam Vertices Maximum vertex count of the cells.
       * @tparam Shape Geometry tag of the cells, static when they all have
       * one geometry.
       * @param mesh Mesh of the spaces.
       * @param polytopes Integrated polytopes, located by prepare().
       * @param dofs Device degrees of freedom of the test space.
       * @param vdim Vector dimension of the test space.
       * @param state Device coefficients of the current displacement.
       * @param law Device evaluation of the hyperelastic law.
       * @param values Entry values.
       * @param offset Position of the first entry.
       * @param sign Factor of the contributions.
       * @param accumulate Whether the contributions are added to the values instead
       * of replacing them.
       * @param indices Entry indices, test degrees of freedom, written as the values
       * unless empty.
       *
       * Local index a * vdim + c is component c of the scalar degree of
       * freedom a.
       */
      template <Index Vertices, class Shape = Kokkos::Variational::DynamicGeometry>
      static void integratePolytopes(const MeshType& mesh, const PolytopesType& polytopes,
        const DOFsType& dofs, Index vdim, const StateViewType& state,
        const LawViewType& law, const ::Kokkos::View<Real*, MemorySpace>& values,
        size_t offset, Real sign, bool accumulate,
        const ::Kokkos::View<Index*, MemorySpace>& indices)
      {
        const auto& execution = mesh.getContext().getExecutionSpace();
        const PolytopeKernel<Vertices, Shape> kernel{mesh.getView(),
          polytopes.getQuadrature(), polytopes.getAttributes(), polytopes.getOffsets(),
          polytopes.getSpacing(), polytopes.getRegion(), polytopes.getDimension(), dofs,
          vdim, state, law, values, offset, sign, accumulate, indices.extent(0) > 0,
          indices};
        ::Kokkos::parallel_for("Rodin hyperelastic law residual integration",
          QuadratureType::policy(execution, polytopes.getPolytopeCount()), kernel);
      }

    private:
      /**
       * @brief Selects the quadrature order of a cell.
       * @param polytope Mesh cell.
       * @return The order set by setQuadratureOrder(), otherwise that of
       * Kokkos::Variational::getConstitutiveOrder() for the largest
       * polynomial order of the operators on @p polytope.
       */
      size_t getOrder(const Geometry::Polytope& polytope) const
      {
        if (m_quadOrder > 0)
          return m_quadOrder;
        const auto testOrder = m_test.get().getOrder(polytope);
        const auto stateOrder = m_displacement.get().getOrder(polytope);
        if (!testOrder || !stateOrder)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "No automatic constitutive quadrature order is established. "
            << "Specify it with setQuadratureOrder()." << Alert::Raise;
        }
        return Kokkos::Variational::getConstitutiveOrder(
          polytope, std::max(*testOrder, *stateOrder));
      }

      /**
       * @brief Checks that the test and displacement spaces are vector spaces
       * of the space dimension on one mesh of full dimension.
       * @param displacement Displacement grid function.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& testfes = m_test.get().getFiniteElementSpace();
        const auto& statefes = displacement.getFiniteElementSpace();
        const size_t d = testfes.getMesh().getSpaceDimension();
        if (&statefes.getMesh() != &testfes.getMesh() ||
          testfes.getVectorDimension() != d || statefes.getVectorDimension() != d ||
          testfes.getMesh().getDimension() != d)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Kokkos hyperelastic residuals require displacement spaces of the "
            << "space dimension on one mesh of full dimension." << Alert::Raise;
        }
      }

      LawType m_law;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      size_t m_quadOrder;
      PolytopesType m_polytopes;

    public:
      /**
       * @brief Kernel of integratePolytopes(), the local vector of one cell
       * per thread.
       */
      template <Index Vertices, class Shape>
      struct PolytopeKernel
      {
        /// @brief Maximum number of entries of the local vector of a cell.
        static constexpr Index Capacity =
          DOFsType::getCapacity(Vertices) * RODIN_MAXIMAL_SPACE_DIMENSION;

        /// @brief Device view of the mesh.
        ::Rodin::Kokkos::View<::Rodin::Geometry::MeshBase> view;

        /// @brief Quadrature tables of the integrated polytopes.
        QuadratureType quadrature;

        /// @brief Selected attributes; empty selects every polytope of the region.
        typename PolytopesType::AttributesType attributes;

        /// @brief Position of the first entry of every polytope, relative to offset.
        ::Kokkos::View<Index*, MemorySpace> offsets;

        /// @brief Distance between consecutive entries of one polytope.
        size_t spacing;

        /// @brief Integration region.
        Geometry::Region region;

        /// @brief Dimension of the integrated polytopes.
        Index dimension;

        /// @brief Device degrees of freedom of the test space.
        DOFsType dofs;

        /// @brief Vector dimension of the test space.
        Index vdim;

        /// @brief Device coefficients of the current displacement.
        StateViewType state;

        /// @brief Device evaluation of the hyperelastic law.
        LawViewType law;

        /// @brief Entry values.
        ::Kokkos::View<Real*, MemorySpace> values;

        /// @brief Position of the first entry of the integration.
        size_t offset;

        /// @brief Factor of the contributions.
        Real sign;

        /**
         * @brief Whether the contributions are added to the values instead of
         * replacing them.
         */
        bool accumulate;

        /// @brief Whether the entry indices are written.
        bool index;

        /// @brief Entry indices, test degrees of freedom.
        ::Kokkos::View<Index*, MemorySpace> indices;

        /**
         * @brief Integrates one cell and writes the entries of its local vector.
         * @param p Index of the cell among the polytopes of the integrated
         * dimension.
         */
        KOKKOS_INLINE_FUNCTION void operator()(Index p) const
        {
          const auto polytope = view.getPolytope(dimension, p);
          if (!Rodin::Kokkos::Geometry::isIntegrated(
                view, region, polytope, attributes))
            return;
          const Index d = Rodin::Kokkos::Variational::getKernelDimension<Shape>(vdim);
          KOKKOS_ASSERT(polytope.getVertices().size() <= Vertices);
          const auto testIndices = dofs.bind(polytope);
          const Index nb = testIndices.size();
          const Index nte = nb * d;
          const Index g = static_cast<Index>(polytope.getGeometry());
          ::Kokkos::Array<Real, Capacity> local{};
          const Index begin = quadrature.begin(g);
          const Index end = quadrature.end(g);
          if (begin < end)
          {
            Rodin::Kokkos::Variational::CellIntegrationPointView ip(
              polytope, quadrature.getReference(polytope, begin), Shape{});
            for (Index q = begin; q < end; ++q)
            {
              // A simplex keeps its Jacobian and P1 gradients.
              if (q > begin)
              {
                ip.setPoint(quadrature.getReference(polytope, q), Shape{});
              }
              const Real wdet = quadrature.getWeight(q) * ip.getDistortion();
              Rodin::Kokkos::Geometry::Matrix stress;
              law.getStress(law.getPoint(state.interpolateJacobian(ip)), stress);
              for (Index b = 0; b < nb; ++b)
              {
                const auto& gradient = dofs.getGradient(ip, b);
                for (Index c = 0; c < d; ++c)
                {
                  Real v = 0;
                  for (Index k = 0; k < d; ++k)
                    v += stress(c, k) * gradient(k);
                  local[b * d + c] += wdet * v;
                }
              }
            }
          }
          const size_t base = offset + offsets(p);
          for (Index te = 0; te < nte; ++te)
          {
            const size_t e = base + te * spacing;
            const Real v = sign * local[te];
            if (accumulate)
              values(e) += v;
            else
              values(e) = v;
            if (index)
              indices(e) = testIndices[te / d] + (te % d) * dofs.getStride();
          }
        }
      };
  };
}

#endif

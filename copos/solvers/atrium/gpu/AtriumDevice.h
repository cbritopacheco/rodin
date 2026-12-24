/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef EXAMPLES_HEART_ATRIUMDEVICE_H
#define EXAMPLES_HEART_ATRIUMDEVICE_H

#include <array>
#include <type_traits>
#include <utility>

#include <Rodin/Kokkos/MPI.h>
#include <Rodin/PETSc/Kokkos.h>
#include <Rodin/QF.h>

#include "Atrium.h"

#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MassSolver.h"

namespace Rodin::Kokkos::Variational
{
  /// @brief Speed at which a fluid enters: the device evaluates its maximum.
  template <class NormalFlux>
  struct View<Copos::Flow::EnteringSpeed<NormalFlux>>
    : View<typename Copos::Flow::EnteringSpeed<NormalFlux>::MaxType>
  {
    /// @param node Function expression.
    View(const Copos::Flow::EnteringSpeed<NormalFlux>& node)
      : View<typename Copos::Flow::EnteringSpeed<NormalFlux>::MaxType>(node.getMax())
    {}
  };
}

namespace Rodin::Examples::Heart
{
#if defined(KOKKOS_ENABLE_CUDA)
  /// @brief Execution backend of the device flow.
  using AtriumBackend = Rodin::Context::CUDA;
#elif defined(KOKKOS_ENABLE_HIP)
  /// @brief Execution backend of the device flow.
  using AtriumBackend = Rodin::Context::HIP;
#elif defined(KOKKOS_ENABLE_SYCL)
  /// @brief Execution backend of the device flow.
  using AtriumBackend = Rodin::Context::SYCL;
#else
  /// @brief Execution backend of the device flow.
  using AtriumBackend = ::Kokkos::DefaultHostExecutionSpace;
#endif

  /// @brief Size of a tetrahedron, the cube root of its volume.
  struct AtriumCellSize
  {
    /// @param p Point of a tetrahedron. @return Size of the tetrahedron.
    KOKKOS_INLINE_FUNCTION Rodin::Real operator()(
      const Rodin::Kokkos::View<Rodin::Geometry::Point>& p) const
    {
      KOKKOS_ASSERT(
        p.getPolytope().getGeometry() == Rodin::Geometry::Polytope::Type::Tetrahedron);
      return ::Kokkos::cbrt(p.getDistortion() / 6);
    }
  };

  /**
   * @brief Value of a function stored per cell, read at the points of the cell.
   * @tparam MemorySpace Kokkos memory space holding the values.
   */
  template <class MemorySpace>
  struct AtriumCellValue
  {
    /// @brief Value of every cell of the local mesh.
    ::Kokkos::View<const Rodin::Real*, MemorySpace> values;

    /// @param p Point of a cell. @return Value of the cell.
    KOKKOS_INLINE_FUNCTION Rodin::Real operator()(
      const Rodin::Kokkos::View<Rodin::Geometry::Point>& p) const
    {
      KOKKOS_ASSERT(p.getPolytope().getDimension() == 3);
      return values(p.getPolytope().getIndex());
    }
  };

  /**
   * @brief Evaluates a device function at the barycenter of every cell.
   * @tparam Value Device view of the function.
   * @tparam MemorySpace Kokkos memory space of the values.
   */
  template <class Value, class MemorySpace>
  struct AtriumCellEvaluation
  {
    /// @brief Device mesh.
    Rodin::Kokkos::View<Rodin::Geometry::MeshBase> mesh;

    /// @brief Device view of the evaluated function.
    Value value;

    /// @brief Value of every cell.
    ::Kokkos::View<Rodin::Real*, MemorySpace> values;

    /// @brief Dimension of the cells.
    Rodin::Index dimension;

    /// @param i Cell. Writes the value of the function at its barycenter.
    KOKKOS_INLINE_FUNCTION void operator()(const Rodin::Index i) const
    {
      const auto cell = mesh.getPolytope(dimension, i);
      Rodin::Kokkos::Geometry::Vector reference(dimension);
      for (Rodin::Index s = 0; s < dimension; ++s)
        reference(s) = Rodin::Real(1) / Rodin::Real(dimension + 1);
      values(i) = value.getValue(cell.getPoint(reference));
    }
  };

  /**
   * @brief Advances the velocity subscale of every cell by one step.
   *
   * The recursion of Copos::Flow::ConvectiveSubscale,
   * @f[
   *   u'^{n+1} = \tau_s\,\rho\,\Bigl(\frac{u'^n}{\Delta t} - \bar r\Bigr),
   * @f]
   * with @f$\bar r@f$ the mean of the residual over the cell.
   *
   * @tparam Residual Device view of the residual, a vector function.
   * @tparam MemorySpace Kokkos memory space of the values.
   */
  template <class Residual, class MemorySpace>
  struct AtriumSubscaleAdvance
  {
    /// @brief Device mesh.
    Rodin::Kokkos::View<Rodin::Geometry::MeshBase> mesh;

    /// @brief Device view of the residual.
    Residual residual;

    /// @brief Reference coordinates of the quadrature, one row per point.
    ::Kokkos::View<const Rodin::Real**, MemorySpace> points;

    /// @brief Weights of the quadrature.
    ::Kokkos::View<const Rodin::Real*, MemorySpace> weights;

    /// @brief Parameter @f$\tau_s@f$ of every cell, that of the step.
    ::Kokkos::View<const Rodin::Real*, MemorySpace> parameter;

    /// @brief Components of the subscale of every cell.
    ::Kokkos::Array<::Kokkos::View<Rodin::Real*, MemorySpace>, 3> subscale;

    /// @brief Fluid density.
    Rodin::Real density;

    /// @brief Time step.
    Rodin::Real dt;

    /// @param i Cell. Advances its subscale.
    KOKKOS_INLINE_FUNCTION void operator()(const Rodin::Index i) const
    {
      constexpr Rodin::Index Dimension = 3;
      const auto cell = mesh.getPolytope(Dimension, i);
      Rodin::Real mean[Dimension] = {};
      Rodin::Real volume = 0;
      for (size_t q = 0; q < weights.extent(0); ++q)
      {
        Rodin::Kokkos::Geometry::Vector reference(Dimension);
        for (Rodin::Index s = 0; s < Dimension; ++s)
          reference(s) = points(q, s);
        const auto point = cell.getPoint(reference);
        const auto value = residual.getValue(point);
        const Rodin::Real weight = weights(q) * point.getDistortion();
        volume += weight;
        for (Rodin::Index c = 0; c < Dimension; ++c)
          mean[c] += weight * value(c);
      }
      for (Rodin::Index c = 0; c < Dimension; ++c)
      {
        subscale[c](i) =
          density * parameter(i) * (subscale[c](i) / dt - mean[c] / volume);
      }
    }
  };

  /**
   * @brief Nodal magnitude of a vector field with interleaved components.
   *
   * The device H1 vector spaces number the degree of freedom of component c
   * of node n as n * components + c, so the owned coefficients of a vector
   * field and of a scalar field of the same degree pair up node by node. A
   * P1 magnitude of a field of higher degree reads, through nodes, the node
   * of the field at the vertex of each P1 coefficient.
   *
   * @tparam MemorySpace Kokkos memory space holding both vectors.
   */
  template <class MemorySpace>
  struct AtriumNodalMagnitude
  {
    /// @brief Unmanaged view of the read coefficients.
    using Input = ::Kokkos::View<const Rodin::Real*, MemorySpace,
      ::Kokkos::MemoryTraits<::Kokkos::Unmanaged>>;

    /// @brief Unmanaged view of the written coefficients.
    using Output = ::Kokkos::View<Rodin::Real*, MemorySpace,
      ::Kokkos::MemoryTraits<::Kokkos::Unmanaged>>;

    Input field; ///< Vector coefficients, interleaved.
    Output magnitude; ///< Scalar coefficients.
    size_t components; ///< Components of the vector field.
    const Rodin::Index*
      nodes; ///< Node of the field at each coefficient, or null if the same.

    /// @param n Node. Writes the Euclidean norm of the field at the node.
    KOKKOS_INLINE_FUNCTION void operator()(const size_t n) const
    {
      const size_t node = nodes ? static_cast<size_t>(nodes[n]) : n;
      Rodin::Real sum = 0;
      for (size_t c = 0; c < components; ++c)
      {
        const Rodin::Real value = field(node * components + c);
        sum += value * value;
      }
      magnitude(n) = ::Kokkos::sqrt(sum);
    }
  };

  /**
   * @brief Flow step of the atrium assembled and solved on a Kokkos device.
   *
   * This is the coupled velocity and pressure problem of Atrium, with the
   * same terms, coefficients and quadrature orders, written with expressions
   * the device evaluates. The host takes the stabilisation from
   * SplitSubscales. Here its parameters and the velocity subscale are arrays
   * with one value per cell, computed by kernels with the same formulas, and
   * the projections are three scalar fields per vector.
   *
   * The wall shear stress recovery, its cycle accumulators and the fluxes
   * through the openings of the step are computed here too, with the host
   * forms of Atrium, so that a step leaves nothing but its output to the host.
   *
   * The device spaces number their degrees of freedom as the host spaces do,
   * so the velocity and the pressure are exchanged with the host as vectors.
   *
   * @tparam K Degree of the velocity space.
   */
  template <size_t K>
  class AtriumDeviceFlow
  {
    public:
      /// @brief Real number type.
      using Real = Rodin::Real;

      /// @brief Configuration of the atrium.
      using Config = AtriumBase::Config;

      /// @brief Distributed host mesh.
      using HostMeshType = AtriumBase::MeshType;

      /// @brief Distributed device context.
      using ContextType = Rodin::Context::Kokkos<Rodin::Context::MPI, AtriumBackend>;

      /// @brief Distributed device mesh.
      using MeshType = Rodin::Geometry::Mesh<ContextType>;

      /// @brief Velocity space.
      using VectorFESType =
        Rodin::Variational::H1<K, Rodin::Math::SpatialVector<Real>, MeshType>;

      /// @brief Pressure space.
      using ScalarFESType = Rodin::Variational::H1<1, Real, MeshType>;

      /// @brief Velocity field.
      using VectorGridFunctionType = decltype(Rodin::PETSc::Variational::GridFunction(
        std::declval<const VectorFESType&>()));

      /// @brief Pressure field.
      using ScalarGridFunctionType = decltype(Rodin::PETSc::Variational::GridFunction(
        std::declval<const ScalarFESType&>()));

      /// @brief Velocity unknown.
      using VectorTrialFunctionType = decltype(Rodin::PETSc::Variational::TrialFunction(
        std::declval<const VectorFESType&>()));

      /// @brief Pressure unknown.
      using ScalarTrialFunctionType = decltype(Rodin::PETSc::Variational::TrialFunction(
        std::declval<const ScalarFESType&>()));

      /// @brief Velocity test function.
      using VectorTestFunctionType = decltype(Rodin::PETSc::Variational::TestFunction(
        std::declval<const VectorFESType&>()));

      /// @brief Pressure test function.
      using ScalarTestFunctionType = decltype(Rodin::PETSc::Variational::TestFunction(
        std::declval<const ScalarFESType&>()));

      /// @brief Coupled velocity and pressure problem.
      using FlowProblemType = decltype(Rodin::Variational::Problem(
        std::declval<VectorTrialFunctionType&>(),
        std::declval<ScalarTrialFunctionType&>(), std::declval<VectorTestFunctionType&>(),
        std::declval<ScalarTestFunctionType&>()));

      /// @brief Mass problem of the velocity space.
      using VectorProblemType =
        decltype(Rodin::Variational::Problem(std::declval<VectorTrialFunctionType&>(),
          std::declval<VectorTestFunctionType&>()));

      /// @brief Mass problem of the pressure space.
      using ScalarProblemType =
        decltype(Rodin::Variational::Problem(std::declval<ScalarTrialFunctionType&>(),
          std::declval<ScalarTestFunctionType&>()));

      /// @brief Solver of the flow problem.
      using FlowSolverType =
        decltype(Rodin::PETSc::Solver::KSP(std::declval<FlowProblemType&>()));

      /// @brief Solver of the velocity mass problem.
      using VectorSolverType =
        decltype(Rodin::PETSc::Solver::KSP(std::declval<VectorProblemType&>()));

      /// @brief Solver of the pressure mass problem.
      using ScalarSolverType =
        decltype(Rodin::PETSc::Solver::KSP(std::declval<ScalarProblemType&>()));

      /// @brief Linear form integrated against the pressure test functions.
      using FluxFormType = Rodin::Variational::LinearForm<ScalarFESType, ::Vec>;

      /// @brief Memory space of the device mesh.
      using MemorySpace = typename MeshType::MemorySpace;

      /// @brief Values stored per cell of the local mesh.
      using CellValues = ::Kokkos::View<Real*, MemorySpace>;

      /**
       * @brief Copies the mesh to the device and builds the problems.
       * @param[in] mesh Host mesh, which must outlive this object.
       * @param[in] cfg Configuration of the atrium.
       * @param[in] inlets Attributes of the pressure inlets.
       */
      AtriumDeviceFlow(const HostMeshType& mesh, const Config& cfg,
        const Rodin::FlatSet<AtriumBase::Attribute>& inlets)
        : m_cfg(cfg),
          m_inlets(inlets),
          m_mesh(ContextType(mesh.getContext()), mesh),
          m_vh(std::integral_constant<size_t, K>{}, m_mesh, m_mesh.getSpaceDimension()),
          m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
          m_u(m_vh),
          m_p(m_sh),
          m_v(m_vh),
          m_q(m_sh),
          m_uOld(m_vh),
          m_uLin(m_vh),
          m_sTrial(m_sh),
          m_sTest(m_sh),
          m_wTrial(m_vh),
          m_wTest(m_vh),
          m_projectionLoad(m_sTest),
          m_divergence(m_sh),
          m_convection{ScalarGridFunctionType(m_sh), ScalarGridFunctionType(m_sh),
            ScalarGridFunctionType(m_sh)},
          m_pressureGradient{ScalarGridFunctionType(m_sh), ScalarGridFunctionType(m_sh),
            ScalarGridFunctionType(m_sh)},
          m_pIn(m_sh),
          m_pOut(m_sh),
          m_mitralZ(m_sh),
          m_wssTrial(m_vh),
          m_wssTest(m_vh),
          m_gradRec0(m_vh),
          m_gradRec1(m_vh),
          m_gradRec2(m_vh),
          m_wallNodes(m_vh),
          m_netShear(m_vh),
          m_absShear(m_sh),
          m_shearMagnitude(m_sh),
          m_qFlux(m_sh),
          m_one(m_sh),
          m_flux(m_qFlux),
          m_flow(m_u, m_p, m_v, m_q),
          m_flowKSP(m_flow),
          m_scalarProjection(m_sTrial, m_sTest),
          m_scalarProjectionKSP(m_scalarProjection),
          m_vectorProjection(m_wTrial, m_wTest),
          m_vectorProjectionKSP(m_vectorProjection),
          m_wss(m_wssTrial, m_wssTest),
          m_wssKSP(m_wss)
      {
        // Same split names as the host flow problem, so that the
        // -fieldsplit_velocity_* and -fieldsplit_pressure_* options of the
        // default solver reach both paths.
        m_u.setName("velocity");
        m_p.setName("pressure");
        Copos::Flow::configureMassSolver(m_vectorProjectionKSP, "atrium_vproj_");
        Copos::Flow::configureMassSolver(m_wssKSP, "atrium_wss_");
        // The recovery of the gradient and the wall shear keep their problems,
        // whose bodies only are assigned again.
        const bool transient = m_cfg.transientPattern >= 1;
        m_scalarProjection.getAssembly().setPattern(
          Assembly::Pattern::Transient, transient);
        m_vectorProjection.getAssembly().setPattern(
          Assembly::Pattern::Transient, transient);
        m_wss.getAssembly().setPattern(Assembly::Pattern::Transient, transient);
        const size_t budget = static_cast<size_t>(m_cfg.sortBudget) << 20;
        m_scalarProjection.getAssembly().setSortBudget(budget);
        m_vectorProjection.getAssembly().setSortBudget(budget);
        m_wss.getAssembly().setSortBudget(budget);
        m_flow.getAssembly().setSortBudget(budget);
        fill(m_uOld, 0);
        fill(m_uLin, 0);
        fill(m_divergence, 0);
        for (size_t c = 0; c < 3; ++c)
        {
          fill(m_convection[c], 0);
          fill(m_pressureGradient[c], 0);
        }
        fill(m_gradRec0, 0);
        fill(m_gradRec1, 0);
        fill(m_gradRec2, 0);
        fill(m_wallNodes, 1);
        fill(m_netShear, 0);
        fill(m_absShear, 0);
        fill(m_shearMagnitude, 0);
        fill(m_one, 1);
        if constexpr (K > 1)
          setupShearNodes();
        setupSubscales();
        setup();
        setupWallShear();
      }

      AtriumDeviceFlow(const AtriumDeviceFlow&) = delete;

      AtriumDeviceFlow& operator=(const AtriumDeviceFlow&) = delete;

      /**
       * @brief Sets the nodes where the wall shear stress is kept.
       * @param[in] nodes Host coefficients, one on the wall and zero elsewhere.
       */
      void setWallNodes(::Vec nodes)
      {
        copy(nodes, m_wallNodes);
      }

      /**
       * @brief Sets the velocity of the previous step.
       * @param[in] velocity Coefficients of the host velocity.
       */
      void setPrevious(::Vec velocity)
      {
        copy(velocity, m_uOld);
        updateParameters();
      }

      /**
       * @brief Sets the velocity the convective term is linearised about.
       * @param[in] velocity Coefficients of the host velocity.
       */
      void setIterate(::Vec velocity)
      {
        copy(velocity, m_uLin);
      }

      /**
       * @brief Sets the scalars of the openings for the current step.
       * @param[in] pIn Pressure of the inlets.
       * @param[in] pOut Pressure behind the outlet.
       * @param[in] mitralZ Resistance of the outlet times its area.
       */
      void setOpenings(Real pIn, Real pOut, Real mitralZ)
      {
        fill(m_pIn, pIn);
        fill(m_pOut, pOut);
        fill(m_mitralZ, mitralZ);
      }

      /// @brief Assembles the flow system.
      void assemble()
      {
        if (m_cfg.nest && !m_fieldSplitsSet)
        {
          const auto ierr = MatSetType(m_flow.getLinearSystem().getOperator(), MATNEST);
          assert(ierr == PETSC_SUCCESS);
          (void)ierr;
        }
        // The flow problem may have been assigned since the last assembly.
        m_flow.getAssembly().setPattern(
          Assembly::Pattern::Parked, m_cfg.transientPattern == 1);
        m_flow.getAssembly().setPattern(
          Assembly::Pattern::Transient, m_cfg.transientPattern >= 2);
        m_flow.assemble();
        if (m_cfg.nest && m_cfg.velocityBlocks)
        {
          // The velocity components of a vertex are consecutive, so the
          // velocity block has one block of the dimension per vertex.
          Mat velocity = PETSC_NULLPTR;
          auto ierr =
            MatNestGetSubMat(m_flow.getLinearSystem().getOperator(), 0, 0, &velocity);
          assert(ierr == PETSC_SUCCESS);
          const auto bs = static_cast<PetscInt>(m_vh.getVectorDimension());
          ierr = MatSetBlockSizes(velocity, bs, bs);
          assert(ierr == PETSC_SUCCESS);
          (void)ierr;
        }
        if (!m_fieldSplitsSet)
        {
          m_flow.setFieldSplits();
          m_fieldSplitsSet = true;
        }
      }

      /**
       * @brief Solves the assembled flow system.
       * @param[in] maxIterations Bound of the iterations.
       */
      void solve(PetscInt maxIterations)
      {
        m_flowKSP.setTolerances(Rodin::PETSc::Solver::KSP::DEFAULT_RTOL,
          Rodin::PETSc::Solver::KSP::DEFAULT_ABSTOL,
          Rodin::PETSc::Solver::KSP::DEFAULT_DTOL, maxIterations);
        m_flow.solve(m_flowKSP);
        // The wall shear recovery and the fluxes read the solution on the
        // cells and faces next to the other ranks, so its ghosts are refreshed.
        refresh(m_u.getSolution());
        refresh(m_p.getSolution());
      }

      /**
       * @brief Advances the subscale and the projections to the new time level.
       *
       * Once per step, after the flow solve and before setPrevious(): both
       * take the convecting velocity and the parameters of the step just
       * solved, as SplitSubscales::advance() does.
       */
      void advance()
      {
        using namespace Rodin::Variational;
        advanceSubscale();

        const auto& u = m_u.getSolution();
        const auto direction = [](size_t c) {
          return VectorFunction{Real(c == 0), Real(c == 1), Real(c == 2)};
        };
        // Every order is that of the integrand on an affine cell.
        if (m_convectionScale > 0)
        {
          for (size_t c = 0; c < 3; ++c)
            project(Dot(Jacobian(u) * u, direction(c)), 2 * K, m_convection[c]);
        }
        if (m_divergenceScale > 0)
          project(cellFunction(m_sqrtDivergence) * Div(u), K, m_divergence);
        if (m_pressureScale > 0)
        {
          const auto gradient = Grad(m_p.getSolution());
          for (size_t c = 0; c < 3; ++c)
          {
            project(cellFunction(m_sqrtPressure) * Dot(gradient, direction(c)), 1,
              m_pressureGradient[c]);
          }
        }
      }

      /**
       * @brief Recovers the wall shear stress of the solved velocity.
       *
       * The three rows of the velocity gradient are projected onto the
       * velocity space, the tangential traction is projected onto the wall
       * and the nodal magnitude is taken, as on the host path; the cycle
       * accumulators receive dt times the stress and dt times its magnitude.
       */
      void computeWallShear()
      {
        using namespace Rodin::Variational;
        const auto& uSol = m_u.getSolution();
        const auto rows = Transpose(Jacobian(uSol));
        const VectorFunction e0{Real(1), Real(0), Real(0)};
        const VectorFunction e1{Real(0), Real(1), Real(0)};
        const VectorFunction e2{Real(0), Real(0), Real(1)};

        // Row i of the Jacobian is (J^T) e_i: the device has no Component
        // view, the product has the same quadrature order as the host rows.
        m_vectorProjection = Integral(m_wTrial, m_wTest) - Integral(rows * e0, m_wTest);
        m_vectorProjection.solve(m_vectorProjectionKSP);
        copy(m_wTrial.getSolution().getData(), m_gradRec0);

        m_vectorProjection = Integral(m_wTrial, m_wTest) - Integral(rows * e1, m_wTest);
        m_vectorProjection.solve(m_vectorProjectionKSP);
        copy(m_wTrial.getSolution().getData(), m_gradRec1);

        m_vectorProjection = Integral(m_wTrial, m_wTest) - Integral(rows * e2, m_wTest);
        m_vectorProjection.solve(m_vectorProjectionKSP);
        copy(m_wTrial.getSolution().getData(), m_gradRec2);

        m_wss.assemble();
        m_wss.solve(m_wssKSP);
        auto& wss = m_wssTrial.getSolution();
        [[maybe_unused]] const PetscErrorCode ierr =
          VecPointwiseMult(wss.getData(), wss.getData(), m_wallNodes.getData());
        assert(ierr == PETSC_SUCCESS);
        refresh(wss);

        // Nodal interpolation of |tau_w|, not an L2 projection, as on the
        // host: the magnitude is non-negative node by node.
        magnitude(wss.getData(), m_shearMagnitude);

        axpy(m_cfg.dt, wss.getData(), m_netShear);
        axpy(m_cfg.dt, m_shearMagnitude.getData(), m_absShear);
      }

      /// @brief Returns the recovered wall shear stress. @return Coefficients.
      ::Vec getWallShear()
      {
        return m_wssTrial.getSolution().getData();
      }

      /// @brief Returns the nodal magnitude of the stress. @return Coefficients.
      ::Vec getShearMagnitude()
      {
        return m_shearMagnitude.getData();
      }

      /// @brief Returns int tau_w dt over the cycle. @return Coefficients.
      ::Vec getNetShear()
      {
        return m_netShear.getData();
      }

      /// @brief Returns int |tau_w| dt over the cycle. @return Coefficients.
      ::Vec getAbsShear()
      {
        return m_absShear.getData();
      }

      /// @brief Zeroes the cycle accumulators, ghosts included.
      void resetCycle()
      {
        fill(m_netShear, 0);
        fill(m_absShear, 0);
      }

      /**
       * @brief Integrates the solved fields over the openings.
       * @param[out] qIn Flux of the velocity through the inlets.
       * @param[out] qOut Flux of the velocity through the outlet.
       * @param[out] pOutlet Integral of the pressure over the outlet.
       */
      void computeFluxes(Real& qIn, Real& qOut, Real& pOutlet)
      {
        using namespace Rodin::Variational;
        const BoundaryNormal normal(m_mesh);
        const auto& uSol = m_u.getSolution();

        m_flux = BoundaryIntegral(Dot(uSol, normal), m_qFlux).over(m_inlets);
        m_flux.assemble();
        qIn = m_flux(m_one);

        m_flux = BoundaryIntegral(Dot(uSol, normal), m_qFlux).over(m_cfg.outlet);
        m_flux.assemble();
        qOut = m_flux(m_one);

        m_flux = BoundaryIntegral(m_p.getSolution(), m_qFlux).over(m_cfg.outlet);
        m_flux.assemble();
        pOutlet = m_flux(m_one);
      }

      /// @brief Returns the solver of the flow system. @return PETSc handle.
      ::KSP getKSP()
      {
        return m_flowKSP.getHandle();
      }

      /// @brief Returns the solved velocity. @return Coefficient vector.
      ::Vec getVelocity()
      {
        return m_u.getSolution().getData();
      }

      /// @brief Returns the solved pressure. @return Coefficient vector.
      ::Vec getPressure()
      {
        return m_p.getSolution().getData();
      }

      auto& getProblem()
      {
        return m_flow;
      }

      /// @brief Returns the number of unknowns. @return Global size.
      size_t getSize() const
      {
        return m_vh.getSize() + m_sh.getSize();
      }

    private:
      /// @brief Copies a vector into a device field.
      template <class GridFunction>
      static void copy(::Vec from, GridFunction& to)
      {
        [[maybe_unused]] PetscErrorCode ierr = VecCopy(from, to.getData());
        assert(ierr == PETSC_SUCCESS);
        refresh(to);
      }

      /// @brief Sets every coefficient of a device field.
      template <class GridFunction>
      static void fill(GridFunction& to, Real value)
      {
        [[maybe_unused]] PetscErrorCode ierr = VecSet(to.getData(), value);
        assert(ierr == PETSC_SUCCESS);
        refresh(to);
      }

      /**
       * @brief Sends the owned coefficients of a device field to its ghosts.
       *
       * Writing through the PETSc handle only reaches the owned
       * coefficients, while the assembly reads the ghost ones on the cells
       * and faces next to the other ranks.
       */
      template <class GridFunction>
      static void refresh(GridFunction& field)
      {
        field.sync();
        [[maybe_unused]] PetscErrorCode ierr =
          VecGhostUpdateBegin(field.getData(), INSERT_VALUES, SCATTER_FORWARD);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecGhostUpdateEnd(field.getData(), INSERT_VALUES, SCATTER_FORWARD);
        assert(ierr == PETSC_SUCCESS);
      }

      /// @brief y <- y + a x on a device field, with the ghosts refreshed.
      template <class GridFunction>
      static void axpy(Real a, ::Vec x, GridFunction& y)
      {
        [[maybe_unused]] PetscErrorCode ierr = VecAXPY(y.getData(), a, x);
        assert(ierr == PETSC_SUCCESS);
        refresh(y);
      }

      /**
       * @brief Writes the nodal magnitude of a vector field into a scalar one.
       *
       * Runs where PETSc keeps the coefficients: on the device for device
       * vectors, on the host execution space otherwise.
       */
      void magnitude(::Vec field, ScalarGridFunctionType& out)
      {
        const size_t components = m_mesh.getSpaceDimension();
        PetscInt nField = 0, nOut = 0;
        PetscErrorCode ierr = VecGetLocalSize(field, &nField);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecGetLocalSize(out.getData(), &nOut);
        assert(ierr == PETSC_SUCCESS);
        const bool sameNodes = (K == 1);
        if (sameNodes
            ? static_cast<size_t>(nField) != components * static_cast<size_t>(nOut)
            : m_shearNodes.extent(0) != static_cast<size_t>(nOut))
        {
          Rodin::Alert::MemberFunctionException(*this, __func__)
            << "The vector field has " << nField << " owned coefficients, the scalar one "
            << nOut << "." << Rodin::Alert::Raise;
        }

        const PetscScalar* in = nullptr;
        PetscScalar* res = nullptr;
        PetscMemType inType = PETSC_MEMTYPE_HOST, resType = PETSC_MEMTYPE_HOST;
        ierr = VecGetArrayReadAndMemType(field, &in, &inType);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecGetArrayWriteAndMemType(out.getData(), &res, &resType);
        assert(ierr == PETSC_SUCCESS);

        const size_t n = static_cast<size_t>(nOut);
        if (PetscMemTypeHost(inType) && PetscMemTypeHost(resType))
        {
          nodalMagnitude<::Kokkos::DefaultHostExecutionSpace>(in, res, nField, n,
            components, sameNodes ? nullptr : m_shearNodesHost.data());
        }
        else if (PetscMemTypeDevice(inType) && PetscMemTypeDevice(resType))
        {
          nodalMagnitude<typename MeshType::ExecutionSpace>(
            in, res, nField, n, components, sameNodes ? nullptr : m_shearNodes.data());
        }
        else
        {
          Rodin::Alert::MemberFunctionException(*this, __func__)
            << "The two fields are not kept in the same memory." << Rodin::Alert::Raise;
        }

        ierr = VecRestoreArrayWriteAndMemType(out.getData(), &res);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecRestoreArrayReadAndMemType(field, &in);
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;
        refresh(out);
      }

      /// @brief Runs the nodal magnitude kernel in an execution space.
      template <class Execution>
      static void nodalMagnitude(const Real* in, Real* res, size_t nIn, size_t n,
        size_t components, const Rodin::Index* nodes)
      {
        using Memory = typename Execution::memory_space;
        using Kernel = AtriumNodalMagnitude<Memory>;
        const Kernel kernel{typename Kernel::Input(in, nIn),
          typename Kernel::Output(res, n), components, nodes};
        ::Kokkos::parallel_for(
          "Atrium nodal shear magnitude", ::Kokkos::RangePolicy<Execution>(0, n), kernel);
        Execution().fence();
      }

      /**
       * @brief Maps each owned P1 coefficient to the owned node of the
       * velocity space at the same vertex, for K > 1.
       *
       * The distributed vector space numbers component c of node n as
       * n * components + c, n being the node of the scalar space of the same
       * degree, so the host scalar space of degree K gives the nodes. A
       * vertex owned in P1 must be owned in degree K, as both spaces give
       * a shared vertex to the same process.
       */
      void setupShearNodes()
      {
        const Rodin::Variational::H1<K, Real, Rodin::Geometry::Mesh<Rodin::Context::MPI>>
          nodes(std::integral_constant<size_t, K>{}, m_mesh.getHost());
        Rodin::Index p1Begin = 0, p1End = 0, kBegin = 0, kEnd = 0;
        m_sh.getOwnershipRange(p1Begin, p1End);
        nodes.getOwnershipRange(kBegin, kEnd);
        PetscInt nVector = 0;
        PetscErrorCode ierr = VecGetLocalSize(m_uOld.getData(), &nVector);
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;
        if ((kEnd - kBegin) * m_mesh.getSpaceDimension() != static_cast<size_t>(nVector))
        {
          Rodin::Alert::MemberFunctionException(*this, __func__)
            << "The velocity has " << nVector << " owned coefficients, not "
            << m_mesh.getSpaceDimension() << " times the " << (kEnd - kBegin)
            << " owned nodes of degree " << K << "." << Rodin::Alert::Raise;
        }

        const Rodin::Index unset = kEnd - kBegin;
        m_shearNodesHost = ::Kokkos::View<Rodin::Index*, ::Kokkos::HostSpace>(
          ::Kokkos::view_alloc(
            std::string("Atrium shear nodes host"), ::Kokkos::WithoutInitializing),
          p1End - p1Begin);
        ::Kokkos::deep_copy(m_shearNodesHost, unset);
        // The distributed mesh counts its vertices globally, getDOFs takes the
        // local index of a vertex of the shard, ghosts included.
        const size_t vertices = m_mesh.getHost().getShard().getPolytopeCount(0);
        for (Rodin::Index v = 0; v < vertices; ++v)
        {
          const Rodin::Index p1 = m_sh.getDOFs(0, v).coeff(0);
          if (p1 < p1Begin || p1 >= p1End)
            continue;
          const Rodin::Index node = nodes.getDOFs(0, v).coeff(0);
          if (node < kBegin || node >= kEnd)
          {
            Rodin::Alert::MemberFunctionException(*this, __func__)
              << "Vertex " << v << " is owned in P1 but not in degree " << K << "."
              << Rodin::Alert::Raise;
          }
          m_shearNodesHost(p1 - p1Begin) = node - kBegin;
        }
        for (size_t i = 0; i < m_shearNodesHost.extent(0); ++i)
        {
          if (m_shearNodesHost(i) == unset)
          {
            Rodin::Alert::MemberFunctionException(*this, __func__)
              << "Owned P1 coefficient " << i << " has no vertex." << Rodin::Alert::Raise;
          }
        }
        m_shearNodes =
          ::Kokkos::create_mirror_view_and_copy(MemorySpace{}, m_shearNodesHost);
      }

      /// @brief Size of the cells as a function the device evaluates.
      static Rodin::Variational::RealFunction<AtriumCellSize> cellSize()
      {
        return Rodin::Variational::RealFunction(AtriumCellSize{});
      }

      /**
       * @brief Carreau-Yasuda viscosity at the previous velocity.
       *
       * With P1 velocities the Jacobian of the previous velocity, hence the
       * viscosity, is constant on each cell, so it is read from the values
       * updateParameters() computes once per step instead of being evaluated
       * again at every quadrature point of every form.
       */
      auto viscosity() const
      {
        if constexpr (K == 1)
          return cellFunction(m_cellViscosity);
        else
          return pointViscosity();
      }

      /// @return Function that reads the values stored per cell.
      static auto cellFunction(const CellValues& values)
      {
        return Rodin::Variational::RealFunction(AtriumCellValue<MemorySpace>{values});
      }

      /**
       * @brief Vector function of three scalar fields.
       *
       * A field given as a component would be copied. The factor makes it an
       * expression, which refers to the field and reads its later values.
       */
      static auto vectorOf(const std::array<ScalarGridFunctionType, 3>& fields)
      {
        return Rodin::Variational::VectorFunction(
          Real(1) * fields[0], Real(1) * fields[1], Real(1) * fields[2]);
      }

      /// @brief Returns the number of cells of the local mesh, ghosts included.
      size_t getCellCount() const
      {
        const auto& local = m_mesh.getLocal();
        return local.getPolytopeCount(local.getDimension());
      }

      /// @brief Evaluates a function at the barycenter of every cell.
      template <class Derived>
      void evaluateCells(const Rodin::Variational::FunctionBase<Derived>& function,
        const CellValues& values)
      {
        const auto& local = m_mesh.getLocal();
        const auto& execution = local.getContext().getExecutionSpace();
        const auto value = lowerFunction(function);
        const Rodin::Index dimension = local.getDimension();
        ::Kokkos::parallel_for("Atrium cell values",
          ::Kokkos::RangePolicy<typename MeshType::ExecutionSpace,
            ::Kokkos::IndexType<Rodin::Index>>(execution, 0, getCellCount()),
          AtriumCellEvaluation<std::decay_t<decltype(value)>, MemorySpace>{
            local.getView(), value, values, dimension});
        execution.fence("Atrium cell values");
      }

      /**
       * @brief Evaluates the parameters of every cell at the previous velocity.
       *
       * The formulas of SplitSubscales::setTransport(), at the barycenter.
       */
      void updateParameters()
      {
        using namespace Rodin::Variational;
        const Real rho = m_cfg.rho;
        constexpr Real K4 = K * K * K * K;
        const auto h = cellSize();
        if constexpr (K == 1)
          evaluateCells(pointViscosity(), m_cellViscosity);
        // The inverse of the time scale tau_1.
        const auto rate = (4 * K4 / rho) * viscosity() / (h * h) +
          Real(2 * K) * Sqrt(Dot(m_uOld, m_uOld)) / h;
        const auto response = 1.0 / (rho / m_cfg.dt + rho * rate);
        evaluateCells(m_convectionScale * response, m_convectionParameter);
        evaluateCells(
          Sqrt((m_divergenceScale * rho / (4 * K4)) * (h * h) * rate), m_sqrtDivergence);
        if (m_pressureScale > 0)
          evaluateCells(Sqrt(m_pressureScale * response), m_sqrtPressure);
      }

      /// @brief Allocates the state of the subscales and sets the fluid at rest.
      void setupSubscales()
      {
        const auto allocate = [this](const char* name) {
          return CellValues(::Kokkos::view_alloc(std::string(name)), getCellCount());
        };
        if constexpr (K == 1)
          m_cellViscosity = allocate("Atrium cell viscosity");
        m_convectionParameter = allocate("Atrium convective parameter");
        m_sqrtDivergence = allocate("Atrium grad-div parameter");
        if (m_pressureScale > 0)
          m_sqrtPressure = allocate("Atrium pressure parameter");
        for (auto& component : m_subscale)
          component = allocate("Atrium velocity subscale");

        // The rule of ConvectiveSubscale, which takes the order of the residual.
        const auto& qf = Rodin::QF::QuadratureFormula::get(
          2 * K - 1, Rodin::Geometry::Polytope::Type::Tetrahedron);
        m_subscalePoints = ::Kokkos::View<Real**, MemorySpace>(
          ::Kokkos::view_alloc(std::string("Atrium subscale points")), qf.getSize(), 3);
        m_subscaleWeights = CellValues(
          ::Kokkos::view_alloc(std::string("Atrium subscale weights")), qf.getSize());
        const auto points = ::Kokkos::create_mirror_view(m_subscalePoints);
        const auto weights = ::Kokkos::create_mirror_view(m_subscaleWeights);
        for (size_t q = 0; q < qf.getSize(); ++q)
        {
          weights(q) = qf.getWeight(q);
          for (size_t s = 0; s < 3; ++s)
            points(q, s) = qf.getPoint(q)(s);
        }
        ::Kokkos::deep_copy(m_subscalePoints, points);
        ::Kokkos::deep_copy(m_subscaleWeights, weights);

        // The solver and the mass matrix of SplitSubscales. The mesh does not
        // move, so the matrix is assembled once.
        m_scalarProjectionKSP.setPrefix("split_subscales_");
        m_scalarProjectionKSP.setType(KSPCG);
        m_scalarProjectionKSP.setTolerances(
          1e-10, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
        ::PC pc = PETSC_NULLPTR;
        [[maybe_unused]] PetscErrorCode ierr =
          KSPGetPC(m_scalarProjectionKSP.getHandle(), &pc);
        assert(ierr == PETSC_SUCCESS);
        ierr = PCSetType(pc, PCJACOBI);
        assert(ierr == PETSC_SUCCESS);
        m_scalarProjection = Rodin::Variational::Integral(m_sTrial, m_sTest);
        m_scalarProjection.assemble();

        updateParameters();
      }

      /// @brief Advances the velocity subscale of every cell.
      void advanceSubscale()
      {
        using namespace Rodin::Variational;
        const auto& local = m_mesh.getLocal();
        const auto& execution = local.getContext().getExecutionSpace();
        const auto residual =
          Jacobian(m_u.getSolution()) * m_uOld - vectorOf(m_convection);
        const auto value = lowerFunction(residual);
        ::Kokkos::parallel_for("Atrium velocity subscale",
          ::Kokkos::RangePolicy<typename MeshType::ExecutionSpace,
            ::Kokkos::IndexType<Rodin::Index>>(execution, 0, getCellCount()),
          AtriumSubscaleAdvance<std::decay_t<decltype(value)>, MemorySpace>{
            local.getView(), value, m_subscalePoints, m_subscaleWeights,
            m_convectionParameter, {m_subscale[0], m_subscale[1], m_subscale[2]},
            m_cfg.rho, m_cfg.dt});
        execution.fence("Atrium velocity subscale");
      }

      /**
       * @brief Projects a scalar function onto the space of the pressure.
       * @param[in] expression Projected function.
       * @param[in] order Quadrature order of the load.
       * @param[out] out Projection.
       */
      template <class Expression>
      void project(
        const Expression& expression, size_t order, ScalarGridFunctionType& out)
      {
        auto load = Rodin::Variational::Integral(expression, m_sTest);
        load.setOrder(order);
        m_projectionLoad = load;
        m_projectionLoad.assemble();
        auto& system = m_scalarProjection.getLinearSystem();
        [[maybe_unused]] PetscErrorCode ierr =
          VecCopy(m_projectionLoad.getVector(), system.getVector());
        assert(ierr == PETSC_SUCCESS);
        // The solution of another load is no starting guess, see SplitSubscales.
        ierr = VecZeroEntries(system.getSolution());
        assert(ierr == PETSC_SUCCESS);
        m_scalarProjection.solve(m_scalarProjectionKSP);
        copy(m_sTrial.getSolution().getData(), out);
      }

      /// @return Device view of a function, as the device integrals lower it.
      template <class Derived>
      static auto lowerFunction(const Rodin::Variational::FunctionBase<Derived>& fn)
      {
        return ::Rodin::Kokkos::Variational::View<
          Rodin::Variational::FunctionBase<Derived>>(fn);
      }

      /// @brief Carreau-Yasuda viscosity at the previous velocity, pointwise.
      auto pointViscosity() const
      {
        using namespace Rodin::Variational;
        const auto& cy = m_cfg.viscosity;
        const auto sym = 0.5 * (Jacobian(m_uOld) + Transpose(Jacobian(m_uOld)));
        const auto shear =
          Sqrt(cy.gammaRegularization * cy.gammaRegularization + 2.0 * Dot(sym, sym));
        return cy.muInf +
          (cy.mu0 - cy.muInf) *
          Pow(1.0 + Pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);
      }

      /// @brief Assigns the flow problem, which is then only reassembled.
      void setup()
      {
        using namespace Rodin::Variational;
        const Real rho = m_cfg.rho;
        const Real dt = m_cfg.dt;
        const BoundaryNormal normal(m_mesh);
        const VectorFunction zero{Real(0), Real(0), Real(0)};

        const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
        const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
        const auto uNormal = Dot(normal, m_u) * normal;
        const auto tau = cellFunction(m_convectionParameter);
        const auto sqrtC = cellFunction(m_sqrtDivergence);
        const VectorFunction subscale(cellFunction(m_subscale[0]),
          cellFunction(m_subscale[1]), cellFunction(m_subscale[2]));

        // max(-u.n, 0) on every pressure boundary, inlets included, as on the host.
        const auto inletBackflow = (0.5 * rho * m_cfg.inletBackflowStabilization) *
          Copos::Flow::entering(m_uLin, normal);
        const auto outletBackflow = (0.5 * rho * m_cfg.outletBackflowStabilization) *
          Copos::Flow::entering(m_uLin, normal);

        // The coefficients read from an array or raised to a power declare no
        // order. The host path assembles these terms with the order of
        // OseenStep; both paths must assemble the same system.
        constexpr size_t Order = 3 * K - 1;
        auto streamline =
          Integral((rho * rho) * tau * Jacobian(m_u) * m_uOld, Jacobian(m_v) * m_uOld);
        streamline.setOrder(Order);
        auto streamlineLoad =
          Integral((rho * rho) * tau * (vectorOf(m_convection) + (1.0 / dt) * subscale),
            Jacobian(m_v) * m_uOld);
        streamlineLoad.setOrder(Order);
        auto gradDiv = Integral(sqrtC * sqrtC * Div(m_u), Div(m_v));
        gradDiv.setOrder(Order);
        auto gradDivLoad = Integral(sqrtC * m_divergence, Div(m_v));
        gradDivLoad.setOrder(Order);
        auto viscous = Integral(2.0 * viscosity() * symU, symV);
        viscous.setOrder(Order);

        const auto oseen = Integral((rho / dt) * m_u, m_v) -
          Integral((rho / dt) * m_uOld, m_v)

          + Integral(rho * Jacobian(m_u) * m_uLin, m_v) +
          Integral((0.5 * rho) * Div(m_uLin) * m_u, m_v)

          // Dynamic orthogonal subscale: the unresolved convection
          // (grad u) u^n - xi^n is implicit, the load carries its projection
          // and the memory u'^n / dt of the previous step.
          + streamline - streamlineLoad

          + gradDiv - gradDivLoad

          + viscous - Integral(m_p, Div(m_v)) + Integral(Div(m_u), m_q) +
          Integral(m_cfg.pressurePenalty * m_p, m_q)

          + BoundaryIntegral(m_pIn * normal, m_v).over(m_inlets) +
          BoundaryIntegral(m_pOut * normal, m_v).over(m_cfg.outlet)

          + BoundaryIntegral(m_cfg.inletImpedance * uNormal, m_v).over(m_inlets) +
          BoundaryIntegral(m_mitralZ * uNormal, m_v).over(m_cfg.outlet)

          + BoundaryIntegral(m_cfg.inletTangentialDamping * (m_u - uNormal), m_v)
              .over(m_inlets)

          + BoundaryIntegral(inletBackflow * m_u, m_v).over(m_inlets) +
          BoundaryIntegral(outletBackflow * m_u, m_v).over(m_cfg.outlet)

          + DirichletBC(m_u, zero).on(m_cfg.wall);

        m_flow = oseen;

        if (m_cfg.newton)
        {
          m_flow += Integral(rho * Jacobian(m_uLin) * m_u, m_v);
          m_flow -= Integral(rho * Jacobian(m_uLin) * m_uLin, m_v);
          m_flow += Integral((0.5 * rho) * Div(m_u), Dot(m_uLin, m_v));
          m_flow -= Integral((0.5 * rho) * Div(m_uLin) * m_uLin, m_v);

          const auto enters = Copos::Flow::enters(m_uLin, normal);
          const auto addBackflow = [&](Real scale, const auto& tags) {
            const Real factor = 0.5 * rho * scale;
            auto derivative =
              BoundaryIntegral(factor * enters * Dot(normal, m_u), Dot(m_uLin, m_v));
            auto value = BoundaryIntegral(
              factor * Copos::Flow::entering(m_uLin, normal) * m_uLin, m_v);
            derivative.over(tags).setOrder(3 * K);
            value.over(tags).setOrder(3 * K);
            m_flow -= derivative;
            m_flow -= value;
          };
          addBackflow(m_cfg.inletBackflowStabilization, m_inlets);
          addBackflow(m_cfg.outletBackflowStabilization, m_cfg.outlet);
        }

        // Same term as addPressureStabilization(), for the equal-order pair.
        if (m_pressureScale > 0)
        {
          const auto sqrtP = cellFunction(m_sqrtPressure);
          auto gradient = Integral(sqrtP * sqrtP * Grad(m_p), Grad(m_q));
          gradient.setOrder(0);
          auto projection = Integral(sqrtP * vectorOf(m_pressureGradient), Grad(m_q));
          projection.setOrder(1);
          m_flow += gradient;
          m_flow -= projection;
        }
      }

      /// @brief Assigns the wall shear problem, which is then only reassembled.
      void setupWallShear()
      {
        using namespace Rodin::Variational;
        const BoundaryNormal normal(m_mesh);
        const auto& cy = m_cfg.viscosity;
        const auto& uSol = m_u.getSolution();

        // Same form as Atrium::setupWallShear: the viscosity is that of the
        // solved velocity, the traction is built from the recovered rows of
        // its gradient.
        const auto symU = 0.5 * (Jacobian(uSol) + Transpose(Jacobian(uSol)));
        const auto shear =
          Sqrt(cy.gammaRegularization * cy.gammaRegularization + 2.0 * Dot(symU, symU));
        const auto mu = cy.muInf +
          (cy.mu0 - cy.muInf) *
            Pow(1.0 + Pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);

        // The viscosity is factored out of the tangential projection: each
        // occurrence of mu in the expression evaluates the velocity gradient
        // on the incident cell again.
        const auto normalRows = VectorFunction(
          Dot(m_gradRec0, normal), Dot(m_gradRec1, normal), Dot(m_gradRec2, normal));
        const auto wallStress = mu * (normalRows - Dot(normalRows, normal) * normal);

        // The order of the host path, see Atrium::setupWallShear.
        auto traction = BoundaryIntegral(Dot(wallStress, m_wssTest));
        traction.over(m_cfg.wall).setOrder(2 * K);

        const Real reg = 1.0e-3;
        m_wss = BoundaryIntegral(Dot(m_wssTrial, m_wssTest)).over(m_cfg.wall) +
          Integral(reg * m_wssTrial, m_wssTest) - traction;
      }

      Config m_cfg;

      /// @brief Multipliers of the subscales, see SplitSubscalesParameters.
      const Real m_convectionScale = m_cfg.useVMS ? m_cfg.vmsScale : 0;
      const Real m_divergenceScale = m_cfg.useVMS ? m_cfg.gradDivScale : 0;
      const Real m_pressureScale = m_cfg.template getPressureScale<K>();

      Rodin::FlatSet<AtriumBase::Attribute> m_inlets;
      MeshType m_mesh;
      VectorFESType m_vh;
      ScalarFESType m_sh;

      VectorTrialFunctionType m_u;
      ScalarTrialFunctionType m_p;
      VectorTestFunctionType m_v;
      ScalarTestFunctionType m_q;
      VectorGridFunctionType m_uOld;
      VectorGridFunctionType m_uLin;

      ScalarTrialFunctionType m_sTrial;
      ScalarTestFunctionType m_sTest;
      VectorTrialFunctionType m_wTrial;
      VectorTestFunctionType m_wTest;

      // Projections of the convection, sqrt(tau_c) div u and sqrt(tau_p) grad p.
      FluxFormType m_projectionLoad;
      ScalarGridFunctionType m_divergence;
      std::array<ScalarGridFunctionType, 3> m_convection;
      std::array<ScalarGridFunctionType, 3> m_pressureGradient;

      // Scalars of the openings, constant fields the assembled form reads.
      ScalarGridFunctionType m_pIn;
      ScalarGridFunctionType m_pOut;
      ScalarGridFunctionType m_mitralZ;

      // Wall shear stress recovery and its cycle accumulators.
      VectorTrialFunctionType m_wssTrial;
      VectorTestFunctionType m_wssTest;
      VectorGridFunctionType m_gradRec0;
      VectorGridFunctionType m_gradRec1;
      VectorGridFunctionType m_gradRec2;
      VectorGridFunctionType m_wallNodes;
      VectorGridFunctionType m_netShear;
      ScalarGridFunctionType m_absShear;
      ScalarGridFunctionType m_shearMagnitude;

      // Fluxes through the openings.
      ScalarTestFunctionType m_qFlux;
      ScalarGridFunctionType m_one;
      FluxFormType m_flux;

      FlowProblemType m_flow;
      FlowSolverType m_flowKSP;
      ScalarProblemType m_scalarProjection;
      ScalarSolverType m_scalarProjectionKSP;
      VectorProblemType m_vectorProjection;
      VectorSolverType m_vectorProjectionKSP;
      VectorProblemType m_wss;
      VectorSolverType m_wssKSP;

      bool m_fieldSplitsSet = false;

      /// @brief Viscosity of every cell at the previous velocity, P1 only.
      CellValues m_cellViscosity;

      /// @brief Parameter tau_s of every cell.
      CellValues m_convectionParameter;

      /// @brief Square root of the grad-div parameter of every cell.
      CellValues m_sqrtDivergence;

      /// @brief Square root of the pressure parameter of every cell, if any.
      CellValues m_sqrtPressure;

      /// @brief Components of the velocity subscale of every cell.
      std::array<CellValues, 3> m_subscale;

      /// @brief Quadrature of the mean residual of a cell.
      ::Kokkos::View<Real**, MemorySpace> m_subscalePoints;
      CellValues m_subscaleWeights;

      /// @brief Velocity node at the vertex of each owned P1 coefficient, K > 1 only.
      ::Kokkos::View<Rodin::Index*, MemorySpace> m_shearNodes;

      /// @brief Host copy of m_shearNodes, for fields kept in host memory.
      ::Kokkos::View<Rodin::Index*, ::Kokkos::HostSpace> m_shearNodesHost;
  };
}

#endif

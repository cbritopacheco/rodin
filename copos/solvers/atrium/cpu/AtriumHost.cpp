/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AtriumHost.cpp
 * @brief Host members of Atrium<K>.
 *
 * Compiled once per velocity degree, which RODIN_EXAMPLES_ATRIUM_K sets
 * (copos/solvers/CMakeLists.txt): the device compiler then works on
 * smaller units, in parallel.
 */
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <petscsys.h>
#include <petscvec.h>

#include <Rodin/Alert.h>
#include <Rodin/Configure.h>

#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

#include "Atrium.h"
#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
#include "AtriumDevice.h"
#endif
#include "Copos/Flow/Backflow.h"
#include "Copos/Run/CoronaryArteryAlerts.h"
#include "Copos/Run/CoronaryArteryTiming.h"

#ifndef RODIN_EXAMPLES_ATRIUM_K
#error "RODIN_EXAMPLES_ATRIUM_K, the velocity degree to instantiate, is not defined."
#endif

namespace Rodin::Examples::Heart
{
  using namespace Rodin;
  using namespace Rodin::Math;
  using namespace Rodin::Solver;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  namespace
  {
    constexpr int RootRank = 0;

    void setPrefixedDefault(
      const std::string& prefix, const char* suffix, const char* value)
    {
      const std::string name = "-" + prefix + suffix;
      PetscBool set = PETSC_FALSE;
      PetscErrorCode ierr =
        PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &set);
      assert(ierr == PETSC_SUCCESS);
      if (!set)
      {
        ierr = PetscOptionsSetValue(PETSC_NULLPTR, name.c_str(), value);
        assert(ierr == PETSC_SUCCESS);
      }
      (void)ierr;
    }

    /// @brief The projections invert mass matrices: CG + Jacobi, never the
    ///        global direct solver used by the coupled flow system.
    void configureMassSolver(Rodin::Solver::KSP& ksp, const std::string& prefix)
    {
      setPrefixedDefault(prefix, "ksp_type", "cg");
      setPrefixedDefault(prefix, "pc_type", "jacobi");
      ksp.setPrefix(prefix);
    }
  }

  template <size_t K>
  Atrium<K>::Atrium(const Context::MPI& context, const Config& cfg)
    : m_cfg(cfg),
      m_input(makeInput(m_cfg)),
      m_model(m_input),
      m_mesh(makeMesh(context, m_cfg)),
      m_xdmf(context.getCommunicator(), m_cfg.xdmfBasename),
      m_inletSet(m_cfg.inlets.begin(), m_cfg.inlets.end()),
      m_vh(std::integral_constant<size_t, K>{}, m_mesh, m_mesh.getSpaceDimension()),
      m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
      m_wh(std::integral_constant<size_t, 1>{}, m_mesh, m_mesh.getSpaceDimension()),
      m_u(m_vh),
      m_p(m_sh),
      m_v(m_vh),
      m_q(m_sh),
      m_uOld(m_vh),
      m_uLin(m_vh),
      m_meshVelocity(m_wh),
      m_subscales(makeSubscalesParameters(m_cfg), m_sh, m_wh),
      m_wTrial(m_vh),
      m_wTest(m_vh),
      m_th(m_sh),
      m_fg(m_sh),
      m_fn(m_sh),
      m_vth(m_sh),
      m_vfg(m_sh),
      m_vfn(m_sh),
      m_thCur(m_sh),
      m_fgCur(m_sh),
      m_fnCur(m_sh),
      m_thPrev(m_sh),
      m_fgPrev(m_sh),
      m_fnPrev(m_sh),
      m_wallNodes(m_vh),
      m_wss(m_vh),
      m_gradRec0(m_vh),
      m_gradRec1(m_vh),
      m_gradRec2(m_vh),
      m_netShear(m_vh),
      m_absShear(m_sh),
      m_shearMagnitude(m_sh),
      m_tawss(m_sh),
      m_osi(m_sh),
      m_activation(m_sh),
      m_qFlux(m_sh),
      m_one(m_sh),
      m_flux(m_qFlux),
      m_flow(m_u, m_p, m_v, m_q),
      m_flowKSP(m_flow),
      m_species(m_th, m_fg, m_fn, m_vth, m_vfg, m_vfn),
      m_speciesKSP(m_species),
      m_vectorProjection(m_wTrial, m_wTest),
      m_vectorProjectionKSP(m_vectorProjection),
      m_wssTrial(m_vh),
      m_wssTest(m_vh),
      m_wssProjection(m_wssTrial, m_wssTest),
      m_wssKSP(m_wssProjection)
  {
    // Queried on every rank, printed on one: nothing that may reduce over the
    // communicator belongs inside a root-only branch.
    const auto cellCount = m_mesh.getCellCount();
    const auto vertexCount = m_mesh.getVertexCount();
    const auto velocityDOFs = m_vh.getSize();
    const auto pressureDOFs = m_sh.getSize();

    if (isRoot())
    {
      Alert::Info() << "[mesh] cells=" << cellCount << " vertices=" << vertexCount
                    << " velocity DOFs=" << velocityDOFs
                    << " pressure DOFs=" << pressureDOFs << Alert::Raise;
    }
  }

  template <size_t K>
  Atrium<K>::~Atrium() = default;

  template <size_t K>
  bool Atrium<K>::isRoot() const
  {
    return m_mesh.getContext().getCommunicator().rank() == RootRank;
  }

  template <size_t K>
  typename Atrium<K>::MeshType Atrium<K>::makeMesh(
    const Context::MPI& context, const Config& cfg)
  {
    const auto& comm = context.getCommunicator();

    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == RootRank)
    {
      Geometry::Mesh<Context::Local> mesh;
      mesh.load(cfg.meshPath, IO::FileFormat::MEDIT);

      if (mesh.getSpaceDimension() != 3)
        throw std::runtime_error("Atrium expects a 3D tetrahedral mesh.");

      const size_t D = mesh.getDimension();
      mesh.getConnectivity().compute(D, D);
      mesh.getConnectivity().compute(D, 0);
      mesh.getConnectivity().compute(D, D - 1);
      mesh.getConnectivity().compute(D - 1, D);
      mesh.getConnectivity().compute(D - 1, 0);
      mesh.getConnectivity().compute(D - 1, 1);
      mesh.getConnectivity().compute(1, 0);

#ifdef RODIN_USE_SCOTCH
      Scotch::Partitioner partitioner(mesh);
#else
      Geometry::BalancedCompactPartitioner partitioner(mesh);
#endif
      partitioner.partition(static_cast<size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(RootRank);
    }

    MeshType mesh = sharder.gather(RootRank);
    mesh.scale(cfg.meshScale);

    const size_t D = mesh.getDimension();
    mesh.getConnectivity().compute(D, D);
    mesh.getConnectivity().compute(D, 0);
    mesh.getConnectivity().compute(D, D - 1);
    mesh.getConnectivity().compute(D - 1, D);
    mesh.getConnectivity().compute(D - 1, 0);
    mesh.getConnectivity().compute(D - 1, 1);
    mesh.getConnectivity().compute(1, 0);
    mesh.reconcile(2);
    mesh.reconcile(1);

    return mesh;
  }

  template <size_t K>
  typename Atrium<K>::Model::Input Atrium<K>::makeInput(const Config& cfg)
  {
    Model::Input input;

    input.rho = cfg.lv.rho;
    input.R0 = cfg.lv.R0;
    input.d0 = cfg.lv.d0;
    input.Es = cfg.lv.Es;
    input.mu = cfg.lv.mu;
    input.eta = cfg.lv.eta;
    input.alpha = cfg.lv.alpha;
    input.alphaR = cfg.lv.alphaR;
    input.k0 = cfg.lv.k0;
    input.sigma0 = cfg.lv.sigma0;

    input.Rp = cfg.lv.Rp;
    input.Cp = cfg.lv.Cp;
    input.Rd = cfg.lv.Rd;
    input.Cd = cfg.lv.Cd;

    input.proximalRadius = cfg.lv.proximalRadius;
    input.proximalLength = cfg.lv.proximalLength;
    input.distalRadius = cfg.lv.distalRadius;
    input.distalLength = cfg.lv.distalLength;

    input.mu_0 = cfg.lv.mu_0;
    input.mu_Inf = cfg.lv.mu_Inf;
    input.lambda = cfg.lv.lambda;
    input.n = cfg.lv.n;
    input.yasuda = cfg.lv.yasuda;

    input.Kat = cfg.lv.Kat;
    input.Kp = cfg.lv.Kp;
    input.Kar = cfg.lv.Kar;

    input.cavityCapacity = cfg.lv.cavityCapacity;
    input.localTolerance = cfg.lv.localTolerance;
    input.localMaxIterations = static_cast<size_t>(cfg.lv.localMaxIterations);
    input.localDamping = cfg.lv.localDamping;
    input.absRegularization = cfg.lv.absRegularization;

    input.pSv = [p = cfg.lv.systemicVenousPressure](Real) { return p; };
    input.pAt = [p = cfg.atrialPressure](Real t) { return atrialWave(p, t); };
    input.u = [a = cfg.activation](Real t) { return activationWave(a, t); };
    input.m0 = [low = cfg.lv.relaxationM0Low, high = cfg.lv.relaxationM0High,
                 lowEc = cfg.lv.relaxationM0LowEc,
                 highEc = cfg.lv.relaxationM0HighEc](Real ec) {
      if (highEc <= lowEc || ec >= highEc)
        return high;
      if (ec <= lowEc)
        return low;
      const Real s = (ec - lowEc) / (highEc - lowEc);
      return (1.0 - s) * low + s * high;
    };
    input.dm0 = [low = cfg.lv.relaxationM0Low, high = cfg.lv.relaxationM0High,
                  lowEc = cfg.lv.relaxationM0LowEc,
                  highEc = cfg.lv.relaxationM0HighEc](Real ec) {
      if (highEc <= lowEc || ec <= lowEc || ec >= highEc)
        return 0.0;
      return (high - low) / (highEc - lowEc);
    };

    {
      using PassiveEnergy = std::decay_t<decltype(input.passiveEnergy)>;
      typename PassiveEnergy::Parameters hp;
      hp.C0 = cfg.lv.passiveC0;
      hp.C1 = cfg.lv.passiveC1;
      hp.C2 = cfg.lv.passiveC2;
      hp.C3 = cfg.lv.passiveC3;
      input.passiveEnergy = PassiveEnergy(hp);
    }

    return input;
  }

  template <size_t K>
  Real Atrium<K>::activationWave(const Activation& cfg, Real t)
  {
    const Real T = cfg.period;
    const Real tau = t - T * std::floor(t / T);

    auto ss = [](Real s) {
      s = s < 0.0 ? 0.0 : (s > 1.0 ? 1.0 : s);
      return s * s * (3.0 - 2.0 * s);
    };

    if (tau < cfg.tRampStart)
      return 0.0;
    if (tau < cfg.tRampEnd)
    {
      return cfg.positiveValue *
        ss((tau - cfg.tRampStart) / (cfg.tRampEnd - cfg.tRampStart));
    }
    if (tau < cfg.tPlateauEnd)
      return cfg.positiveValue;
    if (tau < cfg.tRelaxEnd)
    {
      return cfg.positiveValue +
        (cfg.negativeValue - cfg.positiveValue) *
        ss((tau - cfg.tPlateauEnd) / (cfg.tRelaxEnd - cfg.tPlateauEnd));
    }
    if (tau < cfg.tNegativeEnd)
      return cfg.negativeValue;
    return cfg.negativeValue *
      (1.0 - ss((tau - cfg.tNegativeEnd) / (T - cfg.tNegativeEnd)));
  }

  template <size_t K>
  Real Atrium<K>::atrialWave(const AtrialPressure& cfg, Real t)
  {
    const Real T = cfg.period;
    const Real tau = t - T * std::floor(t / T);

    auto ss = [](Real s) {
      s = s < 0.0 ? 0.0 : (s > 1.0 ? 1.0 : s);
      return s * s * (3.0 - 2.0 * s);
    };
    auto ramp = [&](Real a, Real b, Real s) { return a + (b - a) * ss(s); };

    if (tau < cfg.t1)
      return ramp(cfg.minValue, cfg.maxValue, tau / cfg.t1);
    if (tau < cfg.t2)
      return cfg.maxValue;
    if (tau < cfg.t3)
      return ramp(cfg.maxValue, cfg.minValue, (tau - cfg.t2) / (cfg.t3 - cfg.t2));
    if (tau < cfg.t4)
      return ramp(cfg.minValue, cfg.secondThreshold, (tau - cfg.t3) / (cfg.t4 - cfg.t3));
    if (tau < cfg.t5)
      return cfg.secondThreshold;
    if (tau < cfg.t6)
      return ramp(cfg.secondThreshold, cfg.minValue, (tau - cfg.t5) / (cfg.t6 - cfg.t5));
    return cfg.minValue;
  }

  template <size_t K>
  Real Atrium<K>::cellSize(const Point& p)
  {
    return std::pow(p.getPolytope().getMeasure(), 1.0 / p.getPolytope().getDimension());
  }

  template <size_t K>
  SplitSubscalesParameters Atrium<K>::makeSubscalesParameters(const Config& cfg)
  {
    SplitSubscalesParameters parameters;
    parameters.density = cfg.rho;
    parameters.timeStep = cfg.dt;
    parameters.convectionScale = cfg.useVMS ? cfg.vmsScale : 0;
    parameters.divergenceScale = cfg.useVMS ? cfg.gradDivScale : 0;
    parameters.pressureScale = cfg.template getPressureScale<K>();
    parameters.viscosity = [cy = cfg.viscosity](Real squaredShear) {
      const Real shear =
        std::sqrt(cy.gammaRegularization * cy.gammaRegularization + squaredShear);
      return cy.muInf +
        (cy.mu0 - cy.muInf) *
        std::pow(1.0 + std::pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);
    };
    return parameters;
  }

  template <size_t K>
  void Atrium<K>::axpy(Real a, const ::Vec& x, ::Vec& y)
  {
    PetscErrorCode ierr = VecAXPY(y, a, x);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateBegin(y, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(y, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  template <size_t K>
  Atrium<K>& Atrium<K>::initialize()
  {
    setupSpaces();
    setupFlow();
    if (m_cfg.device)
      deviceCreate();
    setupSpecies();
    setupWallShear();

    if (isRoot())
    {
      m_csv.open(m_cfg.csvPath);
      if (!m_csv)
        throw std::runtime_error("Failed to open " + m_cfg.csvPath);
      writeCSVHeader();
    }

    m_initialized = true;
    return *this;
  }

  template <size_t K>
  void Atrium<K>::setupSpaces()
  {
    Model::State s0;
    s0.t = 0.0;
    s0.y = m_cfg.lv.initialY;
    s0.v = m_cfg.lv.initialV;
    s0.pv = m_input.pAt(0.0) + m_cfg.lv.initialPvOffset;
    s0.par = m_cfg.lv.initialPar;
    s0.pd = m_cfg.lv.initialPd;
    s0.w = m_input.m0(s0.ec);
    m_model.setMaxIterations(m_cfg.lv.maxIterations)
      .setAbsoluteTolerance(m_cfg.lv.absoluteTolerance)
      .setRelativeTolerance(m_cfg.lv.relativeTolerance)
      .setStepTolerance(m_cfg.lv.stepTolerance)
      .setDampingFactor(m_cfg.lv.dampingFactor);
    m_model.initialize(s0);

    const auto zeroVector = Math::SpatialVector<Real>{{0.0, 0.0, 0.0}};

    m_uOld = zeroVector;
    m_uLin = zeroVector;
    m_meshVelocity = zeroVector;
    m_wss = zeroVector;
    m_netShear = zeroVector;
    m_gradRec0 = zeroVector;
    m_gradRec1 = zeroVector;
    m_gradRec2 = zeroVector;

    m_absShear = Real(0);
    m_shearMagnitude = Real(0);
    m_tawss = Real(0);
    m_osi = Real(0);
    m_activation = Real(0);
    m_one = Real(1);

    const Real fg0 =
      m_cfg.thrombosis.fibrinogenSinusRhythm / m_cfg.thrombosis.fibrinogenMolarMass;
    m_thCur = Real(0);
    m_thPrev = Real(0);
    m_fnCur = Real(0);
    m_fnPrev = Real(0);
    m_fgCur = fg0;
    m_fgPrev = fg0;

    configureMassSolver(m_vectorProjectionKSP, "atrium_vproj_");
    configureMassSolver(m_wssKSP, "atrium_wss_");

    // The options without a prefix are those of the flow, whose field split
    // does not know the three species.
    setPrefixedDefault("atrium_species_", "ksp_type", "gmres");
    setPrefixedDefault("atrium_species_", "ksp_rtol", "1e-10");
    setPrefixedDefault("atrium_species_", "pc_type", "bjacobi");
    m_speciesKSP.setPrefix("atrium_species_");

    m_u.setName("velocity");
    m_p.setName("pressure");
    m_thCur.setName("thrombin");
    m_fgCur.setName("fibrinogen");
    m_fnCur.setName("fibrin");
    m_tawss.setName("TAWSS");
    m_osi.setName("OSI");
    m_activation.setName("activation");
    m_wss.setName("shearStress");

    m_xdmf.setMesh(m_mesh);
    m_xdmf.add("velocity", m_u.getSolution());
    m_xdmf.add("pressure", m_p.getSolution());
    m_xdmf.add("thrombin", m_thCur);
    m_xdmf.add("fibrinogen", m_fgCur);
    m_xdmf.add("fibrin", m_fnCur);
    m_xdmf.add("TAWSS", m_tawss);
    m_xdmf.add("OSI", m_osi);
    m_xdmf.add("activation", m_activation);
    m_xdmf.add("shearStress", m_wss);

    m_outletArea = boundaryArea(m_cfg.outlet);
    m_pIn = m_cfg.inletPressureMean;
    m_pOut = m_model.getState().pv;
    m_outletPressure = m_pIn;
    m_mitralZ = m_cfg.mitralResistanceOpen * m_outletArea;

    if (isRoot())
    {
      Alert::Info() << "[outlet] area = " << m_outletArea << " m^2  pv0 = " << m_pOut
                    << " Pa" << Alert::Raise;
    }
  }

  template <size_t K>
  Real Atrium<K>::boundaryArea(Attribute tag)
  {
    m_flux = BoundaryIntegral(m_one, m_qFlux).over(tag);
    m_flux.assemble();
    return std::max<Real>(m_flux(m_one), 1e-12);
  }

  template <size_t K>
  void Atrium<K>::setupFlow()
  {
    const size_t dim = m_mesh.getSpaceDimension();
    const auto normal = BoundaryNormal(m_mesh);
    const Real rho = m_cfg.rho;

    const auto uNormal = Dot(m_u, normal) * normal;
    const auto uTangential = m_u - uNormal;

    // The incoming kinetic energy is max(-u.n, 0) on every pressure boundary,
    // inlets included. With the outward normal, v = u in the convective pair
    // leaves (rho/2) int_G (u^n.n)|u|^2 on the left: where fluid enters this
    // is a cubic, unbounded energy source, which this term cancels.
    // max(+u.n, 0) would add to the branch that is already dissipative. The
    // cancellation needs the velocity that convects: u^n, or the iterate.
    const auto inletBackflow = 0.5 * rho * m_cfg.inletBackflowStabilization *
      Copos::Flow::entering(m_uLin, normal);
    const auto outletBackflow = 0.5 * rho * m_cfg.outletBackflowStabilization *
      Copos::Flow::entering(m_uLin, normal);

    // Time-dependent scalars enter through these, so the form is assigned once
    // and only reassembled.
    RealFunction pInFn = [this](const Point&) { return m_pIn; };
    RealFunction pOutFn = [this](const Point&) { return m_pOut; };
    RealFunction mitralFn = [this](const Point&) { return m_mitralZ; };

    // Inertia, convection with its skew-symmetric half, viscosity and the
    // subscales of the convection and of the divergence, with order 3K - 1.
    // AtriumDevice.h writes the same terms with the same orders.
    const OseenStep step(m_uOld, m_meshVelocity, m_subscales);

    m_flow = FlowBilinearIntegrator(step, m_u, m_v) - FlowLinearIntegrator(step, m_v) -
      Integral(m_p, Div(m_v)) + Integral(Div(m_u), m_q) +
      m_cfg.pressurePenalty * Integral(m_p, m_q)

      + BoundaryIntegral(pInFn * Dot(m_v, normal)).over(m_inletSet) +
      BoundaryIntegral(pOutFn * Dot(m_v, normal)).over(m_cfg.outlet)

      // Source impedance of the pressure inlets and mitral resistance,
      // both positive semidefinite and assembled implicitly.
      + m_cfg.inletImpedance * BoundaryIntegral(Dot(uNormal, m_v)).over(m_inletSet) +
      BoundaryIntegral(mitralFn * Dot(uNormal, m_v)).over(m_cfg.outlet)

      + m_cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(uTangential, m_v)).over(m_inletSet)

      + BoundaryIntegral(inletBackflow * Dot(m_u, m_v)).over(m_inletSet) +
      BoundaryIntegral(outletBackflow * Dot(m_u, m_v)).over(m_cfg.outlet)

      + DirichletBC(m_u, Zero(dim)).on(m_cfg.wall);

    // The equal-order pair needs it, the Taylor-Hood one does not.
    if (m_cfg.template getPressureScale<K>() > 0)
      addPressureStabilization(m_flow, m_subscales, m_p, m_q);

    // Newton linearisation of rho ((u . grad) u + (div u) u / 2) about the
    // iterate u^k. The step holds both terms with the convecting velocity u^n,
    // which is moved to u^k; the rest is the derivative with respect to the
    // convecting velocity on the left and its value at u^k on the right. The two
    // terms leave a flux through the boundary only if they share that velocity.
    if (m_cfg.newton)
    {
      const auto divergence = Div(m_uLin) - Div(m_uOld);
      m_flow += rho * Integral(Dot(Mult(Jacobian(m_u), m_uLin - m_uOld), m_v));
      m_flow += rho * Integral(Dot(Mult(Jacobian(m_uLin), m_u), m_v));
      m_flow -= rho * Integral(Dot(Mult(Jacobian(m_uLin), m_uLin), m_v));
      m_flow += 0.5 * rho * Integral(divergence * Dot(m_u, m_v));
      m_flow += 0.5 * rho * Integral(Div(m_u), Dot(m_uLin, m_v));
      m_flow -= 0.5 * rho * Integral(Div(m_uLin) * Dot(m_uLin, m_v));

      // Same for the backflow terms. The derivative of max(-u . n, 0) is
      // -(u . n) where the iterate enters and zero elsewhere.
      const auto flux = Dot(m_uLin, normal);
      const auto enters = Max(-flux, 0.0) / Sqrt(flux * flux + 1e-30);
      const auto addBackflow = [&](Real scale, const auto& tags) {
        const Real factor = 0.5 * rho * scale;
        auto derivative =
          BoundaryIntegral(factor * enters * Dot(m_u, normal), Dot(m_uLin, m_v));
        auto value = BoundaryIntegral(
          factor * Copos::Flow::entering(m_uLin, normal) * Dot(m_uLin, m_v));
        derivative.over(tags).setOrder(3 * K);
        value.over(tags).setOrder(3 * K);
        m_flow -= derivative;
        m_flow -= value;
      };
      addBackflow(m_cfg.inletBackflowStabilization, m_inletSet);
      addBackflow(m_cfg.outletBackflowStabilization, m_cfg.outlet);
    }
  }

  template <size_t K>
  Real Atrium<K>::crosswind(const Point& p, Real cur, Real prev,
    const Math::SpatialVector<Real>& gradient, Real diffusivity, Real reaction) const
  {
    const Real gn = std::sqrt(Math::dot(gradient, gradient));
    if (gn < 1.0e-14)
      return 0.0;
    const auto uc = m_uOld.getValue(p);
    const Real residual = (cur - prev) / m_cfg.dt + Math::dot(uc, gradient) + reaction;
    return std::max<Real>(0.0,
      m_cfg.crosswindC * std::abs(residual) * cellSize(p) / (2.0 * gn) - diffusivity);
  }

  template <size_t K>
  void Atrium<K>::setupSpecies()
  {
    const Real Dth = m_cfg.thrombosis.diffusivityThrombin;
    const Real Dfg = m_cfg.thrombosis.diffusivityFibrinogen;
    const Real Dfn = m_cfg.thrombosis.diffusivityFibrin;
    const Real keff = m_cfg.thrombosis.reactionRate;
    const Real temam = 0.5 * m_cfg.speciesTemamScale;
    const Real scale = m_cfg.thrombosis.stabilizationScale;
    const Real dt = m_cfg.dt;
    const Real fg0 =
      m_cfg.thrombosis.fibrinogenSinusRhythm / m_cfg.thrombosis.fibrinogenMolarMass;

    // Cell Peclet is of order 1e6 here: these are essentially pure advection
    // problems and their tau is set by the advective and transient scales, not
    // by the flow's tau.
    RealFunction tauThFn = [this, Dth, scale, dt](const Point& p) {
      const auto uc = m_uOld.getValue(p);
      return scale * supgTau(cellSize(p), std::sqrt(Math::dot(uc, uc)), Dth, 0.0, dt);
    };
    RealFunction tauFgFn = [this, Dfg, keff, scale, dt](const Point& p) {
      const auto uc = m_uOld.getValue(p);
      return scale *
        supgTau(cellSize(p), std::sqrt(Math::dot(uc, uc)), Dfg,
          keff * std::abs(m_thCur.getValue(p)), dt);
    };
    RealFunction tauFnFn = [this, Dfn, scale, dt](const Point& p) {
      const auto uc = m_uOld.getValue(p);
      return scale * supgTau(cellSize(p), std::sqrt(Math::dot(uc, uc)), Dfn, 0.0, dt);
    };

    // Codina crosswind: SUPG leaves the crosswind direction free, which is what
    // produces negative concentration bands across shear layers.
    RealFunction invSpeedSqFn = [this](const Point& p) {
      const auto uc = m_uOld.getValue(p);
      const Real u2 = Math::dot(uc, uc);
      return (u2 > 1.0e-20) ? 1.0 / u2 : 0.0;
    };
    RealFunction kdcThFn = [this, Dth](const Point& p) {
      return crosswind(p, m_thCur.getValue(p), m_thPrev.getValue(p),
        Grad(m_thCur).getValue(p), Dth, 0.0);
    };
    RealFunction kdcFgFn = [this, Dfg, keff](const Point& p) {
      return crosswind(p, m_fgCur.getValue(p), m_fgPrev.getValue(p),
        Grad(m_fgCur).getValue(p), Dfg, keff * m_thCur.getValue(p) * m_fgCur.getValue(p));
    };
    RealFunction kdcFnFn = [this, Dfn, keff](const Point& p) {
      return crosswind(p, m_fnCur.getValue(p), m_fnPrev.getValue(p),
        Grad(m_fnCur).getValue(p), Dfn,
        -keff * m_thCur.getValue(p) * m_fgCur.getValue(p));
    };

    const auto pTh = Dot(m_uOld, Grad(m_vth));
    const auto pFg = Dot(m_uOld, Grad(m_vfg));
    const auto pFn = Dot(m_uOld, Grad(m_vfn));

    // Temam correction of the transport, one per species. It is a discrete
    // correction and not part of the strong residual, so it stays out of the
    // SUPG and crosswind residuals below, exactly as the momentum equation
    // keeps its own Temam term out of the VMS residual. It acts on the
    // difference to the inlet value: the discrete divergence is not zero, and
    // the correction of the whole field would not keep a field equal to that
    // value. Only fibrinogen enters with a value other than zero.
    const auto divU = Div(m_uOld);

    // The SUPG history cancels the SUPG mass once a species is steady, so it
    // takes its rule; tau, a callable, declares none and would give one point.
    const auto withOrder = [](auto integral) {
      constexpr size_t MassOrder = 2;
      integral.setOrder(MassOrder);
      return integral;
    };

    m_species = (1.0 / dt) * Integral(m_th, m_vth) -
      (1.0 / dt) * Integral(m_thCur, m_vth) + Dth * Integral(Grad(m_th), Grad(m_vth)) +
      Integral(Dot(m_uOld, Grad(m_th)), m_vth) + temam * Integral(divU * m_th, m_vth)

      + (1.0 / dt) * Integral(m_fg, m_vfg) - (1.0 / dt) * Integral(m_fgCur, m_vfg) +
      Dfg * Integral(Grad(m_fg), Grad(m_vfg)) + Integral(Dot(m_uOld, Grad(m_fg)), m_vfg) +
      temam * Integral(divU * m_fg, m_vfg) - temam * fg0 * Integral(divU, m_vfg) +
      keff * Integral(m_thCur * m_fg, m_vfg)

      + (1.0 / dt) * Integral(m_fn, m_vfn) - (1.0 / dt) * Integral(m_fnCur, m_vfn) +
      Dfn * Integral(Grad(m_fn), Grad(m_vfn)) + Integral(Dot(m_uOld, Grad(m_fn)), m_vfn) +
      temam * Integral(divU * m_fn, m_vfn) -
      keff * Integral(m_thCur * m_fg, m_vfn)

      // Endothelial thrombin flux: a surface flux, armed by the cycle indices.
      - m_cfg.thrombosis.thrombinWallFlux *
        BoundaryIntegral(m_activation * m_vth).over(m_cfg.wall)

      // SUPG. Only fibrinogen has a sink proportional to its own unknown.
      + (1.0 / dt) * Integral(tauThFn * m_th, pTh) -
      (1.0 / dt) * withOrder(Integral(tauThFn * m_thCur, pTh)) +
      Integral(tauThFn * Dot(m_uOld, Grad(m_th)), pTh)

      + (1.0 / dt) * Integral(tauFgFn * m_fg, pFg) -
      (1.0 / dt) * withOrder(Integral(tauFgFn * m_fgCur, pFg)) +
      Integral(tauFgFn * Dot(m_uOld, Grad(m_fg)), pFg) +
      keff * Integral(tauFgFn * m_thCur * m_fg, pFg)

      + (1.0 / dt) * Integral(tauFnFn * m_fn, pFn) -
      (1.0 / dt) * withOrder(Integral(tauFnFn * m_fnCur, pFn)) +
      Integral(tauFnFn * Dot(m_uOld, Grad(m_fn)), pFn) -
      keff * Integral(tauFnFn * m_thCur * m_fg, pFn)

      // Codina crosswind, one pair per species.
      + Integral(kdcThFn * Grad(m_th), Grad(m_vth)) -
      Integral(kdcThFn * invSpeedSqFn * Dot(m_uOld, Grad(m_th)), Dot(m_uOld, Grad(m_vth)))

      + Integral(kdcFgFn * Grad(m_fg), Grad(m_vfg)) -
      Integral(kdcFgFn * invSpeedSqFn * Dot(m_uOld, Grad(m_fg)), Dot(m_uOld, Grad(m_vfg)))

      + Integral(kdcFnFn * Grad(m_fn), Grad(m_vfn)) -
      Integral(kdcFnFn * invSpeedSqFn * Dot(m_uOld, Grad(m_fn)), Dot(m_uOld, Grad(m_vfn)))

      // Pure advection needs a Dirichlet condition on the inflow boundary;
      // fresh blood carries plasma fibrinogen and no thrombin or fibrin.
      + DirichletBC(m_th, RealFunction(Real(0))).on(m_inletSet) +
      DirichletBC(m_fn, RealFunction(Real(0))).on(m_inletSet) +
      DirichletBC(m_fg, RealFunction(fg0)).on(m_inletSet);
  }

  template <size_t K>
  void Atrium<K>::setupWallShear()
  {
    const auto normal = BoundaryNormal(m_mesh);
    const auto& cy = m_cfg.viscosity;
    const auto& uSol = m_u.getSolution();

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

    // The viscosity has no polynomial degree, and without an explicit order the
    // load is integrated with the degree K of the test function alone. The
    // recovered rows have degree K too: the product needs 2K, with the
    // viscosity counted as order 0 as in the viscous term. For K = 2 the
    // inferred order leaves errors of 17 % on a field the recovery reproduces
    // exactly (WallRecoveryTest). Same order in AtriumDevice.h.
    auto traction = BoundaryIntegral(Dot(wallStress, m_wssTest));
    traction.over(m_cfg.wall).setOrder(2 * K);

    const Real reg = 1.0e-3;
    m_wssProjection = BoundaryIntegral(Dot(m_wssTrial, m_wssTest)).over(m_cfg.wall) +
      reg * Integral(Dot(m_wssTrial, m_wssTest)) - traction;

    // One at the nodes of the wall and zero elsewhere. Off the wall the
    // recovery only solves reg M x = 0, whose solution alternates in sign from
    // node to node, so the stress and the cycle indices are kept on the wall.
    m_wallNodes = Math::SpatialVector<Real>{{0.0, 0.0, 0.0}};
    m_wallNodes.project(Region::Boundary, VectorFunction{Real(1), Real(1), Real(1)},
      [this](const Polytope& facet) { return isWall(facet); });
    if (m_cfg.device)
      deviceSetWallNodes();
  }

  template <size_t K>
  bool Atrium<K>::isWall(const Geometry::Polytope& facet) const
  {
    const auto a = m_mesh.getAttribute(facet.getDimension(), facet.getIndex());
    return a && *a == m_cfg.wall;
  }

  template <size_t K>
  bool Atrium<K>::advance0D()
  {
    const auto rep = m_model.step(m_cfg.dt);
    m_pOut = m_model.getState().pv;

    if (isRoot())
    {
      const auto& s = m_model.getState();
      ZeroDInfo() << (rep.converged ? "converged" : "NOT converged")
                  << "  iter=" << rep.iterations << "  |F|=" << rep.finalResidual
                  << "  |  pv=" << s.pv << " par=" << s.par << " pd=" << s.pd << " Pa"
                  << Alert::Raise;
    }

    return rep.converged;
  }

#ifndef RODIN_EXAMPLES_ATRIUM_DEVICE
  template <size_t K>
  void Atrium<K>::deviceCreate()
  {
    Alert::Exception() << "-atrium_device requires a build with Kokkos and PETSc."
                       << Alert::Raise;
  }

  template <size_t K>
  void Atrium<K>::deviceBegin(int)
  {}

  template <size_t K>
  void Atrium<K>::deviceAssemble()
  {}

  template <size_t K>
  ::KSP Atrium<K>::deviceSolve(PetscInt)
  {
    return nullptr;
  }

  template <size_t K>
  ::KSP Atrium<K>::deviceKSP()
  {
    return nullptr;
  }

  template <size_t K>
  void Atrium<K>::deviceEnd()
  {}

  template <size_t K>
  void Atrium<K>::deviceSetWallNodes()
  {}

  template <size_t K>
  void Atrium<K>::deviceWallShear()
  {}

  template <size_t K>
  void Atrium<K>::deviceFluxes()
  {}

  template <size_t K>
  void Atrium<K>::devicePullWallShear()
  {}

  template <size_t K>
  void Atrium<K>::devicePullCycle()
  {}
#endif

  template <size_t K>
  bool Atrium<K>::solveFlow()
  {
    // One pass solves the Oseen step; under Newton the passes are repeated,
    // each from the previous iterate, until the relative update is small.
    const int passes = m_cfg.newton ? m_cfg.newtonMaxIterations : 1;
    ::KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    m_nonlinearIterations = 0;
    m_linearIterations = 0;
    m_update = 0.0;
    bool converged = !m_cfg.newton;

    for (int pass = 0; pass < passes; ++pass)
    {
      const auto vmsStart = CoronaryClock::now();

      // The parameters and the projections are those of the previous step in
      // every pass, so that the Newton passes solve a problem whose sole
      // nonlinearity is the convective term.
      if (m_cfg.device)
        deviceBegin(pass);
      else if (pass == 0)
        m_subscales.setTransport(m_uOld, m_meshVelocity);
      m_timing.vms += secondsSince(vmsStart);

      if (isRoot())
      {
        ThreeDInfo() << "Assembling the flow system ("
                     << (m_vh.getSize() + m_sh.getSize()) << " unknowns) ..."
                     << Alert::Raise;
        std::cout.flush();
      }

      const auto assemblyStart = CoronaryClock::now();
      if (m_cfg.device)
        deviceAssemble();
      else
        m_flow.assemble();
      m_timing.assembly += secondsSince(assemblyStart);

      if (!m_cfg.device && !m_flowFieldSplitsSet)
      {
        if (isRoot())
          ThreeDInfo() << "Creating field splits ..." << Alert::Raise;
        m_flow.setFieldSplits();
        m_flowFieldSplitsSet = true;
      }

      if (isRoot())
      {
        ThreeDInfo() << "Solving with PETSc KSP"
                     << (m_step == 0 && pass == 0
                            ? " (first solve: the preconditioner is "
                              "set up here and is the slowest one)"
                            : "")
                     << " ..." << Alert::Raise;
        std::cout.flush();
      }

      const auto solveStart = CoronaryClock::now();
      ::KSP ksp = m_cfg.device ? deviceKSP() : m_flowKSP.getHandle();
      PetscErrorCode ierr = PETSC_SUCCESS;
      PetscInt iterations = 0;
      bool reused = false;
      for (;;)
      {
        // The kept preconditioner was built with the same mitral resistance:
        // the closed valve adds a Robin term several orders of magnitude
        // larger than the open one, which a kept hierarchy does not know.
        // A direct solver keeps nothing: no iteration would correct the
        // factors of an older matrix.
        PetscBool direct = PETSC_FALSE;
        ierr =
          PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp), KSPPREONLY, &direct);
        assert(ierr == PETSC_SUCCESS);
        reused = m_cfg.pcReuse && !direct && m_pcBuilt && !m_pcRefresh &&
          m_pcMitralZ == m_mitralZ;
        ierr = KSPSetReusePreconditioner(ksp, reused ? PETSC_TRUE : PETSC_FALSE);
        assert(ierr == PETSC_SUCCESS);
        // The solve sets the solver from the options again, which reaches
        // the velocity block once the splits exist.
        if (!reused && !m_cfg.velocityPCOpen.empty())
        {
          ierr = PetscOptionsSetValue(
            PETSC_NULLPTR, "-fieldsplit_velocity_pc_type", velocityPC().c_str());
          assert(ierr == PETSC_SUCCESS);
        }
        // The preconditioner of the open valve gets a bounded attempt, because
        // that of the closed valve can replace it. The option -ksp_max_it has
        // priority over both bounds.
        const bool replaceable = velocityPC() != m_cfg.velocityPCClosed;
        const PetscInt bound = replaceable ? 200 : Rodin::Solver::KSP::DEFAULT_MAXIT;
        if (m_cfg.device)
        {
          deviceSolve(bound);
        }
        else
        {
          using KSPType = Rodin::Solver::KSP;
          m_flowKSP.setTolerances(
            KSPType::DEFAULT_RTOL, KSPType::DEFAULT_ABSTOL, KSPType::DEFAULT_DTOL, bound);
          m_flow.solve(m_flowKSP);
        }
        ierr = KSPGetConvergedReason(ksp, &reason);
        assert(ierr == PETSC_SUCCESS);
        ierr = KSPGetIterationNumber(ksp, &iterations);
        assert(ierr == PETSC_SUCCESS);
        if (!reused)
        {
          m_pcBuilt = true;
          m_pcRefresh = false;
          m_pcMitralZ = m_mitralZ;
          if (pass == 0)
            m_pcFreshIterations = iterations;
          if (reason > 0 || !replaceable)
            break;
          // The point smoothers of the multigrid fail when convection dominates
          // the velocity block, as with P2 once the flow crosses more than a
          // cell per step. The change is kept for the rest of the run.
          if (isRoot())
          {
            KSPInfo() << "Did NOT converge with velocity " << velocityPC() << " after "
                      << iterations << " iterations, continuing with "
                      << m_cfg.velocityPCClosed << Alert::Raise;
          }
          m_cfg.velocityPCOpen = m_cfg.velocityPCClosed;
          m_linearIterations += static_cast<int>(iterations);
          m_pcRefresh = true;
          continue;
        }
        if (reason > 0)
          break;
        // A kept preconditioner that fails is rebuilt and the solve is
        // repeated from where it stopped.
        if (isRoot())
        {
          KSPInfo() << "Did NOT converge with the kept preconditioner after "
                    << iterations << " iterations, rebuilding it" << Alert::Raise;
        }
        m_linearIterations += static_cast<int>(iterations);
        m_pcRefresh = true;
      }
      // The first pass of a step is the one compared with the rebuild: the
      // Newton passes need fewer iterations as they converge.
      if (reused && pass == 0 &&
        static_cast<Real>(iterations) >
          m_cfg.pcRefreshRatio * static_cast<Real>(m_pcFreshIterations))
      {
        m_pcRefresh = true;
      }
      const Real solveTime = secondsSince(solveStart);
      m_timing.solve += solveTime;

      ierr = KSPGetResidualNorm(ksp, &m_residual);
      assert(ierr == PETSC_SUCCESS);
      m_linearIterations += static_cast<int>(iterations);
      ++m_nonlinearIterations;

      // Relative update ||u^{k+1} - u^k||_2 / ||u^{k+1}||_2 of the velocity
      // coefficients, which is the stopping measure of the Newton passes.
      ::Vec& solution = m_u.getSolution().getData();
      ::Vec difference;
      ierr = VecDuplicate(solution, &difference);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecCopy(solution, difference);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAXPY(difference, -1.0, m_uLin.getData());
      assert(ierr == PETSC_SUCCESS);
      PetscReal differenceNorm = 0.0;
      PetscReal solutionNorm = 0.0;
      ierr = VecNorm(difference, NORM_2, &differenceNorm);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(solution, NORM_2, &solutionNorm);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecDestroy(&difference);
      assert(ierr == PETSC_SUCCESS);
      (void)ierr;
      m_update = solutionNorm > 0.0 ? differenceNorm / solutionNorm : 0.0;

      if (isRoot())
      {
        KSPInfo() << (reason > 0 ? "Converged" : "Did NOT converge")
                  << "  iterations = " << iterations << "  (" << solveTime << " s)"
                  << "  pc " << (reused ? "kept" : "built")
                  << (m_cfg.velocityPCOpen.empty() ? "" : " velocity " + velocityPC())
                  << "  pass " << (pass + 1) << "  update = " << m_update << Alert::Raise;
      }

      m_uLin.setData(solution);

      if (reason <= 0 || !std::isfinite(m_update))
        break;
      if (m_cfg.newton && m_update <= m_cfg.newtonRelativeTolerance)
      {
        converged = true;
        break;
      }
    }

    // The projections and the subscale of the step take its own transport and
    // parameters, so they are computed before the velocity is replaced.
    const auto advanceStart = CoronaryClock::now();
    if (m_cfg.device)
      deviceEnd();
    else
      m_subscales.advance(m_uOld, m_u.getSolution(), m_p.getSolution(), m_meshVelocity);
    m_timing.vms += secondsSince(advanceStart);
    m_uOld.setData(m_u.getSolution().getData());

    // A direct solve always "succeeds": check the physics, not the solver.
    m_speed = std::max(std::abs(m_uOld.max()), std::abs(m_uOld.min()));

    if (!converged && isRoot())
    {
      Alert::Warning() << "[flow] Newton did not reach the relative update "
                       << m_cfg.newtonRelativeTolerance << " in " << m_nonlinearIterations
                       << " passes (update = " << m_update << ")" << Alert::Raise;
    }

    return converged && reason > 0 && std::isfinite(m_speed) &&
      m_speed <= m_cfg.maxVelocity;
  }

  template <size_t K>
  void Atrium<K>::computeWallShear()
  {
    const auto shearStart = CoronaryClock::now();
    const auto& uSol = m_u.getSolution();

    if (isRoot() && m_step < 3)
    {
      ThreeDInfo() << "Recovering the wall shear stress ..." << Alert::Raise;
      std::cout.flush();
    }

    if (m_cfg.device)
    {
      // Recovery, magnitude and accumulators all live on the device; the host
      // fields are refreshed when they are written or when the cycle closes.
      deviceWallShear();
      m_timing.shear = secondsSince(shearStart);
      return;
    }

    // A vector of components declares no polynomial degree, so the order is
    // given: K - 1 of the gradient plus K of the test function. For K = 2 the
    // inferred one leaves errors of 60 % in the gradient (WallRecoveryTest).
    const auto recoverRow = [&](size_t i, VectorGridFunctionType& row) {
      const auto jac = Jacobian(uSol);
      projectVector(
        VectorFunction(Component(jac, i, 0), Component(jac, i, 1), Component(jac, i, 2)),
        row, 2 * K - 1);
    };
    recoverRow(0, m_gradRec0);
    recoverRow(1, m_gradRec1);
    recoverRow(2, m_gradRec2);

    m_wssProjection.assemble();
    m_wssProjection.solve(m_wssKSP);
    PetscErrorCode ierr = VecPointwiseMult(
      m_wss.getData(), m_wssTrial.getSolution().getData(), m_wallNodes.getData());
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateBegin(m_wss.getData(), INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(m_wss.getData(), INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    // Cycle accumulators. Two are needed and they are not interchangeable: the
    // vector integral measures how much net direction survives, the scalar one
    // how much shear was applied regardless of direction.
    axpy(m_cfg.dt, m_wss.getData(), m_netShear.getData());

    // Nodal interpolation, NOT an L2 projection. |tau_w| is finite on the wall
    // and zero in the interior; the L2 projection of that onto a continuous P1
    // field undershoots, and a single negative node makes int|tau_w| dt -- and
    // therefore TAWSS, which is non-negative by definition -- come out
    // negative. Interpolating the magnitude at the nodes cannot.
    m_shearMagnitude.project(Sqrt(Dot(m_wss, m_wss)));
    axpy(m_cfg.dt, m_shearMagnitude.getData(), m_absShear.getData());
    m_maxShear = m_shearMagnitude.max();

    m_timing.shear = secondsSince(shearStart);
  }

  template <size_t K>
  void Atrium<K>::closeCycle(Real elapsed)
  {
    if (elapsed <= 0.0)
      return;

    // The three indices live on the wall only: the accumulators vanish at the
    // other nodes, where TAWSS = 0 saturates the activation and OSI is 0/0.
    const auto onWall = [this](const Polytope& facet) { return isWall(facet); };
    m_osi = Real(0);
    m_activation = Real(0);

    // TAWSS = (1/T) int |tau_w| dt. An exact scaling of the accumulator: no
    // projection, no interpolation, no way to change its sign.
    PetscErrorCode ierr = VecCopy(m_absShear.getData(), m_tawss.getData());
    assert(ierr == PETSC_SUCCESS);
    ierr = VecScale(m_tawss.getData(), 1.0 / elapsed);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateBegin(m_tawss.getData(), INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(m_tawss.getData(), INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    // OSI = (1/2)[1 - |int tau_w dt| / int |tau_w| dt]. Both accumulators are
    // built from the same nodal values, so the triangle inequality holds node
    // by node and OSI lands in [0, 1/2] on its own; the clamp is insurance.
    m_osi.project(Region::Boundary, RealFunction([this](const Point& p) -> Real {
      const Real abs = m_absShear.getValue(p);
      if (abs <= 0.0)
        return 0.0;
      const auto net = m_netShear.getValue(p);
      const Real mag = std::sqrt(Math::dot(net, net));
      return std::clamp<Real>(0.5 * (1.0 - mag / abs), 0.0, 0.5);
    }),
      onWall);

    // Smooth, bounded activation: a logistic in the measured shear threshold
    // times the oscillatory index mapped onto [0,1]. Clamped to [0,1] so the
    // endothelial thrombin flux can never turn into a sink -- a negative
    // activation is what drives thrombin, and with it fibrin, negative.
    const Real tauA = m_cfg.thrombosis.activationShearStress;
    const Real width = std::max<Real>(m_cfg.thrombosis.activationShearWidth, 1e-12);
    m_activation.project(Region::Boundary,
      RealFunction([this, tauA, width](const Point& p) -> Real {
        const Real low = 1.0 / (1.0 + std::exp((m_tawss.getValue(p) - tauA) / width));
        const Real osi = std::clamp<Real>(2.0 * m_osi.getValue(p), 0.0, 1.0);
        return std::clamp<Real>(low * osi, 0.0, 1.0);
      }),
      onWall);

    // The ghost entries must be zeroed too, or the next accumulation reads a
    // stale halo.
    const auto zeroWithGhosts = [](::Vec& v) {
      PetscErrorCode e = VecZeroEntries(v);
      assert(e == PETSC_SUCCESS);
      e = VecGhostUpdateBegin(v, INSERT_VALUES, SCATTER_FORWARD);
      assert(e == PETSC_SUCCESS);
      e = VecGhostUpdateEnd(v, INSERT_VALUES, SCATTER_FORWARD);
      assert(e == PETSC_SUCCESS);
      (void)e;
    };

    zeroWithGhosts(m_netShear.getData());
    zeroWithGhosts(m_absShear.getData());
  }

  template <size_t K>
  void Atrium<K>::solveSpecies()
  {
    const auto speciesStart = CoronaryClock::now();

    if (isRoot() && m_step < 3)
    {
      ThreeDInfo() << "Assembling and solving the coagulation kinetics ..."
                   << Alert::Raise;
      std::cout.flush();
    }

    m_species.assemble();
    m_species.solve(m_speciesKSP);

    // History rotates before the current level is overwritten: the crosswind
    // residual needs both c^n and c^{n-1}.
    m_thPrev.setData(m_thCur.getData());
    m_fgPrev.setData(m_fgCur.getData());
    m_fnPrev.setData(m_fnCur.getData());
    m_thCur.setData(m_th.getSolution().getData());
    m_fgCur.setData(m_fg.getSolution().getData());
    m_fnCur.setData(m_fn.getSolution().getData());

    m_timing.species = secondsSince(speciesStart);
  }

  template <size_t K>
  void Atrium<K>::computeFluxes()
  {
    if (m_cfg.device)
    {
      deviceFluxes();
      return;
    }

    const auto normal = BoundaryNormal(m_mesh);
    const auto& uSol = m_u.getSolution();

    m_flux = BoundaryIntegral(Dot(uSol, normal), m_qFlux).over(m_inletSet);
    m_flux.assemble();
    m_qIn = m_flux(m_one);

    m_flux = BoundaryIntegral(Dot(uSol, normal), m_qFlux).over(m_cfg.outlet);
    m_flux.assemble();
    m_qOut = m_flux(m_one);

    m_flux = BoundaryIntegral(m_p.getSolution(), m_qFlux).over(m_cfg.outlet);
    m_flux.assemble();
    m_outletPressure = m_flux(m_one) / m_outletArea;
  }

  template <size_t K>
  void Atrium<K>::writeCSVHeader()
  {
    m_csv << "t,cycle,pIn,pv,par,pd,valveOpen,qIn,qOut,maxU,"
          << "maxTAWSS,maxOSI,maxActivation,maxThrombin,minFibrinogen,maxFibrin\n";
  }

  template <size_t K>
  void Atrium<K>::writeCSVRow(int cycle)
  {
    const auto& s = m_model.getState();
    const Real tawss = m_tawss.max();
    const Real osi = m_osi.max();
    const Real activation = m_activation.max();
    const Real th = m_thCur.max();
    const Real fg = m_fgCur.min();
    const Real fn = m_fnCur.max();

    if (!isRoot())
      return;

    m_csv << m_t << ',' << cycle << ',' << m_pIn << ',' << s.pv << ',' << s.par << ','
          << s.pd << ',' << (m_valveOpen ? 1 : 0) << ',' << m_qIn << ',' << m_qOut << ','
          << m_speed << ',' << tawss << ',' << osi << ',' << activation << ',' << th
          << ',' << fg << ',' << fn << '\n';
    m_csv.flush();
  }

  template <size_t K>
  int Atrium<K>::run()
  {
    if (!m_initialized)
      initialize();

    const Real PI = std::numbers::pi_v<Real>;
    const int stepsPerCycle = static_cast<int>(m_cfg.period / m_cfg.dt + 0.5);
    const int totalCycles = m_cfg.flowCycles + m_cfg.speciesCycles;
    const int totalSteps = m_cfg.maxSteps
      ? std::min(*m_cfg.maxSteps, totalCycles * stepsPerCycle)
      : totalCycles * stepsPerCycle;

    if (isRoot())
    {
      Alert::Info() << "[run] " << totalCycles << " cycles of " << stepsPerCycle
                    << " steps (" << totalSteps << " total); species from cycle "
                    << (m_cfg.flowCycles + 1) << " on; XDMF every " << m_cfg.outputEvery
                    << " steps and at every cycle boundary" << Alert::Raise;
    }

    Real cycleElapsed = 0.0;
    const auto runStart = CoronaryClock::now();

    for (int step = 0; step < totalSteps; ++step)
    {
      m_step = step;
      m_timing = Timing{};
      const auto stepStart = CoronaryClock::now();

      m_t += m_cfg.dt;
      const int cycle = step / stepsPerCycle;
      const bool endOfCycle = (step % stepsPerCycle == stepsPerCycle - 1);

      if (isRoot())
      {
        Alert::Info() << "---- Step " << (step + 1) << "/" << totalSteps << "  cycle "
                      << (cycle + 1) << "/" << totalCycles << "  t = " << m_t
                      << " s  (dt = " << m_cfg.dt << " s"
                      << (cycle < m_cfg.flowCycles ? ", warm-up" : "") << ") ----"
                      << Alert::Raise;
        std::cout.flush();
      }

      const auto zeroDStart = CoronaryClock::now();
      const bool advanced = advance0D();
      m_timing.zeroD = secondsSince(zeroDStart);

      if (!advanced)
      {
        Alert::Exception() << "[0D] Newton did not converge at t = " << m_t
                           << Alert::Raise;
        return 1;
      }

      m_pIn = m_cfg.inletPressureMean +
        m_cfg.inletPressureAmplitude * std::sin(2.0 * PI * m_t / m_cfg.period);

      // Mitral diode, switched on the previous step's outlet pressure.
      m_valveOpen = (m_outletPressure > m_pOut);
      m_mitralZ =
        (m_valveOpen ? m_cfg.mitralResistanceOpen : m_cfg.mitralResistanceClosed) *
        m_outletArea;

      if (!solveFlow())
      {
        Alert::Exception() << "[flow] diverged at step " << (step + 1)
                           << ": max|u| = " << m_speed << " m/s" << Alert::Raise;
        return 1;
      }

      computeWallShear();
      cycleElapsed += m_cfg.dt;

      const auto fluxStart = CoronaryClock::now();
      computeFluxes();
      m_timing.fluxes = secondsSince(fluxStart);

      if (endOfCycle)
      {
        if (m_cfg.device)
          devicePullCycle();
        closeCycle(cycleElapsed);
        cycleElapsed = 0.0;

        // VecMax is collective: every rank must reach it, so the reductions
        // happen outside the root-only print.
        const Real maxTawss = m_tawss.max();
        const Real maxOsi = m_osi.max();
        const Real maxActivation = m_activation.max();

        if (isRoot())
        {
          Alert::Info() << "[cycle " << (cycle + 1) << "/" << totalCycles
                        << "] maxTAWSS=" << maxTawss << " Pa  maxOSI=" << maxOsi
                        << "  maxActivation=" << maxActivation << Alert::Raise;
        }
      }

      if (m_cfg.solveKinetics && cycle >= m_cfg.flowCycles)
        solveSpecies();

      writeCSVRow(cycle);

      // The flow is written from the very first step, so the warm-up cycles are
      // available before the species are switched on.
      const bool output =
        endOfCycle || (m_cfg.outputEvery > 0 && step % m_cfg.outputEvery == 0);
      if (output)
      {
        const auto outputStart = CoronaryClock::now();
        if (m_cfg.device)
          devicePullWallShear();
        m_xdmf.write(m_t).flush();
        m_timing.output = secondsSince(outputStart);
      }

      m_timing.total = secondsSince(stepStart);

      if (isRoot())
      {
        const Real elapsed = secondsSince(runStart);
        const Real perStep = elapsed / static_cast<Real>(step + 1);

        Alert::Info() << "[3D] max|u|=" << m_speed << " m/s  pIn=" << m_pIn
                      << " Pa  pv=" << m_pOut
                      << " Pa  valve=" << (m_valveOpen ? "open" : "closed")
                      << "  qIn=" << m_qIn << "  qOut=" << m_qOut << " m^3/s"
                      << "  max|tau_w|=" << m_maxShear << " Pa" << Alert::Raise;

        Alert::Info() << "[solver] passes=" << m_nonlinearIterations
                      << "  linear iterations=" << m_linearIterations
                      << "  residual=" << m_residual << "  update=" << m_update
                      << Alert::Raise;

        Alert::Info() << "[timing] 0D=" << m_timing.zeroD << "  vms=" << m_timing.vms
                      << "  asm=" << m_timing.assembly << "  ksp=" << m_timing.solve
                      << "  wss=" << m_timing.shear << "  flux=" << m_timing.fluxes
                      << "  species=" << m_timing.species << "  out=" << m_timing.output
                      << "  total=" << m_timing.total << " s  |  ETA "
                      << (perStep * (totalSteps - step - 1) / 60.0) << " min"
                      << Alert::Raise;
        std::cout.flush();
      }
    }

    m_xdmf.close();
    if (isRoot())
      m_csv.close();

    return 0;
  }

  // The device members are instantiated by the AtriumDevice*.cpp units.
  template class Atrium<RODIN_EXAMPLES_ATRIUM_K>;
}

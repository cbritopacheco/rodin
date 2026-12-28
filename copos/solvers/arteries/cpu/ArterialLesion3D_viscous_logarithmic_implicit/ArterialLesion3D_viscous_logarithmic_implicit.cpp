/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArterialLesion3D_viscous_logarithmic_implicit.cpp
 * @brief Driver for pulsatile sPTT/Oldroyd-B flow through an idealised
 *        stenosis or aneurysm in a 3D pipe, fully-implicit log-conformation;
 *        see the header.
 *
 * Run (from the build directory):
 *   mpirun -n 8 ./copos/bin/ArterialLesion3D_viscous_logarithmic_implicit \
 *     -al_mesh ../resources/examples/viscoelastic_fluids/S75_pipe_xcoarse.mesh \
 *     -al_re 300 -al_wo 4 -al_amplitude 0.5 -al_wi 1
 *
 * Options (all prefixed -al_; the header documents each one, Config):
 *   files       mesh, xdmf, csv, waveform
 *   fluid       fluid (sptt|gsptt|cy|newtonian|owens), diameter, rho, eta_s, eta_p,
 *               lambda, ptt_epsilon, lambda0_factor, lambda0_min, eta_ref,
 *               cy_eta_zero, cy_eta_inf, cy_lambda, cy_n, cy_a, two_field,
 *               owens_lambda_h, owens_eta_plasma, owens_a0, owens_a_crit,
 *               owens_gd_crit, owens_gd_max, owens_b_floor, owens_epsilon, owens_n0,
 *               owens_n_inlet
 *   inflow      re, wo, amplitude, wi, de, ramp_cycles, harmonics,
 *               inlet_perturbation, perturbation_cycles, inlet_conformation,
 *               inlet_developed_conformation, inlet_pulsatile_conformation,
 *               inlet_conformation_ramp, start_developed
 *   outflow     outlet_pressure, outlet_conformation_inflow
 *   time        time_order, steps_per_cycle, dt (s, over steps_per_cycle), cycles,
 *               max_steps, adaptive_dt, max_step_retries, dt_shrink, dt_grow,
 *               dt_grow_after, newton_easy, newton_hard, max_velocity_factor
 *   scheme      formulation (psi_rb|exp|psi), vms, dynamic_subscales,
 *               subscale_time_residual, adjoint_reaction, bdf2_extrapolate, psi_skew,
 *               psi_order, wall_kinematics, c1, c2, c3, c4, vms_scale, graddiv_scale,
 *               pressure_scale, stress_div_scale, stress_scale
 *   Newton      conformation_its, conformation_tol, newton_max_step, newton_d2,
 *               newton_predict, newton_predict_safety, newton_calibrate_every,
 *               pc_reuse_solves, pc_reuse_growth, trace_newton, jacobian_check,
 *               jacobian_perturbation
 *   output      output_every, residence_time, dump_stress, dump_max
 * The solver of the flow is that of PETSc without prefix, MUMPS by default.
 *
 * The CSV ends with maxTAWSSLesion, maxOSILesion (tag 5 only) and uyMean,
 * uzMean, the volume means of u_y and u_z over Ubar: both vanish for an
 * axisymmetric flow, so they measure the m = 1 (deflected or tilted jet) mode.
 */
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>
#include <boost/mpi/operations.hpp>

#include <Rodin/Alert.h>
#include <Rodin/Configure.h>

#include "ArterialLesion3D_viscous_logarithmic_implicit.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/CellSize.h"
#include "Copos/Flow/DampedNewton.h"
#include "Copos/Flow/SubscaleFunction.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/CoronaryArteryAlerts.h"
#include "Copos/Run/CoronaryArteryTiming.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/Progress.h"
#include "Copos/Transport/ResidenceTime.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using Copos::Flow::cellSize;
  using Copos::Flow::combine;
  using Copos::Flow::entering;
  using Copos::Flow::logEig;
  using Heart::CoronaryClock;
  using Heart::secondsSince;

  using Driver = ArterialLesion3DViscousLogImplicit;

  namespace
  {
    /// @brief eps(v).
    template <class V>
    auto strain(const V& v)
    {
      return 0.5 * (Jacobian(v) + Transpose(Jacobian(v)));
    }

    /// @brief u u^T. The product of two derivatives along u is ((grad a) u) . ((grad b)
    ///        u) = (grad a (u u^T)) : grad b, with u on the side of the unknown.
    auto dyad(const VectorField& u)
    {
      return PointwiseTensor([&u](const Point& p) -> Eigen::Matrix3d {
        const Eigen::Vector3d value = toEigen(u.getValue(p));
        return value * value.transpose();
      });
    }

    /// @brief Distance to the axis of the pipe, x.
    Real getRadius(const Point& p)
    {
      const auto& x = p.getPhysicalCoordinates();
      return std::sqrt(x(1) * x(1) + x(2) * x(2));
    }

    /// @brief The length of the cell of p along u, or its size if u vanishes.
    Real getStreamlineLength(const Point& p, const Math::SpatialVector<Real>& u)
    {
      const Real speed = std::sqrt(Math::dot(u, u));
      if (!(speed > 0.0))
        return cellSize(p);
      Real low = std::numeric_limits<Real>::max();
      Real high = std::numeric_limits<Real>::lowest();
      for (auto vertex = p.getPolytope().getVertex(); vertex; ++vertex)
      {
        const auto x = vertex->getCoordinates();
        const Real distance = (x(0) * u(0) + x(1) * u(1) + x(2) * u(2)) / speed;
        low = std::min(low, distance);
        high = std::max(high, distance);
      }
      return high > low ? high - low : cellSize(p);
    }

    /// @brief Runs a function and adds its time to a counter.
    template <class Function>
    void addTime(Real& time, const Function& f)
    {
      const auto start = CoronaryClock::now();
      f();
      time += secondsSince(start);
    }
  }

  // ==========================================================================
  // Parameters
  // ==========================================================================
  ArterialLesion3DViscousLogImplicit::ArterialLesion3DViscousLogImplicit(
    const Context::MPI& context, const Config& cfg)
    : m_cfg(cfg),
      // The mesh is written in units of D.
      m_mesh(Copos::Run::loadMesh(context, m_cfg.meshPath, m_cfg.diameter, 3)),
      m_xdmf(context.getCommunicator(), m_cfg.xdmfBasename)
  {
    checkOptions();
    setScales();
    reportParameters();
    reportMesh();
  }

  bool Driver::isRoot() const
  {
    return m_mesh.getContext().getCommunicator().rank() == 0;
  }

  bool Driver::isTwoField() const
  {
    return m_cfg.twoField && m_cfg.blood.isGeneralizedNewtonian();
  }

  void Driver::checkOptions()
  {
    const auto require = [](bool condition, const char* message) {
      if (!condition)
        throw std::runtime_error(message);
    };
    const Config unset;
    const std::string& formulation = m_cfg.formulation;
    const bool isPsi = formulation == "psi";
    const bool isPsiRB = formulation == "psi_rb";
    require(isPsi || isPsiRB || formulation == "exp",
      "formulation must be psi_rb, exp or psi.");
    require(isPsi || !m_cfg.psiSkewAdvection,
      "psi_skew is a term of the psi formulation only.");
    require(isPsi || m_cfg.bdf2Extrapolate == unset.bdf2Extrapolate,
      "bdf2_extrapolate belongs to the psi formulation only.");
    require(isPsiRB || !m_cfg.adjointReaction,
      "adjoint_reaction is a term of the psi_rb formulation only.");
    require(!isPsi ||
        (m_cfg.c1 == unset.c1 && m_cfg.c2 == unset.c2 && m_cfg.c3 == unset.c3 &&
          m_cfg.c4 == unset.c4 && m_cfg.subscaleTimeResidual),
      "c1, c2, c3, c4 and subscale_time_residual are not of the psi formulation.");
    require(!isTwoField() || m_cfg.jacobianCheck <= 0,
      "the two-field system (cy, newtonian) has no Jacobian to check.");
    require(m_cfg.timeOrder == 1 || m_cfg.timeOrder == 2,
      "timeOrder must be 1 (BDF1) or 2 (BDF2).");
    require(m_cfg.reynolds > 0.0, "Re must be positive.");
    require(m_cfg.womersley > 0.0, "Wo must be positive; steady inflow is amplitude 0.");

    BloodModel& blood = m_cfg.blood;
    blood.prepare(m_cfg.etaRef);
    if (blood.isOwens())
    {
      if (isRoot() && (m_cfg.deborah > 0.0 || m_cfg.weissenberg > 0.0))
        Alert::Warning() << "[fluid] owens: Wi and De are ignored; lambda_H = "
                         << blood.owens.lambdaH << " s is the single-cell time."
                         << Alert::Raise;
      m_cfg.deborah = m_cfg.weissenberg = 0.0;
    }
    if (blood.isGeneralizedNewtonian())
      m_cfg.deborah = BloodModel::PassiveDeborah;
    if (isTwoField())
    {
      require(isPsiRB,
        "the two-field system (cy, newtonian) is written for formulation psi_rb.");
      m_cfg.inletDevelopedConformation = false;
    }
    require(!m_cfg.startsDeveloped || !(m_cfg.rampCycles > 0.0),
      "start_developed needs ramp_cycles 0: with a ramp the inlet starts at rest.");
    require(!m_cfg.inletPulsatileConformation ||
        (blood.fluid == "sptt" && blood.oldroydB.pttEpsilon == 0.0 &&
          !m_cfg.inletDevelopedConformation),
      "inlet_pulsatile_conformation is that of Oldroyd-B (sptt with ptt_epsilon 0), and "
      "excludes inlet_developed_conformation.");
    require((blood.fluid != "gsptt" && !m_cfg.inletDevelopedConformation &&
              !m_cfg.inletPulsatileConformation) ||
        (blood.oldroydB.lambda0Factor == 1.0 && blood.oldroydB.lambda0Min <= 0.0),
      "gsptt and a conformation of the inlet that is not zero require lambda0 = lambda "
      "(lambda0_factor 1, lambda0_min 0).");
  }

  void Driver::setScales()
  {
    BloodModel& blood = m_cfg.blood;
    OldroydB& polymer = blood.oldroydB;
    const Real D = m_cfg.diameter;
    const Real rho = m_cfg.rho;
    if (!(m_cfg.etaRef > 0.0))
      m_cfg.etaRef = blood.getReferenceViscosity();
    const Real eta = m_cfg.etaRef;

    // Re = rho Ubar D/eta and Wo = (D/2) sqrt(omega rho/eta).
    m_meanVelocity = m_cfg.reynolds * eta / (rho * D);
    const Real omega = 4.0 * m_cfg.womersley * m_cfg.womersley * eta / (rho * D * D);
    m_period = 2.0 * M_PI / omega;
    if (m_cfg.timeStep > 0.0)
      m_cfg.stepsPerCycle =
        std::max(1, static_cast<int>(std::lround(m_period / m_cfg.timeStep)));

    // De = lambda/T wins over Wi = lambda Ubar/D, which wins over lambda.
    if (m_cfg.deborah > 0.0)
      polymer.lambda = m_cfg.deborah * m_period;
    else if (m_cfg.weissenberg > 0.0)
      polymer.lambda = m_cfg.weissenberg * D / m_meanVelocity;
    if (!(polymer.lambda > 0.0))
      throw std::runtime_error("lambda must be positive (set lambda, Wi or De).");

    if (m_cfg.flowWaveformPath.empty())
      m_inflow.setSinusoidal(m_cfg.amplitude);
    else
      m_inflow.load(m_cfg.flowWaveformPath, static_cast<size_t>(m_cfg.harmonics));
    const Real etaS = blood.isShearThinning() ? blood.carreauYasuda.etaInf : polymer.etaS;
    m_inflow.setFluid(rho, etaS, polymer.etaP, polymer.lambda, omega, 0.5 * D);
    if (!blood.isShearThinning())
      return;
    // The mean mode is the developed steady profile, the others are those of Womersley
    // at eta_inf, as in the axisymmetric driver.
    m_developed.emplace(blood, 0.5 * D, m_meanVelocity);
    m_inflow.setMeanProfile(m_developed->r, m_developed->velocity);
    if (!blood.isOwens())
      blood.checkSolvent();
  }

  Real Driver::getModulus() const
  {
    const BloodModel& blood = m_cfg.blood;
    return blood.oldroydB.etaP / blood.getModulusTime();
  }

  void Driver::reportParameters() const
  {
    if (!isRoot())
      return;
    const BloodModel& blood = m_cfg.blood;
    const OldroydB& polymer = blood.oldroydB;
    const Real D = m_cfg.diameter;
    const bool isSinusoidal = m_cfg.flowWaveformPath.empty();
    if (m_developed)
      Alert::Info() << "[inflow] developed Carreau-Yasuda profile: dp/dx="
                    << m_developed->pressureGradient
                    << " Pa/m  u_max/Ubar=" << m_developed->velocity.front()
                    << "  wall shear rate=" << m_developed->shear.back()
                    << " 1/s  tau_w=" << 0.25 * m_developed->pressureGradient * D << " Pa"
                    << Alert::Raise;
    const Real wi = polymer.lambda * m_meanVelocity / D;
    Alert::Info() << "[groups] Re=" << m_cfg.reynolds << "  Wo=" << m_cfg.womersley
                  << "  Wi=lambda U/D=" << wi
                  << "  De=lambda/T=" << polymer.lambda / m_period
                  << "  El=Wi/Re=" << (wi / m_cfg.reynolds)
                  << "  UT/D=" << (m_meanVelocity * m_period / D)
                  << "  beta=" << (polymer.etaS / (polymer.etaS + polymer.etaP))
                  << "  epsilon=" << polymer.pttEpsilon << "  fluid=" << blood.fluid
                  << "  eta_ref=" << m_cfg.etaRef << Alert::Raise;
    if (blood.isShearThinning())
      blood.report();
    Alert::Info() << "[inflow] D=" << D << " m  Ubar=" << m_meanVelocity
                  << " m/s  T=" << m_period << " s  lambda=" << polymer.lambda
                  << " s  lambda0=" << blood.getModulusTime()
                  << " s  dt=" << m_period / m_cfg.stepsPerCycle << " s  BDF"
                  << m_cfg.timeOrder << "  q_peak=" << m_inflow.getPeak()
                  << "  modes=" << (isSinusoidal ? "sinusoid" : m_cfg.flowWaveformPath)
                  << Alert::Raise;
    if (isSinusoidal && std::abs(m_cfg.amplitude) > 1.0)
      Alert::Warning() << "[inflow] |A| > 1: the inlet reverses, and psi = 0 is then "
                          "imposed on an outflow boundary."
                       << Alert::Raise;
  }

  void Driver::reportMesh() const
  {
    // The counts are collective.
    const auto cells = m_mesh.getCellCount();
    const auto vertices = m_mesh.getVertexCount();
    const auto velocities = m_vh.getSize();
    const auto pressures = m_sh.getSize();
    if (isRoot())
      Alert::Info() << "[mesh] " << m_cfg.meshPath << "  cells=" << cells
                    << " vertices=" << vertices << " velocity DOFs=" << velocities
                    << " pressure DOFs=" << pressures << " psi DOFs=" << 2 * velocities
                    << Alert::Raise;

    // The slowest process sets the pace of the assembly and of the solve, and the
    // internal partitioner is much worse than Scotch.
    const auto& comm = m_mesh.getContext().getCommunicator();
    const auto& shard = m_mesh.getShard();
    size_t owned = 0;
    for (Index i = 0; i < shard.getCellCount(); ++i)
      owned += shard.isOwned(shard.getDimension(), i);
    const size_t ghosts = shard.getCellCount() - owned;
    const auto reduce = [&comm](size_t value, const auto& operation) {
      return boost::mpi::all_reduce(comm, value, operation);
    };
    const size_t smallest = reduce(owned, boost::mpi::minimum<size_t>());
    const size_t largest = reduce(owned, boost::mpi::maximum<size_t>());
    const size_t sum = reduce(owned, std::plus<size_t>());
    const size_t mostGhosts = reduce(ghosts, boost::mpi::maximum<size_t>());
    if (!isRoot())
      return;
#ifdef RODIN_USE_SCOTCH
    const char* partitioner = "Scotch";
#else
    const char* partitioner =
      "BalancedCompact (built without Scotch, RODIN_USE_SCOTCH=OFF)";
#endif
    const Real mean = static_cast<Real>(sum) / comm.size();
    const Real imbalance = mean > 0.0 ? largest / mean : 1.0;
    Alert::Info() << "[partition] " << partitioner << ", " << comm.size()
                  << " ranks: owned cells min/mean/max = " << smallest << "/"
                  << static_cast<size_t>(mean) << "/" << largest
                  << " (max/mean = " << imbalance << "), ghost cells max = " << mostGhosts
                  << Alert::Raise;
    constexpr Real LargestImbalance = 1.2;
    if (comm.size() > 1 && imbalance > LargestImbalance)
      Alert::Warning() << "[partition] the largest shard has " << imbalance
                       << " times the mean: rebuild Rodin with -DRODIN_USE_SCOTCH=ON"
                       << Alert::Raise;
  }

  void Driver::reportRun(const StepControl& control) const
  {
    if (!isRoot())
      return;
    Alert::Info() << "[run] " << m_cfg.cycles << " cycles of " << m_cfg.stepsPerCycle
                  << " steps (" << m_cfg.cycles * m_cfg.stepsPerCycle
                  << " total), inflow ramped over " << m_cfg.rampCycles
                  << " cycle(s); XDMF every " << m_cfg.outputEvery
                  << " steps and at every cycle boundary" << Alert::Raise;
    const char* residual = m_cfg.subscaleTimeResidual
      ? ", d_t of the FE field in the stress subscale residual"
      : ", stress subscale residual without d_t of the FE field";
    if (m_cfg.formulation == "psi" || isTwoField())
      residual = "";
    Alert::Info() << "[run] formulation " << m_cfg.formulation << ", "
                  << (m_cfg.dynamicSubscales ? "dynamic" : "quasi-static") << " subscales"
                  << residual << "; "
                  << (isTwoField() ? "one linear solve of (u, p) per step"
                                   : "Newton on (u, p, psi)")
                  << ", convection at " << (m_cfg.timeOrder == 2 ? "u*" : "u^n")
                  << Alert::Raise;
    const auto& step = m_cfg.stepControl;
    if (step.isAdaptive)
      Alert::Info() << "[run] step control: retry with dt x " << step.shrink
                    << " (at most " << step.maxRetries
                    << " times, dt >= " << control.getSmallest() << " s), growth x "
                    << step.grow << " after " << step.growAfter
                    << " steps of <= " << step.easy
                    << " Newton iterations, up to dt0 = " << control.getNominal()
                    << " s; Newton prediction "
                    << (m_cfg.prediction.isUsed ? "on" : "off")
                    << "; lagged preconditioner over " << m_cfg.preconditioner.maxSolves
                    << " solves" << Alert::Raise;
  }

  // ==========================================================================
  // Inflow
  // ==========================================================================
  Real Driver::getRamp() const
  {
    const Real end = m_cfg.rampCycles * m_period;
    if (!(end > 0.0) || m_t >= end)
      return 1.0;
    return 0.5 * (1.0 - std::cos(M_PI * m_t / end));
  }

  Real Driver::getInletShearRate(Real r) const
  {
    const Real D = m_cfg.diameter;
    return m_developed ? m_developed->getShearRate(r)
                       : 16.0 * m_meanVelocity * r / (D * D);
  }

  Eigen::Vector3d Driver::getInletVelocity(const Point& p) const
  {
    const Real y = p.getPhysicalCoordinates()(1);
    const bool isPerturbed =
      m_cfg.inletPerturbation != 0.0 && m_t < m_cfg.perturbationCycles * m_period;
    const Real seed =
      isPerturbed ? 1.0 + m_cfg.inletPerturbation * y / (0.5 * m_cfg.diameter) : 1.0;
    return {
      m_meanVelocity * getRamp() * m_inflow.velocity(getRadius(p), m_t) * seed, 0.0, 0.0};
  }

  Eigen::Matrix2d Driver::getPulsatileLogConformation(Real r) const
  {
    const auto c = m_inflow.getConformation(r, m_t, m_meanVelocity);
    return BloodModel::getLogConformation(c.shear, c.normal);
  }

  Eigen::Matrix2d Driver::getMeanLogConformation(Real r) const
  {
    const BloodModel& blood = m_cfg.blood;
    const Real shear = getInletShearRate(r);
    // Owens with a fixed size at the inlet: the relaxation time of that size.
    const Real lambda = blood.isOwens() && blood.owens.nInlet > 0.0
      ? blood.getAggregateTime(blood.owens.nInlet, shear)
      : blood.getRelaxationTime(shear);
    return blood.getSteadyLogConformation(-shear, lambda);
  }

  Eigen::Matrix3d Driver::getInletLogConformation(const Point& p) const
  {
    const Real r = getRadius(p);
    // On the axis there is no shear, and no direction.
    if (!(m_cfg.inletDevelopedConformation || m_cfg.inletPulsatileConformation) ||
      r <= 1.0e-14 * m_cfg.diameter)
      return Eigen::Matrix3d::Zero();
    // In the plane (x, r), with du_x/dr < 0:
    // log c = L_xx e_x e_x + L_xr (e_x e_r + e_r e_x) + L_rr e_r e_r.
    const Eigen::Matrix2d L = m_cfg.inletPulsatileConformation
      ? getPulsatileLogConformation(r)
      : getMeanLogConformation(r);
    const auto& x = p.getPhysicalCoordinates();
    const Real y = x(1) / r;
    const Real z = x(2) / r;
    const Eigen::Matrix3d psi =
      unpack(Eigen::Vector3d(L(0, 0), L(1, 1) * y * y, L(1, 1) * z * z),
        Eigen::Vector3d(L(0, 1) * y, L(0, 1) * z, L(1, 1) * y * z));
    return (m_cfg.inletConformationRamp ? getRamp() : 1.0) * psi;
  }

  Real Driver::getInletAggregateSize(const Point& p) const
  {
    const BloodModel& blood = m_cfg.blood;
    return blood.owens.nInlet > 0.0
      ? blood.owens.nInlet
      : blood.getSteadySize(getInletShearRate(getRadius(p)));
  }

  // ==========================================================================
  // Coefficients at a point
  // ==========================================================================
  Real Driver::getShearRate(const VectorField& u, const Point& p)
  {
    const auto J = Jacobian(u).getValue(p);
    Real square = 0.0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
      {
        const Real e = 0.5 * (J(i, j) + J(j, i));
        square += e * e;
      }
    return std::sqrt(2.0 * square);
  }

  Real Driver::getSolventViscosity(const Point& p) const
  {
    const BloodModel& blood = m_cfg.blood;
    return blood.hasConstantSolvent()
      ? blood.oldroydB.etaS
      : blood.getSolventViscosity(getShearRate(m_uAdv, p));
  }

  Real Driver::getPTTFactor(const Point& p) const
  {
    return Copos::Flow::logPTTFactor(
      getLogModel(), logEig(m_psiSteps.now.getValue(p)).exp().trace());
  }

  LogModel Driver::getLogModel() const
  {
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const Real lambda0 = m_cfg.blood.getModulusTime();
    return {polymer.lambda, lambda0, polymer.pttEpsilon,
      2.0 * (1.0 - lambda0 / polymer.lambda), m_scheme.now, m_scheme.before,
      m_scheme.massStep};
  }

  // ==========================================================================
  // The equations of the flow
  // ==========================================================================
  template <class Integral>
  Integral Driver::atPoints(Integral integral) const
  {
    integral.setOrder(m_cfg.psiQuadratureOrder);
    return integral;
  }

  void Driver::setupFlow()
  {
    if (isTwoField())
    {
      addInertia(m_twoFieldFlow.problem);
      addTwoFieldStress();
      addIncompressibility(m_twoFieldFlow.problem);
      addFlowSubscales(m_twoFieldFlow.problem);
      addBoundaryConditions(m_twoFieldFlow.problem);
      return;
    }
    addInertia(m_flow.problem);
    addIncompressibility(m_flow.problem);
    if (m_cfg.formulation == "psi")
      addPsiTerms();
    else if (m_cfg.formulation == "psi_rb")
      addPsiRBTerms();
    else
      addExpTerms();
    if (m_cfg.inletConformation)
      addInletConformation();
  }

  template <class Flow>
  void Driver::addInertia(Flow& flow)
  {
    const Real rho = m_cfg.rho;
    const Real mass = rho / m_scheme.massStep;
    flow = mass * Integral(m_u, m_v) - mass * Integral(m_uSteps.history, m_v) +
      rho * Integral(Dot(Mult(Jacobian(m_u), m_uAdv), m_v)) +
      0.5 * rho * Integral(Dot(Div(m_uAdv) * m_u, m_v));
  }

  template <class Flow>
  void Driver::addIncompressibility(Flow& flow)
  {
    flow -= Integral(m_p, Div(m_v));
    flow += Integral(Div(m_u), m_q);
    flow += m_cfg.pressurePenalty * Integral(m_p, m_q);
  }

  template <class Flow>
  void Driver::addFlowSubscales(Flow& flow)
  {
    const Real rho = m_cfg.rho;
    const Real scale = m_cfg.pressureScale;
    const bool isPsi = m_cfg.formulation == "psi";
    const auto streamline = Mult(Jacobian(m_v), m_uSteps.now);
    // tauK has the factor of the VMS in "psi".
    const Real vms = m_cfg.useVMS ? m_cfg.vmsScale : 0.0;
    const Real convection = (isPsi ? 1.0 : vms) * rho * rho;

    // <u1, -rho (grad v) u^n>, u1 = tauK (rho u1^n/dt - rho P[(grad u) u^n]).
    flow += convection *
      Integral(m_tauK * Mult(Jacobian(m_u), dyad(m_uSteps.now)), Jacobian(m_v));
    // <u2, -grad q>, u2 = alphaP (rho u2^n/dt - P[grad p]).
    flow += scale * Integral(m_alphaP * Grad(m_p), Grad(m_q));
    if (isPsi)
    {
      const Copos::Flow::SubscaleFunction u1(m_subscale, 3);
      flow -=
        convection * Integral(m_tauK * (m_piConv.get() + (1.0 / m_dt) * u1), streamline);
      flow -= scale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q));
    }
    else
    {
      const Real memory = m_cfg.dynamicSubscales ? rho / m_dt : 0.0;
      const auto u1 = m_subscales.get(&Subscale::convection);
      const auto u2 = m_subscales.get(&Subscale::pressure);
      flow -= convection *
        atPoints(Integral(m_tauK * (m_piConv.get() + (memory / rho) * u1), streamline));
      flow -=
        scale * atPoints(Integral(m_alphaP * (m_piGradP.get() + memory * u2), Grad(m_q)));
    }

    // The subscale of the pressure is algebraic: alpha2 P[div u].
    flow += Integral(m_alpha2 * Div(m_u), Div(m_v));
    flow -= Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v));
  }

  template <class Flow>
  void Driver::addBoundaryConditions(Flow& flow)
  {
    const auto normal = BoundaryNormal(m_mesh);
    const Attribute outlet = m_cfg.labels.outlet;
    const RealFunction pressure([this](const Point&) { return m_cfg.outletPressure; });
    flow += BoundaryIntegral(pressure * Dot(m_v, normal)).over(outlet);
    // Directional do-nothing.
    flow += BoundaryIntegral(0.5 * m_cfg.rho * entering(m_uAdv, normal) * Dot(m_u, m_v))
              .over(outlet);
    const auto inlet =
      pointwiseVector([this](const Point& p) { return getInletVelocity(p); });
    flow += DirichletBC(m_u, inlet).on(m_cfg.labels.inlet);
    flow += DirichletBC(m_u, Zero(3)).on(m_wall);
  }

  void Driver::addInletConformation()
  {
    // The equation of psi is hyperbolic: it needs the state of the fluid that enters.
    for (const Block B : Blocks)
    {
      const auto inlet = pointwiseVector(
        [this, B](const Point& p) { return pack(B, getInletLogConformation(p)); });
      m_flow.problem += DirichletBC(m_psi[B], inlet).on(m_cfg.labels.inlet);
    }
  }

  void Driver::addTwoFieldStress()
  {
    // Linear in (u, p) for a viscosity at u*: one iteration of Newton is exact.
    m_twoFieldFlow.problem +=
      atPoints(Integral(2.0 * getSolventField() * strain(m_u), strain(m_v)));
  }

  void Driver::addKnownStress()
  {
    // exp(psi) ~ exp(psi^k) + Dexp[psi - psi^k].
    const Real s = getModulus();
    const Eigen::Matrix3d identity = Eigen::Matrix3d::Identity();
    m_flow.problem += s * atPoints(Integral(m_law.knownExp(), strain(m_v)));
    m_flow.problem -= s *
      Integral(
        PointwiseTensor([identity](const Point&) { return identity; }, 0), strain(m_v));
  }

  template <class Test>
  void Driver::addLogEquation(Block row, const Test& test)
  {
    auto& flow = m_flow.problem;
    const Real w = getWeight(row);
    const Real mass = w / m_scheme.massStep;
    flow += atPoints(Integral(
      m_law.jacobianN(row, row, mass, m_psi[row]) + w * Mult(Jacobian(m_psi[row]), m_uIt),
      test));
    flow +=
      atPoints(Integral(m_law.jacobianN(row, other(row), 0.0, m_psi[other(row)]), test));
    flow += atPoints(Integral(
      w * Mult(Jacobian(m_psiIt[row]), m_u) + m_law.velocityMap(row, m_u), test));
    flow += atPoints(Integral(m_law.knownN(row) - mass * m_psiSteps.history[row] -
        w * Mult(Jacobian(m_psiIt[row]), m_uIt),
      test));
  }

  template <class Test>
  void Driver::removeTimeResidual(Block row, const Test& test)
  {
    const Real mass = 1.0 / m_scheme.massStep * getWeight(row);
    m_flow.problem -= mass * atPoints(Integral(m_psi[row], test));
    m_flow.problem += mass * atPoints(Integral(m_psiSteps.history[row], test));
  }

  template <class Trial>
  void Driver::addStressDivergence(Real k, const CellField& alpha, const Trial& trial)
  {
    for (const Block C : Blocks)
      for (const Block B : Blocks)
        m_flow.problem +=
          k * atPoints(Integral(alpha * trial(B), divergence(C, m_chi[C])));
  }

  void Driver::addKnownStressDivergence(Real k, const CellField& alpha)
  {
    for (const Block C : Blocks)
      m_flow.problem -=
        k * atPoints(Integral(alpha * m_law.divExpKnown(), divergence(C, m_chi[C])));
  }

  void Driver::addDynamicStressDivergence()
  {
    // <u3, div chi>, u3 = tauK (rho u3^n/dt + P[s div exp(psi)]).
    const Real scale = m_cfg.stressDivScale;
    const Real k = scale * getModulus();
    const Real memory = m_cfg.dynamicSubscales ? m_cfg.rho / m_dt : 0.0;
    const auto u3 = m_subscales.get(&Subscale::stress);
    for (const Block C : Blocks)
      m_flow.problem -= scale *
        atPoints(
          Integral(m_tauK * (m_piDivSigma.get() - memory * u3), divergence(C, m_chi[C])));
    if (m_cfg.newtonD2)
    {
      addStressDivergence(k, m_tauK, [this](Block B) {
        return m_law.divExpTrial(B, m_psi[B]) + m_law.divExpSecond(B, m_psi[B]);
      });
      addKnownStressDivergence(k, m_tauK);
    }
    else
      addStressDivergence(
        k, m_tauK, [this](Block B) { return m_law.divExpTrial(B, m_psi[B]); });
  }

  void Driver::addOutletConformation()
  {
    const auto inflow = entering(m_uAdv, BoundaryNormal(m_mesh));
    for (const Block B : Blocks)
    {
      const Real w = getWeight(B);
      const auto load = [&](const auto& psi) {
        auto integral = atPoints(BoundaryIntegral(inflow * Dot(psi, m_chi[B])));
        integral.over(m_cfg.labels.outlet);
        return integral;
      };
      m_flow.problem += w * load(m_psi[B]);
      m_flow.problem -= w * load(m_psiSteps.now[B]);
    }
  }

  void Driver::addPsiTerms()
  {
    auto& flow = m_flow.problem;
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const Real s = getModulus();

    // ---- Momentum, sigma = s (exp(psi) - I) --------------------------------
    flow += 2.0 * Integral(getSolventField() * strain(m_u), strain(m_v));
    for (const Block B : Blocks)
      flow += s * atPoints(Integral(m_law.dexp(B, m_psi[B]), strain(m_v)));
    addKnownStress();
    addFlowSubscales(flow);

    // ---- Equation of psi ---------------------------------------------------
    for (const Block C : Blocks)
      addLogEquation(C, m_chi[C]);

    // ---- S1, div sigma -----------------------------------------------------
    // The equation of psi is twice that of sigma in the exp form.
    const Real scale = 2.0 * m_cfg.stressDivScale;
    const Real k = scale * s;
    addStressDivergence(
      k, m_alpha1, [this](Block B) { return m_law.divExpTrial(B, m_psi[B]); });
    for (const Block C : Blocks)
      flow -=
        scale * Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(C, m_chi[C]));

    // ---- S3: compatibility of u and psi, and the advection of psi -----------
    flow += Integral(m_alpha3 * strain(m_u), strain(m_v));
    flow -= Integral(Sqrt(m_alpha3) *
        (tensor(Block::D, m_piStrain[Block::D].get()) +
          tensor(Block::O, m_piStrain[Block::O].get())),
      strain(m_v));
    const Real advection = Copos::Flow::getAdvectionWeight(
      polymer.etaP, polymer.lambda, m_cfg.blood.getModulusTime());
    for (const Block B : Blocks)
    {
      const Real w = getWeight(B) * advection;
      flow += w *
        Integral(
          m_alpha3 * Mult(Jacobian(m_psi[B]), dyad(m_uSteps.now)), Jacobian(m_chi[B]));
      flow -= w *
        Integral(
          Sqrt(m_alpha3) * m_piAdvPsi[B].get(), Mult(Jacobian(m_chi[B]), m_uSteps.now));
    }
    if (m_cfg.newtonD2)
    {
      addStressDivergence(
        k, m_alpha1, [this](Block B) { return m_law.divExpSecond(B, m_psi[B]); });
      addKnownStressDivergence(k, m_alpha1);
    }

    // ---- Boundary -----------------------------------------------------------
    addBoundaryConditions(flow);
    if (m_cfg.outletConformationInflow)
      addOutletConformation();
    if (m_cfg.psiSkewAdvection)
      for (const Block B : Blocks)
        flow += 0.5 * getWeight(B) * Integral(Dot(Div(m_uAdv) * m_psi[B], m_chi[B]));
  }

  void Driver::addPsiRBTerms()
  {
    // The subscale psi~ = tau (m psi~^n - R + Pi[R^n]), with tau = lambda/(2 eta_p)
    // alpha3' and m the memory, enters
    //   <psi~, -(u^n . grad) chi + JN^*[chi]>  the psi equation: the adjoint of its
    //                                          linearised operator,
    //   <s Dexp[psi~], eps(v)>                 the momentum, with sigma~ = s Dexp[psi~],
    // the second giving the compatibility of u and psi. Both carry the full residual, so
    // they vanish where it is resolved.
    auto& flow = m_flow.problem;
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const auto tau = polymer.lambda / (2.0 * polymer.etaP) * m_alpha3Dyn;
    const Real memory = m_cfg.dynamicSubscales ? 1.0 / m_dt : 0.0;
    // Pi[R^n] + m psi~^n.
    const auto getKnown = [this, memory](const Point& p) -> Eigen::Matrix3d {
      return m_piResidual.getValue(p) + memory * m_subscales.at(p).law;
    };

    addPsiRBStress();
    addKnownStress();
    addFlowSubscales(flow);

    // ---- psi equation, Galerkin and the streamline part of its OSS ----------
    // The test is of Petrov-Galerkin, chi + tau (u^n . grad) chi.
    const auto getStreamline = [&](Block C) {
      return Mult(Jacobian(m_chi[C]), m_uSteps.now);
    };
    for (const Block C : Blocks)
    {
      addLogEquation(C, m_chi[C] + tau * getStreamline(C));
      const auto known =
        pointwiseVector([getKnown, C](const Point& p) -> Eigen::Vector3d {
          return getWeight(C) * pack(C, getKnown(p));
        });
      flow -= atPoints(Integral(tau * known, getStreamline(C)));
    }
    addDynamicStressDivergence();
    addBoundaryConditions(flow);
    if (m_cfg.outletConformationInflow)
      addOutletConformation();

    // ---- The reaction of the adjoint, Config::adjointReaction ----------------
    // -tau JN^*[chi] from the block C of chi to the residual of the block B. Like the
    // rest of the adjoint, JN is that of step n: the term is linear in the unknowns.
    const auto getReaction = [&](Block C, Block B) {
      const auto transpose =
        m_oldLaw.tensorAt(LogNewton, [C, B](const LogPoint& q) -> Eigen::Matrix3d {
          return q.A[size_t(C)][size_t(B)].transpose() / getWeight(B);
        });
      return (-1.0) * tau * Mult(transpose, m_chi[C]);
    };
    if (m_cfg.adjointReaction)
    {
      for (const Block C : Blocks)
        addLogEquation(C, getReaction(C, C));
      for (const Block C : Blocks)
        addLogEquation(other(C), getReaction(C, other(C)));
      for (const Block C : Blocks)
      {
        const auto known =
          pointwiseVector([this, getKnown, C](const Point& p) -> Eigen::Vector3d {
            const auto& A = m_oldLaw.at(p, LogNewton).A[size_t(C)];
            const Eigen::Matrix3d y = getKnown(p);
            return A[0] * pack(Block::D, y) + A[1] * pack(Block::O, y);
          });
        flow += atPoints(Integral(tau * known, m_chi[C]));
      }
    }
    if (m_cfg.subscaleTimeResidual)
      return;
    for (const Block C : Blocks)
      removeTimeResidual(C, tau * getStreamline(C));
    if (!m_cfg.adjointReaction)
      return;
    for (const Block C : Blocks)
      removeTimeResidual(C, getReaction(C, C));
    for (const Block C : Blocks)
      removeTimeResidual(other(C), getReaction(C, other(C)));
  }

  void Driver::addPsiRBStress()
  {
    // 2 eta_s eps(u) + s Dexp[psi] + s Dexp[psi~], with psi~ = tau (m psi~^n + Pi[R^n] -
    // R) at the new residual. Everything that multiplies an unknown is folded into one
    // matrix at each point.
    auto& flow = m_flow.problem;
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const Real s = getModulus();
    const Real k = polymer.lambda / (2.0 * polymer.etaP);
    const Real memory = m_cfg.dynamicSubscales ? 1.0 / m_dt : 0.0;
    const Real mass = m_cfg.subscaleTimeResidual ? 1.0 / m_scheme.massStep : 0.0;

    // The part of the residual that N does not have, at the iterate, and psi~ + tau R.
    const auto getKnown = [this, memory](const Point& p) -> Eigen::Matrix3d {
      return memory * m_subscales.at(p).law + m_piResidual.getValue(p);
    };
    const bool hasD2 = m_cfg.newtonD2;
    if (hasD2)
      m_law.subscale = [=, this](const Point& p, const LogPoint& q) -> Eigen::Matrix3d {
        const Eigen::Matrix3d R =
          q.N + mass * (q.psi - m_psiSteps.history.getValue(p)) + contract(q.u, q.dpsi);
        return k * m_alpha3Dyn.getValue(p) * (getKnown(p) - R);
      };

    // The block B of psi: sum_c H_c psi_c - s tau sum_c D_c (u^k . grad) psi_c, with H_c =
    // s (D_c + U_c) - s tau (DJ_c + D_c/dtM).
    const unsigned need = LogDexp | LogStress | (hasD2 ? LogSubscale : 0u);
    for (const Block B : Blocks)
    {
      const auto getH = [&](size_t c) {
        const size_t m = voigtIndex(B, c);
        return PointwiseTensor([=, this](const Point& p) -> Eigen::Matrix3d {
          const LogPoint& q = m_law.at(p, need);
          Eigen::Matrix3d H =
            q.D[m] - k * m_alpha3Dyn.getValue(p) * (q.DJ[m] + mass * q.D[m]);
          if (hasD2)
            H += q.U[m];
          return s * H;
        });
      };
      const auto getAdvection = [&](size_t c) {
        const size_t m = voigtIndex(B, c);
        return PointwiseTensor([=, this](const Point& p) -> Eigen::Matrix3d {
          return -s * k * m_alpha3Dyn.getValue(p) * m_law.at(p, LogDexp).D[m];
        });
      };
      flow += atPoints(Integral(
        combine(m_psi[B], getH) + combine(Mult(Jacobian(m_psi[B]), m_uIt), getAdvection),
        strain(m_v)));
    }

    // u: Dexp[dN/dL[L]] = -(L' E + E L'^T - c eps(u)), as Dexp Dexp^{-1} = I. Against a
    // symmetric tensor the term is s tau L' (2 E - c I), L' = (1 - w) L + w P L n n^T
    // (WallKinematics), and (u . grad) psi^k gives - s tau sum_j G_j u_j.
    const auto getDeformation = [=, this](
                                  const Point& p, const LogPoint& q) -> Eigen::Matrix3d {
      return s * k * m_alpha3Dyn.getValue(p) *
        (2.0 * q.exp - q.model.c * Eigen::Matrix3d::Identity());
    };
    const unsigned atWall = LogDexp | LogKinematics;
    const PointwiseTensor viscous([=, this](const Point& p) -> Eigen::Matrix3d {
      const LogPoint& q = m_law.at(p, atWall);
      return (1.0 - q.wall) * getDeformation(p, q) +
        2.0 * getSolventViscosity(p) * Eigen::Matrix3d::Identity();
    });
    const auto tangent = m_law.tensorAt(atWall, [](const LogPoint& q) -> Eigen::Matrix3d {
      return q.wall * (Eigen::Matrix3d::Identity() - q.normal * q.normal.transpose());
    });
    const PointwiseTensor shear([=, this](const Point& p) -> Eigen::Matrix3d {
      const LogPoint& q = m_law.at(p, atWall);
      return q.normal * (q.normal.transpose() * getDeformation(p, q));
    });
    const auto getStretch = [&](size_t j) {
      return PointwiseTensor([=, this](const Point& p) -> Eigen::Matrix3d {
        return -s * k * m_alpha3Dyn.getValue(p) * m_law.at(p, LogStretch).G[j];
      });
    };
    flow += atPoints(Integral(Mult(Jacobian(m_u), viscous) +
        Mult(tangent, Mult(Jacobian(m_u), shear)) + combine(m_u, getStretch),
      strain(m_v)));

    // The known part, s Dexp[tau (m psi~^n + Pi[R^n] - R_known)] - s D2exp[psi^k, psi~].
    const PointwiseTensor known([=, this](const Point& p) -> Eigen::Matrix3d {
      const LogPoint& q = m_law.at(p, need | LogNewton);
      const Eigen::Matrix3d R = unpack(q.r[0], 0.5 * q.r[1]) -
        mass * m_psiSteps.history.getValue(p) - contract(q.u, q.dpsi);
      Eigen::Matrix3d stress = applyTo(getKnown(p) - R, q.D);
      stress *= k * m_alpha3Dyn.getValue(p);
      if (hasD2)
        stress -= q.Uk;
      return s * stress;
    });
    flow += atPoints(Integral(known, strain(m_v)));
  }

  void Driver::addExpTerms()
  {
    // <R, chi> + <s~, A(chi) + eps(v)> = 0, with R the residual of ExpForm and the
    // subscale s~ = alpha3' (m s~^n - R + Pi[R^n]), m its memory. The adjoint is (Moreno,
    // Codina, Baiges 2020, eq. 27), at step n,
    //   A(chi) = f chi/(2 eta_p) - (lambda/(2 eta_p)) ((u . grad) chi + chi L + L^T chi).
    // Each pair of an unknown and a test function is assembled once: the test of R is
    // chi - alpha3' A(chi), and its part with eps(v) goes with the stress.
    auto& flow = m_flow.problem;
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const Real s = getModulus();
    const Real k = polymer.lambda / (2.0 * m_cfg.blood.getModulusTime());
    const Real transport = polymer.lambda / (2.0 * polymer.etaP);
    const Real memory = m_cfg.dynamicSubscales ? transport / m_dt : 0.0;
    const auto minusAlpha = -1.0 * m_alpha3Dyn;

    const auto getChi = [&](Block C) { return tensor(C, m_chi[C]); };
    const auto getAdjoint = [&](Block C) {
      const auto L = Jacobian(m_uSteps.now);
      const auto chi = getChi(C);
      return 1.0 / (2.0 * polymer.etaP) * m_pttFactor * chi +
        (-transport) * tensor(C, Mult(Jacobian(m_chi[C]), m_uSteps.now)) +
        (-transport) * Mult(chi, L) + (-transport) * Mult(Transpose(L), chi);
    };

    // ---- The derivative of R in the block B of psi and in u ------------------
    const auto getPsiPart = [&](Block B) {
      const auto M = [&](size_t c) {
        const size_t m = voigtIndex(B, c);
        return m_law.tensorAt(
          LogExpForm, [m](const LogPoint& q) { return q.expForm->M[m]; });
      };
      const auto kD = [&](size_t c) {
        const size_t m = voigtIndex(B, c);
        return m_law.tensorAt(
          LogDexp, [m, k](const LogPoint& q) -> Eigen::Matrix3d { return k * q.D[m]; });
      };
      return combine(m_psi[B], M) + combine(Mult(Jacobian(m_psi[B]), m_uIt), kD);
    };
    const auto kG = [&](size_t j) {
      return m_law.tensorAt(
        LogStretch, [j, k](const LogPoint& q) -> Eigen::Matrix3d { return k * q.G[j]; });
    };
    const auto L = Jacobian(m_u);
    const auto velocityPart = (k - 0.5) * (L + Transpose(L)) + combine(m_u, kG) +
      (-k) * Mult(L, m_law.exp()) + (-k) * Mult(m_law.exp(), Transpose(L));

    // ---- Momentum, sigma = s (exp(psi) - I), with s~ -------------------------
    flow += atPoints(Integral(
      2.0 * getSolventField() * strain(m_u) + minusAlpha * velocityPart, strain(m_v)));
    for (const Block B : Blocks)
      flow += atPoints(
        Integral(s * m_law.dexp(B, m_psi[B]) + minusAlpha * getPsiPart(B), strain(m_v)));
    addKnownStress();

    // ---- Equation of sigma ---------------------------------------------------
    const PointwiseTensor subscale([this, memory](const Point& p) -> Eigen::Matrix3d {
      const Real alpha = m_alpha3Dyn.getValue(p);
      return -alpha * (m_law.at(p, LogExpForm).expForm->K - m_piResidual.getValue(p)) +
        alpha * memory * m_subscales.at(p).law;
    });
    const auto K =
      m_law.tensorAt(LogExpForm, [](const LogPoint& q) { return q.expForm->K; });
    flow += atPoints(Integral(subscale, strain(m_v)));
    for (const Block C : Blocks)
    {
      const auto test = getChi(C) + minusAlpha * getAdjoint(C);
      for (const Block B : Blocks)
        flow += atPoints(Integral(getPsiPart(B), test));
      flow += atPoints(Integral(velocityPart, test));
      flow += atPoints(Integral(K, getChi(C)));
      flow += atPoints(Integral(subscale, getAdjoint(C)));
    }
    addFlowSubscales(flow);
    addDynamicStressDivergence();
    addBoundaryConditions(flow);

    // ---- The psi that enters by the outlet -----------------------------------
    // k |u*.n|_- (E - E^n) : chi, with E linearised as in the stress.
    if (m_cfg.outletConformationInflow)
    {
      const auto inflow = entering(m_uAdv, BoundaryNormal(m_mesh));
      const Attribute outlet = m_cfg.labels.outlet;
      const PointwiseTensor jump([this](const Point& p) -> Eigen::Matrix3d {
        const LogPoint& q = m_law.at(p, LogDexp);
        const Eigen::Matrix3d old = logEig(m_psiSteps.now.getValue(p)).exp();
        Eigen::Matrix3d difference = q.exp - old;
        for (size_t m = 0; m < 6; ++m)
          difference -= getCoefficients(q.psi)[m] * q.D[m];
        return difference;
      });
      for (const Block C : Blocks)
      {
        for (const Block B : Blocks)
          flow += k *
            atPoints(BoundaryIntegral(inflow * Dot(m_law.dexp(B, m_psi[B]), getChi(C))))
              .over(outlet);
        flow +=
          k * atPoints(BoundaryIntegral(inflow * Dot(getChi(C), jump))).over(outlet);
      }
    }

    // ---- Without Config::subscaleTimeResidual --------------------------------
    // d_t E leaves the residual of s~: + alpha3' <k (E - E_hist)/dtM, A(chi) + eps(v)>.
    if (m_cfg.subscaleTimeResidual)
      return;
    const auto knownRate = m_alpha3Dyn *
      m_law.tensorAt(LogExpForm, [](const LogPoint& q) { return q.expForm->Kt; });
    const auto getRate = [&](Block B) {
      return k / m_scheme.massStep * m_alpha3Dyn * m_law.dexp(B, m_psi[B]);
    };
    const auto addRate = [&](const auto& test) {
      for (const Block B : Blocks)
        flow += atPoints(Integral(getRate(B), test));
      flow += atPoints(Integral(knownRate, test));
    };
    for (const Block C : Blocks)
      addRate(getAdjoint(C));
    addRate(strain(m_v));
  }

  // ==========================================================================
  // Stabilisation
  // ==========================================================================
  void Driver::updateStabilization()
  {
    m_piConv.project(Mult(Jacobian(m_uSteps.now), m_uSteps.now));
    if (m_cfg.formulation != "psi")
    {
      updateResidualStabilization();
      return;
    }
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    const VectorField& u = m_uSteps.now;
    Copos::Flow::projectParameters(m_tauK, m_alphaP, m_alpha1, m_alpha2,
      [&](const Point& p) {
        return Copos::Flow::getMomentumScale(
          cellSize(p), getSolventViscosity(p) / m_cfg.rho, getSpeed(u, p));
      },
      {m_cfg.rho, m_dt, m_cfg.useVMS ? m_cfg.vmsScale : 0.0,
        m_cfg.useVMS ? m_cfg.gradDivScale : 0.0});
    m_alpha3.project(RealFunction([&](const Point& p) {
      const Real factor =
        (m_aggregates ? polymer.lambda / m_lambda.getValue(p) : 1.0) * getPTTFactor(p);
      return m_cfg.stressScale *
        Copos::Flow::getStressParameter(cellSize(p), factor, polymer.etaP, polymer.lambda,
          getSpeed(u, p), Jacobian(u).getValue(p).norm());
    }));
  }

  void Driver::updateResidualStabilization()
  {
    const Real rho = m_cfg.rho;
    const Real dt = m_dt;
    const Real gradDiv = m_cfg.useVMS ? m_cfg.gradDivScale : 0.0;
    const bool isDynamic = m_cfg.dynamicSubscales;
    const VectorField& u = m_uSteps.now;
    const OldroydB& polymer = m_cfg.blood.oldroydB;

    // Owens: eta_p = G lambda(p) with G = eta_p,inf/lambda_H, so f/eta_p = (f
    // lambda_H/lambda(p))/eta_p,inf: the factor of lambda goes with f.
    if (isTwoField())
      m_pttFactor = Real(1);
    else
      m_pttFactor.project(RealFunction([&](const Point& p) {
        const Real f = getPTTFactor(p);
        return m_aggregates ? f * polymer.lambda / m_lambda.getValue(p) : f;
      }));
    // alpha1 = [c1 eta_0/h1^2 + c2 rho |u|/h2]^-1, eta_0 = eta_s + eta_p/f.
    m_alpha1.project(RealFunction([&](const Point& p) {
      const Real h1 = cellSize(p);
      const Real h2 = getStreamlineLength(p, u.getValue(p));
      const Real eta = getSolventViscosity(p) + polymer.etaP / m_pttFactor.getValue(p);
      return 1.0 / (m_cfg.c1 * eta / (h1 * h1) + m_cfg.c2 * rho * getSpeed(u, p) / h2);
    }));
    // The pressure gradient keeps the inertia with quasi-static subscales too, see
    // projectParameters (SubscaleParameters.h).
    m_alphaP.project(RealFunction(
      [&](const Point& p) { return 1.0 / (rho / dt + 1.0 / m_alpha1.getValue(p)); }));
    copyField(isDynamic ? m_alphaP : m_alpha1, m_tauK);
    // alpha2 = h1^2/(c1 alpha1).
    m_alpha2.project(RealFunction([&](const Point& p) {
      const Real h1 = cellSize(p);
      return gradDiv * h1 * h1 / (m_cfg.c1 * m_alpha1.getValue(p));
    }));

    // Those of div u^n and of R^n are from the end of the last step.
    m_piGradP.project(Grad(m_pSteps.now));
    if (isTwoField())
      return;

    // alpha3 = [c3 f/(2 eta_p) + c4 (lambda |u|/(2 eta_p h2) + lambda |grad u|/eta_p)]^-1
    // and alpha3' = (lambda/(2 eta_p dt) + 1/alpha3)^-1.
    const auto& [etaS, etaP, lambda, factor, smallest, epsilon] = polymer;
    m_alpha3.project(RealFunction([&](const Point& p) {
      const Real h2 = getStreamlineLength(p, u.getValue(p));
      return m_cfg.stressScale /
        (m_cfg.c3 * m_pttFactor.getValue(p) / (2.0 * etaP) +
          m_cfg.c4 *
            (lambda * getSpeed(u, p) / (2.0 * etaP * h2) +
              lambda * Jacobian(u).getValue(p).norm() / etaP));
    }));
    m_alpha3Dyn.project(RealFunction([&](const Point& p) {
      const Real alpha = m_alpha3.getValue(p);
      return isDynamic ? 1.0 / (lambda / (2.0 * etaP * dt) + 1.0 / alpha) : alpha;
    }));

    m_piDivSigma.project(getModulus() *
      (m_oldLaw.divExp(Block::D, m_psiSteps.now[Block::D]) +
        m_oldLaw.divExp(Block::O, m_psiSteps.now[Block::O])));
    // Of the forms, only the reaction of the adjoint reads step n.
    if (!m_cfg.adjointReaction)
      m_oldLaw.release();
  }

  void Driver::projectSplitTerms(unsigned terms)
  {
    if (terms & SplitDivergence)
      m_piDiv.project(Sqrt(m_alpha2) * Div(m_uIt));
    if (terms & SplitPressure)
      m_piGradP.project(Sqrt(m_alphaP) * Grad(m_p.getSolution()));
    if (terms & SplitStress)
      m_piDivSigma.project(Sqrt(m_alpha1) *
        (getModulus() *
          (m_law.divExp(Block::D, m_psiIt[Block::D]) +
            m_law.divExp(Block::O, m_psiIt[Block::O]))));
    for (const Block B : Blocks)
    {
      if (terms & SplitStrain)
        m_piStrain[B].project(Sqrt(m_alpha3) * blockOf(B, strain(m_uIt)));
      if (terms & SplitAdvection)
        m_piAdvPsi[B].project(Sqrt(m_alpha3) * Mult(Jacobian(m_psiIt[B]), m_uSteps.now));
    }
  }

  void Driver::advanceSubscales()
  {
    if (m_cfg.formulation == "psi")
    {
      m_subscale.advance(
        m_mesh, Mult(Jacobian(m_uIt), m_uSteps.now) - m_piConv.get(),
        [this](Index cell) {
          return m_cfg.rho *
            m_tauK[m_ch.getGlobalIndex({m_mesh.getDimension(), cell}, 0)];
        },
        m_dt);
      const unsigned extrapolated =
        m_cfg.timeOrder == 2 ? static_cast<unsigned>(m_cfg.bdf2Extrapolate) : 0u;
      projectSplitTerms(~extrapolated);
      return;
    }
    projectSplitTerms(SplitDivergence);
    if (m_cfg.dynamicSubscales)
      advanceDynamicSubscales();
    if (isTwoField())
      return;
    // Pi[R^{n+1}], for the next step. The blocks declare no order, and the load would
    // take one point.
    for (const Block B : Blocks)
      m_piResidual[B].project(
        pointwiseVector([this, B](const Point& p) { return pack(B, getResidual(p)); }),
        m_cfg.psiQuadratureOrder);
  }

  Eigen::Matrix3d Driver::getResidual(const Point& p) const
  {
    const bool hasRate = m_cfg.subscaleTimeResidual;
    if (m_cfg.formulation == "exp")
    {
      const ExpForm& form = *m_law.at(p, LogExpForm).expForm;
      return hasRate ? form.R : Eigen::Matrix3d(form.R - form.rate);
    }
    // R = (psi - psi_hist)/dtM + (u . grad) psi + N(psi, grad u).
    const LogPoint& q = m_law.at(p, LogMap | LogKinematics);
    Eigen::Matrix3d R = (hasRate ? 1.0 / m_scheme.massStep : 0.0) *
        (q.psi - m_psiSteps.history.getValue(p)) +
      q.N;
    for (int j = 0; j < 3; ++j)
      R += q.u(j) * q.dpsi[j];
    return R;
  }

  void Driver::advanceDynamicSubscales()
  {
    const Real rho = m_cfg.rho;
    const OldroydB& polymer = m_cfg.blood.oldroydB;
    // The subscale of "exp" is a stress, over 2 eta_p, and that of "psi_rb" a psi.
    const Real k = polymer.lambda / (2.0 * polymer.etaP);
    const bool isStress = m_cfg.formulation == "exp";
    const Real lawMemory = isStress ? k / m_dt : 1.0 / m_dt;

    m_subscales.advance(
      m_cfg.psiQuadratureOrder, [&](const Point& p, const Subscale& old) {
        const Real alpha = m_tauK.getValue(p);
        const Real memory = rho / m_dt;
        const Eigen::Vector3d u = toEigen(m_uSteps.now.getValue(p));
        const Eigen::Matrix3d L = getGradient(m_uIt, p);
        const Eigen::Vector3d convection =
          L.col(0) * u(0) + L.col(1) * u(1) + L.col(2) * u(2);
        const Eigen::Vector3d gradP = toEigen(Grad(m_p.getSolution()).getValue(p));
        Subscale next;
        next.convection = alpha *
          (memory * old.convection -
            rho * (convection - toEigen(m_piConv.get().getValue(p))));
        next.pressure = alpha *
          (memory * old.pressure - (gradP - toEigen(m_piGradP.get().getValue(p))));
        if (isTwoField())
          return next;

        const auto& G = m_law.at(p, LogStretch).G;
        const Eigen::Vector3d divSigma =
          getModulus() * (G[0].col(0) + G[1].col(1) + G[2].col(2));
        next.stress = alpha *
          (memory * old.stress + (divSigma - toEigen(m_piDivSigma.get().getValue(p))));
        next.law = (isStress ? 1.0 : k) * m_alpha3Dyn.getValue(p) *
          (lawMemory * old.law - (getResidual(p) - m_piResidual.getValue(p)));
        return next;
      });
  }

  // ==========================================================================
  // Time loop
  // ==========================================================================
  void Driver::initialize()
  {
    m_one = Real(1);
    // In space these are areas and volumes.
    const auto getArea = [this](Attribute part) {
      return std::max<Real>(integrate(BoundaryIntegral(m_one, m_test).over(part)), 1e-18);
    };
    m_inletArea = getArea(m_cfg.labels.inlet);
    m_outletArea = getArea(m_cfg.labels.outlet);
    m_volume = std::max<Real>(integrate(Integral(m_one, m_test)), 1e-30);
    // The sac of an aneurysm; a stenosis has none.
    const Real radius = 0.5 * m_cfg.diameter;
    m_sacVolume = integrate(Integral(RealFunction([radius](const Point& p) {
      return getRadius(p) > radius ? 1.0 : 0.0;
    }),
      m_test));
    if (!(m_sacVolume > 1.0e-6 * m_volume))
      m_sacVolume = 0.0;

    if (m_cfg.wallKinematics)
    {
      const BoundaryNodes& nodes = m_wallShear.getNodes();
      m_wallKinematics.flag.project(
        RealFunction([&nodes](const Point& p) { return nodes.contains(p) ? 1.0 : 0.0; }));
      for (size_t c = 0; c < 3; ++c)
        setNodalIntegral(
          Component(BoundaryNormal(m_mesh), c), m_wall, m_wallKinematics.normal[c]);
      m_law.wall = m_oldLaw.wall = &m_wallKinematics;
    }
    if (isRoot())
    {
      Alert::Info() << "[wall] no-slip kinematics in the psi equation: "
                    << (m_cfg.wallKinematics ? "on" : "off") << Alert::Raise;
      const Real area = 0.25 * M_PI * m_cfg.diameter * m_cfg.diameter;
      Alert::Info() << "[boundary] inlet area = " << m_inletArea
                    << " m^2  outlet area = " << m_outletArea
                    << " m^2  (pi D^2/4 = " << area << " m^2)" << Alert::Raise;
      // The faces are flat, so the area is a little smaller than that of the disk.
      if (std::abs(m_inletArea / area - 1.0) > 2.0e-2)
        Alert::Warning() << "[boundary] the inlet is not the disk of diameter D: the "
                            "mesh is not the pipe in units of D, and the imposed flow "
                            "rate is not Ubar pi D^2/4 q(t)."
                         << Alert::Raise;
    }

    // Without startsDeveloped the fluid starts at rest with psi = 0, the initial value of
    // every field.
    if (m_cfg.startsDeveloped)
      setDevelopedFlow();
    m_law.history = [this](const Point& p) -> Eigen::Matrix3d {
      Eigen::Matrix3d E = m_scheme.now * logEig(m_psiSteps.now.getValue(p)).exp();
      if (m_scheme.order == 2)
        E += m_scheme.before * logEig(m_psiSteps.before.getValue(p)).exp();
      return E;
    };
    m_results.largestLambda = m_cfg.blood.oldroydB.lambda;
    if (m_cfg.blood.isOwens())
      setupAggregates();
    if (m_cfg.residenceTime)
      setupAge();
    m_wallShear.setStress(
      [this](Real shearRate) { return m_cfg.blood.getSolventViscosity(shearRate); },
      m_sigma);

    m_xdmf.setMesh(m_mesh);
    const auto write = [this](const char* name, auto& field) {
      field.setName(name);
      m_xdmf.add(name, field);
    };
    write("velocity", m_u.getSolution());
    write("pressure", m_p.getSolution());
    // (xx, yy, zz) and (xy, xz, yz).
    write("logConformationDiag", m_psi[Block::D].getSolution());
    write("logConformationOff", m_psi[Block::O].getSolution());
    write("elasticStressDiag", m_sigma[Block::D]);
    write("elasticStressOff", m_sigma[Block::O]);
    write("TAWSS", m_wallShear.getTAWSS());
    write("OSI", m_wallShear.getOSI());
    write("shearStress", m_wallShear.getStress());
    if (m_aggregates)
      write("aggregateSize", m_aggregates->value.now);
    if (m_age)
      write("residenceTime", m_age->value.now);

    if (isRoot())
    {
      m_csv.open(m_cfg.csvPath);
      if (!m_csv)
        throw std::runtime_error("Failed to open " + m_cfg.csvPath);
      const char* separator = "";
      for (const auto& [name, value] : getColumns(0))
      {
        m_csv << separator << name;
        separator = ",";
      }
      m_csv << '\n';
    }
  }

  void Driver::setDevelopedFlow()
  {
    const auto project = [this](
                           Real t, VectorField& u, SymmetricTensor<VectorField>& psi) {
      m_t = t;
      u.project(pointwiseVector([this](const Point& p) { return getInletVelocity(p); }));
      for (const Block B : Blocks)
        psi[B].project(pointwiseVector(
          [this, B](const Point& p) { return pack(B, getInletLogConformation(p)); }));
    };
    // BDF2 reads the step before the first one too, and its size if the first one is
    // shorter.
    m_lastStep = m_period / m_cfg.stepsPerCycle;
    project(-m_lastStep, m_uSteps.before, m_psiSteps.before);
    project(0.0, m_uSteps.now, m_psiSteps.now);
    m_oldLaw.update();
  }

  int Driver::run()
  {
    initialize();
    StepControl control(m_cfg.stepControl, m_period / m_cfg.stepsPerCycle);
    reportRun(control);
    // A step ends a cycle, or reaches an output, if it is this close.
    const Real close = StepControl::Roundoff * control.getNominal();
    m_nextOutput = control.getNominal();

    const auto start = CoronaryClock::now();
    int cycle = 0;
    while (cycle < m_cfg.cycles && !(m_cfg.maxSteps > 0 && m_steps >= m_cfg.maxSteps))
    {
      const auto stepStart = CoronaryClock::now();
      m_timing = {};
      const Real cycleEnd = (cycle + 1) * m_period;
      takeStep(control, cycleEnd - m_t);
      if (m_isJacobianConsistent)
        return *m_isJacobianConsistent ? EXIT_SUCCESS : JacobianCheckFailed;
      if (m_aggregates)
        advanceAggregates();
      if (m_age)
        advanceAge();
      m_lastStep = m_dt;
      ++m_steps;

      addTime(m_timing.shear, [&] { m_wallShear.advance(m_u.getSolution(), m_dt); });
      addTime(m_timing.fluxes, [&] { computeFluxes(); });
      const bool endsCycle = cycleEnd - m_t <= close;
      if (endsCycle)
      {
        m_wallShear.closeCycle();
        const auto& largest = m_wallShear.getLargest();
        if (isRoot())
          Alert::Info() << "[cycle " << (cycle + 1) << "/" << m_cfg.cycles
                        << "] maxTAWSS=" << largest.tawss << " Pa  maxOSI=" << largest.osi
                        << "  lesion: maxTAWSS=" << largest.tawssLesion
                        << " Pa  maxOSI=" << largest.osiLesion << Alert::Raise;
      }
      writeCSVRow(cycle);
      if (isOutputDue(control.getNominal()) || endsCycle)
        addTime(m_timing.output, [&] { m_xdmf.write(m_t).flush(); });
      m_timing.total = secondsSince(stepStart);

      constexpr int ReportEvery = 20;
      const bool isReported = m_cfg.maxSteps > 0 || m_steps <= 3 ||
        m_steps % ReportEvery == 1 || endsCycle || m_timing.retries > 0;
      if (isRoot() && isReported)
        reportStep(cycle, secondsSince(start));
      control.accept(m_dt, m_timing.retries, m_newton.undamped);
      cycle += endsCycle;
    }

    m_xdmf.close();
    if (m_cfg.jacobianCheck <= 0)
      return EXIT_SUCCESS;
    if (isRoot())
      Alert::Warning() << "[jacobian] The run ended before step " << m_cfg.jacobianCheck
                       << ", so the check has no verdict." << Alert::Raise;
    return JacobianCheckFailed;
  }

  void Driver::takeStep(const StepControl& control, Real remaining)
  {
    const Real start = m_t;
    Real dt = control.getStep(remaining);
    while (true)
    {
      m_t = start + dt;
      prepareStep(dt);
      const std::string failure = solveFlow();
      if (failure.empty() || m_isJacobianConsistent)
        return;

      // Nothing of the steps n and n-1 has changed. The solution goes back to step n,
      // which is written if the run stops here.
      copyField(m_uSteps.now, m_u.getSolution());
      copyField(m_pSteps.now, m_p.getSolution());
      for (const Block B : Blocks)
        copyField(m_psiSteps.now[B], m_psi[B].getSolution());
      m_preconditioner.discard();
      dt = control.getRetry(dt, m_timing.retries);
      if (dt <= 0.0)
      {
        // The last accepted state, for locate_blowup.py.
        m_t = start;
        m_xdmf.write(m_t).flush();
        Alert::Exception() << "[flow] diverged at step " << (m_steps + 1)
                           << ", t = " << m_t << " s, dt = " << m_dt << " s: " << failure
                           << Alert::Raise;
      }
      if (isRoot())
        Alert::Warning() << "[step] " << (m_steps + 1) << " rejected at t = " << m_t
                         << " s, dt = " << m_dt << " s: " << failure
                         << "; retrying with dt = " << dt << " s" << Alert::Raise;
      ++m_timing.retries;
    }
  }

  void Driver::prepareStep(Real dt)
  {
    const TimeScheme scheme(m_cfg.timeOrder, dt, m_lastStep);
    const bool isSame = dt == m_dt && scheme.massStep == m_scheme.massStep;
    m_dt = dt;
    m_scheme = scheme;
    m_law.model = m_oldLaw.model = getLogModel();
    if (!isSame)
    {
      setupFlow();
      m_preconditioner.discard();
    }
    m_uSteps.prepare(m_scheme);
    m_psiSteps.prepare(m_scheme);
    m_uSteps.extrapolate(m_scheme, m_uAdv);
  }

  template <class Function>
  void Driver::withFlow(const Function& f)
  {
    if (isTwoField())
      f(m_twoFieldFlow);
    else
      f(m_flow);
  }

  void Driver::startNewton()
  {
    copyField(m_uAdv, m_uIt);
    m_pSteps.extrapolate(m_scheme, m_p.getSolution());
    // Not in the second step: from rest and with a psi on the inlet, psi^1 - psi^0 is a
    // jump and 2 psi^1 a poor guess, from which Newton diverges for "gsptt".
    if (m_steps >= 2)
      m_psiSteps.extrapolate(m_scheme, m_psiIt);
    else
      copyField(m_psiSteps.now, m_psiIt);
    m_law.update();
  }

  void Driver::setUnknowns()
  {
    copyField(m_uIt, m_u.getSolution());
    for (const Block B : Blocks)
      copyField(m_psiIt[B], m_psi[B].getSolution());
  }

  LaggedPreconditioner::Result Driver::solveLinearSystem(bool isFirst)
  {
    LaggedPreconditioner::Result result;
    withFlow([&](auto& flow) {
      addTime(m_timing.assembly, [&] { flow.problem.assemble(); });
      if (!flow.hasFieldSplits)
      {
        if (isRoot())
          Heart::ThreeDInfo() << "Creating field splits ..." << Alert::Raise;
        flow.problem.setFieldSplits();
        flow.hasFieldSplits = true;
      }
    });

    std::optional<FlowJacobianCheck> check;
    if (isFirst && m_steps + 1 == m_cfg.jacobianCheck)
      check.emplace(m_flow.problem.getLinearSystem(),
        FlowJacobianCheck::Fields{m_uIt.getData(), m_p.getSolution().getData(),
          m_psiIt[Block::D].getData(), m_psiIt[Block::O].getData()},
        [this] {
          setUnknowns();
          m_law.update();
          m_flow.problem.assemble();
        });

    withFlow([&](auto& flow) {
      addTime(m_timing.solve,
        [&] { result = m_preconditioner.solve(flow.problem, flow.solver, isFirst); });
    });
    m_timing.builds += !result.isReused;
    m_timing.iterations += result.totalIterations;

    if (check && result.reason > 0)
    {
      const Real a = m_cfg.jacobianPerturbation;
      const Real U = m_meanVelocity;
      std::ostringstream when;
      when << "step " << (m_steps + 1) << ", t = " << m_t << " s";
      m_isJacobianConsistent =
        check->run({m_u.getSolution().getData(), m_p.getSolution().getData(),
                     m_psi[Block::D].getSolution().getData(),
                     m_psi[Block::O].getSolution().getData()},
          a, {a * U, a * m_cfg.rho * U * U, a, a}, when.str(), isRoot());
    }
    return result;
  }

  std::string Driver::solveFlow()
  {
    const bool trace = isRoot() && (m_steps < 3 || m_cfg.traceNewton);
    const Real tolerance = m_cfg.conformationTolerance;
    const bool isAdaptive = m_cfg.stepControl.isAdaptive;
    m_newton = {};

    if (trace)
      Heart::ThreeDInfo() << "VMS: updating the stabilisation ..." << Alert::Raise;
    addTime(m_timing.vms, [&] { updateStabilization(); });
    const size_t unknowns =
      m_vh.getSize() + m_sh.getSize() + (isTwoField() ? 0 : 2 * m_vh.getSize());
    if (trace)
      Heart::ThreeDInfo() << "Assembling the flow system (" << unknowns
                          << " unknowns) ..." << Alert::Raise;

    startNewton();
    if (m_cfg.formulation == "psi" && m_cfg.timeOrder == 2)
      addTime(m_timing.vms,
        [&] { projectSplitTerms(static_cast<unsigned>(m_cfg.bdf2Extrapolate)); });

    m_prediction.start(m_steps);
    bool hasConverged = false;
    Real previous = -1.0; // The last undamped increment, negative if there is none.
    while (!hasConverged && m_newton.iterations < m_cfg.conformationIterations)
    {
      setUnknowns();
      const auto solve = solveLinearSystem(m_newton.iterations == 0);
      if (m_isJacobianConsistent)
        return "the run ends after the Jacobian check";
      if (solve.reason <= 0)
        return "linear solver failed (KSPConvergedReason " +
          std::to_string(static_cast<int>(solve.reason)) + ", " +
          std::to_string(solve.iterations) + " iterations)";

      const auto [step, increment, part] = Copos::Flow::moveIterates(
        {{&m_psi[Block::D].getSolution().getData(), &m_psiIt[Block::D].getData()},
          {&m_psi[Block::O].getSolution().getData(), &m_psiIt[Block::O].getData()}},
        {&m_u.getSolution().getData(), &m_uIt.getData()}, m_cfg.newtonMaxStep);
      m_law.update();
      m_newton.increment = increment;
      ++m_newton.iterations;

      const bool isUndamped = part == 1.0;
      if (isUndamped)
      {
        ++m_newton.undamped;
        m_prediction.record(previous, increment);
      }
      hasConverged = isUndamped && increment < tolerance;
      const bool isPredicted =
        isUndamped && !hasConverged && m_prediction.accepts(increment, tolerance);
      if (trace)
        Heart::KSPInfo() << "Newton " << m_newton.iterations << ": max|dpsi| = " << step
                         << " (relative " << increment << ")"
                         << (part < 1.0 ? " (damped)" : "") << "  ksp its "
                         << solve.iterations << (solve.isReused ? " (lagged PC)" : "")
                         << (isPredicted ? "  accepted: C d^2 = " +
                                  std::to_string(m_prediction.predict(increment))
                                         : std::string())
                         << Alert::Raise;
      if (!std::isfinite(increment))
        return "non-finite Newton increment";
      // Newton is outside its basin, and the other iterations only cost time.
      if (isAdaptive && isUndamped && previous > 0.0 && increment > previous &&
        !hasConverged)
        return "Newton increment grew (" + std::to_string(previous) + " -> " +
          std::to_string(increment) + ")";
      m_newton.isPredicted = isPredicted;
      hasConverged = hasConverged || isPredicted;
      previous = isUndamped ? increment : -1.0;
    }
    if (!hasConverged && isAdaptive)
      return "Newton did not converge in " + std::to_string(m_newton.iterations) +
        " iterations (|dpsi| = " + std::to_string(m_newton.increment) + ")";
    // Without step control the step is accepted.
    if (!hasConverged && isRoot() && m_newton.increment >= 100.0 * tolerance)
      Alert::Warning() << "[log] Newton stopped after " << m_newton.iterations
                       << " iterations with max|dpsi| = " << m_newton.increment
                       << Alert::Raise;

    // The divergence guard, on u^{n+1} before anything is advanced.
    m_results.speed = Copos::Run::getLargestEntry(m_uIt.getData());
    const Real guard =
      m_cfg.maxVelocityFactor * m_meanVelocity * std::max<Real>(1.0, m_inflow.getPeak());
    if (!(m_results.speed <= guard))
      return "divergence guard: max|u| = " + std::to_string(m_results.speed) +
        " m/s = " + std::to_string(m_results.speed / m_meanVelocity) + " Ubar";

    addTime(m_timing.vms, [&] { advanceFields(); });
    return {};
  }

  void Driver::advanceFields()
  {
    advanceSubscales();
    setUnknowns();
    m_uSteps.advance(m_uIt);
    m_pSteps.advance(m_p.getSolution());
    m_psiSteps.advance(m_psiIt);
    m_oldLaw.update();

    if (isTwoField())
      return; // sigma = 0
    const Real s = getModulus();
    m_results.stress = 0.0;
    for (const Block B : Blocks)
    {
      m_sigma[B].project(pointwiseVector([this, s, B](const Point& p) {
        const Eigen::Matrix3d E = logEig(m_psiIt.getValue(p)).exp();
        return pack(B, s * (E - Eigen::Matrix3d::Identity()));
      }));
      m_results.stress =
        std::max(m_results.stress, Copos::Run::getLargestEntry(m_sigma[B].getData()));
    }
  }

  // ==========================================================================
  // What the flow carries
  // ==========================================================================
  void Driver::setupAggregates()
  {
    // D n/Dt = -(1/2) b (n - n_st)(n + n_st - 1), with the scheme of the flow, advected
    // by u^{n+1} and with the reaction linearised about n^n, c = (1/2) b (n^n + n_st - 1):
    //   (n - n_hist)/dtM + u.grad n + c n = c n_st,
    // SUPG with tau = [(2/dtM)^2 + (2 |u|/h)^2 + c^2]^-1/2. It is a pure advection: n is
    // imposed on the inlet. It is solved after the step is accepted, so the velocity is
    // that of m_uSteps.now, and n^n that of `value.now`.
    m_aggregates.emplace(m_sh, "al_struct_");
    const BloodModel& blood = m_cfg.blood;
    const VectorField& u = m_uSteps.now;
    auto& n = m_aggregates->trial;
    auto& test = m_aggregates->test;
    auto& value = m_aggregates->value;

    if (blood.owens.nInitial == 0.0)
      value.now.project(
        RealFunction([this](const Point& p) { return getInletAggregateSize(p); }));
    else
      value.now = Real(
        blood.owens.nInitial > 0.0 ? blood.owens.nInitial : blood.getSteadySize(0.0));
    copyField(value.now, value.before);
    copyField(value.now, n.getSolution());
    updateRelaxationTime();
    m_law.relaxationTime = m_oldLaw.relaxationTime = &m_lambda;

    const auto reaction = [this, &value](const Point& p) -> Real {
      const BloodModel& blood = m_cfg.blood;
      const Real gd = getShearRate(m_uSteps.now, p);
      return 0.5 * blood.getFragmentationRate(gd) *
        (value.now.getValue(p) + blood.getSteadySize(gd) - 1.0);
    };
    const auto tau = [this, reaction](const Point& p) -> Real {
      const Real a = 2.0 / m_scheme.massStep;
      const Real b = 2.0 * getSpeed(m_uSteps.now, p) / cellSize(p);
      const Real c = reaction(p);
      return 1.0 / std::sqrt(a * a + b * b + c * c);
    };
    const auto known = [this, reaction, &value](const Point& p) -> Real {
      return value.history.getValue(p) / m_scheme.massStep +
        reaction(p) * m_cfg.blood.getSteadySize(getShearRate(m_uSteps.now, p));
    };
    const RealFunction mass([this](const Point&) { return 1.0 / m_scheme.massStep; });
    const auto advection = Dot(u, Grad(n));
    const auto streamline = Dot(u, Grad(test));
    // The known part cancels the mass and the reaction once n is steady, so it takes their
    // rule; a callable declares none and would get one point.
    const auto withMassOrder = [](auto integral) {
      integral.setOrder(2);
      return integral;
    };
    m_aggregates->equation = Integral(mass * n, test) + Integral(advection, test) +
      Integral(RealFunction(reaction) * n, test) -
      withMassOrder(Integral(RealFunction(known), test)) +
      Integral(RealFunction([this, tau](const Point& p) {
        return tau(p) / m_scheme.massStep;
      }) * n,
        streamline) +
      Integral(RealFunction(tau) * advection, streamline) +
      Integral(RealFunction([tau, reaction](const Point& p) {
        return tau(p) * reaction(p);
      }) * n,
        streamline) -
      withMassOrder(
        Integral(RealFunction([tau, known](const Point& p) { return tau(p) * known(p); }),
          streamline)) +
      DirichletBC(
        n, RealFunction([this](const Point& p) { return getInletAggregateSize(p); }))
        .on(m_cfg.labels.inlet);
  }

  void Driver::advanceAggregates()
  {
    // Between the single cell and the state at rest.
    m_aggregates->advance(m_scheme, 1.0, m_cfg.blood.getSteadySize(0.0));
    updateRelaxationTime();
  }

  void Driver::updateRelaxationTime()
  {
    const ScalarField& n = m_aggregates->value.now;
    m_lambda.project(RealFunction([&](const Point& p) {
      return m_cfg.blood.getAggregateTime(n.getValue(p), getShearRate(m_uSteps.now, p));
    }));
    m_results.smallestAggregate = n.min();
    m_results.largestAggregate = n.max();
    m_results.largestLambda = m_lambda.max();
  }

  void Driver::setupAge()
  {
    // d_t a + u.grad a = 1 with the scheme of the flow, advected by u^{n+1}, a = 0 on the
    // inlet; on the outlet the backflow brings in the age a^n of the boundary. SUPG with
    // tau = [(2/dtM)^2 + (2 |u|/h)^2]^-1/2.
    m_age.emplace(m_sh, "al_age_");
    const VectorField& u = m_uSteps.now;
    const auto& a = m_age->trial;
    const auto& test = m_age->test;
    const auto& value = m_age->value;
    const auto tau = [this, &u](const Point& p) -> Real {
      const Real rate = 2.0 / m_scheme.massStep;
      const Real advection = 2.0 * getSpeed(u, p) / cellSize(p);
      return 1.0 / std::sqrt(rate * rate + advection * advection);
    };
    const auto inflow = entering(u, BoundaryNormal(m_mesh));
    const Attribute outlet = m_cfg.labels.outlet;
    using namespace Copos::Transport;
    m_age->equation =
      residenceTime(
        a, test, u, value.history, [this] { return m_scheme.massStep; }, tau) +
      withResidenceOrder(BoundaryIntegral(inflow * a, test)).over(outlet) -
      withResidenceOrder(BoundaryIntegral(inflow * value.now, test)).over(outlet) +
      DirichletBC(a, Zero()).on(m_cfg.labels.inlet);
  }

  void Driver::advanceAge()
  {
    m_age->advance(m_scheme, 0.0, m_t);
    const ScalarField& age = m_age->value.now;
    m_results.age = integrate(Integral(age, m_test)) / m_volume;
    if (!(m_sacVolume > 0.0))
      return;
    const Real radius = 0.5 * m_cfg.diameter;
    const RealFunction sacAge([&age, radius](const Point& p) -> Real {
      return getRadius(p) > radius ? age.getValue(p) : 0.0;
    });
    m_results.sacAge = integrate(Integral(sacAge, m_test)) / m_sacVolume;
  }

  // ==========================================================================
  // Output
  // ==========================================================================
  template <class Form>
  Real Driver::integrate(const Form& integral)
  {
    m_functional = integral;
    m_functional.assemble();
    return m_functional(m_one);
  }

  void Driver::computeFluxes()
  {
    const auto normal = BoundaryNormal(m_mesh);
    const VectorField& u = m_u.getSolution();
    const ScalarField& p = m_p.getSolution();
    const Attribute inlet = m_cfg.labels.inlet;
    const Attribute outlet = m_cfg.labels.outlet;

    // The normal is outward: the inflow changes its sign (m^3/s).
    m_results.qIn = -integrate(BoundaryIntegral(Dot(u, normal), m_test).over(inlet));
    m_results.qOut = integrate(BoundaryIntegral(Dot(u, normal), m_test).over(outlet));
    m_results.inletPressure =
      integrate(BoundaryIntegral(p, m_test).over(inlet)) / m_inletArea;
    m_results.outletPressure =
      integrate(BoundaryIntegral(p, m_test).over(outlet)) / m_outletArea;
    const Real scale = m_volume * m_meanVelocity;
    m_results.uy = integrate(Integral(Component(u, 1), m_test)) / scale;
    m_results.uz = integrate(Integral(Component(u, 2), m_test)) / scale;
  }

  bool Driver::isOutputDue(Real nominal)
  {
    bool isDue = false;
    // The steps with a large stress, for locate_blowup.py --last N.
    if (m_cfg.dumpStress > 0.0 && m_results.stress > m_cfg.dumpStress &&
      m_dumps < m_cfg.dumpMax)
    {
      isDue = true;
      ++m_dumps;
    }
    if (m_cfg.outputEvery <= 0)
      return isDue;
    // After the first nominal step, and every outputEvery nominal steps from there.
    const Real close = StepControl::Roundoff * nominal;
    isDue = isDue || m_t >= m_nextOutput - close;
    while (m_nextOutput <= m_t + close)
      m_nextOutput += m_cfg.outputEvery * nominal;
    return isDue;
  }

  std::vector<std::pair<const char*, Real>> Driver::getColumns(int cycle) const
  {
    const Real area = 0.25 * M_PI * m_cfg.diameter * m_cfg.diameter;
    const Results& r = m_results;
    const auto& largest = m_wallShear.getLargest();
    return {{"t", m_t}, {"cycle", cycle},
      {"qTarget", m_meanVelocity * area * getRamp() * m_inflow.flowRate(m_t)},
      {"qIn", r.qIn}, {"qOut", r.qOut}, {"pInletMean", r.inletPressure},
      {"pOutletMean", r.outletPressure}, {"dp", r.inletPressure - r.outletPressure},
      {"maxU", r.speed}, {"maxSigma", r.stress}, {"newtonIts", m_newton.iterations},
      {"dpsi", m_newton.increment}, {"maxTAWSS", largest.tawss}, {"maxOSI", largest.osi},
      {"maxTAWSSLesion", largest.tawssLesion}, {"maxOSILesion", largest.osiLesion},
      {"uyMean", r.uy}, {"uzMean", r.uz}, {"dt", m_dt}, {"retries", m_timing.retries},
      {"nMin", r.smallestAggregate}, {"nMax", r.largestAggregate},
      {"lambdaMax", r.largestLambda}, {"ageMean", r.age}, {"ageSac", r.sacAge}};
  }

  void Driver::writeCSVRow(int cycle)
  {
    if (!isRoot())
      return;
    const char* separator = "";
    for (const auto& [name, value] : getColumns(cycle))
    {
      m_csv << separator << value;
      separator = ",";
    }
    m_csv << std::endl;
  }

  void Driver::reportStep(int cycle, Real elapsed) const
  {
    const Results& r = m_results;
    const Timing& time = m_timing;
    const int steps = m_cfg.cycles * m_cfg.stepsPerCycle;
    const Real remaining = std::max<Real>(m_cfg.cycles * m_period - m_t, 0.0);
    Copos::Run::warnUnreadOptions();
    Alert::Info() << Copos::Run::progress(m_steps, steps) << "---- Step " << m_steps
                  << "/" << steps << "  cycle " << (cycle + 1) << "/" << m_cfg.cycles
                  << "  t = " << m_t << " s" << "  dt = " << m_dt << " s" << Alert::Raise;
    Alert::Info() << "[3D] q=" << getRamp() * m_inflow.flowRate(m_t) << "  qIn=" << r.qIn
                  << "  qOut=" << r.qOut << " m^3/s  max|u|=" << r.speed
                  << " m/s  max|sigma|=" << r.stress
                  << " Pa  dp=" << (r.inletPressure - r.outletPressure)
                  << " Pa  newton=" << m_newton.iterations
                  << (m_newton.isPredicted ? "p" : "")
                  << " (|dpsi|=" << m_newton.increment << ")  <uy,uz>/Ubar=(" << r.uy
                  << ", " << r.uz << ")" << Alert::Raise;
    Alert::Info() << "[timing] vms=" << time.vms << "  asm=" << time.assembly
                  << "  ksp=" << time.solve << " (" << time.iterations << " its, "
                  << time.builds << " PC builds)  wss=" << time.shear
                  << "  flux=" << time.fluxes << "  out=" << time.output
                  << "  retries=" << time.retries << "  total=" << time.total
                  << " s  |  ETA " << elapsed / m_t * remaining / 60.0 << " min"
                  << Alert::Raise;
    std::cout.flush();
  }
}

int main(int argc, char** argv)
{
  using Copos::Run::readOption;
  namespace Lesion = Rodin::Examples::ViscoelasticFluids;

  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::setFactorizedSolver();
    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);

    Lesion::Config cfg;
    readOption("-al_mesh", cfg.meshPath);
    readOption("-al_xdmf", cfg.xdmfBasename);
    readOption("-al_csv", cfg.csvPath);
    readOption("-al_waveform", cfg.flowWaveformPath);
    readOption("-al_fluid", cfg.blood.fluid);
    readOption("-al_formulation", cfg.formulation);
    readOption("-al_c1", cfg.c1);
    readOption("-al_c2", cfg.c2);
    readOption("-al_c3", cfg.c3);
    readOption("-al_c4", cfg.c4);
    readOption("-al_dynamic_subscales", cfg.dynamicSubscales);
    readOption("-al_adjoint_reaction", cfg.adjointReaction);
    readOption("-al_subscale_time_residual", cfg.subscaleTimeResidual);

    readOption("-al_diameter", cfg.diameter);
    readOption("-al_rho", cfg.rho);
    readOption("-al_eta_s", cfg.blood.oldroydB.etaS);
    readOption("-al_eta_p", cfg.blood.oldroydB.etaP);
    readOption("-al_lambda", cfg.blood.oldroydB.lambda);
    readOption("-al_lambda0_factor", cfg.blood.oldroydB.lambda0Factor);
    readOption("-al_lambda0_min", cfg.blood.oldroydB.lambda0Min);
    readOption("-al_ptt_epsilon", cfg.blood.oldroydB.pttEpsilon);

    readOption("-al_re", cfg.reynolds);
    readOption("-al_wo", cfg.womersley);
    readOption("-al_amplitude", cfg.amplitude);
    readOption("-al_wi", cfg.weissenberg);
    readOption("-al_de", cfg.deborah);
    readOption("-al_ramp_cycles", cfg.rampCycles);
    readOption("-al_harmonics", cfg.harmonics, 1);
    readOption("-al_steps_per_cycle", cfg.stepsPerCycle, 1);
    readOption("-al_dt", cfg.timeStep);
    readOption("-al_cycles", cfg.cycles, 1);
    readOption("-al_time_order", cfg.timeOrder);
    readOption("-al_eta_ref", cfg.etaRef);
    readOption("-al_cy_eta_zero", cfg.blood.carreauYasuda.etaZero);
    readOption("-al_cy_eta_inf", cfg.blood.carreauYasuda.etaInf);
    readOption("-al_cy_lambda", cfg.blood.carreauYasuda.lambda);
    readOption("-al_cy_n", cfg.blood.carreauYasuda.n);
    readOption("-al_cy_a", cfg.blood.carreauYasuda.a);
    readOption("-al_inlet_developed_conformation", cfg.inletDevelopedConformation);
    readOption("-al_inlet_pulsatile_conformation", cfg.inletPulsatileConformation);
    readOption("-al_inlet_conformation_ramp", cfg.inletConformationRamp);
    readOption("-al_start_developed", cfg.startsDeveloped);
    readOption("-al_bdf2_extrapolate", cfg.bdf2Extrapolate);
    readOption("-al_output_every", cfg.outputEvery);

    readOption("-al_outlet_pressure", cfg.outletPressure);
    readOption("-al_vms_scale", cfg.vmsScale);
    readOption("-al_graddiv_scale", cfg.gradDivScale);
    readOption("-al_pressure_scale", cfg.pressureScale);
    readOption("-al_stress_div_scale", cfg.stressDivScale);
    readOption("-al_stress_scale", cfg.stressScale);
    readOption("-al_conformation_its", cfg.conformationIterations, 1);
    readOption("-al_conformation_tol", cfg.conformationTolerance);
    readOption("-al_newton_max_step", cfg.newtonMaxStep);
    readOption("-al_max_velocity_factor", cfg.maxVelocityFactor);
    readOption("-al_dump_stress", cfg.dumpStress);
    readOption("-al_wall_kinematics", cfg.wallKinematics);
    readOption("-al_two_field", cfg.twoField);
    readOption("-al_residence_time", cfg.residenceTime);
    readOption("-al_max_steps", cfg.maxSteps);
    readOption("-al_jacobian_check", cfg.jacobianCheck);
    readOption("-al_jacobian_perturbation", cfg.jacobianPerturbation);
    readOption("-al_dump_max", cfg.dumpMax);
    readOption("-al_vms", cfg.useVMS);
    readOption("-al_inlet_conformation", cfg.inletConformation);
    readOption("-al_trace_newton", cfg.traceNewton);
    readOption("-al_newton_d2", cfg.newtonD2);
    readOption("-al_psi_order", cfg.psiQuadratureOrder, 1);
    readOption("-al_inlet_perturbation", cfg.inletPerturbation);
    readOption("-al_perturbation_cycles", cfg.perturbationCycles);
    readOption("-al_adaptive_dt", cfg.stepControl.isAdaptive);
    readOption("-al_max_step_retries", cfg.stepControl.maxRetries);
    readOption("-al_dt_shrink", cfg.stepControl.shrink);
    readOption("-al_dt_grow", cfg.stepControl.grow);
    readOption("-al_dt_grow_after", cfg.stepControl.growAfter);
    readOption("-al_newton_easy", cfg.stepControl.easy);
    readOption("-al_newton_hard", cfg.stepControl.hard);
    readOption("-al_newton_predict", cfg.prediction.isUsed);
    readOption("-al_newton_predict_safety", cfg.prediction.safety);
    readOption("-al_newton_calibrate_every", cfg.prediction.calibrateEvery);
    readOption("-al_pc_reuse_solves", cfg.preconditioner.maxSolves);
    readOption("-al_pc_reuse_growth", cfg.preconditioner.growth);
    readOption("-al_outlet_conformation_inflow", cfg.outletConformationInflow);
    readOption("-al_psi_skew", cfg.psiSkewAdvection);
    readOption("-al_owens_lambda_h", cfg.blood.owens.lambdaH);
    readOption("-al_owens_eta_plasma", cfg.blood.owens.etaPlasma);
    readOption("-al_owens_a0", cfg.blood.owens.a0);
    readOption("-al_owens_a_crit", cfg.blood.owens.aCrit);
    readOption("-al_owens_gd_crit", cfg.blood.owens.gdCrit);
    readOption("-al_owens_gd_max", cfg.blood.owens.gdMax);
    readOption("-al_owens_b_floor", cfg.blood.owens.bFloor);
    readOption("-al_owens_n_inlet", cfg.blood.owens.nInlet);
    readOption("-al_owens_epsilon", cfg.blood.owens.epsilon);
    readOption("-al_owens_n0", cfg.blood.owens.nInitial);

    // The XDMF and CSV writers do not create directories.
    if (world.rank() == 0)
    {
      for (const std::string& path : {cfg.xdmfBasename, cfg.csvPath})
      {
        const auto dir = std::filesystem::path(path).parent_path();
        if (!dir.empty())
          std::filesystem::create_directories(dir);
      }
    }
    world.barrier();

    return Lesion::ArterialLesion3DViscousLogImplicit(context, cfg).run();
  });
}

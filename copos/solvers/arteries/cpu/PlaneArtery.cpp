/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "PlaneArtery.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <type_traits>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/operations.hpp>

#include <Rodin/Alert.h>

#include "Copos/Flow/CellSize.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/CoronaryArteryTiming.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/GhostedVector.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Progress.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  using Heart::CoronaryClock;
  using Heart::secondsSince;

  PlaneArtery::PlaneArtery(
    const Context::MPI& context, const std::string& name, const std::string& mesh)
    : m_cfg(readConfig(name, mesh)),
      m_scheme(m_cfg.timeOrder),
      m_mesh(Copos::Run::loadMesh(context, m_cfg.meshPath, m_cfg.diameter, 2)),
      m_xdmf(context.getCommunicator(), m_cfg.xdmfBasename),
      m_wallSet(m_cfg.labels.wall.begin(), m_cfg.labels.wall.end()),
      m_vh(std::integral_constant<size_t, 1>{}, m_mesh, m_mesh.getSpaceDimension()),
      m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
      m_tauh(std::integral_constant<size_t, 1>{}, m_mesh, 3),
      m_ch(m_mesh),
      m_u(m_vh),
      m_p(m_sh),
      m_psi(m_tauh),
      m_v(m_vh),
      m_q(m_sh),
      m_chi(m_tauh),
      m_uHistory(m_vh, m_cfg.timeOrder),
      m_psiHistory(m_tauh, m_cfg.timeOrder),
      m_uIt(m_vh),
      m_psiIt(m_tauh),
      m_sigma(m_tauh),
      m_tauK(m_ch),
      m_alphaP(m_ch),
      m_alpha1(m_ch),
      m_alpha2(m_ch),
      m_alpha3(m_ch),
      m_piDiv(m_sh, "al_proj_", getOrder(SplitDivergence)),
      m_piGradP(m_vh, "al_proj_", getOrder(SplitPressure)),
      m_piDivSigma(m_vh, "al_proj_", getOrder(SplitStress)),
      m_piEps(m_tauh, "al_proj_", getOrder(SplitStrain)),
      m_piAdvPsi(m_tauh, "al_proj_", getOrder(SplitAdvection)),
      m_piConv(m_vh, "al_proj_", getOrder(SplitConvection)),
      m_subscale(m_mesh),
      m_wallShear(m_vh, m_sh, m_wallSet, "al_"),
      m_boundary(m_sh),
      m_tawssLesion(m_sh),
      m_osiLesion(m_sh)
  {
    // The slowest process sets the pace of all of them.
    const auto& processes = context.getCommunicator();
    const auto& shard = m_mesh.getShard();
    size_t owned = 0;
    for (Index cell = 0; cell < shard.getCellCount(); ++cell)
      owned += shard.isOwned(shard.getDimension(), cell);
    const size_t largest =
      boost::mpi::all_reduce(processes, owned, boost::mpi::maximum<size_t>());
    const size_t cells = boost::mpi::all_reduce(processes, owned, std::plus<size_t>());
    const auto vertices = m_mesh.getVertexCount();
    if (isRoot())
      Alert::Info() << "[mesh] " << m_cfg.meshPath << "  cells=" << cells
                    << " vertices=" << vertices << "  largest part over the mean="
                    << (static_cast<Real>(largest * processes.size()) / cells)
                    << Alert::Raise;
  }

  PlaneArtery::Config PlaneArtery::readConfig(
    const std::string& name, const std::string& mesh)
  {
    using Copos::Run::readOption;
    Config cfg;
    cfg.meshPath = "../resources/examples/viscoelastic_fluids/" + mesh;
    cfg.xdmfBasename = name;
    cfg.csvPath = name + ".csv";
    readOption("-al_mesh", cfg.meshPath);
    readOption("-al_xdmf", cfg.xdmfBasename);
    readOption("-al_csv", cfg.csvPath);
    readOption("-al_diameter", cfg.diameter);
    readOption("-al_rho", cfg.rho);
    readOption("-al_eta_s", cfg.oldroydB.etaS);
    readOption("-al_eta_p", cfg.oldroydB.etaP);
    readOption("-al_lambda", cfg.oldroydB.lambda);
    readOption("-al_lambda0_factor", cfg.oldroydB.lambda0Factor);
    readOption("-al_lambda0_min", cfg.oldroydB.lambda0Min);
    readOption("-al_ptt_epsilon", cfg.oldroydB.pttEpsilon, 0);
    readOption("-al_re", cfg.reynolds);
    readOption("-al_wo", cfg.womersley);
    readOption("-al_wi", cfg.weissenberg);
    readOption("-al_de", cfg.deborah);
    readOption("-al_amplitude", cfg.amplitude);
    readOption("-al_waveform", cfg.flowWaveformPath);
    readOption("-al_harmonics", cfg.harmonics, 1);
    readOption("-al_ramp_cycles", cfg.rampCycles, 0);
    readOption("-al_cycles", cfg.cycles, 1);
    readOption("-al_steps_per_cycle", cfg.stepsPerCycle, 1);
    readOption(
      "-al_time_order", cfg.timeOrder, 1, Copos::Run::BackwardDifferences::MaximumOrder);
    readOption("-al_bdf2_extrapolate", cfg.extrapolated);
    readOption("-al_output_every", cfg.outputEvery, 0);
    readOption("-al_outlet_pressure", cfg.outletPressure);
    readOption("-al_vms", cfg.useVMS);
    readOption("-al_vms_scale", cfg.vmsScale);
    readOption("-al_graddiv_scale", cfg.gradDivScale);
    readOption("-al_pressure_scale", cfg.pressureScale);
    readOption("-al_stress_div_scale", cfg.stressDivScale);
    readOption("-al_stress_scale", cfg.stressScale);
    readOption("-al_conformation_its", cfg.conformationIterations, 1);
    readOption("-al_conformation_tol", cfg.conformationTolerance);
    readOption("-al_newton_max_step", cfg.newtonMaxStep);
    readOption("-al_trace_newton", cfg.traceNewton);
    readOption("-al_inlet_conformation", cfg.inletConformation);
    readOption("-al_max_velocity_factor", cfg.maxVelocityFactor);
    if (!(cfg.diameter > 0.0 && cfg.rho > 0.0 && cfg.reynolds > 0.0))
      throw std::invalid_argument(
        "The diameter, the density and the Reynolds number must be positive.");
    if (!(cfg.oldroydB.etaS > 0.0 && cfg.oldroydB.etaP >= 0.0))
      throw std::invalid_argument(
        "eta_s must be positive and eta_p must not be negative.");
    if (!(cfg.womersley > 0.0))
      throw std::invalid_argument(
        "The Womersley number must be positive. The amplitude 0 gives a steady flow.");
    return cfg;
  }

  void PlaneArtery::setScales(Real viscosity, Real area)
  {
    const auto& [etaS, etaP, lambda, factor, minimum, epsilon] = m_cfg.oldroydB;
    const Real D = m_cfg.diameter;
    m_area = area;
    m_meanVelocity = m_cfg.reynolds * viscosity / (m_cfg.rho * D);
    m_omega = 4.0 * m_cfg.womersley * m_cfg.womersley * viscosity / (m_cfg.rho * D * D);
    const Real period = 2.0 * M_PI / m_omega;
    m_dt = period / static_cast<Real>(m_cfg.stepsPerCycle);
    m_scheme = Copos::Run::makeConstantScheme(m_cfg.timeOrder, m_dt);

    m_model.lambda = m_cfg.deborah > 0.0 ? m_cfg.deborah * period
      : m_cfg.weissenberg > 0.0          ? m_cfg.weissenberg * D / m_meanVelocity
                                         : lambda;
    m_model.lambda0 = std::max(factor * m_model.lambda, minimum);
    if (!(m_model.lambda > 0.0 && m_model.lambda0 > 0.0))
      throw std::invalid_argument("lambda and lambda0 must be positive.");
    m_model.epsilon = epsilon;
    m_model.c = 2.0 * (1.0 - m_model.lambda0 / m_model.lambda);
    m_modulus = etaP / m_model.lambda0;

    if (m_cfg.flowWaveformPath.empty())
      getInflow().setSinusoidal(m_cfg.amplitude);
    else
      getInflow().load(m_cfg.flowWaveformPath, m_cfg.harmonics);

    if (isRoot())
    {
      Alert::Info() << "[groups] Re=" << m_cfg.reynolds << "  Wo=" << m_cfg.womersley
                    << "  Wi=" << (m_model.lambda * m_meanVelocity / D)
                    << "  De=" << (m_model.lambda / period)
                    << "  Ubar T/D=" << (m_meanVelocity * period / D)
                    << "  eta=" << viscosity << " Pa s  eta_s=" << etaS
                    << " Pa s  eta_p=" << etaP << " Pa s  epsilon=" << epsilon
                    << Alert::Raise;
      Alert::Info() << "[scales] D=" << D << " m  Ubar=" << m_meanVelocity
                    << " m/s  T=" << period << " s  dt=" << m_dt
                    << " s  lambda=" << m_model.lambda
                    << " s  lambda0=" << m_model.lambda0 << " s" << Alert::Raise;
    }
  }

  bool PlaneArtery::isRoot() const
  {
    return m_mesh.getContext().getCommunicator().rank() == 0;
  }

  PlaneArtery::Real PlaneArtery::getRamp() const
  {
    const Real duration = m_cfg.rampCycles * (2.0 * M_PI / m_omega);
    return m_t < duration ? 0.5 * (1.0 - std::cos(M_PI * m_t / duration)) : 1.0;
  }

  void PlaneArtery::updateParameters(const VectorGridFunctionType& transport)
  {
    const auto speed = [&transport](const Point& p) {
      const auto u = transport.getValue(p);
      return std::sqrt(Math::dot(u, u));
    };
    projectParameters(m_tauK, m_alphaP, m_alpha1, m_alpha2,
      [this, speed](const Point& p) {
        return getMomentumScale(
          cellSize(p), getSolventViscosity(p) / m_cfg.rho, speed(p));
      },
      {m_cfg.rho, m_dt, m_cfg.useVMS ? m_cfg.vmsScale : 0.0,
        m_cfg.useVMS ? m_cfg.gradDivScale : 0.0});

    const Real etaP = m_cfg.oldroydB.etaP;
    if (etaP > 0.0)
      m_alpha3.project(RealFunction([this, &transport, speed, etaP](const Point& p) {
        return m_cfg.stressScale *
          getStressParameter(cellSize(p), getPTTFactor(p), etaP, m_model.lambda, speed(p),
            Jacobian(transport).getValue(p).norm());
      }));
  }

  bool PlaneArtery::endIteration(const std::vector<Iterate>& psi)
  {
    const auto [step, increment, part] = moveIterates(
      psi, {&m_u.getSolution().getData(), &m_uIt.getData()}, m_cfg.newtonMaxStep);
    m_increment = increment;
    ++m_revision;

    if (isRoot() && (m_step < 3 || m_cfg.traceNewton))
      Alert::Info() << "[newton] " << m_iterations << ": max|dpsi| = " << step
                    << (part < 1.0 ? " (damped)" : "") << Alert::Raise;
    if (part == 1.0 && m_increment < m_cfg.conformationTolerance)
      return true;

    // Only a clear failure is reported.
    constexpr Real Stall = 100.0;
    const bool isLast = m_iterations >= m_cfg.conformationIterations;
    if (isRoot() && isLast && m_increment >= Stall * m_cfg.conformationTolerance)
      Alert::Warning() << "[newton] " << m_iterations
                       << " iterations end with max|dpsi| = " << m_increment
                       << Alert::Raise;
    return isLast;
  }

  void PlaneArtery::updateStress()
  {
    m_psi.getSolution().setData(m_psiIt.getData());
    m_sigma.project(
      VectorFunction(size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
        return pack(m_modulus *
          (planarExp(unpack(m_psiIt.getValue(p))) - Eigen::Matrix2d::Identity()));
      }));
    m_maxSigma = std::max(std::abs(m_sigma.max()), std::abs(m_sigma.min()));
  }

  void PlaneArtery::setupFields()
  {
    m_u.setName("velocity");
    m_p.setName("pressure");
    m_psi.setName("logConformation");
    m_xdmf.setMesh(m_mesh);
    m_xdmf.add("velocity", m_u.getSolution());
    m_xdmf.add("pressure", m_p.getSolution());
    setupFlow();
    m_xdmf.add("TAWSS", m_wallShear.getTAWSS());
    m_xdmf.add("OSI", m_wallShear.getOSI());
    m_xdmf.add("shearStress", m_wallShear.getStress());

    constexpr Real AreaTolerance = 1.0e-2;
    const Real area = getSection(m_cfg.labels.inlet).area;
    if (!(std::abs(area / m_area - 1.0) < AreaTolerance))
      throw std::runtime_error("The inlet has an area of " +
        std::to_string(area / m_area) +
        " times that of the vessel. The mesh must be in units of the diameter: see "
        "make_lesion_mesh.py.");

    const Real peak = getInflow().getPeak();
    m_maxSpeed = m_cfg.maxVelocityFactor * m_meanVelocity * std::max<Real>(1.0, peak);
    if (!isRoot())
      return;
    Alert::Info() << "[inflow] largest q(t)=" << peak << "  " << m_cfg.cycles
                  << " cycles of " << m_cfg.stepsPerCycle << " steps, the first "
                  << m_cfg.rampCycles << " from rest" << Alert::Raise;
    if (m_cfg.flowWaveformPath.empty() && std::abs(m_cfg.amplitude) > 1.0)
      Alert::Warning() << "[inflow] the flow reverses, and psi is then imposed where "
                          "blood leaves."
                       << Alert::Raise;

    m_csv.open(m_cfg.csvPath);
    if (!m_csv)
      throw std::runtime_error("Failed to open " + m_cfg.csvPath);
    m_csv << "t,cycle,qTarget,qIn,qOut,pInletMean,pOutletMean,dp,maxU,maxSigma,"
          << "newtonIts,dpsi,maxTAWSS,maxOSI,maxTAWSSLesion,maxOSILesion\n";
  }

  void PlaneArtery::advanceFlow()
  {
    const auto start = CoronaryClock::now();
    m_flowRate = getRamp() * getInflow().flowRate(m_t);
    m_iterations = 0;
    if (!solveFlow())
      Alert::Exception() << "[flow] stopped at step " << (m_step + 1)
                         << ": the linear solver did not converge or psi is not finite."
                         << Alert::Raise;
    m_u.getSolution().setData(m_uHistory.getLast().getData());
    // A direct solver never fails, so the velocity is checked too.
    m_speed = Copos::Run::getLargestEntry(m_u.getSolution().getData());
    if (!(m_speed <= m_maxSpeed))
      Alert::Exception() << "[flow] diverged at step " << (m_step + 1)
                         << ": max|u| = " << m_speed
                         << " m/s = " << (m_speed / m_meanVelocity) << " Ubar"
                         << Alert::Raise;
    m_timing.vms = secondsSince(start) - m_timing.assembly - m_timing.solve;
  }

  void PlaneArtery::closeCycle(int cycle)
  {
    m_wallShear.closeCycle();
    const AttributeSet lesion{m_cfg.labels.lesion};
    m_tawssLesion.project(Region::Boundary, m_wallShear.getTAWSS(), lesion);
    m_osiLesion.project(Region::Boundary, m_wallShear.getOSI(), lesion);

    const Real tawss = m_tawssLesion.max();
    const Real osi = m_osiLesion.max();
    if (isRoot())
      Alert::Info() << "[cycle " << (cycle + 1) << '/' << m_cfg.cycles
                    << "] on the lesion: max TAWSS=" << tawss << " Pa  max OSI=" << osi
                    << Alert::Raise;
  }

  void PlaneArtery::writeTableRow(int cycle)
  {
    // Collective, so before the branch of the root.
    const std::array<Real, 4> extrema{m_wallShear.getTAWSS().max(),
      m_wallShear.getOSI().max(), m_tawssLesion.max(), m_osiLesion.max()};
    if (!isRoot())
      return;
    m_csv << m_t << ',' << cycle << ',' << (m_meanVelocity * m_area * m_flowRate) << ','
          << -m_inlet.flowRate << ',' << m_outlet.flowRate << ',' << m_inlet.pressure
          << ',' << m_outlet.pressure << ',' << (m_inlet.pressure - m_outlet.pressure)
          << ',' << m_speed << ',' << m_maxSigma << ',' << m_iterations << ','
          << m_increment;
    for (const Real extremum : extrema)
      m_csv << ',' << extremum;
    m_csv << std::endl;
  }

  void PlaneArtery::report(int cycle, Real secondsLeft) const
  {
    Copos::Run::warnUnreadOptions();
    Alert::Info() << Copos::Run::progress(m_step + 1, m_cfg.cycles * m_cfg.stepsPerCycle)
                  << "---- Step " << (m_step + 1) << '/'
                  << (m_cfg.cycles * m_cfg.stepsPerCycle) << "  cycle " << (cycle + 1)
                  << '/' << m_cfg.cycles << "  t = " << m_t << " s" << Alert::Raise;
    Alert::Info() << "[flow] q=" << m_flowRate << "  qIn=" << -m_inlet.flowRate
                  << "  qOut=" << m_outlet.flowRate << "  max|u|=" << m_speed
                  << " m/s  max|sigma|=" << m_maxSigma
                  << " Pa  dp=" << (m_inlet.pressure - m_outlet.pressure)
                  << " Pa  newton=" << m_iterations << " (|dpsi|=" << m_increment << ')'
                  << Alert::Raise;
    Alert::Info() << "[timing] vms=" << m_timing.vms << "  asm=" << m_timing.assembly
                  << "  ksp=" << m_timing.solve << "  wss=" << m_timing.shear
                  << "  sections=" << m_timing.sections << "  out=" << m_timing.output
                  << "  total=" << m_timing.total << " s  |  ETA " << (secondsLeft / 60.0)
                  << " min" << Alert::Raise;
    std::cout.flush();
  }

  void PlaneArtery::run()
  {
    setupFields();
    const int steps = m_cfg.cycles * m_cfg.stepsPerCycle;
    const auto runStart = CoronaryClock::now();
    for (m_step = 0; m_step < steps; ++m_step)
    {
      m_timing = Timing{};
      const auto stepStart = CoronaryClock::now();
      const int cycle = m_step / m_cfg.stepsPerCycle;
      const bool endOfCycle = (m_step + 1) % m_cfg.stepsPerCycle == 0;

      m_t += m_dt;
      advanceFlow();

      const auto shearStart = CoronaryClock::now();
      m_wallShear.advance(m_u.getSolution(), m_dt);
      if (endOfCycle)
        closeCycle(cycle);
      m_timing.shear = secondsSince(shearStart);

      const auto sectionStart = CoronaryClock::now();
      m_inlet = getSection(m_cfg.labels.inlet);
      m_outlet = getSection(m_cfg.labels.outlet);
      m_timing.sections = secondsSince(sectionStart);
      writeTableRow(cycle);

      if (endOfCycle || (m_cfg.outputEvery > 0 && m_step % m_cfg.outputEvery == 0))
      {
        const auto outputStart = CoronaryClock::now();
        m_xdmf.write(m_t).flush();
        m_timing.output = secondsSince(outputStart);
      }

      m_timing.total = secondsSince(stepStart);
      if (isRoot() && (m_step < 3 || m_step % 20 == 0 || endOfCycle))
        report(cycle, secondsSince(runStart) / (m_step + 1) * (steps - m_step - 1));
    }
    m_xdmf.close();
  }
}

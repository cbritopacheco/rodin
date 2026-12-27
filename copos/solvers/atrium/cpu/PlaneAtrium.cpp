/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <type_traits>

#include <Rodin/Alert.h>

#include "PlaneAtrium.h"
#include "Copos/Flow/CellSize.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/GhostedVector.h"
#include "Copos/Run/Progress.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  using Copos::Flow::cellSize;

  PlaneAtrium::Config PlaneAtrium::readConfig()
  {
    using Copos::Run::readOption;
    Config cfg;
    readOption("-la2d_mesh", cfg.meshPath);
    readOption("-la2d_mesh_scale", cfg.meshScale);
    readOption("-la2d_pv", cfg.inletPressurePath);
    readOption("-la2d_mv", cfg.outletPressurePath);
    readOption("-la2d_dt", cfg.dt);
    readOption("-la2d_flow_cycles", cfg.flowCycles, 0);
    readOption("-la2d_species_cycles", cfg.speciesCycles, 0);
    readOption("-la2d_output_every", cfg.outputEvery, 0);
    readOption("-la2d_inlet_impedance", cfg.inletImpedance, 0);
    readOption("-la2d_backflow_scale", cfg.backflowScale, 0);
    readOption("-la2d_vms", cfg.useVMS);
    readOption("-la2d_vms_scale", cfg.vmsScale, 0);
    readOption("-la2d_graddiv_scale", cfg.gradDivScale, 0);
    readOption("-la2d_kinetics", cfg.solveKinetics);
    readOption("-la2d_th_in", cfg.inletThrombin, 0);
    return cfg;
  }

  PlaneAtrium::PlaneAtrium(const Context::MPI& context, const std::string& name)
    : m_cfg(readConfig()),
      m_inletWave(Copos::Run::readTimeSeries(m_cfg.inletPressurePath)),
      m_outletWave(Copos::Run::readTimeSeries(m_cfg.outletPressurePath)),
      m_mesh(Copos::Run::loadMesh(context, m_cfg.meshPath, m_cfg.meshScale, 2)),
      m_xdmf(context.getCommunicator(), name),
      m_inletSet(m_cfg.labels.inlets.begin(), m_cfg.labels.inlets.end()),
      m_wallSet(m_cfg.labels.wall.begin(), m_cfg.labels.wall.end()),
      m_vh(std::integral_constant<size_t, 1>{}, m_mesh, m_mesh.getSpaceDimension()),
      m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
      m_u(m_vh),
      m_p(m_sh),
      m_v(m_vh),
      m_q(m_sh),
      m_uOld(m_vh),
      m_wallShear(m_vh, m_sh, m_wallSet, "la2d_"),
      m_name(name),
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
      m_activation(m_sh),
      m_species(m_th, m_fg, m_fn, m_vth, m_vfg, m_vfn),
      m_speciesKSP(m_species),
      m_boundary(m_sh)
  {
    if (!(m_cfg.dt > 0.0 && m_cfg.meshScale > 0.0))
      throw std::invalid_argument("The time step and the mesh scale must be positive.");

    // The shear indices are means over a cycle, so both pressures must have the
    // same period and the steps must divide it.
    const Real period = m_inletWave.getPeriod();
    if (std::abs(period - m_outletWave.getPeriod()) > 1.0e-9)
      throw std::runtime_error("The two pressures have different periods.");
    m_stepsPerCycle = std::max(1, static_cast<int>(std::lround(period / m_cfg.dt)));
    if (std::abs(m_stepsPerCycle * m_cfg.dt - period) > 1.0e-9 * period)
    {
      m_cfg.dt = period / m_stepsPerCycle;
      if (isRoot())
        Alert::Warning() << "[run] the time step does not divide the period of " << period
                         << " s: it is changed to " << m_cfg.dt << " s." << Alert::Raise;
    }

    // Collective, so outside the branch of the root.
    const auto cells = m_mesh.getCellCount();
    const auto vertices = m_mesh.getVertexCount();
    if (isRoot())
      Alert::Info() << "[mesh] " << m_cfg.meshPath << "  cells=" << cells
                    << " vertices=" << vertices << Alert::Raise;
  }

  bool PlaneAtrium::isRoot() const
  {
    return m_mesh.getContext().getCommunicator().rank() == 0;
  }

  void PlaneAtrium::setupFields()
  {
    const Real fg0 =
      m_cfg.thrombosis.fibrinogenSinusRhythm / m_cfg.thrombosis.fibrinogenMolarMass;
    m_thCur = Real(m_cfg.inletThrombin);
    m_thPrev = Real(m_cfg.inletThrombin);
    m_fnCur = Real(m_cfg.inletFibrin);
    m_fnPrev = Real(m_cfg.inletFibrin);
    m_fgCur = fg0;
    m_fgPrev = fg0;

    // Prefixes of the options of the linear solvers.
    m_u.setName("velocity");
    m_p.setName("pressure");

    m_xdmf.setMesh(m_mesh);
    m_xdmf.add("velocity", m_u.getSolution());
    m_xdmf.add("pressure", m_p.getSolution());
    m_xdmf.add("thrombin", m_thCur);
    m_xdmf.add("fibrinogen", m_fgCur);
    m_xdmf.add("fibrin", m_fnCur);
    m_xdmf.add("TAWSS", m_wallShear.getTAWSS());
    m_xdmf.add("OSI", m_wallShear.getOSI());
    m_xdmf.add("activation", m_activation);
    m_xdmf.add("shearStress", m_wallShear.getStress());

    const Real inletLength = m_boundary.measure(m_inletSet);
    m_outletLength = m_boundary.measure(m_cfg.labels.outlet);
    if (!(inletLength > 0.0 && m_outletLength > 0.0))
      throw std::runtime_error(
        "The mesh has no edge with the label of the mitral orifice "
        "or none with those of the veins.");

    // Without body forces and with rigid walls the pressures cannot give a larger
    // velocity than this one. A faster flow gains energy from the scheme.
    Real maxDrop = 0.0;
    constexpr int Samples = 2000;
    for (int i = 0; i <= Samples; ++i)
    {
      const Real t = m_inletWave.getPeriod() * static_cast<Real>(i) / Samples;
      maxDrop = std::max<Real>(maxDrop, std::abs(m_inletWave(t) - m_outletWave(t)));
    }
    m_velocityScale = std::sqrt(2.0 * maxDrop / m_cfg.rho);

    if (isRoot())
    {
      Alert::Info() << "[boundary] mitral orifice " << m_outletLength << " m  veins "
                    << inletLength << " m" << Alert::Raise;
      Alert::Info() << "[scale] max|dp| = " << maxDrop
                    << " Pa  ->  sqrt(2 dp/rho) = " << m_velocityScale
                    << " m/s; the run stops at " << m_cfg.maxVelocity << " m/s"
                    << Alert::Raise;
    }
  }

  PlaneAtrium::Real PlaneAtrium::crosswind(const Point& p, Real cur, Real prev,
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

  void PlaneAtrium::setupSpecies()
  {
    const Real Dth = m_cfg.thrombosis.diffusivityThrombin;
    const Real Dfg = m_cfg.thrombosis.diffusivityFibrinogen;
    const Real Dfn = m_cfg.thrombosis.diffusivityFibrin;
    const Real keff = m_cfg.thrombosis.reactionRate;
    const Real scale = m_cfg.thrombosis.stabilizationScale;
    const Real dt = m_cfg.dt;
    const Real fg0 =
      m_cfg.thrombosis.fibrinogenSinusRhythm / m_cfg.thrombosis.fibrinogenMolarMass;
    const Real thIn = m_cfg.inletThrombin;
    const Real fnIn = m_cfg.inletFibrin;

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

    // The SUPG history cancels the SUPG mass once a species is steady, so it
    // takes its rule; tau, a callable, declares none and would give one point.
    const auto withOrder = [](auto integral) {
      constexpr size_t MassOrder = 2;
      integral.setOrder(MassOrder);
      return integral;
    };

    m_species = (1.0 / dt) * Integral(m_th, m_vth) -
      (1.0 / dt) * Integral(m_thCur, m_vth) + Dth * Integral(Grad(m_th), Grad(m_vth)) +
      Integral(Dot(m_uOld, Grad(m_th)), m_vth)

      + (1.0 / dt) * Integral(m_fg, m_vfg) - (1.0 / dt) * Integral(m_fgCur, m_vfg) +
      Dfg * Integral(Grad(m_fg), Grad(m_vfg)) + Integral(Dot(m_uOld, Grad(m_fg)), m_vfg) +
      keff * Integral(m_thCur * m_fg, m_vfg)

      + (1.0 / dt) * Integral(m_fn, m_vfn) - (1.0 / dt) * Integral(m_fnCur, m_vfn) +
      Dfn * Integral(Grad(m_fn), Grad(m_vfn)) + Integral(Dot(m_uOld, Grad(m_fn)), m_vfn) -
      keff * Integral(m_thCur * m_fg, m_vfn)

      // Endothelial thrombin flux: a surface flux, armed by the cycle indices.
      // The activation field is identically zero until the first cycle has
      // closed, so this term contributes nothing before the OSI exists.
      - m_cfg.thrombosis.thrombinWallFlux *
        BoundaryIntegral(m_activation * m_vth).over(m_wallSet)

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

      // Pure advection needs a Dirichlet condition on the inflow boundary. The
      // veins carry plasma fibrinogen, the circulating thrombin level, and no
      // fibrin. Imposing it on the whole PV patch rather than only where
      // u.n < 0 is what makes this a *boundary* condition and not a switch:
      // the mitral outlet is left free, so the reverse-flow terms there are
      // the ones that have to hold the transport together during backflow.
      + DirichletBC(m_th, RealFunction(Real(thIn))).on(m_inletSet) +
      DirichletBC(m_fn, RealFunction(Real(fnIn))).on(m_inletSet) +
      DirichletBC(m_fg, RealFunction(Real(fg0))).on(m_inletSet);
  }

  void PlaneAtrium::solveSpecies()
  {
    const auto speciesStart = CoronaryClock::now();

    m_species.assemble();
    Copos::Run::solve(m_species, m_speciesKSP);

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

  void PlaneAtrium::computeActivation()
  {
    // A logistic function of the shear times the oscillatory index. It stays in
    // [0, 1], so the wall flux of thrombin never becomes a sink.
    const auto& tawss = m_wallShear.getTAWSS();
    const auto& osi = m_wallShear.getOSI();
    const Real tauA = m_cfg.thrombosis.activationShearStress;
    const Real width = std::max<Real>(m_cfg.thrombosis.activationShearWidth, 1e-12);
    m_activation.project(Region::Boundary,
      RealFunction([&tawss, &osi, tauA, width](const Point& p) -> Real {
        const Real low = 1.0 / (1.0 + std::exp((tawss.getValue(p) - tauA) / width));
        const Real oscillation = std::clamp<Real>(2.0 * osi.getValue(p), 0.0, 1.0);
        return std::clamp<Real>(low * oscillation, 0.0, 1.0);
      }),
      m_wallSet);
  }

  void PlaneAtrium::computeFluxes()
  {
    const auto flux = Dot(m_u.getSolution(), BoundaryNormal(m_mesh));
    const auto& [inlets, outlet, wall] = m_cfg.labels;
    m_qIn = m_boundary.integrate(flux, m_inletSet);
    for (size_t i = 0; i < inlets.size(); ++i)
      m_qInPatch[i] = m_boundary.integrate(flux, inlets[i]);
    m_qOut = m_boundary.integrate(flux, outlet);
    m_outletPressure = m_boundary.integrate(m_p.getSolution(), outlet) / m_outletLength;
  }

  void PlaneAtrium::writeTableHeader()
  {
    m_csv << "t,cycle,pPV,pMV,dp,qIn,qOut,";
    for (const auto label : m_cfg.labels.inlets)
      m_csv << "qIn" << label << ',';
    m_csv << "pOutletMean,maxU,uScale,";
    for (const auto& diagnostic : getDiagnostics())
      m_csv << diagnostic.name << ',';
    m_csv << "maxTAWSS,maxOSI,maxActivation,maxThrombin,minFibrinogen,maxFibrin\n";
  }

  void PlaneAtrium::writeTableRow(int cycle)
  {
    // Collective, so before the branch of the root.
    const std::array<Real, 6> extrema{m_wallShear.getTAWSS().max(),
      m_wallShear.getOSI().max(), m_activation.max(), m_thCur.max(), m_fgCur.min(),
      m_fnCur.max()};
    if (!isRoot())
      return;

    m_csv << m_t << ',' << cycle << ',' << m_pIn << ',' << m_pOut << ','
          << (m_pIn - m_pOut) << ',' << m_qIn << ',' << m_qOut << ',';
    for (const Real q : m_qInPatch)
      m_csv << q << ',';
    m_csv << m_outletPressure << ',' << m_speed << ',' << m_velocityScale;
    for (const auto& diagnostic : getDiagnostics())
      m_csv << ',' << diagnostic.value;
    for (const Real extremum : extrema)
      m_csv << ',' << extremum;
    m_csv << std::endl;
  }

  void PlaneAtrium::report(int cycle, int cycles, Real secondsLeft) const
  {
    std::ostringstream flow;
    flow << "[2D] max|u|=" << m_speed << " m/s (" << (m_speed / m_velocityScale)
         << "x scale)";
    for (const auto& [name, value] : getDiagnostics())
      flow << "  " << name << '=' << value;
    flow << "  p_pv=" << m_pIn << " Pa  p_mv=" << m_pOut << " Pa  qIn=" << m_qIn << " (";
    for (size_t i = 0; i < m_qInPatch.size(); ++i)
      flow << (i > 0 ? ", " : "") << m_qInPatch[i];
    flow << ")  qOut=" << m_qOut << " m^2/s";

    Copos::Run::warnUnreadOptions();
    Alert::Info() << Copos::Run::progress(m_step + 1, cycles * m_stepsPerCycle) << "---- Step "
                  << (m_step + 1) << '/' << (cycles * m_stepsPerCycle) << "  cycle " << (cycle + 1) << '/' << cycles << "  t = " << m_t << " s"
                  << (cycle < m_cfg.flowCycles ? "  (without species)" : "")
                  << Alert::Raise;
    Alert::Info() << flow.str() << Alert::Raise;
    Alert::Info() << "[timing] vms=" << m_timing.vms << "  asm=" << m_timing.assembly
                  << "  ksp=" << m_timing.solve << "  wss=" << m_timing.shear
                  << "  flux=" << m_timing.fluxes << "  species=" << m_timing.species
                  << "  out=" << m_timing.output << "  total=" << m_timing.total
                  << " s  |  ETA " << (secondsLeft / 60.0) << " min" << Alert::Raise;
    std::cout.flush();
  }

  void PlaneAtrium::run()
  {
    setupFields();
    setupFlow();
    setupSpecies();
    if (isRoot())
    {
      m_csv.open(m_name + ".csv");
      if (!m_csv)
        throw std::runtime_error("Failed to open " + m_name + ".csv");
      writeTableHeader();
    }

    const int cycles = m_cfg.flowCycles + m_cfg.speciesCycles;
    const int steps = cycles * m_stepsPerCycle;
    if (isRoot())
      Alert::Info() << "[run] " << cycles << " cycles of " << m_stepsPerCycle
                    << " steps; species from cycle " << (m_cfg.flowCycles + 1)
                    << " on, and never before the first OSI" << Alert::Raise;

    const auto runStart = CoronaryClock::now();
    for (m_step = 0; m_step < steps; ++m_step)
    {
      m_timing = Timing{};
      const auto stepStart = CoronaryClock::now();
      const int cycle = m_step / m_stepsPerCycle;
      const bool endOfCycle = (m_step + 1) % m_stepsPerCycle == 0;

      m_t += m_cfg.dt;
      m_pIn = m_inletWave(m_t);
      m_pOut = m_outletWave(m_t);

      if (!solveFlow())
        Alert::Exception() << "[flow] stopped at step " << (m_step + 1)
                           << ": the linear solver did not converge or psi is not finite."
                           << Alert::Raise;
      // A direct solver never fails, so the velocity is checked too.
      m_speed = Copos::Run::getLargestEntry(m_uOld.getData());
      if (!(m_speed <= m_cfg.maxVelocity))
        Alert::Exception() << "[flow] diverged at step " << (m_step + 1)
                           << ": max|u| = " << m_speed
                           << " m/s = " << (m_speed / m_velocityScale)
                           << "x sqrt(2 max|dp|/rho)" << Alert::Raise;

      const auto shearStart = CoronaryClock::now();
      m_wallShear.advance(m_u.getSolution(), m_cfg.dt);
      m_timing.shear = secondsSince(shearStart);

      const auto fluxStart = CoronaryClock::now();
      computeFluxes();
      m_timing.fluxes = secondsSince(fluxStart);

      // Before the species, which read the indices of the cycle that ends.
      if (endOfCycle)
      {
        m_wallShear.closeCycle();
        computeActivation();
      }

      // The wall flux needs the indices of a whole cycle.
      if (m_cfg.solveKinetics && cycle >= m_cfg.flowCycles &&
        m_step + 1 >= m_stepsPerCycle)
        solveSpecies();

      writeTableRow(cycle);

      if (endOfCycle || (m_cfg.outputEvery > 0 && m_step % m_cfg.outputEvery == 0))
      {
        const auto outputStart = CoronaryClock::now();
        m_xdmf.write(m_t).flush();
        m_timing.output = secondsSince(outputStart);
      }

      m_timing.total = secondsSince(stepStart);
      if (isRoot() && (m_step < 3 || m_step % 20 == 0 || endOfCycle))
        report(
          cycle, cycles, secondsSince(runStart) / (m_step + 1) * (steps - m_step - 1));
    }
    m_xdmf.close();
  }
}

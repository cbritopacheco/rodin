/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Circulation.h"

#include <cmath>

#include <Rodin/Alert.h>

#include "Fluid/Fluid.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  namespace
  {
    /// The ventricular model uses SI units: 1 Pa in kPa.
    constexpr Real Pascal = 1e-3;

    /// 1 m^3/(Pa s) in mm^3/(kPa s).
    constexpr Real Conductance = 1e12;

    Atrium::Fluid::Parameters makeVentricle(Real period)
    {
      Atrium::Fluid::Parameters ventricle;
      ventricle.activation.period = period;
      return ventricle;
    }
  }

  Circulation::Circulation(const Parameters& parameters)
    : m_veins(parameters.veins),
      m_period(parameters.period),
      m_atrialPressure(std::make_shared<Real>(0)),
      m_initialOffset(makeVentricle(parameters.period).lv.initialPvOffset),
      m_input([&] {
        auto input = Atrium::Fluid::makeInput(makeVentricle(parameters.period));
        input.pAt = [pressure = m_atrialPressure](Real) { return *pressure; };
        return input;
      }()),
      m_ventricle(m_input),
      m_venousConductance(Milliliter / (MmHg * parameters.veins.resistance)),
      m_openConductance(Conductance * m_input.Kat),
      m_closedConductance(Conductance * m_input.Kp),
      m_venousPressure(getVenousPressure(0))
  {
    const Atrium::Fluid::Parameters ventricle = makeVentricle(parameters.period);
    m_ventricle.setMaxIterations(ventricle.lv.maxIterations)
      .setAbsoluteTolerance(ventricle.lv.absoluteTolerance)
      .setRelativeTolerance(ventricle.lv.relativeTolerance)
      .setStepTolerance(ventricle.lv.stepTolerance)
      .setDampingFactor(ventricle.lv.dampingFactor);
  }

  Real Circulation::getVenousPressure(Real time) const
  {
    const auto wave = [&](Real centre, Real width) {
      const Real distance = time - centre;
      const Real wrapped = distance - m_period * std::round(distance / m_period);
      return std::exp(-Real(0.5) * wrapped * wrapped / (width * width));
    };
    return MmHg *
      (m_veins.base + m_veins.aAmplitude * wave(m_veins.aTime, m_veins.aWidth) +
        m_veins.vAmplitude * wave(m_veins.vTime, m_veins.vWidth));
  }

  Real Circulation::getRestPressure() const
  {
    // G (p_pv - P) = K (P - p_v) with p_v = P + offset.
    const Real offset = Pascal * m_initialOffset;
    const Real conductance = offset <= 0 ? m_openConductance : m_closedConductance;
    return getVenousPressure(0) + conductance * offset / m_venousConductance;
  }

  void Circulation::initialize(Real pressure)
  {
    const Atrium::Fluid::Parameters ventricle = makeVentricle(m_period);
    *m_atrialPressure = pressure / Pascal;
    Ventricle::State state;
    state.t = 0;
    state.y = ventricle.lv.initialY;
    state.v = ventricle.lv.initialV;
    state.pv = *m_atrialPressure + m_initialOffset;
    state.par = ventricle.lv.initialPar;
    state.pd = ventricle.lv.initialPd;
    state.w = m_input.m0(state.ec);
    m_ventricle.initialize(state);
    m_venousPressure = getVenousPressure(0);
  }

  void Circulation::advance(Real timeStep)
  {
    const auto report = m_ventricle.step(timeStep);
    if (!report.converged)
    {
      Alert::Exception() << "The ventricular model did not converge at t = "
                         << m_ventricle.getState().t << " s" << Alert::Raise;
    }
    m_venousPressure = getVenousPressure(m_ventricle.getState().t);
  }

  Circulation::Balance Circulation::getFlows(Real pressure) const
  {
    const Real ventricular = getVentricularPressure();
    Balance balance;
    balance.pressure = pressure;
    balance.mitralOpen = pressure >= ventricular;
    const Real conductance = balance.mitralOpen ? m_openConductance : m_closedConductance;
    balance.slope = -1 / (m_venousConductance + conductance);
    balance.venousFlow = m_venousConductance * (m_venousPressure - pressure);
    balance.mitralFlow = conductance * (pressure - ventricular);
    return balance;
  }

  Circulation::Balance Circulation::getBalance(Real volumeRate) const
  {
    // The valve is open if the pressure of the open valve is above the
    // ventricle; otherwise the pressure of the closed valve is below it.
    const Real ventricular = getVentricularPressure();
    const auto solve = [&](Real conductance) {
      return (m_venousConductance * m_venousPressure + conductance * ventricular -
               volumeRate) /
        (m_venousConductance + conductance);
    };
    const Real open = solve(m_openConductance);
    return getFlows(open >= ventricular ? open : solve(m_closedConductance));
  }

  void Circulation::accept(Real pressure)
  {
    *m_atrialPressure = pressure / Pascal;
  }

  Real Circulation::getVentricularPressure() const
  {
    return Pascal * m_ventricle.getState().pv;
  }

  Real Circulation::getAorticPressure() const
  {
    return Pascal * m_ventricle.getState().par;
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "ViscoelasticPlaneAtrium.h"
#include "Copos/Flow/CellSize.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Flow/SubscaleParameters.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  using namespace Copos::Flow;
  using Copos::Flow::Planar::tensor;
  using Copos::Flow::Planar::voigt;

  ViscoelasticPlaneAtrium::ViscoelasticPlaneAtrium(const Context::MPI& context,
    const std::string& name, const std::string& unknown, const TimeScheme& time)
    : PlaneAtrium(context, name),
      m_time(time),
      m_scheme(Copos::Run::makeConstantScheme(time.order, m_cfg.dt)),
      m_tauh(std::integral_constant<size_t, 1>{}, m_mesh, 3),
      m_ch(m_mesh),
      m_tau(m_tauh),
      m_chi(m_tauh),
      m_uHistory(m_vh, time.order),
      m_tauHistory(m_tauh, time.order),
      m_flow(m_u, m_p, m_tau, m_v, m_q, m_chi),
      m_flowKSP(m_flow),
      m_tauK(m_ch),
      m_alphaP(m_ch),
      m_alpha1(m_ch),
      m_alpha2(m_ch),
      m_alpha3(m_ch),
      m_subscale(m_mesh),
      m_piConv(m_vh, "la2d_proj_", getOrder(SplitConvection)),
      m_piDiv(m_sh, "la2d_proj_", getOrder(SplitDivergence)),
      m_piGradP(m_vh, "la2d_proj_", getOrder(SplitPressure)),
      m_piDivSigma(m_vh, "la2d_proj_", getOrder(SplitStress)),
      m_piEps(m_tauh, "la2d_proj_", getOrder(SplitStrain))
  {
    using Copos::Run::readOption;
    readOption("-la2d_eta_s", m_fluid.etaS);
    readOption("-la2d_eta_p", m_fluid.etaP);
    readOption("-la2d_lambda", m_fluid.lambda);
    readOption("-la2d_pressure_scale", m_cfg.pressureScale, 0);
    readOption("-la2d_stress_div_scale", m_stressDivScale, 0);
    readOption("-la2d_stress_scale", m_stressScale, 0);
    if (!(m_fluid.etaS > 0.0 && m_fluid.etaP > 0.0 && m_fluid.lambda > 0.0))
      throw std::invalid_argument(
        "eta_s, eta_p and lambda must be positive. With a small eta_p the fluid is "
        "Newtonian, with the viscosity eta_s.");
    m_tau.setName(unknown);
  }

  void ViscoelasticPlaneAtrium::setupFlow()
  {
    const Real rho = m_cfg.rho;
    const Real dt = m_cfg.dt;
    const Real dtM = m_scheme.getMassStep();
    const auto& a = getTransport();
    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto convection = Mult(Jacobian(m_u), a);
    const auto stream = Mult(Jacobian(m_v), a);
    const Copos::Flow::SubscaleFunction subscale(m_subscale, m_mesh.getSpaceDimension());

    m_flow = (rho / dtM) * Integral(m_u, m_v) -
      (rho / dtM) * Integral(m_uHistory.getHistory(), m_v) +
      rho * Integral(Dot(convection, m_v)) +
      0.5 * rho * Integral(Div(a) * Dot(m_u, m_v)) +
      2.0 * m_fluid.etaS * Integral(symU, symV) - Integral(m_p, Div(m_v)) +
      Integral(Div(m_u), m_q) +
      m_cfg.pressurePenalty * Integral(m_p, m_q)

      // S1, convection and pressure (Eq. 52)
      + rho * rho * Integral(m_tauK * convection, stream) -
      rho * rho * Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), stream) +
      m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q)) -
      m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q))

      // S2 (Eq. 53)
      + Integral(m_alpha2 * Div(m_u), Div(m_v)) -
      Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v))

      // S3, the velocity (Eq. 54)
      + Integral(m_alpha3 * symU, symV) -
      Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV);
    addStress();
    addBoundaryConditions(m_flow, a);
  }

  void ViscoelasticPlaneAtrium::updateParameters()
  {
    const auto start = CoronaryClock::now();
    const auto speed = [this](const Point& p) {
      const auto u = getTransport().getValue(p);
      return std::sqrt(Math::dot(u, u));
    };
    projectParameters(m_tauK, m_alphaP, m_alpha1, m_alpha2,
      [this, speed](const Point& p) {
        return getMomentumScale(cellSize(p), m_fluid.etaS / m_cfg.rho, speed(p));
      },
      {m_cfg.rho, m_cfg.dt, m_cfg.useVMS ? m_cfg.vmsScale : 0.0,
        m_cfg.useVMS ? m_cfg.gradDivScale : 0.0});
    m_alpha3.project(RealFunction([this, speed](const Point& p) {
      return m_stressScale *
        getStressParameter(cellSize(p), getRelaxationFactor(p), m_fluid.etaP,
          m_fluid.lambda, speed(p), Jacobian(getTransport()).getValue(p).norm());
    }));
    m_timing.vms += secondsSince(start);
  }

  void ViscoelasticPlaneAtrium::advanceSubscales()
  {
    const auto start = CoronaryClock::now();
    const Real rho = m_cfg.rho;
    const size_t D = m_mesh.getDimension();
    const auto& u = m_u.getSolution();
    m_subscale.advance(
      m_mesh, Mult(Jacobian(u), getTransport()) - m_piConv.get(),
      [&](Index cell) { return rho * m_tauK[m_ch.getGlobalIndex({D, cell}, 0)]; },
      m_cfg.dt);
    m_piConv.project(Mult(Jacobian(u), u));
    m_piDiv.project(Sqrt(m_alpha2) * Div(u));
    m_piGradP.project(Sqrt(m_alphaP) * Grad(m_p.getSolution()));
    m_piEps.project(Sqrt(m_alpha3) * voigt(0.5 * (Jacobian(u) + Transpose(Jacobian(u)))));
    projectStressTerms();
    m_timing.vms += secondsSince(start);
  }

  void ViscoelasticPlaneAtrium::advanceHistory()
  {
    m_uOld.setData(m_u.getSolution().getData());
    m_uHistory.advance(m_uOld, m_scheme);
    m_tauHistory.advance(m_tau.getSolution(), m_scheme);
  }
}

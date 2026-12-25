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

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  using Copos::Flow::cellSize;

  ViscoelasticPlaneAtrium::ViscoelasticPlaneAtrium(
    const Context::MPI& context, const std::string& name)
    : PlaneAtrium(context, name),
      m_tauh(std::integral_constant<size_t, 1>{}, m_mesh, 3),
      m_ch(m_mesh),
      m_tauK(m_ch),
      m_alphaP(m_ch),
      m_alpha1(m_ch),
      m_alpha2(m_ch),
      m_alpha3(m_ch),
      m_subscale(m_mesh),
      m_piConv(m_vh, "la2d_proj_"),
      m_piDiv(m_sh, "la2d_proj_"),
      m_piGradP(m_vh, "la2d_proj_"),
      m_piDivSigma(m_vh, "la2d_proj_"),
      m_piEps(m_tauh, "la2d_proj_")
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
  }

  Real ViscoelasticPlaneAtrium::getTau1(const Point& p) const
  {
    const auto uc = m_uOld.getValue(p);
    const Real h = cellSize(p);
    const Real nu = m_fluid.etaS / m_cfg.rho;
    return 1.0 / (4.0 * nu / (h * h) + 2.0 * std::sqrt(Math::dot(uc, uc)) / h);
  }

  Real ViscoelasticPlaneAtrium::getAlpha3(const Point& p) const
  {
    const auto& [etaS, etaP, lambda] = m_fluid;
    const auto uc = m_uOld.getValue(p);
    const Real h = cellSize(p);
    const Real speed = std::sqrt(Math::dot(uc, uc));
    const Real gradNorm = Jacobian(m_uOld).getValue(p).norm();
    return 1.0 /
      (4.0 * getRelaxationFactor(p) / (2.0 * etaP) +
        0.25 * (lambda * speed / (2.0 * etaP * h) + lambda * gradNorm / etaP));
  }

  void ViscoelasticPlaneAtrium::updateParameters()
  {
    const auto start = CoronaryClock::now();
    const Real rho = m_cfg.rho;
    const Real dt = m_cfg.dt;
    const Real convection = m_cfg.useVMS ? m_cfg.vmsScale : 0.0;
    const Real divergence = m_cfg.useVMS ? m_cfg.gradDivScale : 0.0;

    m_tauK.project(RealFunction([this, rho, dt, convection](const Point& p) {
      return convection / (rho / dt + rho / getTau1(p));
    }));
    // The projection of grad p is that of the last step, which leaves
    // alphaP dt d(grad p)/dt in the continuity equation. Without the inertia this is
    // not small when dt < tau_1, and the error of the pressure does not decay with dt.
    // div sigma enters the constitutive equation, which has its own time derivative:
    // there the inertia does not lower the error.
    m_alphaP.project(RealFunction(
      [this, rho, dt](const Point& p) { return 1.0 / (rho / dt + rho / getTau1(p)); }));
    m_alpha1.project(
      RealFunction([this, rho](const Point& p) { return getTau1(p) / rho; }));
    m_alpha2.project(RealFunction([this, rho, divergence](const Point& p) {
      const Real h = cellSize(p);
      return divergence * rho * h * h / (4.0 * getTau1(p));
    }));
    m_alpha3.project(
      RealFunction([this](const Point& p) { return m_stressScale * getAlpha3(p); }));
    m_timing.vms += secondsSince(start);
  }

  void ViscoelasticPlaneAtrium::advanceSubscales()
  {
    const auto start = CoronaryClock::now();
    const Real rho = m_cfg.rho;
    const size_t D = m_mesh.getDimension();
    const auto& u = m_u.getSolution();
    m_subscale.advance(
      m_mesh, Mult(Jacobian(u), m_uOld) - m_piConv.get(),
      [&](Index cell) { return rho * m_tauK[m_ch.getGlobalIndex({D, cell}, 0)]; },
      m_cfg.dt);
    m_piConv.project(Mult(Jacobian(u), u));
    m_piDiv.project(Sqrt(m_alpha2) * Div(u));
    m_piGradP.project(Sqrt(m_alphaP) * Grad(m_p.getSolution()));
    m_piEps.project(Sqrt(m_alpha3) *
      Copos::Flow::Planar::voigt(0.5 * (Jacobian(u) + Transpose(Jacobian(u)))));
    projectStressTerms();
    m_timing.vms += secondsSince(start);
  }
}

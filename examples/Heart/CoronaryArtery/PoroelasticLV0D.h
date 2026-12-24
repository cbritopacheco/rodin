/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PoroelasticLV0D.h
 * @brief Pieces shared by the 0D drivers of the reduced poroelastic ventricle
 *        (PoroelasticSphere_0D, PoroelasticWall_Radial): calibrations, model
 *        input with multiplicative factors, and the terminal coronary
 *        compartment of the 3D coupling with its WRMS apparent viscosity.
 */
#ifndef RODIN_EXAMPLES_HEART_POROELASTICLV0D_H
#define RODIN_EXAMPLES_HEART_POROELASTICLV0D_H

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "PoroelasticLV.h"

namespace Rodin::Examples::Heart::ZeroD
{
  using Model = PoroelasticLV;

  constexpr Real T = 0.85; // Cardiac period of the activation and atrial forcings.
  constexpr Real mmHg = 133.322;
  constexpr Real mLmin = 6.0e7; // m^3/s -> mL/min.

  /// Apparent viscosity mu_ap(nominal wall shear rate) of Carreau-Yasuda tube
  /// flow (Weissenberg-Rabinowitsch-Mooney-Schofield), as in the 3D drivers.
  struct WRMSTable
  {
      std::vector<Real> logGamma, logMu;

      explicit WRMSTable(const BloodRheology& cy)
      {
        const Real delta = cy.mu0 - cy.muInf;
        auto mu = [&](Real g) { return cy(g); };
        auto dmu = [&](Real g) {
          const Real base = 1.0 + std::pow(cy.lambda * g, cy.yasuda);
          return delta * (cy.n - 1.0) * std::pow(base, (cy.n - 1.0 - cy.yasuda) / cy.yasuda) *
            std::pow(cy.lambda, cy.yasuda) * std::pow(g, cy.yasuda - 1.0);
        };
        auto shearAt = [&](Real tauW) {
          Real lo = std::log(1e-14), hi = std::log(std::max<Real>(tauW / cy.muInf, 1e-12)) + 1.0;
          Real s = 0.5 * (lo + hi);
          for (int it = 0; it < 200; ++it)
          {
            const Real g = std::exp(s);
            const Real f = mu(g) * g - tauW;
            (f < 0.0 ? lo : hi) = s;
            const Real df = (mu(g) + g * dmu(g)) * g;
            Real sNext = (std::abs(df) > 0.0) ? s - f / df : 0.5 * (lo + hi);
            if (!(sNext > lo && sNext < hi))
              sNext = 0.5 * (lo + hi);
            const Real step = std::abs(sNext - s);
            s = sNext;
            if (step < 1e-12)
              break;
          }
          return std::exp(s);
        };
        auto integral = [&](Real gammaW) {
          const int m = 2000;
          const Real h = gammaW / m;
          auto f = [&](Real g) {
            if (g <= 0.0)
              return Real(0);
            const Real mg = mu(g);
            return g * g * g * mg * mg * (mg + g * dmu(g));
          };
          Real sum = f(0.0) + f(gammaW);
          for (int i = 1; i < m; ++i)
            sum += ((i % 2 == 1) ? 4.0 : 2.0) * f(i * h);
          return sum * h / 3.0;
        };
        const int nodes = 241;
        const Real a = std::log(1e-6), b = std::log(1e4);
        for (int i = 0; i < nodes; ++i)
        {
          const Real tauW = std::exp(a + (b - a) * i / (nodes - 1));
          const Real I = integral(shearAt(tauW));
          if (!(I > 0.0) || !std::isfinite(I))
            continue;
          const Real muAp = std::pow(tauW, 4.0) / (4.0 * I);
          const Real lg = std::log(tauW / muAp);
          if (!logGamma.empty() && lg <= logGamma.back())
            continue;
          logGamma.push_back(lg);
          logMu.push_back(std::log(muAp));
        }
      }

      Real operator()(Real gamma) const
      {
        const Real lg = std::log(std::max(gamma, 1e-300));
        if (lg <= logGamma.front())
          return std::exp(logMu.front());
        if (lg >= logGamma.back())
          return std::exp(logMu.back());
        const auto it = std::upper_bound(logGamma.begin(), logGamma.end(), lg);
        const size_t i = static_cast<size_t>(it - logGamma.begin()) - 1;
        const Real w = (lg - logGamma[i]) / (logGamma[i + 1] - logGamma[i]);
        return std::exp(logMu[i] + w * (logMu[i + 1] - logMu[i]));
      }
  };

  /// Terminal compartment of the 3D coupling, fed by p_ar (see file header).
  struct Compartment
  {
      Real Ra = 0, Rv = 0, C = 0, q0 = 0;
      Real gammaA = 0, gammaV = 0, muN = 0.0035;
      Real ptm = 0, Q = 0, qv = 0, chiA = 1, chiV = 1;

      void update(const WRMSTable& wrms, Real par, Real pext, Real dt)
      {
        auto chi = [&](Real gamma0, Real q) {
          return wrms(std::max<Real>(gamma0 * std::abs(q) / q0, 1e-16)) / muN;
        };
        chiA = chi(gammaA, Q); // Lagged, as the implicit outlet impedance of the 3D form.
        const Real Ga = 1.0 / (Ra * chiA);
        const Real ptmOld = ptm;
        for (int it = 0; it < 50; ++it)
        {
          chiV = chi(gammaV, qv);
          const Real Gv = 1.0 / (Rv * chiV);
          const bool open = ptm > 0.0;
          qv = open ? ptm * Gv : 0.0;
          Q = Ga * (par - pext - ptm);
          const Real R = C * (ptm - ptmOld) / dt - Q + qv;
          const Real J = C / dt + Ga + (open ? Gv : 0.0);
          const Real d = -R / J;
          ptm += d;
          if (std::abs(d) < 1e-9 * (1.0 + std::abs(ptm)))
            break;
        }
        chiV = chi(gammaV, qv);
        qv = (ptm > 0.0) ? ptm / (Rv * chiV) : 0.0;
        Q = Ga * (par - pext - ptm);
      }
  };

  using Factors = std::map<std::string, Real>;

  /// Baseline factors of the healthy reference (see the file header).
  inline Factors calibration(const std::string& name)
  {
    // The defaults of PoroelasticLV.h are the physiological set (also used by
    // the 3D drivers); "paper" restores the previous set (EF ~23 %).
    if (name == "physiological")
      return {};
    if (name == "paper")
      return {{"contractility", 1.0 / 1.9}, {"Rd", 1.0 / 0.47}, {"Rp", 1.0 / 0.47},
              {"Cp", 1.0 / 1.6}, {"Kar", 1.0 / 6.0}};
    throw std::runtime_error("calibration must be paper or physiological.");
  }

  /// Model input of a scenario with multiplicative factors (missing keys = 1).
  inline Model::Input makeInput(Scenario scenario, Real gammaAr, const Factors& f)
  {
    auto k = [&](const char* key) {
      const auto it = f.find(key);
      return (it == f.end()) ? Real(1) : it->second;
    };
    scenario.aorticConductance *= k("Kar");
    scenario.bloodViscosity *= k("viscosity");
    scenario.wallThickness *= k("h0");
    scenario.passiveStiffness *= k("stiffness");
    scenario.storageCompliance *= k("C0");
    scenario.permeability *= k("K");
    Model::Input in = makePoroelasticLVInput(scenario, gammaAr);
    in.sigma0 *= k("contractility");
    in.k0 *= k("contractility");
    in.Rd *= k("Rd");
    in.distalLength *= k("Rd"); // Cross tube: resistance ~ length.
    in.Rp *= k("Rp");
    in.proximalLength *= k("Rp");
    in.Cp *= k("Cp");
    in.Cd *= k("Cd");
    in.venousConductance *= k("Gven");
    const Real preload = k("preload");
    in.pAt = [preload](Real t) { return preload * atrialPressure(t); };
    return in;
  }

}

#endif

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
 *        compartment of the 3D coupling.
 */
#ifndef RODIN_EXAMPLES_HEART_POROELASTICLV0D_H
#define RODIN_EXAMPLES_HEART_POROELASTICLV0D_H

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Ventricle/PoroelasticLV.h"

namespace Rodin::Examples::Heart::ZeroD
{
  using Model = PoroelasticLV;

  constexpr Real T = 0.85; // Cardiac period of the activation and atrial forcings.
  constexpr Real mmHg = 133.322;
  constexpr Real mLmin = 6.0e7; // m^3/s -> mL/min.

  /// Terminal compartment of the 3D coupling, fed by p_ar (see file header).
  struct Compartment
  {
    Real Ra = 0, Rv = 0, C = 0, q0 = 0;
    Real gammaA = 0, gammaV = 0, muN = 0.0035;
    Real ptm = 0, Q = 0, qv = 0, chiA = 1, chiV = 1;

    void update(
      const Copos::Coronary::TubeViscosity& viscosity, Real par, Real pext, Real dt)
    {
      auto chi = [&](Real gamma0, Real q) {
        return viscosity(std::max<Real>(gamma0 * std::abs(q) / q0, 1e-16)) / muN;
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
    // the 3D drivers); "paper" is a set of lower contractility (EF ~23 %).
    if (name == "physiological")
      return {};
    if (name == "paper")
    {
      return {{"contractility", 1.0 / 1.9}, {"Rd", 1.0 / 0.47}, {"Rp", 1.0 / 0.47},
        {"Cp", 1.0 / 1.6}, {"Kar", 1.0 / 6.0}};
    }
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

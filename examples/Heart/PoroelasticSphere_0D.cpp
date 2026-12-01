/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PoroelasticSphere_0D.cpp
 * @brief Standalone driver for the reduced poroelastic left ventricle.
 *
 * Integrates @ref Rodin::Heart::PoroelasticSphereT (shell reduction,
 * Usyk-type passive energy, CCMLC2014 activation, valves and Windkessel,
 * exponential pore storage, shear-dependent venous drainage). The model and
 * its parameters are those of the coronary FSI drivers
 * (CoronaryArtery/PoroelasticLV.h); only the coronary supply closure differs:
 *
 *   supply=lumped       Q_ar = gammaAr (p_ar - p~)                  (default)
 *   supply=wave         Q_ar = prescribed periodic coronary inflow wave
 *                       (built-in resting LCA template, or wave=<csv>)
 *   supply=compartment  Q_ar = q_v of the terminal compartment of the 3D
 *                       coupling, fed directly by p_ar:
 *                         Q   = (p_ar - p_c) / (R_a chi_a),
 *                         C d(p_tm)/dt = Q - q_v,  p_tm = p_c - p_ext,
 *                         q_v = max(p_tm, 0) / (R_v chi_v),
 *                       with p_ext = p~ (load=poro) or alpha p_v (load=prop).
 *                       Same calibration (healthy budget, f_v, C, WRMS chi)
 *                       and the same staggering as the 3D drivers. The six
 *                       outlets share one time constant and operating point,
 *                       so they collapse exactly into this single compartment.
 *
 * Usage: PoroelasticSphere_0D [scenario] [cycles] [csv] [key=value ...]
 *   scenario: healthy (default), aortic_stenosis, hyperviscosity, lvh.
 *   calibration=paper (default) | physiological
 *     Healthy baseline. "paper" is the parameter set of the FSI runs (stroke
 *     volume 27 mL, ejection fraction 23 %). "physiological" rescales the
 *     contractility, the systemic branches and the aortic valve so that the
 *     healthy beat ejects 70 mL (EF 60 %) at 120/80 mmHg with a valve gradient
 *     of 4 mmHg. The factors below multiply the chosen baseline, and the
 *     coronary bed is calibrated on its healthy budget.
 *   Factors on the scenario values:
 *     Kar, viscosity, h0, stiffness, C0, K          (Scenario fields)
 *     contractility (sigma0 and k0), Rd, Rp, Cp, Cd, Gven,
 *     preload (atrial pressure)
 *   Absolute values: psv [Pa], gammaAr [m^3/(Pa s)], dt [s]
 *   supply=wave:        qmean [mL/min] (default 90), wave=<csv t[s],Q[any unit]>
 *   supply=compartment: load=poro|prop, alpha (0.508), rscale (1),
 *                       qtarget [mL/min] (90), fit=<mean inflow, mL/min>
 *                       (finds rscale by secant iterations)
 *   summary=<csv>  appends one line of last-cycle metrics;  label=<name>.
 */
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "CoronaryArtery/PoroelasticLV.h"

using Real = Rodin::Real;
using namespace Rodin::Examples::Heart;
using Model = PoroelasticLV;

namespace
{
  constexpr Real T = 0.85; // Cardiac period of the activation and atrial forcings.
  constexpr Real mmHg = 133.322;
  constexpr Real mLmin = 6.0e7; // m^3/s -> mL/min.

  struct Options
  {
      std::string scenario = "healthy";
      int cycles = 10;
      std::string csv;
      std::map<std::string, std::string> kv;

      bool has(const std::string& k) const
      {
        return kv.count(k) > 0;
      }
      Real num(const std::string& k, Real def) const
      {
        const auto it = kv.find(k);
        return (it == kv.end()) ? def : std::stod(it->second);
      }
      std::string str(const std::string& k, const std::string& def) const
      {
        const auto it = kv.find(k);
        return (it == kv.end()) ? def : it->second;
      }
  };

  /// Periodic waveform of unit mean, sampled on [0, T).
  struct Wave
  {
      std::vector<Real> t, q;

      Real operator()(Real time) const
      {
        const Real tau = time - T * std::floor(time / T);
        const auto it = std::upper_bound(t.begin(), t.end(), tau);
        const size_t i = (it == t.begin()) ? 0 : static_cast<size_t>(it - t.begin()) - 1;
        const size_t j = std::min(i + 1, t.size() - 1);
        if (j == i)
          return q[i];
        const Real s = (tau - t[i]) / (t[j] - t[i]);
        return q[i] + (q[j] - q[i]) * s;
      }

      void normalize()
      {
        Real mean = 0.0;
        const int n = 4000;
        for (int k = 0; k < n; ++k)
          mean += (*this)((k + 0.5) * T / n);
        mean /= n;
        for (auto& v : q)
          v /= mean;
      }

      /**
       * Synthetic template with the phasic features of resting left coronary
       * flow, aligned with the activation of the model (isovolumic contraction
       * at 0.17-0.21 s, ejection until 0.45 s): dip at the onset of contraction,
       * systolic plateau at about a third of the diastolic level, early
       * diastolic peak and slow diastolic decay. It is not a measurement; pass
       * wave=<csv> to impose a recorded one.
       */
      static Wave restingLCA()
      {
        const std::vector<std::pair<Real, Real>> knots{{0.00, 1.00}, {0.15, 0.82},
          {0.20, 0.20}, {0.27, 0.50}, {0.36, 0.45}, {0.44, 0.32}, {0.53, 1.55},
          {0.62, 1.42}, {0.85, 1.00}};
        Wave w;
        const int n = 850;
        for (int k = 0; k <= n; ++k)
        {
          const Real tau = T * k / n;
          size_t i = 0;
          while (i + 2 < knots.size() && tau >= knots[i + 1].first)
            ++i;
          const Real s = (tau - knots[i].first) / (knots[i + 1].first - knots[i].first);
          w.t.push_back(tau);
          w.q.push_back(
            knots[i].second + (knots[i + 1].second - knots[i].second) * smoothstep(s));
        }
        w.normalize();
        return w;
      }

      /// CSV with two columns (time [s], flow in any unit); one period is used.
      static Wave fromFile(const std::string& path)
      {
        std::ifstream f(path);
        if (!f)
          throw std::runtime_error("Cannot open wave file " + path);
        Wave w;
        std::string line;
        while (std::getline(f, line))
        {
          std::replace(line.begin(), line.end(), ',', ' ');
          std::istringstream ss(line);
          Real a = 0, b = 0;
          if (ss >> a >> b)
          {
            w.t.push_back(a);
            w.q.push_back(b);
          }
        }
        if (w.t.size() < 3)
          throw std::runtime_error("Wave file needs at least 3 rows: " + path);
        // Rescale the recorded period onto the model period.
        const Real t0 = w.t.front(), span = w.t.back() - w.t.front();
        for (auto& v : w.t)
          v = (v - t0) / span * T;
        w.normalize();
        return w;
      }
  };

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

  struct Metrics
  {
      std::map<std::string, Real> v;
      std::vector<std::string> order;
      void set(const std::string& k, Real x)
      {
        if (!v.count(k))
          order.push_back(k);
        v[k] = x;
      }
  };

  void configure(Model& model)
  {
    model.setMaxIterations(200)
      .setAbsoluteTolerance(1e-8)
      .setRelativeTolerance(1e-8)
      .setStepTolerance(1e-10)
      .setDampingFactor(1.0);
  }

  using Factors = std::map<std::string, Real>;

  /// Baseline factors of the healthy reference (see the file header).
  Factors calibration(const std::string& name)
  {
    if (name == "paper")
      return {};
    if (name == "physiological")
      return {{"contractility", 1.9}, {"Rd", 0.47}, {"Rp", 0.47}, {"Cp", 1.6}, {"Kar", 6.0}};
    throw std::runtime_error("calibration must be paper or physiological.");
  }

  /// Model input of a scenario with multiplicative factors (missing keys = 1).
  Model::Input makeInput(Scenario scenario, Real gammaAr, const Factors& f)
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

  /// Healthy hand-off budget (p_ar, p~) of the 3D drivers: two cycles with the
  /// lumped conductance Q_target / (p_ar(0) - 4.6 kPa).
  std::pair<Real, Real> healthyBudget(Real qTarget, Real dt, const Factors& base)
  {
    Real qA = 0.0, qT = 0.0;
    Model::Input in = makeInput(Scenario::make("healthy"), 0.0, base);
    in.qArterialExternal = [&qA](Real) { return qA; };
    in.qPerfusionExternal = [&qT](Real) { return qT; };
    Model m(in);
    configure(m);
    m.initialize(makePoroelasticLVInitialState(in));
    const Real gamma = qTarget / std::max<Real>(m.getState().par - 4.6e3, 1.0);
    const int n = 2 * static_cast<int>(std::lround(T / dt));
    for (int k = 0; k < n; ++k)
    {
      if (!m.step(dt).converged)
        throw std::runtime_error("Healthy calibration warm-up failed.");
      qA = qT = gamma * (m.getState().par - m.getState().pf);
    }
    return {m.getState().par, m.getState().pf};
  }

  /// One simulation. Returns the last-cycle metrics; writes the CSV if asked.
  Metrics simulate(const Options& opt, Real rscale, bool write)
  {
    const Real dt = opt.num("dt", 1e-3);
    const std::string supply = opt.str("supply", "lumped");
    const bool wave = supply == "wave";
    const bool comp = supply == "compartment";
    if (!wave && !comp && supply != "lumped")
      throw std::runtime_error("supply must be lumped, wave or compartment.");
    const bool prop = opt.str("load", "poro") == "prop";
    const Real alpha = opt.num("alpha", 0.508);

    // Baseline factors times the factors of this case.
    const Factors base = calibration(opt.str("calibration", "paper"));
    Factors factors = base;
    for (const char* key : {"Kar", "viscosity", "h0", "stiffness", "C0", "K", "contractility",
           "Rd", "Rp", "Cp", "Cd", "Gven", "preload"})
      if (opt.has(key))
        factors[key] = (factors.count(key) ? factors[key] : Real(1)) * opt.num(key, 1.0);
    Scenario scenario = Scenario::make(opt.scenario);
    scenario.bloodViscosity *= factors.count("viscosity") ? factors["viscosity"] : Real(1);

    // External (staggered) coronary exchange: flow drawn from the proximal
    // node and supply delivered to the wall, both lagged one step.
    Real qInLag = 0.0, qTissueLag = 0.0;
    Model::Input in = makeInput(Scenario::make(opt.scenario),
      (wave || comp) ? 0.0 : opt.num("gammaAr", 2.0e-10), factors);
    in.qArterialExternal = [&qInLag](Real) { return qInLag; };
    in.qPerfusionExternal = [&qTissueLag](Real) { return qTissueLag; };
    const Real psv = opt.num("psv", 1.0e3);
    in.pSv = [psv](Real) { return psv; };

    Model model(in);
    configure(model);
    model.initialize(makePoroelasticLVInitialState(in));

    Wave shape;
    const Real qMean = opt.num("qmean", 90.0) / mLmin;
    if (wave)
      shape = opt.has("wave") ? Wave::fromFile(opt.str("wave", "")) : Wave::restingLCA();

    const WRMSTable wrms(scenario.blood());
    Compartment bed;
    if (comp)
    {
      // Bed calibrated once on the healthy budget, whatever the scenario.
      const Real q0 = opt.num("qtarget", 90.0) / mLmin;
      const auto [parCal, pfCal] = healthyBudget(q0, dt, base);
      const WRMSTable ref{BloodRheology()};
      const Real dP = std::max<Real>(parCal - pfCal, 1.0), fv = 0.13;
      bed.q0 = q0;
      bed.Ra = rscale * (1.0 - fv) * dP / q0;
      bed.Rv = rscale * fv * dP / q0;
      bed.C = 4.0e-10;
      bed.gammaA = 4.0 * 5.0e-3 / 25.0e-6;
      bed.gammaV = 4.0 * 3.0e-3 / 30.0e-6;
      bed.ptm = fv * dP * ref(bed.gammaV) / bed.muN;
      bed.Q = bed.qv = q0;
      qInLag = qTissueLag = q0;
    }

    const int spc = static_cast<int>(std::lround(T / dt));
    const int nsteps = opt.cycles * spc;
    const Real pi = std::numbers::pi_v<Real>;
    auto volume = [&](Real y) { return (4.0 / 3.0) * pi * std::pow(in.R0 + y, 3.0); };

    std::ofstream out;
    if (write && !opt.csv.empty())
    {
      out.open(opt.csv);
      out << std::setprecision(12);
      out << "t,y,y_epi,h,phi,pv,par,pd,ec,kc,tauc,w,V,Q,pat,lambdaBar,pP,pf,Qar,Qven,"
             "shear_rate,nu_eff,Qcor,ptm,pc,pext,chi_a,chi_v\n";
    }

    struct Row
    {
        Real t, V, pv, par, pat, pf, pP, phi, h, Qar, Qven, nu, Qcor, ptm;
    };
    std::vector<Row> last, prev;
    Real Vprev = volume(0.0);

    for (int i = 0; i < nsteps; ++i)
    {
      if (wave)
        qInLag = qTissueLag = qMean * shape((i + 1) * dt);
      const auto rep = model.step(dt);
      if (!rep.converged)
        throw std::runtime_error("0D step " + std::to_string(i) + " did not converge (t = " +
          std::to_string(model.getState().t) + ").");
      const auto& s = model.getState();
      const Real pext = prop ? alpha * s.pv : s.pf;
      Real qCor = s.qArterial; // Inflow drawn from the aorta.
      if (comp)
      {
        bed.update(wrms, s.par, pext, dt);
        qInLag = bed.Q;
        qTissueLag = bed.qv;
        qCor = bed.Q;
      }
      const Real V = volume(s.y);
      if (out)
        out << s.t << ',' << s.y << ',' << s.yEpi << ',' << s.thickness << ',' << s.phi << ','
            << s.pv << ',' << s.par << ',' << s.pd << ',' << s.ec << ',' << s.kc << ','
            << s.tauc << ',' << s.w << ',' << V << ',' << (V - Vprev) / dt << ','
            << in.pAt(s.t) << ',' << s.lambdaBar << ',' << s.pP << ',' << s.pf << ','
            << s.qArterial << ',' << s.qVenous << ',' << s.shearRate << ','
            << s.poreViscosity << ',' << qCor << ',' << bed.ptm << ','
            << (comp ? bed.ptm + pext : 0.0) << ',' << pext << ',' << bed.chiA << ','
            << bed.chiV << '\n';
      Vprev = V;
      const int cyc = i / spc;
      if (cyc == opt.cycles - 2)
        prev.push_back({s.t, V, s.pv, s.par, in.pAt(s.t), s.pf, s.pP, s.phi, s.thickness,
          s.qArterial, s.qVenous, s.poreViscosity, qCor, bed.ptm});
      if (cyc == opt.cycles - 1)
        last.push_back({s.t, V, s.pv, s.par, in.pAt(s.t), s.pf, s.pP, s.phi, s.thickness,
          s.qArterial, s.qVenous, s.poreViscosity, qCor, bed.ptm});
    }

    // Last-cycle metrics. Systole: from the onset of contraction (p_v rises
    // 5 % of its excursion above the end-diastolic value at the start of the
    // cycle) to aortic closure (last step with p_v > p_ar).
    auto mean = [&](const std::vector<Row>& r, auto f) {
      Real a = 0.0;
      for (const auto& x : r)
        a += f(x);
      return a / static_cast<Real>(r.size());
    };
    const int n = static_cast<int>(last.size());
    int kEjEnd = -1, kEjStart = -1;
    for (int k = 0; k < n; ++k)
      if (last[k].pv > last[k].par)
      {
        if (kEjStart < 0)
          kEjStart = k;
        kEjEnd = k;
      }
    Real pvPeak = -1e300;
    for (const auto& x : last)
      pvPeak = std::max(pvPeak, x.pv);
    const Real pvOnset = last.front().pv + 0.05 * (pvPeak - last.front().pv);
    int kSysStart = std::max(kEjStart, 0);
    while (kSysStart > 0 && last[kSysStart - 1].pv > pvOnset)
      --kSysStart;
    Real vMax = -1e300, vMin = 1e300, pvMax = -1e300, parMax = -1e300, parMin = 1e300;
    Real phiMax = -1e300, phiMin = 1e300, fwd = 0, rev = 0, qSys = 0, qDia = 0, grad = 0;
    Real pfSys = 0, pfDia = 0, qvenSys = 0;
    int nSys = 0, nDia = 0, nEj = 0;
    for (int k = 0; k < n; ++k)
    {
      const auto& x = last[k];
      vMax = std::max(vMax, x.V);
      vMin = std::min(vMin, x.V);
      pvMax = std::max(pvMax, x.pv);
      parMax = std::max(parMax, x.par);
      parMin = std::min(parMin, x.par);
      phiMax = std::max(phiMax, x.phi);
      phiMin = std::min(phiMin, x.phi);
      (x.Qcor >= 0.0 ? fwd : rev) += std::abs(x.Qcor) * dt;
      const bool sys = kEjEnd >= 0 && k >= kSysStart && k <= kEjEnd;
      if (sys)
      {
        qSys += x.Qcor;
        pfSys += x.pf;
        qvenSys += x.Qven * dt;
        ++nSys;
      }
      else
      {
        qDia += x.Qcor;
        pfDia += x.pf;
        ++nDia;
      }
      if (x.pv > x.par)
      {
        grad += x.pv - x.par;
        ++nEj;
      }
    }
    Metrics m;
    const Real sv = vMax - vMin;
    m.set("EDV_mL", vMax * 1e6);
    m.set("SV_mL", sv * 1e6);
    m.set("EF_pct", 100.0 * sv / vMax);
    m.set("CO_Lmin", sv / T * 6.0e4);
    m.set("pv_max_mmHg", pvMax / mmHg);
    m.set("par_sys_mmHg", parMax / mmHg);
    m.set("par_dia_mmHg", parMin / mmHg);
    m.set("valve_grad_mmHg", nEj ? grad / nEj / mmHg : 0.0);
    m.set("pf_mean_mmHg", mean(last, [](const Row& x) { return x.pf; }) / mmHg);
    m.set("pf_sys_mmHg", nSys ? pfSys / nSys / mmHg : 0.0);
    m.set("pf_dia_mmHg", nDia ? pfDia / nDia / mmHg : 0.0);
    m.set("pP_mean_mmHg", mean(last, [](const Row& x) { return x.pP; }) / mmHg);
    m.set("phi_mean_pct", 100.0 * mean(last, [](const Row& x) { return x.phi; }));
    m.set("phi_swing_pp", 100.0 * (phiMax - phiMin));
    m.set("Qcor_mean_mLmin", mean(last, [](const Row& x) { return x.Qcor; }) * mLmin);
    m.set("Qcor_dia_sys", (nSys && nDia && qSys != 0.0) ? (qDia / nDia) / (qSys / nSys) : 0.0);
    // Share of the net inflow volume delivered in systole (negative when the
    // systolic flow is reversed on average); well defined where D/S is not.
    m.set("Qcor_sys_share_pct",
      (qSys + qDia != 0.0) ? 100.0 * qSys / (qSys + qDia) : 0.0);
    m.set("fwd_uL", fwd * 1e9);
    m.set("rev_uL", rev * 1e9);
    m.set("Qven_sys_frac",
      qvenSys / std::max<Real>(mean(last, [](const Row& x) { return x.Qven; }) * T, 1e-30));
    m.set("nu_eff_mPas", 1e3 * mean(last, [](const Row& x) { return x.nu; }));
    m.set("ptm_mean_mmHg", mean(last, [](const Row& x) { return x.ptm; }) / mmHg);
    // Periodicity: change of the cycle means between the last two cycles and
    // residual storage drift (Q_ar - Q_ven) / Q_ar.
    if (!prev.empty())
    {
      const Real q1 = mean(last, [](const Row& x) { return x.Qcor; });
      const Real q2 = mean(prev, [](const Row& x) { return x.Qcor; });
      m.set("dQcor_cycle_pct", 100.0 * std::abs(q1 - q2) / std::max(std::abs(q1), 1e-30));
    }
    const Real qa = mean(last, [](const Row& x) { return x.Qar; });
    const Real qv = mean(last, [](const Row& x) { return x.Qven; });
    m.set("storage_drift_pct", 100.0 * std::abs(qa - qv) / std::max(std::abs(qa), 1e-30));
    m.set("rscale", rscale);
    return m;
  }
}

int main(int argc, char** argv)
{
  try
  {
    Options opt;
    std::vector<std::string> pos;
    for (int i = 1; i < argc; ++i)
    {
      const std::string a = argv[i];
      const auto eq = a.find('=');
      if (eq == std::string::npos)
        pos.push_back(a);
      else
        opt.kv[a.substr(0, eq)] = a.substr(eq + 1);
    }
    if (pos.size() > 0)
      opt.scenario = pos[0];
    if (pos.size() > 1)
      opt.cycles = std::max(2, std::atoi(pos[1].c_str()));
    opt.csv = (pos.size() > 2) ? pos[2] : ("poroelastic_sphere_0d_" + opt.scenario + ".csv");
    const std::string label = opt.str("label", opt.scenario);

    // Optional fit of the bed resistance scale to a target mean inflow
    // (secant on log rscale; the run itself is the function evaluation).
    Real rscale = opt.num("rscale", 1.0);
    if (opt.has("fit"))
    {
      if (opt.str("supply", "lumped") != "compartment")
        throw std::runtime_error("fit= requires supply=compartment.");
      const Real target = opt.num("fit", 0.0);
      auto f = [&](Real r) {
        return std::log(simulate(opt, r, false).v.at("Qcor_mean_mLmin") / target);
      };
      Real r0 = rscale, f0 = f(r0);
      Real r1 = r0 * std::exp(f0), f1 = f(r1);
      for (int it = 0; it < 12 && std::abs(f1) > 1e-5 && f1 != f0; ++it)
      {
        const Real r2 = std::exp(std::log(r1) - f1 * (std::log(r1) - std::log(r0)) / (f1 - f0));
        r0 = r1;
        f0 = f1;
        r1 = r2;
        f1 = f(r1);
      }
      rscale = r1;
    }

    const Metrics m = simulate(opt, rscale, true);
    std::cout << std::setprecision(5) << "[" << label << "]";
    for (const auto& k : m.order)
      std::cout << "  " << k << "=" << m.v.at(k);
    std::cout << '\n';

    if (opt.has("summary"))
    {
      const std::string path = opt.str("summary", "");
      const bool fresh = !std::ifstream(path).good();
      std::ofstream s(path, std::ios::app);
      if (fresh)
      {
        s << "label";
        for (const auto& k : m.order)
          s << ',' << k;
        s << '\n';
      }
      s << label << std::setprecision(8);
      for (const auto& k : m.order)
        s << ',' << m.v.at(k);
      s << '\n';
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "PoroelasticSphere_0D: " << e.what() << '\n';
    return 1;
  }
  return 0;
}

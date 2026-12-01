/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PoroelasticWall_Radial.cpp
 * @brief Radially resolved poroelastic wall versus the shell reduction and the
 *        proportional load, driven by prescribed ventricular and aortic
 *        pressure histories (benchmark of the manuscript, Sec. radial-benchmark).
 *
 * Modes (mode=...):
 *   radial     Spherical wall R in [R_in, R_out] (Appendix radial-reduction):
 *              P1 radii at nodes, P0 porosity and incompressibility multiplier
 *              per cell. Weak radial equilibrium with the cavity pressure on the
 *              endocardium and a traction-free epicardium; exact cell volume
 *              constraint (r_{i+1}^3 - r_i^3) = (R_{i+1}^3 - R_i^3)(1 - phi0 + Phi);
 *              finite-volume blood balance with Darcy flux
 *              q_R = -(K/nu) (lt^2/lr) d(p~)/dR, zero flux at both surfaces,
 *              arterial supply and venous drainage distributed uniformly per
 *              unit reference volume. Usyk passive law, Kelvin-Voigt viscosity
 *              and one CCMLC2014 contractile unit driven by the mid-surface
 *              stretch, whose active stress acts in every cell.
 *   shell      The reduced ventricle of PoroelasticSphereT with p_v prescribed
 *              (sigma_rr = -p_v/2 closure, uniform porosity).
 *   prop       Terminal compartment only, p_ext = alpha p_v.
 *   inflation  Passive incompressible neo-Hookean sphere (shear modulus mu),
 *              prescribed inner stretch, traction-free outer surface; prints
 *              the cavity pressure and its error against
 *              mu [f(s_o) - f(s_i)],  f(s) = 2/s + 1/(2 s^4).
 *
 * The coronary bed is the terminal compartment of the 3D coupling, fed by the
 * prescribed p_ar (same staggering as PoroelasticSphere_0D). For radial, the
 * load is the reference-volume average of the pore pressure p~ = p_P - lambda.
 *
 * Usage: PoroelasticWall_Radial mode=<...> history=<0D csv> bed_Ra=<> bed_Rv=<>
 *          [calibration=paper|physiological] [h0= stiffness= C0= K= viscosity=
 *           contractility= Gven=] [psv=<Pa>] [alpha=0.508] [rscale_rel=1]
 *          [cells=64] [dt=2.5e-4] [max_cycles=80] [tol=1e-6]
 *          [out=<csv>] [summary=<csv>] [label=<name>]
 *        PoroelasticWall_Radial mode=inflation [mu=1e4] [cells=64] [stretch=1.05]
 * history: CSV written by PoroelasticSphere_0D (columns t, pv, par); its last
 * period is repeated. bed_Ra, bed_Rv: bed resistances [Pa s/m^3] of the run that
 * produced the history (printed by PoroelasticSphere_0D as bed_Ra, bed_Rv).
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

#include <Eigen/Dense>

#include "CoronaryArtery/PoroelasticLV0D.h"

using Real = Rodin::Real;
using namespace Rodin::Examples::Heart;
using namespace Rodin::Examples::Heart::ZeroD;
using Vec = Eigen::VectorXd;
using Mat = Eigen::MatrixXd;

namespace
{
  struct Args
  {
      std::map<std::string, std::string> kv;
      bool has(const std::string& k) const { return kv.count(k) > 0; }
      Real num(const std::string& k, Real d) const
      {
        const auto it = kv.find(k);
        return it == kv.end() ? d : std::stod(it->second);
      }
      std::string str(const std::string& k, const std::string& d) const
      {
        const auto it = kv.find(k);
        return it == kv.end() ? d : it->second;
      }
  };

  /// Periodic p_v(t), p_ar(t) from the last period of a 0D CSV.
  struct History
  {
      std::vector<Real> tau, pv, par;

      explicit History(const std::string& path)
      {
        std::ifstream f(path);
        if (!f)
          throw std::runtime_error("Cannot open history " + path);
        std::string line;
        std::getline(f, line);
        std::vector<std::string> head;
        {
          std::stringstream ss(line);
          std::string c;
          while (std::getline(ss, c, ','))
            head.push_back(c);
        }
        auto col = [&](const std::string& n) {
          const auto it = std::find(head.begin(), head.end(), n);
          if (it == head.end())
            throw std::runtime_error("History lacks column " + n);
          return static_cast<size_t>(it - head.begin());
        };
        const size_t it = col("t"), iv = col("pv"), ia = col("par");
        std::vector<Real> t, v, a;
        while (std::getline(f, line))
        {
          std::stringstream ss(line);
          std::string c;
          std::vector<Real> row;
          while (std::getline(ss, c, ','))
            row.push_back(std::stod(c));
          if (row.size() <= std::max({it, iv, ia}))
            continue;
          t.push_back(row[it]);
          v.push_back(row[iv]);
          a.push_back(row[ia]);
        }
        if (t.size() < 10)
          throw std::runtime_error("History too short: " + path);
        const Real tEnd = t.back();
        const Real t0 = tEnd - T;
        for (size_t k = 0; k < t.size(); ++k)
          if (t[k] >= t0 - 1e-12)
          {
            tau.push_back(t[k] - t0);
            pv.push_back(v[k]);
            par.push_back(a[k]);
          }
      }

      void eval(Real time, Real& v, Real& a) const
      {
        Real s = time - T * std::floor(time / T);
        if (s < tau.front())
          s += T;
        const auto itr = std::upper_bound(tau.begin(), tau.end(), s);
        size_t j = static_cast<size_t>(itr - tau.begin());
        if (j == 0)
          j = 1;
        if (j >= tau.size())
          j = tau.size() - 1;
        const size_t i = j - 1;
        const Real w = std::clamp((s - tau[i]) / (tau[j] - tau[i]), 0.0, 1.0);
        v = pv[i] + w * (pv[j] - pv[i]);
        a = par[i] + w * (par[j] - par[i]);
      }
  };

  // ---------------------------------------------------------------------------
  // Active contractile unit (CCMLC2014, as in PoroelasticSphere DynamicSystem).
  // ---------------------------------------------------------------------------
  struct Active
  {
      const Model::Input& in;

      static Real recruitment(Real ec)
      {
        const Real x[6] = {-0.4, 0.3, 0.73, 1.0, 1.3, 2.4};
        const Real y[6] = {0.0, 0.38, 0.74, 1.0, 1.0, 0.0};
        Real v = 0.0;
        if (ec < x[1])
          v = (y[1] - y[0]) / (x[1] - x[0]) * (ec - x[1]) + y[1];
        else if (ec < x[2])
          v = (y[2] - y[1]) / (x[2] - x[1]) * (ec - x[2]) + y[2];
        else if (ec < x[3])
          v = (y[3] - y[2]) / (x[3] - x[2]) * (ec - x[3]) + y[3];
        else if (ec < x[4])
          v = y[3];
        else if (ec < x[5])
          v = (y[5] - y[4]) / (x[5] - x[4]) * (ec - x[5]) + y[5];
        return std::max(v, 0.0);
      }

      /// Residuals of (ec, kc, tauc, w) given the 1D strain and BDF rates.
      void residual(Real t, Real E1D, const Real* x, const Real* xd, Real* r) const
      {
        const Real ec = x[0], kc = x[1], tauc = x[2], w = x[3];
        const Real ecDot = xd[0];
        const Real h = 1.0 + 2.0 * ec, h3 = h * h * h;
        r[0] = (tauc + in.mu * ecDot) * h3 - in.Es * (E1D - ec) * (1.0 + 2.0 * E1D);
        const Real u = in.u(t);
        const Real up = std::max(u, 0.0), un = std::max(-u, 0.0);
        const Real n0 = recruitment(ec);
        const Real eps = in.absRegularization;
        const Real rate = up + w * un + in.alpha * std::sqrt(ecDot * ecDot + eps * eps);
        r[1] = xd[1] + rate * kc - n0 * in.k0 * up;
        r[2] = xd[2] - kc * ecDot - n0 * in.sigma0 * up + rate * tauc;
        r[3] = (in.alphaR <= 1e-15) ? w - in.m0(ec) : xd[3] - (in.m0(ec) - w) / in.alphaR;
      }

      Real stress(Real E1D, Real ec) const
      {
        const Real h = 1.0 + 2.0 * ec;
        return in.Es / (h * h) * (E1D - ec);
      }
  };

  // ---------------------------------------------------------------------------
  // Pore storage, viscosity and shear-rate closure (PerfusionEvaluator).
  // ---------------------------------------------------------------------------
  struct Pore
  {
      const Model::Input& in;

      Real pP(Real phi) const
      {
        const Real p0 = in.storagePressureScale;
        const Real dmax = in.storageCompliance * p0;
        const Real zc = in.storageSaturationGuard;
        const Real z = (phi - in.phi0) / dmax;
        if (z < zc)
          return -p0 * std::log(1.0 - z);
        const Real d = p0 / (dmax * (1.0 - zc));
        return -p0 * std::log(1.0 - zc) + d * dmax * (z - zc);
      }

      Real nu(Real lr, Real lt, Real phi, Real Qa) const
      {
        const Real K = in.permeability;
        const Real S2 = lr / (lt * lt * K * phi);
        const Real Aw0 = 4.0 * std::numbers::pi * in.R0 * in.R0;
        const Real c = in.poreShearFactor * in.poreShearFactor / (Aw0 * Aw0);
        const Real eps = in.poreViscosity.shearRegularization;
        const Real g = std::sqrt(c * S2 * Qa * Qa + eps * eps);
        const auto& cy = in.poreViscosity;
        return cy.etaInf +
          (cy.eta0 - cy.etaInf) * std::pow(1.0 + std::pow(cy.lambda * g, cy.a), (cy.n - 1.0) / cy.a);
      }
  };

  // ---------------------------------------------------------------------------
  // Generic implicit step: F(x) = 0 by Newton with a finite-difference dense
  // Jacobian, reused across iterations and steps while it keeps contracting.
  // ---------------------------------------------------------------------------
  template <class Fn>
  struct NewtonSolver
  {
      Fn F;
      Vec typ; // Typical magnitudes (step scaling and FD increments).
      Eigen::PartialPivLU<Mat> lu;
      bool haveJ = false;
      int jacobians = 0;

      void jacobian(const Vec& x, const Vec& f0)
      {
        const int n = static_cast<int>(x.size());
        Mat J(n, n);
        Vec xp = x, fp;
        for (int j = 0; j < n; ++j)
        {
          const Real h = 1e-7 * std::max(std::abs(x[j]), typ[j]);
          xp[j] = x[j] + h;
          F(xp, fp);
          J.col(j) = (fp - f0) / h;
          xp[j] = x[j];
        }
        lu.compute(J);
        haveJ = true;
        ++jacobians;
      }

      bool solve(Vec& x)
      {
        Vec f;
        for (int attempt = 0; attempt < 2; ++attempt)
        {
          Vec xs = x;
          F(xs, f);
          if (!haveJ || attempt > 0)
            jacobian(xs, f);
          Real prev = 1e300;
          bool ok = false;
          for (int it = 0; it < 25; ++it)
          {
            const Vec d = lu.solve(-f);
            if (!d.allFinite())
              break;
            xs += d;
            const Real e = (d.array().abs() / typ.array()).maxCoeff();
            if (e < 1e-10)
            {
              ok = true;
              break;
            }
            if (e > 0.5 * prev && it > 1)
              break; // Slow contraction: refresh the Jacobian.
            prev = e;
            F(xs, f);
            if (!f.allFinite())
              break;
          }
          if (ok)
          {
            x = xs;
            return true;
          }
        }
        return false;
      }
  };

  struct Bed
  {
      Compartment c;
      const WRMSTable* wrms = nullptr;
  };

  Real bdf(Real a, Real b, Real c, Real dt, bool second)
  {
    return second ? (1.5 * a - 2.0 * b + 0.5 * c) / dt : (a - b) / dt;
  }

  // ---------------------------------------------------------------------------
  // Radially resolved wall.
  // ---------------------------------------------------------------------------
  struct RadialWall
  {
      const Model::Input& in;
      Active act;
      Pore pore;
      int N;
      std::vector<Real> R, Rc, dR, dV; // Nodes, cell centres, widths, ref. volumes/(4 pi).
      Real Vw0 = 0; // Total reference volume/(4 pi).
      // Unknowns: [ec, kc, tauc, w, r_0, (Phi_0, lambda_0, r_1), ...].
      int nUnk() const { return 4 + 3 * N + 1; }
      static int ir(int i) { return 4 + 3 * i; }
      static int iphi(int c) { return 4 + 3 * c + 1; }
      static int ilam(int c) { return 4 + 3 * c + 2; }

      // Step data.
      Vec xn, xnm1;
      std::vector<Real> lrN, lrNm1, ltN, ltNm1;
      Real t = 0, dt = 0, pv = 0, Qa = 0, psv = 0;
      bool second = false;

      RadialWall(const Model::Input& input, int cells)
        : in(input), act{input}, pore{input}, N(cells)
      {
        if (N % 2)
          throw std::runtime_error("cells must be even (mid-surface node).");
        const Real Rin = in.R0 - 0.5 * in.d0, Rout = in.R0 + 0.5 * in.d0;
        R.resize(N + 1);
        for (int i = 0; i <= N; ++i)
          R[i] = Rin + (Rout - Rin) * i / N;
        for (int c = 0; c < N; ++c)
        {
          Rc.push_back(0.5 * (R[c] + R[c + 1]));
          dR.push_back(R[c + 1] - R[c]);
          dV.push_back((std::pow(R[c + 1], 3) - std::pow(R[c], 3)) / 3.0);
          Vw0 += dV.back();
        }
      }

      void kin(const Vec& x, int c, Real& lr, Real& lt) const
      {
        const Real rc = 0.5 * (x[ir(c)] + x[ir(c + 1)]);
        lt = rc / Rc[c];
        lr = (1.0 - in.phi0 + x[iphi(c)]) / (lt * lt);
      }

      Real pf(const Vec& x, int c) const { return pore.pP(x[iphi(c)]) - x[ilam(c)]; }

      void residual(const Vec& x, Vec& r, Real supplyRate) const
      {
        r.setZero(nUnk());
        const Real E1D = 0.5 * (std::pow(x[ir(N / 2)] / in.R0, 2) - 1.0);
        Real xd[4];
        for (int k = 0; k < 4; ++k)
          xd[k] = bdf(x[k], xn[k], xnm1[k], dt, second);
        act.residual(t, E1D, x.data(), xd, r.data());
        const Real sigma = act.stress(E1D, x[0]);

        std::vector<Real> PRR(N), Ptt(N), lrv(N), ltv(N), mob(N), sven(N);
        for (int c = 0; c < N; ++c)
        {
          Real lr, lt;
          kin(x, c, lr, lt);
          lrv[c] = lr;
          ltv[c] = lt;
          const Real lrDot = bdf(lr, lrN[c], lrNm1[c], dt, second);
          const Real ltDot = bdf(lt, ltN[c], ltNm1[c], dt, second);
          const auto pas = in.passiveEnergy.radialStress(lr, lt);
          const Real lam = x[ilam(c)];
          PRR[c] = pas.PRR + in.eta * lr * lr * lrDot + lam * lt * lt;
          Ptt[c] = pas.Ptt + in.eta * lt * lt * ltDot + 0.5 * sigma * lt + lam * lr * lt;
          const Real phi = x[iphi(c)];
          const Real nu = pore.nu(lr, lt, phi, Qa);
          mob[c] = in.permeability / nu;
          sven[c] = in.venousConductance / nu * (pf(x, c) - psv) / (4.0 * std::numbers::pi);
          // Constraint (scaled by R^3).
          r[ilam(c)] =
            (std::pow(x[ir(c + 1)], 3) - std::pow(x[ir(c)], 3)) / (3.0 * dV[c]) - (1.0 - in.phi0 + phi);
        }
        // Equilibrium at the nodes.
        for (int c = 0; c < N; ++c)
        {
          r[ir(c)] += -PRR[c] * Rc[c] * Rc[c] + Ptt[c] * Rc[c] * dR[c];
          r[ir(c + 1)] += PRR[c] * Rc[c] * Rc[c] + Ptt[c] * Rc[c] * dR[c];
        }
        const Real ltIn = x[ir(0)] / R[0];
        r[ir(0)] -= R[0] * R[0] * pv * ltIn * ltIn;
        // Blood balance per cell (per steradian): flux F_i = R_i^2 q_R(R_i).
        std::vector<Real> F(N + 1, 0.0);
        for (int i = 1; i < N; ++i)
        {
          const Real lt = x[ir(i)] / R[i];
          const Real lr = 0.5 * (lrv[i - 1] + lrv[i]);
          const Real k = 0.5 * (mob[i - 1] + mob[i]);
          const Real grad = (pf(x, i) - pf(x, i - 1)) / (Rc[i] - Rc[i - 1]);
          F[i] = -R[i] * R[i] * k * lt * lt / lr * grad;
        }
        const Real sar = supplyRate / (4.0 * std::numbers::pi * Vw0);
        for (int c = 0; c < N; ++c)
        {
          const Real phiDot = bdf(x[iphi(c)], xn[iphi(c)], xnm1[iphi(c)], dt, second);
          r[iphi(c)] = phiDot * dV[c] + F[c + 1] - F[c] - dV[c] * (sar - sven[c] / Vw0);
        }
        // Scaling: equilibrium rows by 1/(R0^2 * 1 kPa), balance rows by 1/Vw0.
        for (int i = 0; i <= N; ++i)
          r[ir(i)] /= in.R0 * in.R0 * 1e3;
        for (int c = 0; c < N; ++c)
          r[iphi(c)] /= Vw0;
      }

      /// Reference-volume averages and diagnostics of a converged state.
      void diagnostics(const Vec& x, Real& pfMean, Real& qven, Real& phiMin, Real& phiMean) const
      {
        pfMean = qven = phiMean = 0.0;
        phiMin = 1e300;
        for (int c = 0; c < N; ++c)
        {
          Real lr, lt;
          kin(x, c, lr, lt);
          const Real nu = pore.nu(lr, lt, x[iphi(c)], Qa);
          pfMean += pf(x, c) * dV[c] / Vw0;
          qven += in.venousConductance / nu * (pf(x, c) - psv) * dV[c] / Vw0;
          phiMin = std::min(phiMin, x[iphi(c)]);
          phiMean += x[iphi(c)] * dV[c] / Vw0;
        }
      }

      void storeKinematics(const Vec& x)
      {
        lrNm1 = lrN;
        ltNm1 = ltN;
        for (int c = 0; c < N; ++c)
          kin(x, c, lrN[c], ltN[c]);
      }

      Vec initial(Real pv0) const
      {
        // Reference configuration slightly inflated so that the first steps
        // start near equilibrium; the periodic iterations wash it out.
        Vec x = Vec::Zero(nUnk());
        x[0] = in.initFibDef;
        x[3] = in.m0(x[0]);
        for (int i = 0; i <= N; ++i)
          x[ir(i)] = R[i];
        for (int c = 0; c < N; ++c)
        {
          x[iphi(c)] = in.phi0;
          x[ilam(c)] = -0.5 * pv0;
        }
        return x;
      }

      Vec typical() const
      {
        Vec s(nUnk());
        s[0] = 0.1;
        s[1] = in.k0;
        s[2] = in.sigma0;
        s[3] = 1.0;
        for (int i = 0; i <= N; ++i)
          s[ir(i)] = in.R0;
        for (int c = 0; c < N; ++c)
        {
          s[iphi(c)] = in.phi0;
          s[ilam(c)] = 1e3;
        }
        return s;
      }
  };

  // ---------------------------------------------------------------------------
  // Shell with prescribed p_v. Unknowns [ec, kc, tauc, w, y, Phi].
  // ---------------------------------------------------------------------------
  struct ShellWall
  {
      const Model::Input& in;
      Active act;
      Pore pore;
      Vec xn, xnm1;
      Real t = 0, dt = 0, pv = 0, Qa = 0, psv = 0;
      bool second = false;
      Real Vw0;

      explicit ShellWall(const Model::Input& input) : in(input), act{input}, pore{input}
      {
        const Real Rin = in.R0 - 0.5 * in.d0, Rout = in.R0 + 0.5 * in.d0;
        Vw0 = 4.0 / 3.0 * std::numbers::pi * (std::pow(Rout, 3) - std::pow(Rin, 3));
      }
      int nUnk() const { return 6; }

      struct Kin
      {
          Real lt, lr, lam, pf, nu;
      };

      Kin kin(const Vec& x, const Vec& xa, const Vec& xb, bool withRates) const
      {
        Kin k;
        k.lt = 1.0 + x[4] / in.R0;
        k.lr = (1.0 - in.phi0 + x[5]) / (k.lt * k.lt);
        Real PMR = in.passiveEnergy.radialStress(k.lr, k.lt).PRR;
        if (withRates)
        {
          auto lrOf = [&](const Vec& v) {
            const Real lt = 1.0 + v[4] / in.R0;
            return (1.0 - in.phi0 + v[5]) / (lt * lt);
          };
          PMR += in.eta * k.lr * k.lr * bdf(k.lr, lrOf(xa), lrOf(xb), dt, second);
        }
        k.lam = -0.5 * pv - PMR / (k.lt * k.lt);
        k.pf = pore.pP(x[5]) - k.lam;
        k.nu = pore.nu(k.lr, k.lt, x[5], Qa);
        return k;
      }

      void residual(const Vec& x, Vec& r, Real supplyRate) const
      {
        r.setZero(6);
        const Real lt = 1.0 + x[4] / in.R0;
        const Real E1D = 0.5 * (lt * lt - 1.0);
        Real xd[4];
        for (int k = 0; k < 4; ++k)
          xd[k] = bdf(x[k], xn[k], xnm1[k], dt, second);
        act.residual(t, E1D, x.data(), xd, r.data());
        const Real sigma = act.stress(E1D, x[0]);
        const Kin k = kin(x, xn, xnm1, true);
        const auto pas = in.passiveEnergy.radialStress(k.lr, k.lt);
        auto ltOf = [&](const Vec& v) { return 1.0 + v[4] / in.R0; };
        const Real ltDot = bdf(k.lt, ltOf(xn), ltOf(xnm1), dt, second);
        const Real PMt = pas.Ptt + in.eta * lt * lt * ltDot + 0.5 * sigma * lt;
        const Real Ptt = PMt + k.lam * k.lr * k.lt;
        r[4] = (2.0 * in.d0 / in.R0 * Ptt / (lt * lt) - pv) / 1e3;
        const Real qven = in.venousConductance / k.nu * (k.pf - psv);
        r[5] = bdf(x[5], xn[5], xnm1[5], dt, second) - (supplyRate - qven) / Vw0;
      }

      Vec initial(Real) const
      {
        Vec x = Vec::Zero(6);
        x[0] = in.initFibDef;
        x[3] = in.m0(x[0]);
        x[5] = in.phi0;
        return x;
      }
      Vec typical() const
      {
        Vec s(6);
        s << 0.1, in.k0, in.sigma0, 1.0, in.R0, in.phi0;
        return s;
      }
  };

  struct Row
  {
      Real t, pv, par, pext, Q, qv, qven, phiMin, phiMean, r_in, r_out, pP;
  };

  // ---------------------------------------------------------------------------
  // Passive inflation test.
  // ---------------------------------------------------------------------------
  int inflation(const Args& a)
  {
    const Real mu = a.num("mu", 1e4);
    const int N = static_cast<int>(a.num("cells", 64));
    const Real si = a.num("stretch", 1.05);
    const Real R0 = 2.4e-2, h0 = a.num("h0", 1.0) * 1.45e-2;
    const Real Rin = R0 - 0.5 * h0, Rout = R0 + 0.5 * h0;
    std::vector<Real> R(N + 1), Rc(N), dR(N), dV(N);
    for (int i = 0; i <= N; ++i)
      R[i] = Rin + (Rout - Rin) * i / N;
    for (int c = 0; c < N; ++c)
    {
      Rc[c] = 0.5 * (R[c] + R[c + 1]);
      dR[c] = R[c + 1] - R[c];
      dV[c] = (std::pow(R[c + 1], 3) - std::pow(R[c], 3)) / 3.0;
    }
    // Unknowns: [p_v, r_1..r_N, lambda_0..lambda_{N-1}].
    const int n = 1 + N + N;
    auto rOf = [&](const Vec& x, int i) { return i == 0 ? si * Rin : x[i]; };
    auto F = [&](const Vec& x, Vec& r) {
      r.setZero(n);
      std::vector<Real> eq(N + 1, 0.0);
      for (int c = 0; c < N; ++c)
      {
        const Real lt = 0.5 * (rOf(x, c) + rOf(x, c + 1)) / Rc[c];
        const Real lr = 1.0 / (lt * lt);
        const Real lam = x[1 + N + c];
        const Real PRR = mu * lr + lam * lt * lt;
        const Real Ptt = mu * lt + lam * lr * lt;
        eq[c] += -PRR * Rc[c] * Rc[c] + Ptt * Rc[c] * dR[c];
        eq[c + 1] += PRR * Rc[c] * Rc[c] + Ptt * Rc[c] * dR[c];
        r[1 + N + c] = (std::pow(rOf(x, c + 1), 3) - std::pow(rOf(x, c), 3)) / (3.0 * dV[c]) - 1.0;
      }
      eq[0] -= Rin * Rin * x[0] * si * si;
      for (int i = 0; i <= N; ++i)
        r[i] = eq[i] / (R0 * R0 * mu);
    };
    Vec x = Vec::Zero(n), typ(n);
    typ[0] = mu;
    for (int i = 1; i <= N; ++i)
    {
      x[i] = std::cbrt(std::pow(R[i], 3) + std::pow(si * Rin, 3) - std::pow(Rin, 3));
      typ[i] = R0;
    }
    for (int c = 0; c < N; ++c)
      typ[1 + N + c] = mu;
    NewtonSolver<decltype(F)> ns{F, typ};
    if (!ns.solve(x))
      throw std::runtime_error("Inflation test did not converge.");
    const Real so = x[N] / Rout;
    auto f = [](Real s) { return 2.0 / s + 1.0 / (2.0 * std::pow(s, 4)); };
    const Real exact = mu * (f(so) - f(si));
    std::cout << std::setprecision(10) << "[inflation] cells=" << N << " stretch=" << si
              << " p_exact_kPa=" << exact / 1e3 << " p_num_kPa=" << x[0] / 1e3
              << " rel_err_pct=" << 100.0 * std::abs(x[0] - exact) / exact << '\n';
    if (a.has("summary"))
    {
      const std::string path = a.str("summary", "");
      const bool fresh = !std::ifstream(path).good();
      std::ofstream s(path, std::ios::app);
      if (fresh)
        s << "cells,stretch,p_exact_kPa,p_num_kPa,rel_err_pct\n";
      s << std::setprecision(10) << N << ',' << si << ',' << exact / 1e3 << ',' << x[0] / 1e3
        << ',' << 100.0 * std::abs(x[0] - exact) / exact << '\n';
    }
    return 0;
  }

  // ---------------------------------------------------------------------------
  // Periodic simulation with prescribed histories.
  // ---------------------------------------------------------------------------
  int run(const Args& a)
  {
    const std::string mode = a.str("mode", "radial");
    const History hist(a.str("history", ""));
    Factors f = calibration(a.str("calibration", "paper"));
    for (const char* key : {"h0", "stiffness", "C0", "K", "viscosity", "contractility", "Gven"})
      if (a.has(key))
        f[key] = (f.count(key) ? f[key] : Real(1)) * a.num(key, 1.0);
    Model::Input in = makeInput(Scenario::make(a.str("scenario", "healthy")), 0.0, f);
    Scenario sc = Scenario::make(a.str("scenario", "healthy"));
    sc.bloodViscosity *= f.count("viscosity") ? f["viscosity"] : Real(1);
    const WRMSTable wrms(sc.blood());

    const Real dt = a.num("dt", 2.5e-4);
    const int spc = static_cast<int>(std::lround(T / dt));
    const int maxCycles = static_cast<int>(a.num("max_cycles", 80));
    const Real tol = a.num("tol", 1e-6);
    const Real psv = a.num("psv", 1.0e3);
    const Real alpha = a.num("alpha", 0.508);
    const Real rel = a.num("rscale_rel", 1.0);

    Compartment bed;
    bed.q0 = a.num("qtarget", 90.0) / mLmin;
    bed.Ra = rel * a.num("bed_Ra", 0.0);
    bed.Rv = rel * a.num("bed_Rv", 0.0);
    if (!(bed.Ra > 0.0 && bed.Rv > 0.0))
      throw std::runtime_error("bed_Ra and bed_Rv are required (printed by PoroelasticSphere_0D).");
    bed.C = a.num("bed_C", 4.0e-10);
    bed.gammaA = 4.0 * 5.0e-3 / 25.0e-6;
    bed.gammaV = 4.0 * 3.0e-3 / 30.0e-6;
    bed.ptm = 0.5 * bed.Rv * bed.q0;
    bed.Q = bed.qv = bed.q0;

    std::vector<Row> last;
    Real mismatch = 1e300;
    int cycle = 0;
    bool failed = false;
    Real phiMinAll = 1e300;

    auto cycleLoop = [&](auto& wall, auto pextOf, auto rowOf, auto stateVec) {
      Vec x = wall.initial(hist.pv.front());
      wall.xn = x;
      wall.xnm1 = x;
      wall.dt = dt;
      wall.psv = psv;
      if constexpr (requires { wall.storeKinematics(x); })
      {
        wall.lrN.assign(wall.N, 0.0);
        wall.ltN.assign(wall.N, 0.0);
        wall.storeKinematics(x);
        wall.storeKinematics(x);
      }
      Real supply = bed.qv;
      auto F = [&](const Vec& v, Vec& r) { wall.residual(v, r, supply); };
      NewtonSolver<decltype(F)> ns{F, wall.typical()};
      Vec endPrev = stateVec(x);
      for (cycle = 0; cycle < maxCycles; ++cycle)
      {
        std::vector<Row> rows;
        for (int k = 0; k < spc; ++k)
        {
          const int step = cycle * spc + k;
          wall.t = (step + 1) * dt;
          wall.second = step > 0;
          Real pv, par;
          hist.eval(wall.t, pv, par);
          wall.pv = pv;
          wall.Qa = supply;
          if (!ns.solve(x))
          {
            if (std::getenv("RADIAL_DEBUG"))
            {
              Vec r;
              F(x, r);
              std::cerr << "x =\n" << x.transpose() << "\nres =\n" << r.transpose() << '\n';
            }
            failed = true;
            std::cerr << "[" << mode << "] Newton failed at t = " << wall.t << '\n';
            return;
          }
          // Load and diagnostics with the rates of this step, then shift.
          const Real pext = pextOf(x);
          Row row = rowOf(x);
          if (std::getenv("RADIAL_DEBUG") && k % 40 == 0)
            std::cerr << "t=" << wall.t << " pv=" << pv << " pext=" << pext << " phi_min="
                      << row.phiMin << " phi_mean=" << row.phiMean << " r_in=" << row.r_in
                      << " ec=" << x[0] << " tauc=" << x[2] << " Q=" << bed.Q << '\n';
          wall.xnm1 = wall.xn;
          wall.xn = x;
          if constexpr (requires { wall.storeKinematics(x); })
            wall.storeKinematics(x);
          bed.update(wrms, par, pext, dt);
          supply = bed.qv;
          row.t = wall.t;
          row.pv = pv;
          row.par = par;
          row.pext = pext;
          row.Q = bed.Q;
          row.qv = bed.qv;
          phiMinAll = std::min(phiMinAll, row.phiMin);
          rows.push_back(row);
        }
        Vec end = stateVec(x);
        mismatch = ((end - endPrev).array().abs()).maxCoeff();
        endPrev = end;
        last = rows;
        std::cerr << "[" << mode << "] cycle " << cycle + 1 << "  mismatch " << mismatch
                  << "  Jacobians " << ns.jacobians << '\n';
        if (mismatch < tol && cycle > 1)
        {
          ++cycle;
          break;
        }
      }
    };

    if (mode == "radial")
    {
      RadialWall wall(in, static_cast<int>(a.num("cells", 64)));
      auto pextOf = [&](const Vec& x) {
        Real pfm, qv, pmin, pmean;
        wall.diagnostics(x, pfm, qv, pmin, pmean);
        return pfm;
      };
      auto rowOf = [&](const Vec& x) {
        Row r{};
        Real pfm;
        wall.diagnostics(x, pfm, r.qven, r.phiMin, r.phiMean);
        for (int c = 0; c < wall.N; ++c)
          r.pP += wall.pore.pP(x[RadialWall::iphi(c)]) * wall.dV[c] / wall.Vw0;
        r.r_in = x[RadialWall::ir(0)];
        r.r_out = x[RadialWall::ir(wall.N)];
        return r;
      };
      auto stateVec = [&](const Vec& x) {
        const Vec s = wall.typical();
        Vec v(x.size() + 1);
        v.head(x.size()) = x.cwiseQuotient(s);
        v[x.size()] = bed.ptm / 1e3;
        return v;
      };
      cycleLoop(wall, pextOf, rowOf, stateVec);
    }
    else if (mode == "shell")
    {
      ShellWall wall(in);
      // lambda_bar includes the viscous radial stress, as in the 0D model.
      auto pextOf = [&](const Vec& x) { return wall.kin(x, wall.xn, wall.xnm1, true).pf; };
      auto rowOf = [&](const Vec& x) {
        Row r{};
        const auto k = wall.kin(x, wall.xn, wall.xnm1, true);
        r.qven = in.venousConductance / k.nu * (k.pf - psv);
        r.phiMin = r.phiMean = x[5];
        r.pP = wall.pore.pP(x[5]);
        r.r_in = in.R0 + x[4] - 0.5 * in.d0 * k.lr;
        r.r_out = in.R0 + x[4] + 0.5 * in.d0 * k.lr;
        return r;
      };
      auto stateVec = [&](const Vec& x) {
        Vec v(7);
        v.head(6) = x.cwiseQuotient(wall.typical());
        v[6] = bed.ptm / 1e3;
        return v;
      };
      cycleLoop(wall, pextOf, rowOf, stateVec);
    }
    else if (mode == "prop")
    {
      std::vector<Row> rows;
      Real endPrev = 1e300;
      for (cycle = 0; cycle < maxCycles; ++cycle)
      {
        rows.clear();
        for (int k = 0; k < spc; ++k)
        {
          const Real t = (cycle * spc + k + 1) * dt;
          Real pv, par;
          hist.eval(t, pv, par);
          bed.update(wrms, par, alpha * pv, dt);
          rows.push_back({t, pv, par, alpha * pv, bed.Q, bed.qv, 0, 0, 0, 0, 0, 0});
        }
        mismatch = std::abs(bed.ptm - endPrev) / 1e3;
        endPrev = bed.ptm;
        if (mismatch < tol && cycle > 1)
        {
          ++cycle;
          break;
        }
      }
      last = rows;
    }
    else
      throw std::runtime_error("mode must be radial, shell, prop or inflation.");

    // Metrics of the last cycle.
    Real fwd = 0, rev = 0, qm = 0, pe = 0, fwdEj = 0, net = 0, ppm = 0;
    // Failed runs report the smallest porosity reached before the failure.
    Real phiMinCycle = failed ? phiMinAll : 1e300;
    if (failed)
      last.clear();
    for (const auto& r : last)
    {
      (r.Q >= 0 ? fwd : rev) += std::abs(r.Q) * dt;
      qm += r.Q / last.size();
      pe += r.pext / last.size();
      ppm += r.pP / last.size();
      net += r.Q * dt;
      if (r.pv > r.par)
        fwdEj += r.Q * dt;
      phiMinCycle = std::min(phiMinCycle, r.phiMin);
    }
    const std::string label = a.str("label", mode);
    std::cout << std::setprecision(6) << "[" << label << "] mode=" << mode
              << " converged=" << (!failed && mismatch < tol) << " cycles=" << cycle
              << " mismatch=" << mismatch << " fwd_uL=" << fwd * 1e9 << " rev_uL=" << rev * 1e9
              << " Qcor_mean_mLmin=" << qm * mLmin << " pext_mean_mmHg=" << pe / mmHg
              << " ej_share_pct=" << (net != 0 ? 100.0 * fwdEj / net : 0.0)
              << " phi_min=" << (mode == "prop" ? 0.0 : phiMinCycle)
              << " pP_mean_mmHg=" << ppm / mmHg << '\n';

    if (a.has("out") && !last.empty())
    {
      std::ofstream o(a.str("out", ""));
      o << std::setprecision(12) << "t,pv,par,pext,Qcor,qv,Qven,phi_min,phi_mean,r_in,r_out\n";
      for (const auto& r : last)
        o << r.t << ',' << r.pv << ',' << r.par << ',' << r.pext << ',' << r.Q << ',' << r.qv
          << ',' << r.qven << ',' << r.phiMin << ',' << r.phiMean << ',' << r.r_in << ','
          << r.r_out << '\n';
    }
    if (a.has("summary"))
    {
      const std::string path = a.str("summary", "");
      const bool fresh = !std::ifstream(path).good();
      std::ofstream s(path, std::ios::app);
      if (fresh)
        s << "label,mode,converged,cycles,mismatch,fwd_uL,rev_uL,Qcor_mean_mLmin,"
             "pext_mean_mmHg,ej_share_pct,phi_min,pP_mean_mmHg\n";
      s << std::setprecision(10) << label << ',' << mode << ',' << (!failed && mismatch < tol)
        << ',' << cycle << ',' << mismatch << ',' << fwd * 1e9 << ',' << rev * 1e9 << ','
        << qm * mLmin << ',' << pe / mmHg << ',' << (net != 0 ? 100.0 * fwdEj / net : 0.0)
        << ',' << (mode == "prop" ? 0.0 : phiMinCycle) << ',' << ppm / mmHg << '\n';
    }
    return failed ? 2 : 0;
  }
}

int main(int argc, char** argv)
{
  try
  {
    Args a;
    for (int i = 1; i < argc; ++i)
    {
      const std::string s = argv[i];
      const auto eq = s.find('=');
      if (eq != std::string::npos)
        a.kv[s.substr(0, eq)] = s.substr(eq + 1);
    }
    if (a.str("mode", "radial") == "inflation")
      return inflation(a);
    return run(a);
  }
  catch (const std::exception& e)
  {
    std::cerr << "PoroelasticWall_Radial: " << e.what() << '\n';
    return 1;
  }
}

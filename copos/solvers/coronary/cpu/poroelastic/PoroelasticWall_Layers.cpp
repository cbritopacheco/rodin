/* Distributed under the Boost Software License, Version 1.0.
 * See LICENSE at the root of this repository.
 */
/**
 * @file PoroelasticWall_Layers.cpp
 * @brief Pressure-driven coronary benchmark with independent or shared ventricular storage.
 * Inputs and reported model settings are documented in wall-layers/README.md.
 */
#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Copos/Ventricle/PoroelasticLV0D.h"

using Rodin::Real;
using namespace Rodin::Examples::Heart;
using Copos::Coronary::TubeViscosity;

namespace
{
  constexpr Real period = 0.85;
  constexpr Real pressureScale = 1e4;
  constexpr Real porosityScale = .05;
  constexpr Real activeStateScale = 1e5;
  constexpr Real cycleTolerance = 1e-6;
  constexpr Real newtonTolerance = 5e-9;
  const Real pi = std::numbers::pi_v<Real>;
  using Vector = Eigen::VectorXd;

  Real cube(Real value)
  {
    return value * value * value;
  }

  struct Forcing
  {
    Real time, pv, pa;
    Real initialShellRadius, initialPorosity, initialPtm, initialSupply;
    Real initialFiberStrain, initialStiffness, initialStress, initialRelaxation;
  };

  std::vector<Forcing> readForcing(const char* path)
  {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line))
      throw std::runtime_error("Missing forcing CSV");
    std::vector<Forcing> samples;
    while (std::getline(input, line))
    {
      std::replace(line.begin(), line.end(), ',', ' ');
      std::istringstream row(line);
      Forcing sample{};
      if (!(row >> sample.time >> sample.pv >> sample.pa >> sample.initialShellRadius >>
            sample.initialPorosity >> sample.initialPtm >> sample.initialSupply >>
            sample.initialFiberStrain >> sample.initialStiffness >>
            sample.initialStress >> sample.initialRelaxation))
        throw std::runtime_error("Invalid forcing CSV");
      if (std::abs(sample.time - samples.size() * .00025) > 1e-12)
        throw std::runtime_error("Forcing must be sampled at 0.25 ms from phase zero");
      samples.push_back(sample);
    }
    if (samples.size() != 3401)
      throw std::runtime_error("Expected one 850 ms beat in forcing");
    return samples;
  }

  Forcing interpolate(const std::vector<Forcing>& samples, Real t)
  {
    const Real index = t / .00025;
    const auto lower = std::min(static_cast<std::size_t>(index), samples.size() - 2);
    const Real weight = index - lower;
    const auto& a = samples[lower];
    const auto& b = samples[lower + 1];
    return {t, std::lerp(a.pv, b.pv, weight), std::lerp(a.pa, b.pa, weight), 0., 0., 0.,
      0., 0., 0., 0., 0.};
  }

  struct Terminal
  {
    // With common pressure and load and proportional R_i^{-1}, C_i and q0_i,
    // all six normalized states coincide. These are their exact aggregate equations.
    static constexpr Real targetFlow = 1.5e-6;
    static constexpr Real referenceViscosity = 0.0035;
    static constexpr Real compliance = 4e-10;
    static constexpr Real venularFraction = 0.13;

    Terminal(const TubeViscosity& table, Real resistance, Real initialPtm)
      : table(table),
        ra((1 - venularFraction) * resistance),
        rv(venularFraction * resistance),
        ptm(initialPtm)
    {
      gammaA = 4 * 5.0e-3 / 25.0e-6;
      gammaV = 4 * 3.0e-3 / 30.0e-6;
      phiA = factor(targetFlow, gammaA);
    }

    Real factor(Real q, Real shear) const
    {
      const Real magnitude = std::abs(q);
      constexpr Real floor = 1.0e-16;
      return table(magnitude < floor ? floor : shear * magnitude / targetFlow) /
        referenceViscosity;
    }

    void advance(Real pa, Real load, Real dt)
    {
      inflow = (pa - load - ptm) / (ra * phiA);
      const Real dtOverC = dt / compliance;
      const Real predicted = ptm + dtOverC * inflow;
      supply = 0;
      if (predicted > 0.)
      {
        Real lo = 0., hi = predicted / dtOverC;
        for (int i = 0; i < 52; ++i)
        {
          supply = (lo + hi) / 2;
          if ((dtOverC + rv * factor(supply, gammaV)) * supply < predicted)
            lo = supply;
          else
            hi = supply;
        }
      }
      const Real newPtm = predicted - dtOverC * supply;
      balance = compliance * (newPtm - ptm) / dt - inflow + supply;
      ptm = newPtm;
      phiA = factor(inflow, gammaA);
    }

    const TubeViscosity& table;
    Real ra, rv, ptm, gammaA, gammaV, phiA, inflow = 0., supply = 0., balance = 0.;
  };

  struct TissueOutput
  {
    Real meanPore, meanStorage, meanRadialStress, meanPhi, minPhi, maxPhi;
    Real minPore, maxPore, drainage, radius, balance, mechResidual, activeStress,
      fiberStrain;
  };

  class Tissue
  {
    public:
      using Input = PoroelasticLV::Input;

      Tissue(
        int cells, const Input& material, int shellPoints = 0, bool sharedContent = false)
        : radial(cells > 0),
          sharedContent(sharedContent),
          material(material),
          count(std::max(1, cells)),
          inner(material.R0 - material.d0 / 2),
          outer(material.R0 + material.d0 / 2),
          volume(4 * pi / 3 * (cube(outer) - cube(inner))),
          area(4 * pi * material.R0 * material.R0),
          spacing(material.d0 / count),
          reference(count),
          cellVolume(count),
          cubicMid(count),
          toMidsurface(count),
          faces(count + 1),
          weight(count),
          lr(count),
          lt(count),
          phi(count),
          pf(count),
          storage(count),
          pfr(count),
          srr(count),
          sigmaR(count),
          tangentTerm(count),
          flux(Vector::Zero(count + 1)),
          drainDensity(count)
      {
        if (shellPoints > 0)
        {
          // Gauss-Legendre nodes and weights mapped onto the reference wall.
          Eigen::MatrixXd jacobi = Eigen::MatrixXd::Zero(shellPoints, shellPoints);
          for (int j = 1; j < shellPoints; ++j)
            jacobi(j - 1, j) = jacobi(j, j - 1) = j / std::sqrt(4. * j * j - 1.);
          Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> rule(jacobi);
          quadratureR =
            (material.R0 + material.d0 / 2 * rule.eigenvalues().array()).matrix();
          quadratureW = material.d0 *
            rule.eigenvectors().row(0).transpose().array().square().matrix();
        }
        for (int i = 0; i <= count; ++i)
          faces[i] = inner + i * spacing;
        for (int i = 0; i < count; ++i)
        {
          reference[i] = (faces[i] + faces[i + 1]) / 2;
          cellVolume[i] = 4 * pi / 3 * (cube(faces[i + 1]) - cube(faces[i]));
          cubicMid[i] = cube(reference[i]) - cube(faces[i]);
          toMidsurface[i] =
            std::max(0., cube(std::min(faces[i + 1], material.R0)) - cube(faces[i]));
          weight[i] = cellVolume[i] / volume;
        }
      }

      Vector initial(const Forcing& forcing) const
      {
        Vector state(count + 5);
        state.segment(1, count).setConstant(forcing.initialPorosity);
        Real radius = forcing.initialShellRadius;
        if (radial)
        {
          const Real jacobian = 1 - material.phi0 + forcing.initialPorosity;
          radius = std::cbrt(cube(radius) - jacobian * (cube(material.R0) - cube(inner)));
        }
        state[0] = radius / material.R0;
        state.tail(4) << forcing.initialFiberStrain,
          forcing.initialStiffness / activeStateScale,
          forcing.initialStress / activeStateScale, forcing.initialRelaxation;
        if (!admissible(state))
          throw std::runtime_error("Inadmissible initial state");
        return state;
      }

      bool admissible(const Vector& state) const
      {
        const Real cap = material.phi0 +
          material.storageSaturationGuard * material.storageCompliance *
            material.storagePressureScale;
        const bool cavityOpen = quadratureR.size() == 0 ||
          cube(material.R0 * state[0]) >
            (1 - material.phi0 + state[1]) * (cube(material.R0) - cube(inner));
        return state.allFinite() && cavityOpen && state[0] > 0. &&
          state[count + 1] > -.49 && state.segment(1, count).minCoeff() > 0. &&
          state.segment(1, count).maxCoeff() < cap;
      }

      // Mechanical equilibrium is integrated from the stress-free epicardium.
      // FV perfusion uses reference-volume sources and zero Darcy flux at both faces.
      TissueOutput evaluate(const Vector& state, const Vector& history, Real a0,
        const Forcing& drive, Real supply, Vector& residual)
      {
        return evaluateWithStress(state, history, a0, drive, supply, residual,
          [this](Real radialStretch, Real hoopStretch) {
            return material.passiveEnergy.radialStress(radialStretch, hoopStretch);
          });
      }

      template <class StressLaw>
      TissueOutput evaluateWithStress(const Vector& state, const Vector& history, Real a0,
        const Forcing& drive, Real supply, Vector& residual, StressLaw stress)
      {
        const Real radius = material.R0 * state[0];
        const Real radiusRate = material.R0 * a0 * (state[0] - history[0]);
        Real edgeCube = cube(radius);
        Real edgeRate = radius * radius * radiusRate;
        // Keep the shell's scalar active law in the radial reference. Its stress
        // is uniform through the wall and responds to the current midsurface stretch.
        const Real midRadius = radial
          ? std::cbrt(edgeCube +
              toMidsurface.dot(
                (state.segment(1, count).array() + 1 - material.phi0).matrix()))
          : radius;
        const Real midStretch = midRadius / material.R0;
        const Real hoopStrain = .5 * (midStretch * midStretch - 1.);
        const Real fiberStrain = state[count + 1];
        const Real activeStretch = 1 + 2 * fiberStrain;
        const Real activeStress =
          material.Es * (hoopStrain - fiberStrain) / (activeStretch * activeStretch);
        const Real saturation =
          material.storageCompliance * material.storagePressureScale;
        auto skeletalStress = [&](Real lr, Real hoop, Real hoopRate, Real phiRate) {
          const Real hoop2 = hoop * hoop;
          const Real radialRate = (phiRate - 2 * lr * hoop * hoopRate) / hoop2;
          const auto passive = stress(lr, hoop);
          return std::pair<Real, Real>{
            (passive.PRR + material.eta * lr * lr * radialRate) / hoop2,
            (passive.Ptt + material.eta * hoop2 * hoopRate + .5 * activeStress * hoop) /
              (lr * hoop)};
        };
        for (int i = 0; i < count; ++i)
        {
          phi[i] = state[i + 1];
          const Real phiRate = a0 * (state[i + 1] - history[i + 1]);
          const Real jacobian = 1 - material.phi0 + phi[i];
          Real hoopRate = radiusRate / material.R0;
          Real localRadius = radius;
          Real hoop = radius / material.R0;
          if (radial)
          {
            localRadius = std::cbrt(edgeCube + jacobian * cubicMid[i]);
            const Real localRate =
              (edgeRate + phiRate * cubicMid[i] / 3) / (localRadius * localRadius);
            hoopRate = localRate / reference[i];
            hoop = localRadius / reference[i];
            const Real cubicWidth = 3 * cellVolume[i] / (4 * pi);
            edgeCube += jacobian * cubicWidth;
            edgeRate += phiRate * cubicWidth / 3;
          }
          lt[i] = hoop;
          const Real hoop2 = hoop * hoop;
          lr[i] = jacobian / hoop2;
          const auto [skeletalRadial, skeletalTangential] =
            skeletalStress(lr[i], hoop, hoopRate, phiRate);
          srr[i] = skeletalRadial;
          tangentTerm[i] =
            2 * lr[i] / localRadius * (skeletalTangential - skeletalRadial);
          storage[i] = -material.storagePressureScale *
            std::log1p(-(phi[i] - material.phi0) / saturation);
          const Real shear = material.poreShearFactor *
            std::sqrt(lr[i] / (hoop2 * material.permeability * phi[i])) * supply / area;
          Real viscosity = 0., derivative = 0.;
          Rodin::Heart::PoroelasticSphere::Physics::carreauYasuda(material.poreViscosity,
            std::hypot(shear, material.poreViscosity.shearRegularization), viscosity,
            derivative);
          pfr[i] = material.venousConductance / viscosity;
        }

        Real wallPressure = 0.;
        if (radial)
        {
          for (int i = count - 1; i >= 0; --i)
          {
            const Real jump = spacing * tangentTerm[i];
            sigmaR[i] = -wallPressure - .5 * jump;
            wallPressure += jump;
          }
        }
        else if (quadratureR.size() > 0)
        {
          // A single, uniform porosity gives r(R)^3 = r_mid^3 + J (R^3-R0^3).
          // Integrate the stress difference in spherical equilibrium. Switching
          // integration order gives the reference-volume mean of -sigma_rr
          // directly from the enclosed fraction (R^3-Rin^3)/(Rout^3-Rin^3).
          const Real jacobian = 1 - material.phi0 + phi[0];
          const Real phiRate = a0 * (state[1] - history[1]);
          const Real volumeFactor = cube(outer) - cube(inner);
          srr[0] = 0.;
          sigmaR[0] = 0.;
          for (Eigen::Index j = 0; j < quadratureR.size(); ++j)
          {
            const Real R = quadratureR[j];
            const Real offset = cube(R) - cube(material.R0);
            const Real r = std::cbrt(cube(radius) + jacobian * offset);
            const Real hoop = r / R;
            const Real radialStretch = jacobian / (hoop * hoop);
            const Real hoopRate =
              (radius * radius * radiusRate + phiRate * offset / 3) / (r * r * R);
            const auto [sr, st] = skeletalStress(radialStretch, hoop, hoopRate, phiRate);
            const Real jump = quadratureW[j] * 2 * radialStretch * (st - sr) / r;
            wallPressure += jump;
            sigmaR[0] -= jump * (cube(R) - cube(inner)) / volumeFactor;
            srr[0] += quadratureW[j] * 3 * R * R * sr / volumeFactor;
          }
        }
        else
        {
          sigmaR[0] = -.5 * drive.pv;
          wallPressure = material.d0 * tangentTerm[0] +
            2 * material.d0 / material.R0 * lr[0] / lt[0] * sigmaR[0];
        }

        for (int i = 0; i < count; ++i)
        {
          pf[i] = storage[i] + srr[i] - sigmaR[i];
          drainDensity[i] = pfr[i] * (pf[i] - material.pSv(0.));
        }

        for (int i = 1; !sharedContent && i < count; ++i)
        {
          const Real hoopFace = (lt[i - 1] + lt[i]) / 2;
          const Real radialFace = (lr[i - 1] + lr[i]) / 2;
          const Real phiFace = (phi[i - 1] + phi[i]) / 2;
          const Real gradient = (pf[i] - pf[i - 1]) / spacing;
          const Real factor = material.permeability * hoopFace * hoopFace / radialFace;
          const Real shearPerFlux = material.poreShearFactor *
            std::sqrt(
              radialFace / (hoopFace * hoopFace * material.permeability * phiFace));
          flux[i] =
            4 * pi * faces[i] * faces[i] * darcyFlux(gradient, factor, shearPerFlux);
        }

        residual.resize(count + 5);
        const Real mechanicalResidual = wallPressure - drive.pv;
        residual[0] = mechanicalResidual / pressureScale;
        Real balance = 0.;
        for (int i = 0; i < count; ++i)
        {
          const Real source = weight[i] * (supply - drainDensity[i]);
          const Real mass = cellVolume[i] * a0 * (state[i + 1] - history[i + 1]) +
            flux[i + 1] - flux[i] - source;
          balance += mass;
          residual[i + 1] = mass / (cellVolume[i] * a0 * porosityScale);
        }
        if (sharedContent)
        {
          // The same mechanics and drainage use one whole-wall storage balance.
          residual[1] = balance / (volume * a0 * porosityScale);
          for (int i = 1; i < count; ++i)
            residual[i + 1] = (state[i + 1] - state[1]) / porosityScale;
        }
        activeResidual(state, history, a0, drive.time, hoopStrain, residual);
        return {weight.dot(pf), weight.dot(storage), weight.dot(sigmaR), weight.dot(phi),
          phi.minCoeff(), phi.maxCoeff(), pf.minCoeff(), pf.maxCoeff(),
          weight.dot(drainDensity), radius, balance, mechanicalResidual, activeStress,
          fiberStrain};
      }

      std::string radialProfile() const
      {
        std::ostringstream out;
        out << std::setprecision(17) << "R_m,reference_volume_m3,porosity,pore_Pa\n";
        for (int i = 0; i < count; ++i)
        {
          out << reference[i] << ',' << cellVolume[i] << ',' << phi[i] << ',' << pf[i]
              << '\n';
        }
        return out.str();
      }

    private:
      void activeResidual(const Vector& state, const Vector& history, Real a0, Real time,
        Real hoopStrain, Vector& residual) const
      {
        const int i = count + 1;
        const Real ec = state[i];
        const Real kc = activeStateScale * state[i + 1];
        const Real tauc = activeStateScale * state[i + 2];
        const Real w = state[i + 3];
        const Real ecRate = a0 * (ec - history[i]);
        const Real kcRate = a0 * activeStateScale * (state[i + 1] - history[i + 1]);
        const Real taucRate = a0 * activeStateScale * (state[i + 2] - history[i + 2]);
        const Real wRate = a0 * (w - history[i + 3]);
        const Real up = std::max(0., material.u(time));
        const Real down = std::max(0., -material.u(time));
        const Real rate =
          up + w * down + material.alpha * std::hypot(ecRate, material.absRegularization);
        constexpr std::array<Real, 6> strain = {-.4, .3, .73, 1., 1.3, 2.4};
        constexpr std::array<Real, 6> recruitment = {0., .38, .74, 1., 1., 0.};
        Real recruited = 0.;
        const auto upper = std::upper_bound(strain.begin(), strain.end(), ec);
        if (upper != strain.begin() && upper != strain.end())
        {
          const auto k = std::distance(strain.begin(), upper) - 1;
          recruited = std::lerp(recruitment[k], recruitment[k + 1],
            (ec - strain[k]) / (strain[k + 1] - strain[k]));
        }
        residual[i] = ((tauc + material.mu * ecRate) * cube(1 + 2 * ec) -
                        material.Es * (hoopStrain - ec) * (1 + 2 * hoopStrain)) /
          material.Es;
        residual[i + 1] =
          (kcRate + rate * kc - recruited * material.k0 * up) / (a0 * activeStateScale);
        residual[i + 2] =
          (taucRate - kc * ecRate - recruited * material.sigma0 * up + rate * tauc) /
          (a0 * activeStateScale);
        residual[i + 3] = (wRate - (material.m0(ec) - w) / material.alphaR) / a0;
      }

      Real darcyFlux(Real gradient, Real mobilityFactor, Real shearPerFlux) const
      {
        if (gradient == 0.)
          return 0.;
        const auto& rheology = material.poreViscosity;
        const Real target = std::abs(gradient) * mobilityFactor * shearPerFlux;
        Real lo = target / rheology.eta0;
        Real hi = target / rheology.etaInf;
        Real shear = hi;
        for (int i = 0; i < 32; ++i)
        {
          const Real regularized = std::hypot(shear, rheology.shearRegularization);
          Real mu = 0., dmu = 0.;
          Rodin::Heart::PoroelasticSphere::Physics::carreauYasuda(
            rheology, regularized, mu, dmu);
          const Real error = shear * mu - target;
          if (std::abs(error) <= 3e-12 * target)
            return -std::copysign(shear / shearPerFlux, gradient);
          if (error > 0.)
            hi = shear;
          else
            lo = shear;
          const Real candidate = shear - error / (mu + dmu * shear * shear / regularized);
          shear = lo < candidate && candidate < hi ? candidate : (lo + hi) / 2;
        }
        throw std::runtime_error("Darcy viscosity inversion failed");
      }

      bool radial;
      bool sharedContent;
      const Input& material;
      int count;
      Real inner, outer, volume, area, spacing;
      Vector quadratureR, quadratureW;
      Vector reference, cellVolume, cubicMid, toMidsurface, faces, weight;
      Vector lr, lt, phi, pf, storage, pfr, srr, sigmaR, tangentTerm, flux, drainDensity;
  };

  class WallStepper
  {
    public:
      WallStepper(Tissue& tissue, const Vector& initial)
        : tissue(tissue),
          now(initial),
          old(initial),
          history(initial),
          x(initial)
      {}

      TissueOutput advance(const Forcing& forcing, Real supply, Real dt)
      {
        const bool bdf2 = steps > 0;
        const Real a0 = (bdf2 ? 1.5 : 1.) / dt;
        history = now;
        if (bdf2)
        {
          history += (now - old) / 3.;
          x = 2 * now - old;
        }
        if (!bdf2 || !tissue.admissible(x))
          x = now;

        auto evaluate = [&](const Vector& state, Vector& r) {
          return tissue.evaluate(state, history, a0, forcing, supply, r);
        };
        auto output = evaluate(x, residual);
        bool refresh = steps % 12 == 0;
        for (int iteration = 0; iteration <= 48; ++iteration)
        {
          const Real error = residual.lpNorm<Eigen::Infinity>();
          if (error < newtonTolerance)
          {
            old = now;
            now = x;
            ++steps;
            return output;
          }
          if (iteration == 48)
            break;
          if (refresh)
          {
            matrix.resize(x.size(), x.size());
            for (Eigen::Index j = 0; j < x.size(); ++j)
            {
              trial = x;
              constexpr Real bump = 5e-8;
              trial[j] += bump;
              evaluate(trial, candidateResidual);
              trial[j] -= 2 * bump;
              if (tissue.admissible(trial))
              {
                evaluate(trial, oppositeResidual);
                matrix.col(j) = (candidateResidual - oppositeResidual) / (2 * bump);
              }
              else
                matrix.col(j) = (candidateResidual - residual) / bump;
            }
            jacobian.compute(matrix);
          }
          increment = jacobian.solve(-residual);

          bool accepted = false;
          for (Real scale = 1.; scale >= 1. / 128.; scale *= .5)
          {
            trial = x + scale * increment;
            if (!tissue.admissible(trial))
              continue;
            const auto trialOutput = evaluate(trial, candidateResidual);
            const Real newError = candidateResidual.lpNorm<Eigen::Infinity>();
            if (newError < error)
            {
              accepted = true;
              x = trial;
              output = trialOutput;
              residual = candidateResidual;
              refresh = newError > .4 * error;
              break;
            }
          }
          if (!accepted)
          {
            if (refresh)
              break;
            refresh = true;
          }
        }
        std::ostringstream error;
        error << "Wall step failed at step " << steps + 1 << " with scaled residual "
              << residual.lpNorm<Eigen::Infinity>() << " and first residual "
              << residual[0] << ", porosity range ["
              << x.segment(1, x.size() - 5).minCoeff() << ", "
              << x.segment(1, x.size() - 5).maxCoeff() << "]";
        throw std::runtime_error(error.str());
      }

      const Vector& state() const
      {
        return now;
      }
      const Vector& previous() const
      {
        return old;
      }

    private:
      Tissue& tissue;
      Vector now, old, history, x, trial, residual, candidateResidual, oppositeResidual,
        increment;
      Eigen::MatrixXd matrix;
      Eigen::PartialPivLU<Eigen::MatrixXd> jacobian;
      int steps = 0;
  };

  struct Sample
  {
    TissueOutput tissue;
    Real pv, pa, load, inflow, supply, ptm, terminalBalance;
  };
}

int main(int argc, char** argv)
try
{
  if (argc == 2 &&
    (std::string(argv[1]) == "--passive-inflation" ||
      std::string(argv[1]) == "--passive-equilibrium-shell"))
  {
    const auto material =
      ZeroD::makeInput(Scenario::make("healthy"), 0., ZeroD::calibration("paper"));
    const Real inner = material.R0 - material.d0 / 2;
    const Real outer = material.R0 + material.d0 / 2;
    constexpr Real mu = 10000.;
    struct NominalStress
    {
      Real PRR, Ptt;
    };
    auto stress = [mu](Real radial, Real hoop) {
      return NominalStress{mu * radial, mu * hoop};
    };
    auto primitive = [](Real stretch) { return 2 / stretch + .5 / std::pow(stretch, 4); };
    const bool shell = std::string(argv[1]) == "--passive-equilibrium-shell";
    // The cells reach the exact pressure with order 2. The quadrature reaches it with
    // twelve points and not with fewer.
    bool passed = true;
    std::cout << (shell ? "quadrature_points" : "cells")
              << ",inner_stretch,exact_pressure_Pa,computed_pressure_Pa,relative_error"
              << (shell ? ",mean_compressive_radial_stress_Pa\n" : "\n");
    for (Real innerStretch : {1.05, 1.15, 1.25})
    {
      const Real offset = cube(inner) * (cube(innerStretch) - 1);
      const Real outerStretch = std::cbrt(cube(outer) + offset) / outer;
      const Real midStretch = std::cbrt(cube(material.R0) + offset) / material.R0;
      const Real exact = mu * (primitive(outerStretch) - primitive(innerStretch));
      Real previous = 0, error = 0;
      for (int resolution :
        (shell ? std::array{2, 3, 6, 12} : std::array{16, 32, 64, 128}))
      {
        const int cells = shell ? 1 : resolution;
        Tissue tissue(shell ? 0 : cells, material, shell ? resolution : 0);
        Vector state = Vector::Zero(cells + 5), residual;
        state[0] = shell ? midStretch : innerStretch * inner / material.R0;
        state.segment(1, cells).setConstant(material.phi0);
        state[cells + 1] = .5 * (midStretch * midStretch - 1);
        const auto result =
          tissue.evaluateWithStress(state, state, 1., Forcing{}, 0., residual, stress);
        previous = error;
        error = (result.mechResidual - exact) / exact;
        if (shell)
          passed = passed && (std::abs(error) < 1e-12) == (resolution == 12);
        else if (previous != 0)
          passed = passed && std::abs(previous / error - 4) < .5;
        std::cout << std::setprecision(15) << resolution << ',' << innerStretch << ','
                  << exact << ',' << result.mechResidual << ',' << error;
        if (shell)
          std::cout << ',' << -result.meanRadialStress;
        std::cout << '\n';
      }
    }
    return passed ? 0 : 1;
  }
  if (argc != 8 && argc != 9 && argc != 11)
  {
    throw std::runtime_error(
      "usage: PoroelasticWall_Layers CELLS|uniform:N|shell-gauss:N DT R ALPHA "
      "FORCING_CSV WAVEFORM_CSV DIAGNOSTIC_CSV [THICKNESS_FACTOR [PROFILE_TIME_S "
      "PROFILE_CSV]]");
  }
  const std::string mode(argv[1]);
  const bool equilibriumShell = mode.starts_with("shell-gauss:");
  const int shellPoints = equilibriumShell ? std::stoi(mode.substr(12)) : 0;
  const bool sharedContent = mode.starts_with("uniform:");
  const int cells =
    equilibriumShell ? 0 : std::stoi(sharedContent ? mode.substr(8) : mode);
  const Real dt = std::stod(argv[2]);
  const Real resistance = std::stod(argv[3]);
  const Real alpha = std::stod(argv[4]);
  if (cells < 0 || (sharedContent && cells < 1) || !std::isfinite(dt) || dt <= 0 ||
    !std::isfinite(resistance) || resistance <= 0 || !std::isfinite(alpha) ||
    ((cells > 0 || equilibriumShell) && alpha >= 0) ||
    (equilibriumShell && (shellPoints < 2 || shellPoints > 64)))
    throw std::runtime_error("Invalid cells, step, load or resistance");
  const int steps = std::lround(period / dt);
  if (steps < 1 || std::abs(steps * dt - period) > 1e-12)
    throw std::runtime_error("The time step must divide the cardiac period");
  auto scenario = Scenario::make("healthy");
  if (argc >= 9)
  {
    scenario.wallThickness = std::stod(argv[8]);
  }
  const auto material = ZeroD::makeInput(scenario, 0., ZeroD::calibration("paper"));
  if (!(material.d0 > 0 && material.d0 < 2 * material.R0))
    throw std::runtime_error("Wall thickness must give a positive inner radius");
  const TubeViscosity table(scenario.blood());
  const auto input = readForcing(argv[5]);
  std::vector<Forcing> forcing;
  for (int i = 0; i < steps; ++i)
    forcing.push_back(interpolate(input, (i + 1) * dt));

  Tissue tissue(cells, material, shellPoints, sharedContent);
  Forcing initial = input.front();
  if (cells > 0 && scenario.wallThickness != 1.)
  {
    initial.initialShellRadius = material.R0;
    initial.initialPorosity = material.phi0;
    initial.initialFiberStrain = 0.;
  }
  WallStepper solver(tissue, tissue.initial(initial));
  Terminal terminal(table, resistance, input.front().initialPtm);
  terminal.supply = input.front().initialSupply;
  int profileStep = -1;
  std::string profile;
  if (argc == 11)
  {
    const Real time = std::stod(argv[9]);
    if (!std::isfinite(time) || time < dt || time > period || cells <= 0)
      throw std::runtime_error("Invalid radial profile time or cell count");
    profileStep = std::lround(time / dt) - 1;
    if (std::abs((profileStep + 1) * dt - time) > 1e-12)
      throw std::runtime_error("Profile time must coincide with a time step");
  }
  std::vector<Sample> beat(steps);
  Real mismatch = std::numeric_limits<Real>::infinity();
  int cycle = 0;
  for (; cycle < 160;)
  {
    const Vector begin = solver.state();
    const Vector previous = solver.previous();
    const Real ptm = terminal.ptm, arm = terminal.phiA, source = terminal.supply;
    ++cycle;
    for (int j = 0; j < steps; ++j)
    {
      const auto& drive = forcing[j];
      const auto output = solver.advance(drive, terminal.supply, dt);
      if (j == profileStep)
        profile = tissue.radialProfile();
      const Real load = alpha >= 0 ? alpha * drive.pv : output.meanPore;
      terminal.advance(drive.pa, load, dt);
      beat[j] = {output, drive.pv, drive.pa, load, terminal.inflow, terminal.supply,
        terminal.ptm, terminal.balance};
    }
    mismatch = std::max({(solver.state() - begin).lpNorm<Eigen::Infinity>(),
      (solver.previous() - previous).lpNorm<Eigen::Infinity>(),
      std::abs(terminal.ptm - ptm) / 1000, std::abs(terminal.phiA - arm),
      std::abs(terminal.supply - source) / 1e-6});
    if (cycle >= 5 && mismatch < cycleTolerance)
      break;
  }
  if (mismatch >= cycleTolerance)
    throw std::runtime_error("Periodic state failed to converge");

  if (argc == 11)
  {
    std::ofstream out(argv[10]);
    if (!(out << profile))
      throw std::runtime_error("Could not write radial profile");
  }
  std::ofstream saved(argv[6]);
  saved << std::setprecision(17)
        << "phase_s,lv_Pa,aortic_Pa,fiber_strain,terminal_load_Pa,"
           "pore_mean_Pa,pore_min_Pa,pore_max_Pa,"
           "storage_mean_Pa,radial_stress_mean_Pa,"
           "inflow_m3_s,tissue_supply_m3_s,pore_drainage_m3_s,"
           "porosity_mean,porosity_min,porosity_max,radius_m,ptm_Pa,"
           "mass_residual_m3_s,terminal_residual_m3_s,"
           "traction_residual_Pa,active_series_stress_Pa\n";
  Real maxWallBalance = 0., maxTerminalBalance = 0., maxTractionResidual = 0.;
  for (int j = 0; j < steps; ++j)
  {
    const auto& row = beat[j];
    const auto& wall = row.tissue;
    maxWallBalance = std::max(maxWallBalance, std::abs(wall.balance));
    maxTerminalBalance = std::max(maxTerminalBalance, std::abs(row.terminalBalance));
    maxTractionResidual = std::max(maxTractionResidual, std::abs(wall.mechResidual));
    saved << (j + 1) * dt << ',' << row.pv << ',' << row.pa << ',' << wall.fiberStrain
          << ',' << row.load << ',' << wall.meanPore << ',' << wall.minPore << ','
          << wall.maxPore << ',' << wall.meanStorage << ',' << wall.meanRadialStress
          << ',' << row.inflow << ',' << row.supply << ',' << wall.drainage << ','
          << wall.meanPhi << ',' << wall.minPhi << ',' << wall.maxPhi << ','
          << wall.radius << ',' << row.ptm << ',' << wall.balance << ','
          << row.terminalBalance << ',' << wall.mechResidual << ',' << wall.activeStress
          << '\n';
  }
  std::ofstream diagnostic(argv[7]);
  diagnostic << std::setprecision(17)
             << "cycles,cycle_endpoint_mismatch,wall_mass_residual_m3_s,"
                "terminal_mass_residual_m3_s,traction_residual_Pa\n"
             << cycle << ',' << mismatch << ',' << maxWallBalance << ','
             << maxTerminalBalance << ',' << maxTractionResidual << '\n';
  if (!saved || !diagnostic)
    throw std::runtime_error("Could not write result CSVs");
  std::cout << "Converged in " << cycle << " cycles with endpoint mismatch " << mismatch
            << '\n';
  return 0;
}
catch (const std::exception& error)
{
  std::cerr << error.what() << '\n';
  return 1;
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Ventricle.h
 * @brief Left ventricle of the coronary programs: data, waveforms and initial state.
 *
 * It is the reduced sphere of Caruel, Chabiniok, Moireau, Lecarpentier and Chapelle
 * (CCMLC2014) in a closed circulation. A program whose ventricle has other values
 * writes them over the ones of this header.
 */
#ifndef COPOS_CORONARY_VENTRICLE_H
#define COPOS_CORONARY_VENTRICLE_H

#include <algorithm>
#include <cmath>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/Types.h>

#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /// @brief Reduced model of the left ventricle.
  using Ventricle = Rodin::Heart::CCMLC2014T<>;

  /**
   * @brief Electrical activation of the fibres, piecewise linear in time.
   * @param[in] t Time (s). The beat lasts 0.85 s.
   * @return Activation rate (1/s), positive in contraction and negative in relaxation.
   */
  inline Rodin::Real linearActivation(Rodin::Real t)
  {
    const Rodin::Real T = 0.85;
    const Rodin::Real tau = t - T * std::floor(t / T);
    if (tau < 0.13)
      return 0.0;
    if (tau < 0.141)
      return 35.0 * ((tau - 0.13) / 0.011);
    if (tau < 0.281)
      return 35.0;
    if (tau < 0.361)
      return 35.0 - 55.0 * ((tau - 0.281) / 0.08);
    if (tau < 0.45)
      return -20.0;
    return 0.0;
  }

  /**
   * @brief Pressure of the left atrium, piecewise linear in time.
   * @param[in] t Time (s). The beat lasts 0.85 s.
   * @return Pressure (Pa).
   */
  inline Rodin::Real linearAtrialPressure(Rodin::Real t)
  {
    using Real = Rodin::Real;
    const Real T = 0.85;
    const Real tau = t - T * std::floor(t / T);
    const Real minValue = 500.0;
    const Real maxValue = 1000.0;
    const Real secondThreshold = 1250.0;
    const Real t1 = 0.02;
    const Real t2 = 0.15;
    const Real t3 = 0.17;
    const Real t4 = 0.56;
    const Real t5 = 0.62;
    const Real t6 = 0.85;

    if (tau < t1)
    {
      const Real alpha = -(tau - t1) / t1;
      return alpha * minValue + (1.0 - alpha) * maxValue;
    }
    if (tau < t2)
      return maxValue;
    if (tau < t3)
    {
      const Real alpha = -(tau - t3) / (t3 - t2);
      return alpha * maxValue + (1.0 - alpha) * minValue;
    }
    if (tau < t4)
    {
      const Real alpha = -(tau - t4) / (t4 - t3);
      return alpha * minValue + (1.0 - alpha) * secondThreshold;
    }
    if (tau < t5)
      return secondThreshold;
    if (tau < t6)
    {
      const Real alpha = -(tau - t6) / (t6 - t5);
      return alpha * secondThreshold + (1.0 - alpha) * minValue;
    }
    return minValue;
  }

  /**
   * @brief Returns the data of the ventricle and of its circulation, in SI units.
   * @param[in] rheology Law of the blood in the large vessels of the circulation.
   * @return Input of the reduced model.
   */
  inline Ventricle::Input makeVentricleInput(
    Rodin::Heart::CCMLC2014::Model::WindkesselRheology rheology)
  {
    using Rodin::Real;
    Ventricle::Input in;

    in.rho = 1.0e3;
    in.R0 = 2.36e-2;
    in.d0 = 1.42e-2;

    in.Es = 3.0e7;
    in.mu = 70.0;
    in.eta = 70.0;
    in.alpha = 1.5;
    in.alphaR = 0.12;
    in.k0 = 1.0e5;
    in.sigma0 = 1.24e5;

    in.Rp = 8.0e6;
    in.Cp = 2.5e-9;
    in.Rd = 1.0e8;
    in.Cd = 1.0e-8;

    in.mu_0 = 0.0526559;
    in.mu_Inf = 0.0052704;
    in.lambda = 0.2435;
    in.n = 0.2079;
    in.m = 0.0035;
    in.yasuda = 1.541;
    in.mu_plasma = 0.0032704;
    in.k_0 = 3.5678;
    in.gamma_c = 10.2754;
    in.k_Inf = 1.5352;
    in.proximalRadius = 0.015;
    in.proximalLength = 0.4;
    in.distalRadius = 0.0007;
    in.distalLength = 0.004;
    in.windkesselRheology = rheology;

    in.Kat = 9.0e-6;
    in.Kp = 5.0e-10;
    in.Kar = 1.3e-5;
    in.cavityCapacity = 5.0e-12;

    in.localTolerance = 1.0e-12;
    in.localMaxIterations = 50;
    in.localDamping = 1.0;
    in.absRegularization = 1.0e-14;

    in.initFibDef = 0.0;
    in.initActiveStiffness = 0.0;
    in.initActiveStress = 0.0;

    in.pSv = [](Real) { return 1.0e3; };
    in.pAt = linearAtrialPressure;
    in.u = linearActivation;
    in.m0 = Rodin::Examples::Heart::loadDependentRelaxationM0;
    in.dm0 = Rodin::Examples::Heart::loadDependentRelaxationDM0;

    using PassiveEnergy = std::decay_t<decltype(in.passiveEnergy)>;
    typename PassiveEnergy::Parameters hp;
    hp.mu1 = 0.0;
    hp.mu2 = 0.0;
    hp.C0 = 1.9e3;
    hp.C1 = 1.1e-1;
    hp.C2 = 1.9e3;
    hp.C3 = 1.1e-1;
    in.passiveEnergy = PassiveEnergy(hp);

    return in;
  }

  /**
   * @brief Sets the tolerances of the time steps and the state at the start.
   *
   * The ventricle starts at rest, relaxed and open to the atrium.
   *
   * @param[in,out] ventricle Model to initialize.
   * @param[in] in Input that built the model.
   */
  inline void initializeVentricle(Ventricle& ventricle, const Ventricle::Input& in)
  {
    using Rodin::Real;
    ventricle.setMaxIterations(200)
      .setAbsoluteTolerance(1.0e-8)
      .setRelativeTolerance(1.0e-8)
      .setStepTolerance(1.0e-10)
      .setDampingFactor(1.0);

    Ventricle::State s0;
    s0.t = 0.0;
    s0.y = 0.0;
    s0.v = 0.0;
    s0.pv = in.pAt(0.0) - 100.0;
    s0.par = 11000.0;
    s0.pd = 10000.0;
    s0.ec = in.initFibDef;
    s0.gamma = std::sqrt(std::max<Real>(in.initActiveStiffness, 0.0));
    s0.beta = (s0.gamma > 0.0) ? (in.initActiveStress / s0.gamma) : 0.0;
    s0.kc = s0.gamma * s0.gamma;
    s0.tauc = s0.gamma * s0.beta;
    s0.w = in.m0(s0.ec);

    ventricle.initialize(s0);
  }

  /**
   * @brief Advances the ventricle by one step. It stops the program when Newton does
   *        not converge.
   * @param[in,out] ventricle Reduced model.
   * @param[in] dt Time step (s).
   */
  inline void advance(Ventricle& ventricle, Rodin::Real dt)
  {
    if (!ventricle.step(dt).converged)
      throw std::runtime_error("The ventricle did not converge at t = " +
        std::to_string(ventricle.getState().t) + " s.");
  }

  /**
   * @brief Writes the names of the columns of `writeHistory`.
   * @param[in,out] out CSV file.
   */
  inline void writeHistoryColumns(std::ostream& out)
  {
    out << "t,y,v,pv,par,pd,ec,gamma,beta,w,kc,tauc,V,Q,pat\n";
  }

  /**
   * @brief Writes the state of the ventricle in one row, in SI units.
   *
   * The last columns are the volume of the cavity, its rate and the atrial pressure.
   *
   * @param[in,out] out CSV file.
   * @param[in] ventricle Reduced model.
   * @param[in] in Input that built the model.
   */
  inline void writeHistory(
    std::ostream& out, const Ventricle& ventricle, const Ventricle::Input& in)
  {
    using Rodin::Real;
    const auto& s = ventricle.getState();
    const Real R = in.R0 + s.y;
    const Real V = (4.0 / 3.0) * std::numbers::pi_v<Real> * R * R * R;
    const Real Q = 4.0 * std::numbers::pi_v<Real> * R * R * s.v;
    out << s.t << "," << s.y << "," << s.v << "," << s.pv << "," << s.par << "," << s.pd
        << "," << s.ec << "," << s.gamma << "," << s.beta << "," << s.w << "," << s.kc
        << "," << s.tauc << "," << V << "," << Q << "," << in.pAt(s.t) << "\n";
  }
}

#endif

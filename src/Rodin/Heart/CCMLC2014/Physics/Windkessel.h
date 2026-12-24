/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Windkessel.h
 * @brief Windkessel outflow evaluator for the arterial branch.
 *
 * Implements the three-element Windkessel outflow term
 * @f$ Q_{ar} = K_{ar} (p_v - p_{ar}) @f$ when the aortic valve is open
 * (Caruel et al. 2014, §4, arterial outflow model).
 */
#ifndef RODIN_HEART_CCMLC2014_PHYSICS_WINDKESSEL_H
#define RODIN_HEART_CCMLC2014_PHYSICS_WINDKESSEL_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <utility>

#include "Rodin/Math/RootFinding/NewtonRaphson.h"

namespace Rodin::Heart::CCMLC2014::Physics
{
  /// @brief Numerical tolerances and iteration limits for branch-flow solves.
  struct SolverConfig
  {
    /// @brief Absolute denominator floor in square-root shear-stress units; legacy clamp.
    static constexpr Real sqrtStressFloor = 1e-12;

    /// @brief Dimensionless Quemada alpha floor before negative powers; legacy clamp.
    static constexpr Real alphaFloor = 1e-10;

    /// @brief Dimensionless floor on 1-q in the logarithm denominator; legacy clamp.
    static constexpr Real oneMinusQFloor = 1e-10;

    /// @brief Dimensionless threshold below which the logarithm contribution is suppressed.
    static constexpr Real logArgumentFloor = 1e-12;

    /// @brief Dimensionless denominator floor in the shape-function derivative.
    static constexpr Real shapeDerivativeFloor = 1e-12;

    /// @brief Dimensionless shape-function floor for the flow derivative.
    static constexpr Real flowShapeFloor = 1e-12;

    /// @brief Pressure-drop threshold for the Poiseuille fallback.
    static constexpr Real pressureDropTolerance = 1.0e-12;

    /// @brief Smallest upper end of the bracket of the wall shear rate.
    static constexpr Real minShearRate = 1.0e-8;

    /// @brief Lower end of the bracket of the wall shear rate.
    static constexpr Real minShearBracket = 1.0e-12;

    /// @brief Number of Simpson panels for the WRMS flow integral.
    static constexpr int integralSteps = 100;

    /// @brief Maximum bracketing expansions for outlet scalar solves.
    static constexpr int maxBracketIterations = 100;

    /// @brief Wall shear root solver absolute tolerance.
    static constexpr Real shearAbsoluteTolerance = 1.0e-12;

    /// @brief Wall shear root solver relative tolerance.
    static constexpr Real shearRelativeTolerance = 1.0e-10;

    /// @brief Wall shear root solver step tolerance.
    static constexpr Real shearStepTolerance = 1.0e-12;

    /// @brief Wall shear root solver maximum iterations.
    static constexpr int shearMaxIterations = 50;

    /// @brief Flow inversion root solver absolute tolerance.
    static constexpr Real flowAbsoluteTolerance = 1.0e-10;

    /// @brief Flow inversion root solver relative tolerance.
    static constexpr Real flowRelativeTolerance = 1.0e-9;

    /// @brief Flow inversion root solver step tolerance.
    static constexpr Real flowStepTolerance = 1.0e-12;

    /// @brief Flow inversion root solver maximum iterations.
    static constexpr int flowMaxIterations = 50;

    /// @brief Flow magnitude treated as zero in pressure-drop inversion.
    static constexpr Real zeroFlowTolerance = 1.0e-16;

    /// @brief Minimum pressure-drop bracket.
    static constexpr Real pressureDropBracketMin = 1.0;

    /// @brief Distal capacitor bracket pressure pad.
    static constexpr Real distalPressureBracketPad = 1000.0;
  };

  namespace Rheology
  {
    /// @brief Viscosity of a generalized Newtonian fluid at one shear rate.
    struct ShearViscosity
    {
      Real value; ///< @f$ \mu(\dot\gamma) @f$.
      Real slope; ///< @f$ \dot\gamma \, \mu'(\dot\gamma) @f$.
    };

    /**
     * @brief Flow of a generalized Newtonian fluid through a circular tube.
     *
     * The wall shear rate @f$ \dot\gamma_w @f$ is the root of
     * @f$ \dot\gamma \mu(\dot\gamma) = \tau_w = R |\Delta p| / (2 L) @f$. With
     * it, the Weissenberg-Rabinowitsch-Mooney-Schofield formula gives
     * @f[
     *   q = \frac{\pi R^3}{\tau_w^3} \int_0^{\dot\gamma_w}
     *     \dot\gamma^3 \mu^2 (\mu + \dot\gamma \mu') \, d\dot\gamma,
     *   \qquad
     *   \frac{dq}{d|\Delta p|} = \frac{\pi R^3 \dot\gamma_w - 3 q}{|\Delta p|}.
     * @f]
     * The integral uses the composite Simpson rule and evaluates the viscosity
     * once per node.
     *
     * @tparam Viscosity Callable from a shear rate to a ShearViscosity.
     * @param dp Pressure drop.
     * @param L Tube length, positive.
     * @param radius Tube radius, positive.
     * @param mu0 Viscosity at rest, the upper bound of the law.
     * @param muInf Viscosity at infinite shear rate, its lower bound.
     * @param viscosity Viscosity law.
     * @return Pair containing flow and derivative.
     */
    template <class Viscosity>
    std::pair<Real, Real> tubeFlow(
      Real dp, Real L, Real radius, Real mu0, Real muInf, const Viscosity& viscosity)
    {
      const Real sgn = (dp >= 0.0) ? 1.0 : -1.0;
      const Real adp = std::abs(dp);

      const Real R0 = 8.0 * mu0 * L / (std::numbers::pi_v<Real> * std::pow(radius, 4.0));

      if (adp < SolverConfig::pressureDropTolerance)
        return {dp / R0, 1.0 / R0};

      const Real tauW = radius * adp / (2.0 * L);

      // Below the bracket of the root the viscosity is that at rest.
      if (tauW <= mu0 * SolverConfig::minShearBracket)
        return {dp / R0, 1.0 / R0};

      auto tauMinusTauW = [&](Real g) -> std::pair<Real, Real> {
        const ShearViscosity mu = viscosity(g);
        return {g * mu.value - tauW, mu.value + mu.slope};
      };

      Math::RootFinding::NewtonRaphson<Real> rootFinder(
        SolverConfig::shearAbsoluteTolerance, SolverConfig::shearRelativeTolerance,
        SolverConfig::shearStepTolerance, SolverConfig::shearMaxIterations);

      Real gHi = std::max<Real>(tauW / muInf, SolverConfig::minShearRate);

      for (int k = 0;
           k < SolverConfig::maxBracketIterations && tauMinusTauW(gHi).first < 0.0; ++k)
        gHi *= 2.0;

      if (tauMinusTauW(gHi).first < 0.0)
      {
        std::cerr << "Warning: failed to bracket wall shear rate. "
                  << "Using Poiseuille fallback.\n";
        return {dp / R0, 1.0 / R0};
      }

      const auto gammaRoot =
        rootFinder.solve(tauMinusTauW, 0.5 * gHi, SolverConfig::minShearBracket, gHi);

      if (!gammaRoot)
      {
        std::cerr << "Warning: failed to solve wall shear rate. "
                  << "Using Poiseuille fallback.\n";
        return {dp / R0, 1.0 / R0};
      }

      const Real gammaW = *gammaRoot;

      auto integrand = [&](Real g) -> Real {
        const ShearViscosity mu = viscosity(g);
        return g * g * g * mu.value * mu.value * (mu.value + mu.slope);
      };

      // The integrand vanishes on the axis, where g = 0.
      constexpr int intervals = 2 * SolverConfig::integralSteps;
      const Real h = gammaW / static_cast<Real>(intervals);
      Real I = integrand(gammaW);
      for (int i = 1; i < intervals; ++i)
        I += ((i % 2 == 1) ? 4.0 : 2.0) * integrand(static_cast<Real>(i) * h);
      I *= h / 3.0;

      if (I <= 0.0 || !std::isfinite(I))
      {
        std::cerr << "Warning: invalid WRMS integral. Using Poiseuille fallback.\n";
        return {dp / R0, 1.0 / R0};
      }

      const Real piR3 = std::numbers::pi_v<Real> * std::pow(radius, 3.0);
      const Real qAbs = piR3 * I / std::pow(tauW, 3.0);
      const Real dqAbs = (piR3 * gammaW - 3.0 * qAbs) / adp;

      if (!std::isfinite(qAbs) || !std::isfinite(dqAbs) || dqAbs <= 0.0)
      {
        std::cerr << "Warning: invalid WRMS flow derivative. "
                  << "Using Poiseuille fallback.\n";
        return {dp / R0, 1.0 / R0};
      }

      return {sgn * qAbs, dqAbs};
    }

    /// @brief Linear Newtonian branch-flow law.
    struct Newtonian
    {
      /**
       * @brief Evaluates flow and derivative with respect to pressure drop.
       * @tparam Input Model input type.
       * @param dp Pressure drop.
       * @param L Branch length.
       * @param radius Branch radius.
       * @param fallbackResistance Linear fallback resistance.
       * @param input Model input parameters.
       * @return Pair containing flow and derivative.
       */
        template <typename Input>
        static std::pair<Real, Real> flowLaw(
          Real dp, Real L, Real radius, Real fallbackResistance, const Input& input)
        {
          return {dp / fallbackResistance, 1.0 / fallbackResistance};
        }
    };

    /// @brief Power-law non-Newtonian branch-flow law.
    struct PowerLaw
    {
    /**
     * @brief Evaluates flow and derivative with respect to pressure drop.
     * @tparam Input Model input type.
     * @param dp Pressure drop.
     * @param L Branch length.
     * @param radius Branch radius.
     * @param fallbackResistance Linear fallback resistance.
     * @param input Model input parameters.
     * @return Pair containing flow and derivative.
     */
        template <typename Input>
        static std::pair<Real, Real> flowLaw(
          Real dp, Real L, Real radius, Real fallbackResistance, const Input& input)
        {
          if (L <= 0.0 || radius <= 0.0)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          const Real adp = std::abs(dp);
          const Real sgn = (dp >= 0.0) ? 1.0 : -1.0;

          if (adp < SolverConfig::pressureDropTolerance)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          const Real m = input.m;
          const Real n = input.n;
          const Real invN = 1.0 / n;
          const Real tauW = (radius * adp) / (2.0 * L);

          const Real piR3 = std::numbers::pi_v<Real> * std::pow(radius, 3.0);
          const Real qAbs = (n * piR3 / (3.0 * n + 1.0)) * std::pow(tauW / m, invN);

          const Real dqAbs = invN * (qAbs / adp);

          if (!std::isfinite(qAbs) || dqAbs <= 0.0)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          return {sgn * qAbs, dqAbs};
        }
    };

    /// @brief Quemada non-Newtonian branch-flow law.
    struct Quemada
    {
    /**
     * @brief Evaluates flow and derivative with respect to pressure drop.
     * @tparam Input Model input type.
     * @param dp Pressure drop.
     * @param L Branch length.
     * @param radius Branch radius.
     * @param fallbackResistance Linear fallback resistance.
     * @param input Model input parameters.
     * @return Pair containing flow and derivative.
     */
        template <typename Input>
        static std::pair<Real, Real> flowLaw(
          Real dp, Real L, Real radius, Real fallbackResistance, const Input& input)
        {
          if (L <= 0.0 || radius <= 0.0)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          const Real adp = std::abs(dp);
          const Real sgn = (dp >= 0.0) ? 1.0 : -1.0;

          if (adp < SolverConfig::pressureDropTolerance)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          const Real tauW = (adp * radius) / (2.0 * L);
          const Real k0 = input.k_0;
          const Real kInf = input.k_Inf;
          const Real phi = input.phi_quemada;
          const Real gammaC = input.gamma_c;
          const Real muPl = input.mu_plasma;
          const Real muInfBlood = input.mu_Inf;

          const Real oneMinusHalfKInfPhi = 1.0 - 0.5 * kInf * phi;
          const Real tau_0 = muInfBlood * gammaC *
            std::pow(0.5 * phi * (k0 - kInf), 2.0) / std::pow(oneMinusHalfKInfPhi, 4.0);
          const Real nu_inf = muInfBlood / std::pow(oneMinusHalfKInfPhi, 2.0);
          const Real lambda =
            gammaC * std::pow((1.0 - 0.5 * k0 * phi) / oneMinusHalfKInfPhi, 2.0);

          const Real sqrtTau0 = std::sqrt(tau_0);
          const Real sqrtNuInfLambda = std::sqrt(nu_inf * lambda);

          const Real q = (sqrtTau0 - sqrtNuInfLambda) /
            std::max(sqrtTau0 + sqrtNuInfLambda, SolverConfig::sqrtStressFloor);
          const Real alpha = (sqrtTau0 + sqrtNuInfLambda) /
            std::max(std::sqrt(tauW), SolverConfig::sqrtStressFloor);

          Real P[8];
          {
            const Real q2 = q * q;
            const Real q3 = q2 * q;
            const Real q4 = q3 * q;
            const Real q5 = q4 * q;
            const Real q6 = q5 * q;
            const Real q7 = q6 * q;

            P[0] = -(1.0 / 7.0) * (q + 8.0);
            P[1] = -(1.0 / 42.0) * (13.0 * q2 - 8.0 * q - 7.0);
            P[2] = -(1.0 / 210.0) * (143.0 * q3 - 88.0 * q2 - 113.0 * q + 48.0);
            P[3] = -(1.0 / 840.0) *
              (1287.0 * q4 - 792.0 * q3 - 1342.0 * q2 + 632.0 * q + 175.0);
            P[4] = -(1.0 / 840.0) *
              (3003.0 * q5 - 1848.0 * q4 - 3894.0 * q3 + 1944.0 * q2 + 1011.0 * q -
                256.0);
            P[5] = -(1.0 / 1680.0) *
              (15015.0 * q6 - 9240.0 * q5 - 23331.0 * q4 + 12096.0 * q3 + 9081.0 * q2 -
                3179.0 * q - 525.0);
            P[6] = -(1.0 / 1680.0) *
              (45045.0 * q7 - 27720.0 * q6 - 82005.0 * q5 + 43680.0 * q4 + 42819.0 * q3 -
                17304.0 * q2 - 5619.0 * q + 1024.0);
            P[7] = -(1.0 / 16.0) * std::pow(1.0 - q, 2.0) * (1.0 + q) *
              (429.0 * q5 + 165.0 * q4 - 330.0 * q3 - 90.0 * q2 + 45.0 * q + 5.0);
          }

          Real F = 0.0, dFdAlpha = 0.0;

          if (alpha > 1.0)
          {
            const Real common = (2.0 / 9.0) * std::pow(1.0 - q, 2.0) * (1.0 + q);
            F = 0.5 * (0.25 * std::pow(1.0 - q, 2.0) + common / alpha);
            dFdAlpha = 0.5 * (-common / (alpha * alpha));
          }
          else
          {
            const Real a = std::max(alpha, SolverConfig::alphaFloor);
            const Real a2 = a * a;
            const Real a7 = a2 * a2 * a2 * a;
            const Real a8 = a7 * a;

            Real S = 0.0, derS = 0.0;
            Real aPow = a;
            for (int i = 0; i < 7; ++i)
            {
              S += aPow * P[i];
              derS += (i + 1) * (aPow / a) * P[i];
              aPow *= a;
            }

            const Real T = std::max(0.0, 1.0 - 2.0 * a * q + a2);
            const Real sqrtT = std::sqrt(T);

            const Real safeDenom = std::max(1.0 - q, SolverConfig::oneMinusQFloor);
            const Real argLog = (1.0 - a * q + sqrtT) / (a * safeDenom);
            const Real logT =
              (argLog <= SolverConfig::logArgumentFloor) ? 0.0 : std::log(argLog);

            const Real bracket = 1.0 - (8.0 / 7.0) * a * (1.0 + q) + (4.0 / 3.0) * a2 -
              a8 * P[6] + (1.0 + S) * sqrtT + a8 * P[7] * logT;
            F = 0.5 * bracket;

            constexpr Real eps = SolverConfig::shapeDerivativeFloor;
            const Real dSqrtT = (a - q) / std::max(sqrtT, eps);
            const Real dLogT =
              ((dSqrtT - q) / std::max(1.0 - a * q + sqrtT, eps)) - (1.0 / a);

            Real dBracket = -(8.0 / 7.0) * (1.0 + q) + (8.0 / 3.0) * a - 8.0 * a7 * P[6];
            dBracket += (derS * sqrtT + (1.0 + S) * dSqrtT);
            dBracket += P[7] * (8.0 * a7 * logT + a8 * dLogT);

            dFdAlpha = 0.5 * dBracket;
          }

          const Real constPart = std::pow(oneMinusHalfKInfPhi, 2.0) / (4.0 * muPl);
          const Real IQ = std::pow(tauW, 4.0) * constPart * F;

          const Real geomFactor =
            (8.0 * std::numbers::pi_v<Real> * std::pow(L, 3.0)) / std::pow(adp, 3.0);
          const Real qAbs = geomFactor * IQ;

          const Real dqAbs = (qAbs / adp) *
            (1.0 - 0.5 * alpha * dFdAlpha / std::max(F, SolverConfig::flowShapeFloor));

          if (!std::isfinite(qAbs) || !std::isfinite(dqAbs) || dqAbs <= 0.0)
            return {dp / fallbackResistance, 1.0 / fallbackResistance};

          return {sgn * qAbs, dqAbs};
        }
    };

    /// @brief Cross non-Newtonian branch-flow law.
    struct Cross
    {
      /**
       * @brief Evaluates flow and derivative with respect to pressure drop.
       * @tparam Input Model input type.
       * @param dp Pressure drop.
       * @param L Branch length.
       * @param radius Branch radius.
       * @param fallbackResistance Linear fallback resistance.
       * @param input Model input parameters.
       * @return Pair containing flow and derivative.
       */
      template <typename Input>
      static std::pair<Real, Real> flowLaw(
        Real dp, Real L, Real radius, Real fallbackResistance, const Input& input)
      {
        if (L <= 0.0 || radius <= 0.0)
          return {dp / fallbackResistance, 1.0 / fallbackResistance};

        // In the Cross law, input.n is the Cross transition exponent.
        const Real n = input.n;
        const Real delta = input.mu_0 - input.mu_Inf;
        return tubeFlow(
          dp, L, radius, input.mu_0, input.mu_Inf, [&](Real g) -> ShearViscosity {
            const Real x = std::pow(input.lambda * g, n);
            const Real excess = delta / (1.0 + x);
            return {input.mu_Inf + excess, -n * excess * x / (1.0 + x)};
          });
      }
    };

    /// @brief Carreau-Yasuda non-Newtonian branch-flow law.
    struct CarreauYasuda
    {
      /**
       * @brief Evaluates flow and derivative with respect to pressure drop.
       * @tparam Input Model input type.
       * @param dp Pressure drop.
       * @param L Branch length.
       * @param radius Branch radius.
       * @param fallbackResistance Linear fallback resistance.
       * @param input Model input parameters.
       * @return Pair containing flow and derivative.
       */
      template <typename Input>
      static std::pair<Real, Real> flowLaw(
        Real dp, Real L, Real radius, Real fallbackResistance, const Input& input)
      {
        if (L <= 0.0 || radius <= 0.0)
          return {dp / fallbackResistance, 1.0 / fallbackResistance};

        const Real n = input.n;
        const Real yasuda = input.yasuda;
        const Real delta = input.mu_0 - input.mu_Inf;
        return tubeFlow(
          dp, L, radius, input.mu_0, input.mu_Inf, [&](Real g) -> ShearViscosity {
            const Real x = std::pow(input.lambda * g, yasuda);
            const Real excess = delta * std::pow(1.0 + x, (n - 1.0) / yasuda);
            return {input.mu_Inf + excess, (n - 1.0) * excess * x / (1.0 + x)};
          });
      }
    };
  } // namespace Rheology

  /**
   * @brief Evaluates the Windkessel outflow and its pressure derivatives.
   *
   * The outflow is the positive part of the aortic flow rate
   * @f$ Q_{ar}^+ = \max(0, K_{ar}(p_{v,\text{mid}} - p_{ar,\text{mid}})) @f$.
   *
   * @tparam Input Model input parameter type.
   */
  template <class Input, typename RheologyModel = Rheology::CarreauYasuda>
  class WindkesselOutflowEvaluator
  {
    public:
      /**
       * @brief Constructs an evaluator from model input parameters.
       * @param input Model input parameters.
       */
      explicit WindkesselOutflowEvaluator(const Input& input)
        : m_input(input)
      {}

      /**
       * @brief Evaluates Windkessel flows and derivatives into cached data.
       * @tparam EvalData Evaluation-data type.
       * @param data Evaluation data updated in place.
       */
      template <class EvalData>
      void evaluate(EvalData& data) const
      {
        using Scalar = decltype(data.y);

        const Scalar aorticFlowRate = m_input.Kar * (data.pvMid - data.parMid);
        data.windkesselOutflow =
          (aorticFlowRate > Scalar(0)) ? aorticFlowRate : Scalar(0);

        const Scalar valveDeriv = (aorticFlowRate > Scalar(0)) ? m_input.Kar : Scalar(0);
        data.dWindkesselOutflow_dPv = valveDeriv;
        data.dWindkesselOutflow_dPar = -valveDeriv;

        const auto [qp, dqp] = RheologyModel::flowLaw(data.parMid - data.pdMid,
          m_input.proximalLength, m_input.proximalRadius, m_input.Rp, m_input);

        const auto [qd, dqd] = RheologyModel::flowLaw(data.pSvMid - data.pdMid,
          m_input.distalLength, m_input.distalRadius, m_input.Rd, m_input);

        data.windkesselflowP = qp - data.windkesselOutflow;
        data.windkesselflowD = -qp - qd;

        data.dWindkesselflowP_dPar = dqp - data.dWindkesselOutflow_dPar;
        data.dWindkesselflowP_dPd = -dqp;
        data.dWindkesselflowD_dPar = -dqp;
        data.dWindkesselflowD_dPd = dqp + dqd;
      }

    private:
      const Input& m_input;
  };
} // namespace Rodin::Heart::CCMLC2014::Physics

#endif

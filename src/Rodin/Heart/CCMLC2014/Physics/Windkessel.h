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

    /**
     * @brief Quemada non-Newtonian branch-flow law.
     *
     * With @f$ x = \sqrt{\dot\gamma / \dot\gamma_c} @f$ the viscosity is
     * @f[
     *   \mu(\dot\gamma) = \mu_{pl} \left( 1 - \frac{k \phi}{2} \right)^{-2},
     *   \qquad
     *   k = \frac{k_0 + k_\infty x}{1 + x},
     * @f]
     * where @f$ \mu_{pl} @f$ is the viscosity of the plasma. The factor
     * @f$ (1 - k_\infty \phi / 2)^{-2} @f$ already raises it to that of blood at
     * high shear rate, so `mu_Inf` does not enter.
     */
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
        const Real phi = input.phi_quemada;
        const Real rest = 1.0 - 0.5 * input.k_0 * phi;
        const Real plateau = 1.0 - 0.5 * input.k_Inf * phi;

        // The viscosity is finite at every shear rate only below the packing
        // limit of both coefficients.
        if (L <= 0.0 || radius <= 0.0 || input.gamma_c <= 0.0 ||
          input.mu_plasma <= 0.0 || rest <= 0.0 || plateau <= 0.0)
          return {dp / fallbackResistance, 1.0 / fallbackResistance};

        const Real k0 = input.k_0;
        const Real kInf = input.k_Inf;
        const Real muPlasma = input.mu_plasma;
        return tubeFlow(dp, L, radius, muPlasma / (rest * rest),
          muPlasma / (plateau * plateau), [&](Real g) -> ShearViscosity {
            const Real x = std::sqrt(g / input.gamma_c);
            const Real s = 1.0 - 0.5 * phi * (k0 + kInf * x) / (1.0 + x);
            const Real mu = muPlasma / (s * s);
            return {mu, 0.5 * mu * phi * (kInf - k0) * x / (s * (1.0 + x) * (1.0 + x))};
          });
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

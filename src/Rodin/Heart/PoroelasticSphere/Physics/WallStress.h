/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallStress.h
 * @brief Skeletal stress, incompressibility multiplier and pressure law of the
 * reduced poroelastic shell.
 *
 * The skeletal nominal stresses collect the passive, viscous and active parts,
 * @f[
 *   P_{M,R} = P^{pas}_{M,R} + \eta \lambda_r^2 \dot\lambda_r, \qquad
 *   P_{M,\theta} = P^{pas}_{M,\theta} + \eta \lambda_\theta^2 \dot\lambda_\theta
 *     + \tfrac12 \sigma_{1D} \lambda_\theta,
 * @f]
 * (viscous @f$ \mathbf S^v = \eta \dot{\mathbf E} @f$; active in-plane average
 * of the CCMLC2014 fiber stress). The radial-stress closure
 * @f$ \bar\sigma_{rr} = -p_v/2 @f$ fixes the multiplier and the shell
 * equilibrium gives the pressure law:
 * @f[
 *   \bar\lambda = -\frac{p_v}{2} - \frac{P_{M,R}}{\lambda_\theta^2}, \qquad
 *   \bar P_{\theta\theta} = P_{M,\theta} + \bar\lambda \lambda_r \lambda_\theta, \qquad
 *   p_v = \frac{2 h_0}{R_0 \lambda_\theta^2} \bar P_{\theta\theta}.
 * @f]
 */
#ifndef RODIN_HEART_POROELASTICSPHERE_PHYSICS_WALLSTRESS_H
#define RODIN_HEART_POROELASTICSPHERE_PHYSICS_WALLSTRESS_H

#include <cmath>

namespace Rodin::Heart::PoroelasticSphere::Physics
{
  /**
   * @brief Evaluates the skeletal stresses, @f$ \bar\lambda @f$ and the shell
   * pressure law with their derivatives with respect to
   * @f$ (y, \bar\Phi, p_v, e_c) @f$.
   *
   * @tparam PassiveLaw Functor type returning the radial Piola components.
   * @tparam Input Model input parameter type.
   */
  template <class PassiveLaw, class Input>
  class WallStressEvaluator
  {
    public:
      /**
       * @brief Construct with model input parameters.
       * @param[in] input Model parameters.
       */
      explicit WallStressEvaluator(const Input& input)
        : m_input(input)
      {}

      /**
       * @brief Evaluate stresses, multiplier and wall pressure.
       *
       * Requires the kinematics and the active stress in @p data.
       *
       * @tparam EvalData Evaluation data structure type.
       * @param[in,out] data Evaluation data.
       */
      template <class EvalData>
      void evaluate(EvalData& data) const
      {
        using Scalar = decltype(data.y);
        const Scalar eta = m_input.eta;
        const Scalar lt = data.lt;
        const Scalar lr = data.lr;
        const Scalar lt2 = lt * lt;
        const Scalar lt3 = lt2 * lt;

        const Scalar sigma = data.active.activeStressOneDimensional;
        const Scalar sigma_y = data.active.partialActiveStressWrtDisplacement;
        const Scalar sigma_ec = data.active.partialActiveStressWrtFiberDeformation;

        PassiveLaw passiveLaw;
        const auto pas = passiveLaw(m_input.passiveEnergy, lr, lt);

        // Radial skeletal stress (passive + viscous).
        data.PMR = pas.PRR + eta * lr * lr * data.lrDot;
        data.dPMRDY = pas.dPRR_dlr * data.dLrDY + pas.dPRR_dlt * data.dLtDY +
          eta * (Scalar(2) * lr * data.dLrDY * data.lrDot + lr * lr * data.dLrDotDY);
        data.dPMRDPhi = pas.dPRR_dlr * data.dLrDPhi +
          eta * (Scalar(2) * lr * data.dLrDPhi * data.lrDot + lr * lr * data.dLrDotDPhi);

        // Tangential skeletal stress (passive + viscous + active).
        data.PMt = pas.Ptt + eta * lt2 * data.ltDot + Scalar(0.5) * sigma * lt;
        data.dPMtDY = pas.dPtt_dlr * data.dLrDY + pas.dPtt_dlt * data.dLtDY +
          eta * (Scalar(2) * lt * data.dLtDY * data.ltDot + lt2 * data.dLtDotDY) +
          Scalar(0.5) * (sigma_y * lt + sigma * data.dLtDY);
        data.dPMtDPhi = pas.dPtt_dlr * data.dLrDPhi;
        data.dPMtDEc = Scalar(0.5) * sigma_ec * lt;

        // Multiplier from the radial-stress closure sigma_rr = -p_v / 2.
        data.lambdaBar = -Scalar(0.5) * data.pv - data.PMR / lt2;
        data.dLambdaBar_dy =
          -(data.dPMRDY / lt2 - Scalar(2) * data.PMR * data.dLtDY / lt3);
        data.dLambdaBar_dphi = -data.dPMRDPhi / lt2;
        data.dLambdaBar_dpv = -Scalar(0.5);
        data.dLambdaBar_dec = Scalar(0);

        // Total tangential nominal stress and shell pressure law.
        const Scalar Ptt = data.PMt + data.lambdaBar * lr * lt;
        const Scalar dPttDY = data.dPMtDY + data.dLambdaBar_dy * lr * lt +
          data.lambdaBar * (data.dLrDY * lt + lr * data.dLtDY);
        const Scalar dPttDPhi = data.dPMtDPhi + data.dLambdaBar_dphi * lr * lt +
          data.lambdaBar * data.dLrDPhi * lt;
        const Scalar dPttDPv = data.dLambdaBar_dpv * lr * lt;
        const Scalar dPttDEc = data.dPMtDEc;
        data.Ptt = Ptt;

        const Scalar c = Scalar(2) * m_input.d0 / m_input.R0;
        data.wallPressure = c * Ptt / lt2;
        data.dWallPressure_dy = c * (dPttDY / lt2 - Scalar(2) * Ptt * data.dLtDY / lt3);
        data.dWallPressure_dphi = c * dPttDPhi / lt2;
        data.dWallPressure_dpv = c * dPttDPv / lt2;
        data.dWallPressure_dec = c * dPttDEc / lt2;
      }

    private:
      const Input& m_input;
  };
}

#endif

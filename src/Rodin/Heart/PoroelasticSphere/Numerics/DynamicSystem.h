/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DynamicSystem.h
 * @brief Residual and analytic Jacobian assembly for the 0D poroelastic
 * sphere.
 *
 * The unknowns are solved as one global Newton system:
 * @f[
 *   (y, \Phi, p_v, p_{ar}, p_d, e_c, k_c, \tau_c, w).
 * @f]
 * The wall is quasi-static: the shell pressure law
 * @f$ p_v = 2 h_0 \bar P_{\theta\theta} / (R_0 \bar\lambda_\theta^2) @f$, with the
 * multiplier eliminated by the radial-stress closure, is an algebraic
 * equation in @f$ y @f$. The blood-volume balance
 * @f$ V_{w0}\dot{\bar\Phi} = Q_{ar} - Q_{ven} @f$ is the differential equation
 * of the porosity. The active, valve and Windkessel equations are those of
 * CCMLC2014 on the same implicit time grid. The lumped supply
 * @f$ \gamma_{ar}(p_{ar} - \tilde p) @f$ is drawn from the proximal Windkessel
 * compartment so that blood is conserved. An external coronary model (a 3D
 * tree coupled in a staggered way) enters through two lagged sources:
 * @f$ Q_{ar}^{ext}(t) @f$ drawn from the proximal node and the supply
 * @f$ Q_{\Phi}^{ext}(t) @f$ delivered to the myocardium; both are data at
 * @f$ t_{n+1} @f$. The latter also sets the effective pore shear rate.
 */
#ifndef RODIN_HEART_POROELASTICSPHERE_NUMERICS_DYNAMICSYSTEM_H
#define RODIN_HEART_POROELASTICSPHERE_NUMERICS_DYNAMICSYSTEM_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

#include "Rodin/Heart/CCMLC2014/Numerics/ResidualScales.h"
#include "Rodin/Heart/CCMLC2014/Numerics/TimeIntegration.h"
#include "Rodin/Heart/CCMLC2014/Physics/ActiveRates.h"
#include "Rodin/Heart/CCMLC2014/Physics/Windkessel.h"
#include "Rodin/Heart/PoroelasticSphere/Model/State.h"
#include "Rodin/Heart/PoroelasticSphere/Physics/Kinematics.h"
#include "Rodin/Heart/PoroelasticSphere/Physics/Perfusion.h"
#include "Rodin/Heart/PoroelasticSphere/Physics/WallStress.h"

namespace Rodin::Heart::PoroelasticSphere::Numerics
{
  using CCMLC2014::Numerics::timeDerivative;
  using CCMLC2014::Physics::activeStretch;
  using CCMLC2014::Physics::evaluateActiveRates;

  /**
   * @brief Assembles the coupled full-state residual and exact tangent.
   *
   * @tparam PassiveLaw Passive stress operator type (radial Piola components).
   * @tparam Input Model input parameter type.
   */
  template <class PassiveLaw, class Input>
  class DynamicSystem
  {
    public:
      /**
       * @brief Construct the dynamic system assembler.
       * @param[in] input Model parameters.
       */
      explicit DynamicSystem(const Input& input)
        : m_input(input),
          m_kinematics(input),
          m_wall(input),
          m_perfusion(input)
      {}

      /**
       * @brief Build intermediate evaluation data from candidate unknowns.
       * @param[in] candidateUnknowns Trial values in solver order.
       * @param[in] currentState State at the start of the step.
       * @param[in] previousState State one step earlier.
       * @param[in] tnp1 Time at the end of the step.
       * @param[in] dt Step length.
       * @param[out] evalData Intermediate values for the residual and Jacobian.
       */
      template <class DenseVector, class StateType, class EvalData>
      void buildEvalData(const DenseVector& candidateUnknowns,
        const StateType& currentState, const StateType& previousState,
        typename DenseVector::Scalar tnp1, typename DenseVector::Scalar dt,
        EvalData& evalData) const
      {
        evalData.sn = currentState;
        evalData.snm1 = previousState;

        evalData.tnp1 = tnp1;
        evalData.dt = dt;

        evalData.y = candidateUnknowns[Model::RadialDisplacement];
        evalData.phi = candidateUnknowns[Model::Porosity];
        evalData.pv = candidateUnknowns[Model::VentricularPressure];
        evalData.par = candidateUnknowns[Model::ArterialPressure];
        evalData.pd = candidateUnknowns[Model::DistalPressure];
        evalData.ec = candidateUnknowns[Model::FiberDeformation];
        evalData.kc = candidateUnknowns[Model::ActiveStiffness];
        evalData.tauc = candidateUnknowns[Model::ActiveStress];
        evalData.w = candidateUnknowns[Model::LoadDependentRelaxation];

        evalData.pAtCur = m_input.pAt(tnp1);
        evalData.pSvMid = m_input.pSv(tnp1);
        evalData.externalArterialOutflow = m_input.qArterialExternal(tnp1);
        evalData.externalPerfusionInflow = m_input.qPerfusionExternal(tnp1);

        evaluateKinematicsAndStresses(evalData);
        evaluateActiveDiagnostics(evalData);
        evaluateValveDiagnostics(evalData);
      }

      /**
       * @brief Evaluate the coupled 0D residual vector.
       * @param[in] evalData Trial state and its derived quantities.
       * @param[out] residualVector Residual in solver order.
       */
      template <class DenseVector, class EvalData>
      void evaluateResidual(const EvalData& evalData, DenseVector& residualVector) const
      {
        using Scalar = typename DenseVector::Scalar;
        residualVector.resize(Model::NumberOfVariables);
        residualVector.setZero();

        const auto tc = getTimeCoefficients(evalData);
        const Scalar pvDot =
          timeDerivative(evalData.pv, evalData.sn.pv, evalData.snm1.pv, tc);
        const Scalar parDot =
          timeDerivative(evalData.par, evalData.sn.par, evalData.snm1.par, tc);
        const Scalar pdDot =
          timeDerivative(evalData.pd, evalData.sn.pd, evalData.snm1.pd, tc);
        const Scalar ecDot =
          timeDerivative(evalData.ec, evalData.sn.ec, evalData.snm1.ec, tc);
        const Scalar kcDot =
          timeDerivative(evalData.kc, evalData.sn.kc, evalData.snm1.kc, tc);
        const Scalar taucDot =
          timeDerivative(evalData.tauc, evalData.sn.tauc, evalData.snm1.tauc, tc);
        const Scalar wDot =
          timeDerivative(evalData.w, evalData.sn.w, evalData.snm1.w, tc);

        // Shell equilibrium: 2 h0 P_tt / (R0 lt^2) - p_v = 0.
        residualVector[Model::RadialDisplacement] = evalData.wallPressure - evalData.pv;

        // Blood-volume balance: V_w0 dPhi/dt = Q_ar - Q_ven.
        residualVector[Model::Porosity] =
          evalData.phiDot - evalData.netPerfusion / evalData.Vw0;

        // Cavity: V_cav = 4 pi (R0 + y)^3 / 3.
        residualVector[Model::VentricularPressure] = m_input.cavityCapacity * pvDot +
          evalData.cavityFluxCur +
          Scalar(4) * std::numbers::pi_v<Scalar> * evalData.radius * evalData.radius *
            evalData.yDot;

        residualVector[Model::ArterialPressure] = m_input.Cp * parDot +
          evalData.windkesselflowP + evalData.perfusionLumped +
          evalData.externalArterialOutflow;

        residualVector[Model::DistalPressure] =
          m_input.Cd * pdDot + evalData.windkesselflowD;

        {
          const Scalar h = activeStretch(evalData.ec);
          const Scalar h3 = h * h * h;
          residualVector[Model::FiberDeformation] =
            (evalData.tauc + m_input.mu * ecDot) * h3 -
            m_input.Es * (evalData.strain1D - evalData.ec) *
              (Scalar(1) + Scalar(2) * evalData.strain1D);
        }

        const auto active = evaluateActiveRates(m_input, evalData, ecDot);
        residualVector[Model::ActiveStiffness] = kcDot + active.rate * evalData.kc -
          active.recruitment * m_input.k0 * active.uPositive;

        residualVector[Model::ActiveStress] = taucDot - evalData.kc * ecDot -
          active.recruitment * m_input.sigma0 * active.uPositive +
          active.rate * evalData.tauc;

        if (m_input.alphaR <= std::numeric_limits<Scalar>::epsilon())
        {
          residualVector[Model::LoadDependentRelaxation] =
            evalData.w - m_input.m0(evalData.ec);
        }
        else
        {
          residualVector[Model::LoadDependentRelaxation] =
            wDot - (m_input.m0(evalData.ec) - evalData.w) / m_input.alphaR;
        }
      }

      /**
       * @brief Assemble the exact Jacobian of the coupled residual.
       * @param[in] evalData Trial state and its derived quantities.
       * @param[out] jacobianMatrix Derivatives of the coupled residual.
       * @param[in] dt Step length retained for compatibility with the stepper. The coefficients use evalData.
       */
      template <class DenseMatrix, class EvalData>
      void evaluateJacobian(const EvalData& evalData, DenseMatrix& jacobianMatrix,
        [[maybe_unused]] typename DenseMatrix::Scalar dt) const
      {
        using Scalar = typename DenseMatrix::Scalar;
        jacobianMatrix.resize(Model::NumberOfVariables, Model::NumberOfVariables);
        jacobianMatrix.setZero();

        const auto tc = getTimeCoefficients(evalData);
        const Scalar a0 = tc.current;

        const Scalar dEdy = evalData.diffGreen;
        const Scalar F = Scalar(1) + Scalar(2) * evalData.strain1D;

        // Shell equilibrium.
        jacobianMatrix(Model::RadialDisplacement, Model::RadialDisplacement) =
          evalData.dWallPressure_dy;
        jacobianMatrix(Model::RadialDisplacement, Model::Porosity) =
          evalData.dWallPressure_dphi;
        jacobianMatrix(Model::RadialDisplacement, Model::VentricularPressure) =
          evalData.dWallPressure_dpv - Scalar(1);
        jacobianMatrix(Model::RadialDisplacement, Model::FiberDeformation) =
          evalData.dWallPressure_dec;

        // Blood-volume balance.
        const Scalar iV = Scalar(1) / evalData.Vw0;
        jacobianMatrix(Model::Porosity, Model::RadialDisplacement) =
          -iV * evalData.dNet_dy;
        jacobianMatrix(Model::Porosity, Model::Porosity) = a0 - iV * evalData.dNet_dphi;
        jacobianMatrix(Model::Porosity, Model::VentricularPressure) =
          -iV * evalData.dNet_dpv;
        jacobianMatrix(Model::Porosity, Model::ArterialPressure) =
          -iV * evalData.dNet_dpar;
        jacobianMatrix(Model::Porosity, Model::FiberDeformation) =
          -iV * evalData.dNet_dec;

        // Cavity pressure balance.
        jacobianMatrix(Model::VentricularPressure, Model::RadialDisplacement) =
          Scalar(4) * std::numbers::pi_v<Scalar> * evalData.radius *
          (Scalar(2) * evalData.yDot + evalData.radius * a0);

        jacobianMatrix(Model::VentricularPressure, Model::VentricularPressure) =
          m_input.cavityCapacity * a0 + evalData.dCavityFluxCur_dPv;

        jacobianMatrix(Model::VentricularPressure, Model::ArterialPressure) =
          evalData.dCavityFluxCur_dPar;

        // Proximal Windkessel balance (lumped supply drawn from it).
        const Scalar gAr = m_input.gammaAr;
        jacobianMatrix(Model::ArterialPressure, Model::VentricularPressure) =
          -evalData.dWindkesselOutflow_dPv - gAr * evalData.dPf_dpv;

        jacobianMatrix(Model::ArterialPressure, Model::ArterialPressure) +=
          m_input.Cp * a0 + evalData.dWindkesselflowP_dPar + gAr;

        jacobianMatrix(Model::ArterialPressure, Model::DistalPressure) +=
          evalData.dWindkesselflowP_dPd;

        jacobianMatrix(Model::ArterialPressure, Model::RadialDisplacement) =
          -gAr * evalData.dPf_dy;
        jacobianMatrix(Model::ArterialPressure, Model::Porosity) =
          -gAr * evalData.dPf_dphi;
        jacobianMatrix(Model::ArterialPressure, Model::FiberDeformation) =
          -gAr * evalData.dPf_dec;

        // --- Row: DistalPressure ---
        jacobianMatrix(Model::DistalPressure, Model::ArterialPressure) +=
          evalData.dWindkesselflowD_dPar;

        jacobianMatrix(Model::DistalPressure, Model::DistalPressure) +=
          m_input.Cd * a0 + evalData.dWindkesselflowD_dPd;

        // Fiber-deformation equilibrium.
        const Scalar ecDot =
          timeDerivative(evalData.ec, evalData.sn.ec, evalData.snm1.ec, tc);
        const Scalar h = activeStretch(evalData.ec);
        const Scalar h2 = h * h;
        const Scalar h3 = h2 * h;
        const Scalar activeRateStress = evalData.tauc + m_input.mu * ecDot;

        jacobianMatrix(Model::FiberDeformation, Model::RadialDisplacement) =
          -m_input.Es * dEdy * (F + Scalar(2) * (evalData.strain1D - evalData.ec));

        jacobianMatrix(Model::FiberDeformation, Model::FiberDeformation) =
          m_input.mu * a0 * h3 + Scalar(6) * activeRateStress * h2 + m_input.Es * F;

        jacobianMatrix(Model::FiberDeformation, Model::ActiveStress) = h3;

        const auto active = evaluateActiveRates(m_input, evalData, ecDot);
        const Scalar dRateDec = active.dRateDEcDot * a0;
        const Scalar dn0Dec = active.dRecruitmentDEc;

        // Active stiffness evolution.
        jacobianMatrix(Model::ActiveStiffness, Model::FiberDeformation) =
          evalData.kc * dRateDec - dn0Dec * m_input.k0 * active.uPositive;

        jacobianMatrix(Model::ActiveStiffness, Model::ActiveStiffness) = a0 + active.rate;

        jacobianMatrix(Model::ActiveStiffness, Model::LoadDependentRelaxation) =
          evalData.kc * active.uNegative;

        // Active stress evolution.
        jacobianMatrix(Model::ActiveStress, Model::FiberDeformation) = -evalData.kc * a0 -
          dn0Dec * m_input.sigma0 * active.uPositive + evalData.tauc * dRateDec;

        jacobianMatrix(Model::ActiveStress, Model::ActiveStiffness) = -ecDot;

        jacobianMatrix(Model::ActiveStress, Model::ActiveStress) = a0 + active.rate;

        jacobianMatrix(Model::ActiveStress, Model::LoadDependentRelaxation) =
          evalData.tauc * active.uNegative;

        // Load-dependent relaxation.
        if (m_input.alphaR <= std::numeric_limits<Scalar>::epsilon())
        {
          jacobianMatrix(Model::LoadDependentRelaxation, Model::FiberDeformation) =
            -m_input.dm0(evalData.ec);
          jacobianMatrix(Model::LoadDependentRelaxation, Model::LoadDependentRelaxation) =
            Scalar(1);
        }
        else
        {
          jacobianMatrix(Model::LoadDependentRelaxation, Model::FiberDeformation) =
            -m_input.dm0(evalData.ec) / m_input.alphaR;
          jacobianMatrix(Model::LoadDependentRelaxation, Model::LoadDependentRelaxation) =
            a0 + Scalar(1) / m_input.alphaR;
        }
      }

      /**
       * @brief Characteristic magnitude of each residual row.
       *
       * Completes CCMLC2014::Numerics::evaluateSharedResidualScales with the
       * shell equilibrium (storage pressure scale) and the blood-volume
       * balance (reference porosity over one step).
       *
       * @param dt Time-step size.
       * @param scales Output scales, strictly positive.
       */
      template <class DenseVector>
      void evaluateResidualScales(
        typename DenseVector::Scalar dt, DenseVector& scales) const
      {
        using Scalar = typename DenseVector::Scalar;
        scales.resize(Model::NumberOfVariables);
        scales[Model::RadialDisplacement] = m_input.storagePressureScale;
        scales[Model::Porosity] =
          (m_input.phi0 > Scalar(0) ? m_input.phi0 : Scalar(1)) / dt;
        CCMLC2014::Numerics::evaluateSharedResidualScales<Model::Variable>(
          m_input, m_input.storagePressureScale, dt, scales);
      }

    private:
      /**
       * @param[in] data Trial state and time history.
       * @return Differentiation coefficients for the current step.
       */
      template <class EvalData>
      auto getTimeCoefficients(const EvalData& data) const
      {
        return CCMLC2014::Numerics::getTimeCoefficients(
          m_input.timeScheme, data.sn.t, data.snm1.t, data.dt);
      }

      /// @param[in,out] data Trial state receiving stretches and wall stresses.
      template <class EvalData>
      void evaluateKinematicsAndStresses(EvalData& data) const
      {
        using Scalar = decltype(data.y);
        const auto tc = getTimeCoefficients(data);
        data.a0 = tc.current;
        data.yDot = timeDerivative(data.y, data.sn.y, data.snm1.y, tc);
        data.phiDot = timeDerivative(data.phi, data.sn.phi, data.snm1.phi, tc);
        data.pvMid = data.pv;
        data.parMid = data.par;
        data.pdMid = data.pd;

        m_kinematics.evaluate(data);

        // Series-element fiber stress of the single contractile unit,
        // evaluated at the hoop strain.
        const Scalar h = activeStretch(data.ec);
        const Scalar h2 = h * h;
        const Scalar h3 = h2 * h;
        data.active.activeStressOneDimensional =
          m_input.Es / h2 * (data.strain1D - data.ec);
        data.active.partialActiveStressWrtDisplacement = m_input.Es / h2 * data.diffGreen;
        data.active.partialActiveStressWrtFiberDeformation =
          m_input.Es * (-Scalar(1) / h2 - Scalar(4) * (data.strain1D - data.ec) / h3);

        m_wall.evaluate(data);
        m_perfusion.evaluate(data);
      }

      /// @param[in,out] data Trial state receiving active contraction rates.
      template <class EvalData>
      void evaluateActiveDiagnostics(EvalData& data) const
      {
        using Scalar = decltype(data.y);
        const auto tc = getTimeCoefficients(data);
        const Scalar ecDot = timeDerivative(data.ec, data.sn.ec, data.snm1.ec, tc);
        const auto active = evaluateActiveRates(m_input, data, ecDot);

        data.active.activationDrive = m_input.u(data.tnp1);
        data.active.activationDrivePositivePart = active.uPositive;
        data.active.activationDriveNegativePart = active.uNegative;
        data.active.relaxationTarget = m_input.m0(data.ec);
        data.active.relaxationDrive = active.rate;
        data.active.recruitmentFraction = active.recruitment;
      }

      /// @param[in,out] data Trial state receiving valve flows and derivatives.
      template <class EvalData>
      void evaluateValveDiagnostics(EvalData& data) const
      {
        using Scalar = decltype(data.y);

        const bool mitralOpenCurrent = data.pv <= data.pAtCur;
        const bool bothClosedCurrent = data.pAtCur <= data.pv && data.pv <= data.par;

        if (mitralOpenCurrent)
        {
          data.cavityFluxCur = m_input.Kat * (data.pv - data.pAtCur);
          data.dCavityFluxCur_dPv = m_input.Kat;
          data.dCavityFluxCur_dPar = Scalar(0);
        }
        else if (bothClosedCurrent)
        {
          data.cavityFluxCur = m_input.Kp * (data.pv - data.pAtCur);
          data.dCavityFluxCur_dPv = m_input.Kp;
          data.dCavityFluxCur_dPar = Scalar(0);
        }
        else
        {
          data.cavityFluxCur =
            m_input.Kar * (data.pv - data.par) + m_input.Kp * (data.par - data.pAtCur);
          data.dCavityFluxCur_dPv = m_input.Kar;
          data.dCavityFluxCur_dPar = -m_input.Kar + m_input.Kp;
        }

        using namespace CCMLC2014::Physics;
        if (m_input.windkesselRheology == Model::WindkesselRheology::CarreauYasuda)
        {
          WindkesselOutflowEvaluator<Input, Rheology::CarreauYasuda> windkessel(m_input);
          windkessel.evaluate(data);
        }
        else if (m_input.windkesselRheology == Model::WindkesselRheology::Cross)
        {
          WindkesselOutflowEvaluator<Input, Rheology::Cross> windkessel(m_input);
          windkessel.evaluate(data);
        }
        else if (m_input.windkesselRheology == Model::WindkesselRheology::PowerLaw)
        {
          WindkesselOutflowEvaluator<Input, Rheology::PowerLaw> windkessel(m_input);
          windkessel.evaluate(data);
        }
        else if (m_input.windkesselRheology == Model::WindkesselRheology::Quemada)
        {
          WindkesselOutflowEvaluator<Input, Rheology::Quemada> windkessel(m_input);
          windkessel.evaluate(data);
        }
        else
        {
          WindkesselOutflowEvaluator<Input, Rheology::Newtonian> windkessel(m_input);
          windkessel.evaluate(data);
        }
      }

      const Input& m_input;
      Physics::WallKinematics<Input> m_kinematics;
      Physics::WallStressEvaluator<PassiveLaw, Input> m_wall;
      Physics::PerfusionEvaluator<Input> m_perfusion;
  };
}

#endif

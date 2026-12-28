/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArterialLesion2D_viscous_logarithmic_implicit.cpp
 * @brief The lesion of PlaneArtery.h in a channel.
 *
 * The channel is not the axisymmetric pipe, which needs the hoop components of the
 * strain and of psi and the weight r in the integrals. In the plane the same profile
 * reduces the width by 1 - sqrt(1 - S), and not the area by S. The reference viscosity
 * is eta_s + eta_p, and the fluid enters relaxed, psi = 0.
 *
 * Run (from the build directory):
 *   python3 ../copos/solvers/arteries/cpu/make_lesion_mesh.py S75 0.35 \
 *     ../resources/examples/viscoelastic_fluids/S75_planar_coarse.mesh
 *   mpirun -n 4 ./copos/bin/ArterialLesion2D_viscous_logarithmic_implicit \
 *     -al_re 300 -al_wo 4 -al_amplitude 0.5 -al_wi 1
 *
 * Options: those of PlaneArtery.h.
 */
#include "PlaneArtery.h"

#include <stdexcept>

#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/DistributedProgram.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  /// @brief Pulsatile flow of an sPTT fluid through a lesion of a channel.
  class ArterialLesion2DViscousLogImplicit final : public PlaneArtery
  {
    public:
      explicit ArterialLesion2DViscousLogImplicit(const Context::MPI& context)
        : PlaneArtery(context, "ArterialLesion2D_viscous_logarithmic_implicit",
            "S75_planar_coarse.mesh"),
          m_flow(m_u, m_p, m_psi, m_v, m_q, m_chi),
          m_flowKSP(m_flow)
      {
        const auto& ob = m_cfg.oldroydB;
        if (!(ob.etaP > 0.0))
          throw std::invalid_argument(
            "eta_p must be positive. With a small eta_p the fluid is Newtonian, with the "
            "viscosity eta_s.");
        setScales(ob.etaS + ob.etaP, m_cfg.diameter);
        m_inflow.setFluid(
          m_cfg.rho, ob.etaS, ob.etaP, m_model.lambda, m_omega, 0.5 * m_cfg.diameter);
      }

    private:
      using FlowProblemType = Problem<LinearSystemType, VectorTrialFunctionType,
        ScalarTrialFunctionType, VectorTrialFunctionType, VectorTestFunctionType,
        ScalarTestFunctionType, VectorTestFunctionType>;

      PulsatileInflow& getInflow() override
      {
        return m_inflow;
      }

      Section getSection(Attribute label) override
      {
        const Real length = m_boundary.measure(label);
        return {length,
          m_boundary.integrate(Dot(m_u.getSolution(), BoundaryNormal(m_mesh)), label),
          m_boundary.integrate(m_p.getSolution(), label) / length};
      }

      Real getSolventViscosity(const Point&) const override
      {
        return m_cfg.oldroydB.etaS;
      }

      Real getPTTFactor(const Point& p) const override
      {
        // The third eigenvalue of exp(psi) is one.
        return logPTTFactor(
          m_model, planarExp(unpack(m_psiHistory.getLast().getValue(p))).trace() + 1.0);
      }

      /// @return The velocity that convects a step: the last ones, extrapolated.
      const VectorGridFunctionType& getTransport() const
      {
        return m_uHistory.getExtrapolation();
      }

      /// @return The law of psi, at the Newton iterate.
      auto getLaw() const
      {
        return LogConformation(m_psiIt, m_uIt, m_model, m_revision);
      }

      void setupFlow() override
      {
        const auto normal = BoundaryNormal(m_mesh);
        const Real rho = m_cfg.rho;
        const Real dt = m_dt;
        const Real dtM = m_scheme.getMassStep();
        const Real s = m_modulus;
        const auto law = getLaw();

        const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
        const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
        const auto& a = getTransport();
        const auto convU = Mult(Jacobian(m_u), a);
        const auto streamV = Mult(Jacobian(m_v), a);
        const auto X = tensor(m_chi);
        const auto divX = divergence(m_chi);
        const auto advectionX = advection(m_chi, a);
        const auto I =
          MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

        // Momentum. Newton takes exp(psi) = exp(psi^k) + Dexp[psi - psi^k].
        m_flow += (rho / dtM) * Integral(m_u, m_v);
        m_flow -= (rho / dtM) * Integral(m_uHistory.getHistory(), m_v);
        m_flow += rho * Integral(Dot(convU, m_v));
        m_flow += 0.5 * rho * Integral(Div(a) * Dot(m_u, m_v));
        m_flow += 2.0 * m_cfg.oldroydB.etaS * Integral(symU, symV);
        m_flow += s * Integral(law.dexp(m_psi), symV);
        m_flow += s * Integral(law.exp() - law.dexp(m_psiIt), symV);
        m_flow -= s * Integral(I, symV);
        m_flow -= Integral(m_p, Div(m_v));

        // Continuity.
        m_flow += Integral(Div(m_u), m_q);
        m_flow += m_cfg.pressurePenalty * Integral(m_p, m_q);

        // psi, linearised at (psi^k, u^k): the terms in psi, in u and the known ones.
        m_flow += Integral(
          (1.0 / dtM) * tensor(m_psi) + law.jacobianN(m_psi) + advection(m_psi, m_uIt),
          X);
        m_flow += Integral(advection(m_psiIt, m_u) + law.velocityMap(m_u), X);
        m_flow += Integral(law.N() - law.jacobianN(m_psiIt) - law.velocityMap(m_uIt) -
            (1.0 / dtM) * tensor(m_psiHistory.getHistory()) - advection(m_psiIt, m_uIt),
          X);

        // S1, the momentum. The equation of psi is twice that of the stress, hence the
        // factor of the terms of div sigma.
        const SubscaleFunction subscale(m_subscale, 2);
        m_flow += rho * rho * Integral(m_tauK * convU, streamV);
        m_flow -= rho * rho *
          Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), streamV);
        m_flow += m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q));
        m_flow -=
          m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q));
        const Real stressDiv = 2.0 * m_cfg.stressDivScale;
        m_flow += stressDiv * s * Integral(m_alpha1 * law.divExpDerivative(m_psi), divX);
        m_flow -= stressDiv * s * Integral(m_alpha1 * law.divExpKnown(), divX);
        m_flow -= stressDiv * Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divX);

        // S2, the continuity.
        m_flow += Integral(m_alpha2 * Div(m_u), Div(m_v));
        m_flow -= Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v));

        // S3, the strain and the advection of psi.
        m_flow += Integral(m_alpha3 * symU, symV);
        m_flow -= Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV);
        const Real weight =
          getAdvectionWeight(m_cfg.oldroydB.etaP, m_model.lambda, m_model.lambda0);
        m_flow += weight * Integral(m_alpha3 * advection(m_psi, a), advectionX);
        m_flow -=
          weight * Integral(Sqrt(m_alpha3) * tensor(m_piAdvPsi.get()), advectionX);

        const auto& [inlet, outlet, lesion, wall] = m_cfg.labels;
        m_flow += m_cfg.outletPressure * BoundaryIntegral(Dot(m_v, normal)).over(outlet);
        m_flow +=
          BoundaryIntegral(0.5 * rho * entering(a, normal) * Dot(m_u, m_v)).over(outlet);
        m_flow += DirichletBC(m_u, getInletVelocity()).on(inlet);
        m_flow += DirichletBC(m_u, Zero(size_t(2))).on(m_wallSet);
        if (m_cfg.inletConformation)
          m_flow += DirichletBC(m_psi, Zero(size_t(3))).on(inlet);

        m_xdmf.add("logConformation", m_psi.getSolution());
        m_xdmf.add("elasticStress", m_sigma);
        m_wallShear.setStress(m_cfg.oldroydB.etaS, m_sigma);
      }

      bool solveFlow() override
      {
        updateParameters(getTransport());
        m_uIt.setData(getTransport().getData());
        m_psiIt.setData(m_psiHistory.getExtrapolation().getData());
        ++m_revision;
        if (!solveNewton(
              m_flow, m_flowKSP, {{&m_psi.getSolution().getData(), &m_psiIt.getData()}}))
          return false;
        advanceSubscales();
        m_uHistory.advance(m_uIt, m_scheme);
        m_psiHistory.advance(m_psiIt, m_scheme);
        updateStress();
        return true;
      }

      /// @brief Hands the subscales of the step to the next one, before its
      ///        convecting velocity moves.
      void advanceSubscales()
      {
        const auto convection = Mult(Jacobian(m_uIt), getTransport());
        m_subscale.advance(
          m_mesh, convection - m_piConv.get(),
          [this](
            Index cell) { return m_cfg.rho * m_tauK[m_ch.getGlobalIndex({2, cell}, 0)]; },
          m_dt);
        m_piConv.project(Mult(Jacobian(m_uIt), m_uIt));
        m_piDiv.project(Sqrt(m_alpha2) * Div(m_uIt));
        m_piGradP.project(Sqrt(m_alphaP) * Grad(m_p.getSolution()));
        m_piDivSigma.project(Sqrt(m_alpha1) * (m_modulus * getLaw().divExp(m_psiIt)));
        m_piEps.project(
          Sqrt(m_alpha3) * voigt(0.5 * (Jacobian(m_uIt) + Transpose(Jacobian(m_uIt)))));
        m_piAdvPsi.project(Sqrt(m_alpha3) * Mult(Jacobian(m_psiIt), getTransport()));
      }

      PulsatileChannelInflow m_inflow;
      FlowProblemType m_flow;
      Rodin::Solver::KSP m_flowKSP;
  };
}

int main(int argc, char** argv)
{
  using Rodin::Examples::ViscoelasticFluids::ArterialLesion2DViscousLogImplicit;
  return Copos::Run::runSolver<ArterialLesion2DViscousLogImplicit>(argc, argv);
}

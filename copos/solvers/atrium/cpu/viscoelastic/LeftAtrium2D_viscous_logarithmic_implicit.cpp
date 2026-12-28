/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous_logarithmic_implicit.cpp
 * @brief The plane atrium in the log-conformation, with the equation of psi itself
 *        and Newton iterations (Knechtges, JNNFM 2015).
 *
 * The equation of LeftAtrium2D_viscous_logarithmic, divided by lambda/(2 lambda0) and
 * taken through the inverse of Dexp, becomes
 *
 *   d psi/dt + (u.grad) psi = Dexp^{-1}[L exp(psi) + exp(psi) L^T
 *       - 2 (1 - lambda0/lambda) eps(u)] - (f/lambda) (I - exp(-psi)).
 *
 * The stretch is bounded by |grad u| whatever psi is, and the relaxation is bounded
 * and monotone. So implicit Euler has no change of sign for 2 |grad u| dt > 1, and it
 * has one in the equation of exp(psi), where besides a fixed point only contracts for
 * dt |grad u| < 1. The corners between the veins and the wall exceed both limits.
 *
 * Dexp^{-1} comes from the eigenvalues of psi, as Dexp, without a special case for two
 * equal ones. The derivatives in psi are exact (LogConformation.h), the dependence on
 * grad u is linear, and the advection is linearised as
 * u^k.grad psi + u.grad psi^k - u^k.grad psi^k. An increment of psi above
 * -la2d_newton_max_step is scaled down to it.
 *
 * The stabilization is that of the other solvers with two changes. For a small psi
 * this equation is twice that of sigma, so the subscale of div sigma has a factor 2.
 * The term of S3 for the advection acts on psi, with the weight 2 k^2 (eta_p/lambda0)
 * alpha3 that it has for sigma ~ (eta_p/lambda0) psi, k = lambda/(2 eta_p); the term
 * of the stretch, which has no sign, is left out, as in the term by term form of
 * Castillo and Codina (2016).
 *
 * The equation is hyperbolic in psi and needs a value where blood enters. That blood
 * is relaxed: + int max(-u^n.n, 0) psi : chi over the veins and the mitral orifice
 * imposes psi = 0 there, and adds nothing where blood leaves.
 *
 * Run (from the build directory, with the mesh of LeftAtrium2D):
 *   mpirun -n 4 ./copos/bin/LeftAtrium2D_viscous_logarithmic_implicit -la2d_dt 1e-3
 *
 * Options: those of LogarithmicPlaneAtrium.h, and with the same prefix
 *
 *   newton_max_step      largest increment of psi in an iteration
 *   inlet_conformation   whether the blood that enters is relaxed; without it the
 *                        value of psi there is left free
 *   time_order           1, 2 or 3: backward differences of that order. BDF3 is not
 *                        stable for an undamped oscillation: see BackwardDifferences.h
 *   bdf2_extrapolate     projections of the subscales that an order above 1 extrapolates,
 *                        as a sum of Copos::Flow::SplitTerm. The default is 8, that of
 *                        eps(u). In a flow from rest the viscosity of the solvent pays
 *                        for its sum if beta >= 1/9, but not in each step
 */
#include "LogarithmicPlaneAtrium.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/DistributedProgram.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow::Planar;

  /// @brief Plane atrium with sPTT blood, in psi.
  class LeftAtrium2DViscousLogImplicit final : public LogarithmicPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscousLogImplicit(const Context::MPI& context)
        : LogarithmicPlaneAtrium(context, "LeftAtrium2D_viscous_logarithmic_implicit", 6,
            1.0e-6, readTimeScheme()),
          m_advectionWeight(Copos::Flow::getAdvectionWeight(
            m_fluid.etaP, m_fluid.lambda, m_model.lambda0)),
          m_piAdvection(m_tauh, "la2d_proj_", getOrder(Copos::Flow::SplitAdvection))
      {
        m_maxStep = 2.0;
        Copos::Run::readOption("-la2d_newton_max_step", m_maxStep);
        Copos::Run::readOption("-la2d_inlet_conformation", m_relaxedInflow);
      }

    private:
      /// @return The scheme that the command line asks for.
      static TimeScheme readTimeScheme()
      {
        TimeScheme time;
        Copos::Run::readOption("-la2d_time_order", time.order, 1,
          Copos::Run::BackwardDifferences::MaximumOrder);
        Copos::Run::readOption("-la2d_bdf2_extrapolate", time.extrapolated);
        return time;
      }

      void addConstitutiveEquation() override
      {
        const Real dt = m_scheme.getMassStep();
        const auto& a = getTransport();
        const auto X = tensor(m_chi);

        // With N the right hand side at (psi^k, u^k), with the opposite sign, JN its
        // derivative in psi and G(v) its linear dependence on the velocity,
        //   (psi - psi^n)/dt + u^k.grad psi + u.grad psi^k - u^k.grad psi^k
        //     + N + JN[psi - psi^k] + G(u) - G(u^k) = 0.
        m_flow += Integral(
          (1.0 / dt) * tensor(m_tau) + m_law.jacobianN(m_tau) + advection(m_tau, m_uIt),
          X);
        m_flow += Integral(advection(m_psi, m_u) + m_law.velocityMap(m_u), X);
        m_flow += Integral(m_law.N() - m_law.jacobianN(m_psi) - m_law.velocityMap(m_uIt) -
            (1.0 / dt) * tensor(m_tauHistory.getHistory()) - advection(m_psi, m_uIt),
          X);

        // S1, the stress, with the exact derivative of div exp(psi)
        const Real scale = 2.0 * m_stressDivScale;
        const auto divX = divergence(m_chi);
        m_flow +=
          scale * m_modulus * Integral(m_alpha1 * m_law.divExpDerivative(m_tau), divX);
        m_flow -= scale * m_modulus * Integral(m_alpha1 * m_law.divExpKnown(), divX);
        m_flow -= scale * Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divX);

        // S3, the advection of psi
        const auto advectionX = advection(m_chi, a);
        m_flow +=
          m_advectionWeight * Integral(m_alpha3 * advection(m_tau, a), advectionX);
        m_flow -= m_advectionWeight *
          Integral(Sqrt(m_alpha3) * tensor(m_piAdvection.get()), advectionX);

        if (m_relaxedInflow)
        {
          auto openings = m_inletSet;
          openings.insert(m_cfg.labels.outlet);
          const auto inflow = Copos::Flow::entering(a, BoundaryNormal(m_mesh));
          m_flow += BoundaryIntegral(inflow * tensor(m_tau), X).over(openings);
        }
      }

      void projectStressTerms() override
      {
        LogarithmicPlaneAtrium::projectStressTerms();
        m_piAdvection.project(Sqrt(m_alpha3) * Mult(Jacobian(m_psi), getTransport()));
      }

      Real m_advectionWeight; ///< Of alpha3 in the subscale of the advection.
      bool m_relaxedInflow = true;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piAdvection;
  };
}

int main(int argc, char** argv)
{
  return Copos::Run::runSolver<Rodin::Examples::Heart::LeftAtrium2DViscousLogImplicit>(
    argc, argv);
}

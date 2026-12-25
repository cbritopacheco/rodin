/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous_logarithmic_implicit.h
 * @brief LeftAtrium2D_viscous_logarithmic with the constitutive equation
 *        written in the log-conformation variable itself and solved by Newton
 *        (Knechtges, JNNFM 2015, fully-implicit log-conformation), instead of
 *        the exp(psi) form of Castillo et al. linearised by Picard.
 *
 * Same fluid, sigma = (eta_p/lambda0)(exp(psi) - I), sPTT factor f, same mesh,
 * data, P1 spaces, BDF1 everywhere and lagged split-OSS stabilisation. The
 * constitutive equation (21) of the exp form, divided by lambda/(2 lambda0)
 * and pulled through Dexp^{-1}, becomes
 *
 *   d psi/dt + (u.grad) psi = Dexp_psi^{-1}[L exp(psi) + exp(psi) L^T
 *       - 2 (1 - lambda0/lambda) eps(u)] - (f(psi)/lambda) (I - exp(-psi)),
 *
 * with Dexp_psi^{-1}[exp(psi) - I] = I - exp(-psi) exactly. Exponential growth
 * of the conformation is linear growth of psi here (the stretch term is
 * bounded by |grad u|, whatever psi is), and the relaxation I - exp(-psi) is
 * bounded and monotone: implicit Euler on this equation has no sign change at
 * 2 |grad u| dt > 1, unlike an implicit stretch in the exp form, and a Picard
 * fixed point on the exp form only contracts for dt |grad u| < 1, which the
 * ostium/wall junctions violate at peak inflow.
 *
 * Dexp^{-1} comes from the same eigen-decomposition as Dexp (1/F_ij instead of
 * F_ij), so there is no lambda_1 = lambda_2 special case as in the Fattal-
 * Kupferman decomposition. Newton: the pointwise nonlinear map
 * N(psi; L) = -Dexp^{-1}[...] + (f/lambda)(I - exp(-psi)) is differentiated in
 * psi in closed form (Copos/Flow/LogConformation.h); its dependence on grad u
 * is linear and kept exact and implicit, and the advection is linearised as
 * u^k.grad psi + u.grad psi^k - u^k.grad psi^k. Momentum sees exp(psi) ~
 * exp(psi^k) + Dexp[psi - psi^k] as before. The iteration stops on the relative
 * psi increment; a step above newtonMaxStep in max norm is scaled down to it.
 *
 * Stabilisation: S1 and S2 as before; the constitutive equation is now the psi
 * equation, which is 2x the sigma equation of the exp form in the linear
 * regime (psi/lambda0 - 2 eps(u) against psi/(2 lambda0) - eps(u)), so the
 * terms tested with chi carry that factor. The S3 convective pair acts on psi,
 * alpha_psi <P^perp[u.grad psi], u.grad chi> with alpha_psi = 2 k^2 s alpha3,
 * the weight the sigma pair had for sigma ~ s psi; the indefinite stretch pair
 * is dropped (the term-by-term form of Castillo & Codina 2016 does the same).
 * The psi equation is hyperbolic in psi and needs a value where blood enters. That
 * blood is relaxed: + int_G max(-u^n.n, 0) psi:chi on the veins and on the mitral
 * orifice imposes psi = 0 there, and adds nothing where blood leaves.
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <petscvec.h>

#include <Rodin/Alert.h>

#include "ViscoelasticPlaneAtrium.h"
#include "Copos/Run/GhostedVector.h"
#include "Copos/Flow/PlanarLogConformation.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin;
  using namespace Rodin::Math;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;
  using Copos::Run::axpy;

  class LeftAtrium2DViscousLogImplicit final : public ViscoelasticPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscousLogImplicit(const Context::MPI& context);

    private:
      void setupFlow() override;
      bool solveFlow() override;
      void projectStressTerms() override;
      std::vector<Diagnostic> getDiagnostics() const override;
      Real getRelaxationFactor(const Point& p) const override;
      Real lambda0() const;
      void updateConformation();
      Real pttFactor(Real traceExp) const;

      Real m_lambda0Factor = 1.0;
      Real m_lambda0Min = 0.0;
      Real m_epsilon = 0.1;
      int m_iterations = 6;
      Real m_tolerance = 1.0e-6;
      Real m_maxStep = 2.0;
      bool m_relaxedInflow = true;
      CellGridFunctionType m_alphaPsi;
      VectorTrialFunctionType m_psi;
      VectorTestFunctionType m_chi;
      VectorGridFunctionType m_psiOld;
      VectorGridFunctionType m_uIt;
      VectorGridFunctionType m_psiIt;
      VectorGridFunctionType m_sigma;
      LogRevision m_psiRevision;
      OrthogonalProjection<VectorFESType> m_piAdvPsi;
      int m_conformationIts = 0;
      Real m_psiIncrement = 0.0;
      Real m_stress = 0.0;
      FlowProblemType m_flow;
      Solver::KSP m_flowKSP;
  };

  LeftAtrium2DViscousLogImplicit::LeftAtrium2DViscousLogImplicit(
    const Context::MPI& context)
    : ViscoelasticPlaneAtrium(context, "LeftAtrium2D_viscous_logarithmic_implicit"),
      m_alphaPsi(m_ch),
      m_psi(m_tauh),
      m_chi(m_tauh),
      m_psiOld(m_tauh),
      m_uIt(m_vh),
      m_psiIt(m_tauh),
      m_sigma(m_tauh),
      m_piAdvPsi(m_tauh, "la2d_proj_"),
      m_flow(m_u, m_p, m_psi, m_v, m_q, m_chi),
      m_flowKSP(m_flow)
  {
    using Copos::Run::readOption;
    readOption("-la2d_lambda0_factor", m_lambda0Factor);
    readOption("-la2d_lambda0_min", m_lambda0Min);
    readOption("-la2d_ptt_epsilon", m_epsilon, 0);
    readOption("-la2d_conformation_its", m_iterations, 1);
    readOption("-la2d_conformation_tol", m_tolerance, 0);
    readOption("-la2d_newton_max_step", m_maxStep, 0);
    readOption("-la2d_inlet_conformation", m_relaxedInflow);
  }

  Real LeftAtrium2DViscousLogImplicit::lambda0() const
  {
    const Real l0 = std::max(m_lambda0Factor * m_fluid.lambda, m_lambda0Min);
    if (!(l0 > 0.0))
      throw std::runtime_error("lambda0 = max(k lambda, lambda0_min) must be positive.");
    return l0;
  }

  Real LeftAtrium2DViscousLogImplicit::pttFactor(Real traceExp) const
  {
    const auto& ob = m_fluid;
    if (m_epsilon == 0.0)
      return 1.0;
    return 1.0 + m_epsilon * (ob.lambda / lambda0()) * (traceExp - 2.0);
  }

  Real LeftAtrium2DViscousLogImplicit::getRelaxationFactor(const Point& p) const
  {
    return pttFactor(planarExp(unpack(m_psiOld.getValue(p))).trace());
  }

  void LeftAtrium2DViscousLogImplicit::updateConformation()
  {
    // Nodal (P1 interpolation), from psi^k; output and wall traction only.
    const Real s = m_fluid.etaP / lambda0();
    const auto field = [](auto f) { return VectorFunction(size_t(3), f); };

    m_sigma.project(field([&](const Point& p) -> Math::SpatialVector<Real> {
      return pack(
        s * (planarExp(unpack(m_psiIt.getValue(p))) - Eigen::Matrix2d::Identity()));
    }));
  }

  void LeftAtrium2DViscousLogImplicit::setupFlow()
  {
    const size_t dim = m_mesh.getSpaceDimension();
    const auto normal = BoundaryNormal(m_mesh);
    const Real rho = m_cfg.rho;
    const Real dt = m_cfg.dt;
    const auto& ob = m_fluid;
    const Real etaS = ob.etaS;
    const Real l0 = lambda0();
    const Real s = ob.etaP / l0;                  // sigma = s (exp(psi) - I)
    /// The psi equation is 2x the sigma equation of the exp form (header).
    const Real chiScale = 2.0;
    const LogModel model{ob.lambda, l0, m_epsilon, 2.0 * (1.0 - l0 / ob.lambda)};

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));

    const auto convU = Mult(Jacobian(m_u), m_uOld);
    const auto temam = Div(m_uOld) * Dot(m_u, m_v);

    const auto streamV = Mult(Jacobian(m_v), m_uOld);  // (grad v) u^n
    const Copos::Flow::SubscaleFunction subscale(m_subscale, dim);
    const auto X = tensor(m_chi);
    const auto I = MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

    // Everything pointwise is at (psi^k, u^k), the Newton linearisation point.
    const LogConformation law(m_psiIt, m_uIt, model, m_psiRevision);

    // Momentum: exp(psi) ~ exp(psi^k) + Dexp[psi - psi^k] = T + C, all at psi^k.
    const auto T = law.dexp(m_psi);
    const auto C = law.exp() - law.dexp(m_psiIt);

    // psi equation, Newton about (psi^k, u^k):
    //   (psi - psi^n)/dt + u^k.grad psi + u.grad psi^k - u^k.grad psi^k
    //   + N + JN[psi - psi^k] + Gu(u) - Gu(u^k) = 0,
    // N = -Dexp^{-1}[L^k T + T L^kT - c eps^k] + (f/lambda)(I - exp(-psi^k)),
    // Gu(v) = -Dexp^{-1}[L(v) T + T L(v)^T - c eps(v)].
    const auto known = law.N() - law.jacobianN(m_psiIt) - law.velocityMap(m_uIt) -
      (1.0 / dt) * tensor(m_psiOld) - advection(m_psiIt, m_uIt);

    m_flow =
      // ---- Momentum, Eq. (19), sigma = s (exp(psi) - I) ----------------------
        (rho / dt) * Integral(m_u, m_v) - (rho / dt) * Integral(m_uOld, m_v)
      + rho * Integral(Dot(convU, m_v)) + 0.5 * rho * Integral(temam)
      + 2.0 * etaS * Integral(symU, symV)
      + s * Integral(T, symV) + s * Integral(C, symV) - s * Integral(I, symV)
      - Integral(m_p, Div(m_v))

      // ---- Continuity, Eq. (20) -------------------------------------------
      + Integral(Div(m_u), m_q) + m_cfg.pressurePenalty * Integral(m_p, m_q)

      // ---- Constitutive, psi form, BDF1, Newton --------------------------------
      + Integral((1.0 / dt) * tensor(m_psi) + law.jacobianN(m_psi)             // psi
          + advection(m_psi, m_uIt), X)                            //   u^k . grad psi
      + Integral(advection(m_psiIt, m_u) + law.velocityMap(m_u), X)             // u
      + Integral(known, X)                                         // known

      // ---- S1, momentum (Eqs. 52, 74) -------------------------------------
      + rho * rho * Integral(m_tauK * convU, streamV) -
      rho * rho * Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), streamV) +
      m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q)) -
      m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q)) +
      chiScale * m_stressDivScale * s *
        Integral(m_alpha1 * law.divExpDerivative(m_psi), divergence(m_chi)) -
      chiScale * m_stressDivScale * s *
        Integral(m_alpha1 * law.divExpKnown(), divergence(m_chi)) -
      chiScale * m_stressDivScale *
        Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi))

      // ---- S2, continuity (Eq. 53) ----------------------------------------
      + Integral(m_alpha2 * Div(m_u), Div(m_v)) -
      Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v))

      // ---- S3: u-psi compatibility, and the psi advection (header) ----------
      + Integral(m_alpha3 * symU, symV) -
      Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV) +
      Integral(m_alphaPsi * advection(m_psi, m_uOld), advection(m_chi, m_uOld)) -
      Integral(Sqrt(m_alphaPsi) * tensor(m_piAdvPsi.get()), advection(m_chi, m_uOld));

    addBoundaryConditions(m_flow);
    // The psi equation is hyperbolic in psi, so it needs a value only where blood
    // enters. That blood is relaxed: the flux |u.n| (psi - 0) imposes psi = 0.
    if (m_relaxedInflow)
    {
      auto openings = m_inletSet;
      openings.insert(m_cfg.labels.outlet);
      m_flow += BoundaryIntegral(Copos::Flow::entering(m_uOld, normal) * tensor(m_psi), X)
                  .over(openings);
    }
    m_psi.setName("logConformation");
    m_xdmf.add("logConformation", m_psi.getSolution());
    m_xdmf.add("elasticStress", m_sigma);
    m_wallShear.setStress(m_fluid.etaS, m_sigma);
  }

  bool LeftAtrium2DViscousLogImplicit::solveFlow()
  {
    updateParameters();
    const Real k = m_fluid.lambda / (2.0 * m_fluid.etaP);
    const Real s = m_fluid.etaP / lambda0();
    m_alphaPsi.project(RealFunction([this, k, s](const Point& p) {
      return 2.0 * k * k * s * m_stressScale * getAlpha3(p);
    }));
    // Newton about (u^k, psi^k), from (u^n, psi^n); every iteration
    // re-assembles everything and solves once.
    bool converged = false;
    PetscErrorCode ierr = PETSC_SUCCESS;
    ::Vec increment = PETSC_NULLPTR;
    ierr = VecDuplicate(m_psiIt.getData(), &increment);
    assert(ierr == PETSC_SUCCESS);
    ::Vec uIncrement = PETSC_NULLPTR;
    ierr = VecDuplicate(m_uIt.getData(), &uIncrement);
    assert(ierr == PETSC_SUCCESS);
    m_conformationIts = 0;
    m_uIt.setData(m_uOld.getData());
    for (int k = 0; k < m_iterations; ++k)
    {
      converged = solveOnce(m_flow, m_flowKSP);
      if (!converged)
        break;

      // psi^{k+1} = psi^k + omega dpsi, omega < 1 only to cap max|dpsi| at
      // newtonMaxStep; the increment is reported relative to max(1, |psi^k|).
      const ::Vec& solution = m_psi.getSolution().getData();
      ierr = VecWAXPY(increment, -1.0, m_psiIt.getData(), solution);
      assert(ierr == PETSC_SUCCESS);
      Real stepSize = 0.0;
      ierr = VecNorm(increment, NORM_INFINITY, &stepSize);
      assert(ierr == PETSC_SUCCESS);
      Real psiScale = 0.0;
      ierr = VecNorm(m_psiIt.getData(), NORM_INFINITY, &psiScale);
      assert(ierr == PETSC_SUCCESS);
      const Real omega =
        (std::isfinite(stepSize) && stepSize > m_maxStep) ? m_maxStep / stepSize : 1.0;
      m_psiIncrement = stepSize / std::max<Real>(1.0, psiScale);
      axpy(omega, increment, m_psiIt.getData());
      ierr = VecWAXPY(uIncrement, -1.0, m_uIt.getData(), m_u.getSolution().getData());
      assert(ierr == PETSC_SUCCESS);
      axpy(omega, uIncrement, m_uIt.getData());
      ++m_psiRevision;
      ++m_conformationIts;

      if (isRoot() && m_step < 3)
        Alert::Info() << "[flow] Newton " << m_conformationIts
                      << ": max|dpsi| = " << stepSize << (omega < 1.0 ? " (damped)" : "")
                      << Alert::Raise;
      if (!std::isfinite(m_psiIncrement) ||
        (omega == 1.0 && m_psiIncrement < m_tolerance))
        break;
    }
    ierr = VecDestroy(&increment);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDestroy(&uIncrement);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    // Only a real stall is worth a line.
    if (isRoot() && m_conformationIts >= m_iterations &&
      m_psiIncrement >= 100.0 * m_tolerance)
      Alert::Warning() << "[log] Newton stopped after " << m_conformationIts
                       << " iterations with max|dpsi| = " << m_psiIncrement << Alert::Raise;

    m_u.getSolution().setData(m_uIt.getData());
    advanceSubscales();

    // The accepted state is the (damped) iterate pair, so u and psi stay
    // consistent with each other.
    m_uOld.setData(m_uIt.getData());
    m_psiOld.setData(m_psiIt.getData());
    m_psi.getSolution().setData(m_psiIt.getData());
    ++m_psiRevision;
    updateConformation();

    m_stress = std::max(std::abs(m_sigma.max()), std::abs(m_sigma.min()));

    return converged;
  }

  void LeftAtrium2DViscousLogImplicit::projectStressTerms()
  {
    const auto& ob = m_fluid;
    const Real l0 = lambda0();
    const Real s = ob.etaP / l0;
    const LogModel model{ob.lambda, l0, m_epsilon, 2.0 * (1.0 - l0 / ob.lambda)};
    const LogConformation law(m_psiIt, m_uIt, model, m_psiRevision);
    m_piDivSigma.project(Sqrt(m_alpha1) * (s * law.divExp(m_psiIt)));
    m_piAdvPsi.project(Sqrt(m_alphaPsi) * Mult(Jacobian(m_psiIt), m_uOld));
  }

  std::vector<PlaneAtrium::Diagnostic>
  LeftAtrium2DViscousLogImplicit::getDiagnostics() const
  {
    return {{"maxSigma", m_stress}, {"iterations", Real(m_conformationIts)},
      {"dpsi", m_psiIncrement}};
  }
}

int main(int argc, char** argv)
{
  return Rodin::Examples::Heart::runPlaneAtrium<
    Rodin::Examples::Heart::LeftAtrium2DViscousLogImplicit>(argc, argv);
}

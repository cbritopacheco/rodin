/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous.h
 * @brief LeftAtrium2D with Oldroyd-B blood: the standard (not log-conformation)
 *        three-field problem of Castillo, Moreno, Baiges & Codina, "Stabilised
 *        variational multi-scale finite element formulations for viscoelastic
 *        fluids", Eqs. (1)-(4) and (16)-(18):
 *
 *   rho(du/dt + (u.grad)u) - div(2 eta_s eps(u) + sigma) + grad p = 0,
 *   div u = 0,
 *   sigma/(2 eta_p) - eps(u) + lambda/(2 eta_p)(dsigma/dt + (u.grad)sigma
 *                                              - L sigma - sigma L^T) = 0,
 *
 * L = grad u. Unknowns (u, p, sigma), equal order P1, one monolithic solve per
 * step: BDF1, u^n advects and stretches (Picard), stabilisation and
 * projections lagged one step (Sec. 7.1).
 *
 * sigma is symmetric and stored as a P1 vector field in Voigt order
 * (xx, xy, yy). It enters every form as the full tensor
 * E0 s_xx + E1 s_xy + E2 s_yy (see tensor() in the .cpp), so every pairing is
 * the Frobenius product sigma:chi. The Euclidean dot of the stored vectors
 * would weight s_xy half as much and break the cancellation between
 * (sigma, eps(v)) and (eps(u), chi).
 *
 * Stabilisation, split OSS (Eqs. 51-54), with the alphas (P0) set in
 * updateParameters() from the fields of step n.
 * alpha P^perp[f] = sqrt(alpha) (sqrt(alpha) f - Pi_h[sqrt(alpha^n) f^n]): the
 * lagged projection (OrthogonalProjection) carries the parameter and the
 * convecting velocity of its own step, see projectSplitTerms(). The terms are:
 *   S1  momentum    rho^2 tau_K <(grad u)u^n - Pi - u'/dt, (grad v)u^n>  (dynamic)
 *                   + alpha1 <P^perp[grad p], grad q>   (replaces PSPG)
 *                   + alpha1 <P^perp[div sigma], div chi>
 *   S2  continuity  alpha2 <P^perp[div u], div v>
 *   S3  constitutive alpha3 [ <P^perp[eps(u)], eps(v)>
 *                   + k^2 <P^perp[(u.grad)sigma], (u.grad)chi>
 *                   - k^2 <P^perp[L sigma + sigma L^T], chi L + L^T chi> ],
 *                   k = lambda/(2 eta_p).
 *
 * Range of use: this formulation does not keep the conformation tensor
 * I + (lambda/eta_p) sigma positive definite, and a solution that loses it is
 * not one of an Oldroyd-B fluid. In a channel of half width H it happens for
 * lambda max|u|/H above 0.4 with 8 cells across and above 0.2 with 16, whatever
 * the time step; with 16 cells a faster flow then blows up. The run reports the
 * smallest eigenvalue and warns once. The logarithmic variants keep the tensor
 * positive by construction.
 *
 * Mesh, boundary data, coagulation kinetics and wall indices are those of
 * LeftAtrium2D.h; the wall traction now includes sigma n.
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

namespace Rodin::Examples::Heart
{
  using namespace Rodin;
  using namespace Rodin::Math;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  namespace
  {
    // ---- sigma in Voigt order (xx, xy, yy), 2D ---------------------------------
    // tensor() turns the stored vector into the full symmetric tensor, so every
    // pairing below is sigma:chi. The rest are the operators of the
    // constitutive equation; they take trial/test functions and finite element
    // fields alike, so a term and its projection share one definition.

    /// @brief E0 = e_x e_x, E1 = e_x e_y + e_y e_x, E2 = e_y e_y.
    MatrixFunction<Math::Matrix<Real>> voigtBasis(size_t k)
    {
      Math::Matrix<Real> E = Math::Matrix<Real>::Zero(2, 2);
      if (k == 0)
        E(0, 0) = 1;
      else if (k == 1)
        E(0, 1) = E(1, 0) = 1;
      else
        E(1, 1) = 1;
      return MatrixFunction(E);
    }

    /// @brief e_j. VectorFunction keeps a reference, hence the static storage.
    VectorFunction<Math::Vector<Real>> unit(size_t j)
    {
      static const Math::Vector<Real> e[2] = {
        Math::Vector<Real>::Unit(2, 0), Math::Vector<Real>::Unit(2, 1) };
      return VectorFunction(e[j]);
    }

    /// @brief sigma = E0 s_xx + E1 s_xy + E2 s_yy.
    template <class S>
    auto tensor(const S& s)
    {
      return voigtBasis(0) * Component(s, 0) + voigtBasis(1) * Component(s, 1) +
        voigtBasis(2) * Component(s, 2);
    }

    /// @brief The Voigt vector of a symmetric tensor function, for projections.
    template <class M>
    auto voigt(const M& m)
    {
      return VectorFunction{ Component(m, 0, 0), Component(m, 0, 1), Component(m, 1, 1) };
    }

    /// @brief (u . grad) sigma.
    template <class S, class U>
    auto advection(const S& s, const U& u)
    {
      return tensor(Mult(Jacobian(s), u));
    }

    /// @brief L t + t L^T, L = grad u (sigma . grad u + (grad u)^T . sigma in
    ///        Castillo et al.).
    template <class T, class U>
    auto stretch(const T& t, const U& u)
    {
      return Mult(Jacobian(u), t) + Mult(t, Transpose(Jacobian(u)));
    }

    /// @brief t L + L^T t, the adjoint of stretch() for the Frobenius product.
    template <class T, class U>
    auto adjointStretch(const T& t, const U& u)
    {
      return Mult(t, Jacobian(u)) + Mult(Transpose(Jacobian(u)), t);
    }

    /// @brief (div sigma)_i = d sigma_ij / d x_j.
    template <class S>
    auto divergence(const S& s)
    {
      const auto dx = Mult(Jacobian(s), unit(0));
      const auto dy = Mult(Jacobian(s), unit(1));
      return unit(0) * (Component(dx, 0) + Component(dy, 1)) +
        unit(1) * (Component(dx, 1) + Component(dy, 2));
    }
  }

  class LeftAtrium2DViscous final : public ViscoelasticPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscous(const Context::MPI& context);

    private:
      void setupFlow() override;
      bool solveFlow() override;
      void projectStressTerms() override;
      std::vector<Diagnostic> getDiagnostics() const override;

      VectorTrialFunctionType m_tau;
      VectorTestFunctionType m_chi;
      VectorGridFunctionType m_tauOld;
      ScalarGridFunctionType m_conformation;
      OrthogonalProjection<VectorFESType> m_piAdvTau;
      OrthogonalProjection<VectorFESType> m_piStretch;
      Real m_minConformation = 1.0;
      bool m_conformationLost = false;
      Real m_stress = 0.0;
      FlowProblemType m_flow;
      Solver::KSP m_flowKSP;
  };

  LeftAtrium2DViscous::LeftAtrium2DViscous(const Context::MPI& context)
    : ViscoelasticPlaneAtrium(context, "LeftAtrium2D_viscous"),
      m_tau(m_tauh),
      m_chi(m_tauh),
      m_tauOld(m_tauh),
      m_conformation(m_sh),
      m_piAdvTau(m_tauh, "la2d_proj_"),
      m_piStretch(m_tauh, "la2d_proj_"),
      m_flow(m_u, m_p, m_tau, m_v, m_q, m_chi),
      m_flowKSP(m_flow)
  {}

  void LeftAtrium2DViscous::setupFlow()
  {
    const size_t dim = m_mesh.getSpaceDimension();
    const Real rho = m_cfg.rho;
    const Real dt = m_cfg.dt;
    const Real etaS = m_fluid.etaS;
    const Real etaP = m_fluid.etaP;
    const Real k = m_fluid.lambda / (2.0 * etaP);

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));

    const auto convU = Mult(Jacobian(m_u), m_uOld);
    const auto temam = Div(m_uOld) * Dot(m_u, m_v);

    const auto streamV = Mult(Jacobian(m_v), m_uOld);  // (grad v) u^n
    const Copos::Flow::SubscaleFunction subscale(m_subscale, dim);
    const auto S = tensor(m_tau);
    const auto X = tensor(m_chi);

    m_flow =
      // ---- Momentum, Eq. (16) ---------------------------------------------
        (rho / dt) * Integral(m_u, m_v) - (rho / dt) * Integral(m_uOld, m_v)
      + rho * Integral(Dot(convU, m_v)) + 0.5 * rho * Integral(temam)
      + 2.0 * etaS * Integral(symU, symV)
      + Integral(S, symV)
      - Integral(m_p, Div(m_v))

      // ---- Continuity, Eq. (17) -------------------------------------------
      + Integral(Div(m_u), m_q) + m_cfg.pressurePenalty * Integral(m_p, m_q)

      // ---- Constitutive, Eq. (18): BDF1, advected and stretched by u^n -----
      + (1.0 / (2.0 * etaP) + k / dt) * Integral(S, X)
      - (k / dt) * Integral(tensor(m_tauOld), X)
      - Integral(symU, X)
      + k * Integral(advection(m_tau, m_uOld), X)
      - k * Integral(stretch(S, m_uOld), X)

      // ---- S1, momentum (Eq. 52) ------------------------------------------
      + rho * rho * Integral(m_tauK * convU, streamV) -
      rho * rho * Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), streamV) +
      m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q)) -
      m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q)) +
      m_stressDivScale * Integral(m_alpha1 * divergence(m_tau), divergence(m_chi)) -
      m_stressDivScale * Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi))

      // ---- S2, continuity (Eq. 53) ----------------------------------------
      + Integral(m_alpha2 * Div(m_u), Div(m_v)) -
      Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v))

      // ---- S3, constitutive (Eq. 54) --------------------------------------
      + Integral(m_alpha3 * symU, symV) -
      Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV) +
      k * k * Integral(m_alpha3 * advection(m_tau, m_uOld), advection(m_chi, m_uOld)) -
      k * k *
        Integral(Sqrt(m_alpha3) * tensor(m_piAdvTau.get()), advection(m_chi, m_uOld)) -
      k * k * Integral(m_alpha3 * stretch(S, m_uOld), adjointStretch(X, m_uOld)) +
      k * k *
        Integral(Sqrt(m_alpha3) * tensor(m_piStretch.get()), adjointStretch(X, m_uOld));
    addBoundaryConditions(m_flow);
    m_tau.setName("elasticStress");
    m_xdmf.add("elasticStress", m_tau.getSolution());
    m_wallShear.setStress(m_fluid.etaS, m_tau.getSolution());
  }

  bool LeftAtrium2DViscous::solveFlow()
  {
    updateParameters();
    const bool converged = solveOnce(m_flow, m_flowKSP);
    advanceSubscales();

    m_uOld.setData(m_u.getSolution().getData());
    m_tauOld.setData(m_tau.getSolution().getData());

    m_stress = std::max(std::abs(m_tauOld.max()), std::abs(m_tauOld.min()));

    const Real relaxation = m_fluid.lambda / m_fluid.etaP;
    m_conformation.project(RealFunction([this, relaxation](const Point& p) {
      const auto sigma = m_tauOld.getValue(p);
      const Real mean = 0.5 * (sigma(0) + sigma(2));
      const Real radius = std::hypot(0.5 * (sigma(0) - sigma(2)), sigma(1));
      return 1.0 + relaxation * (mean - radius);
    }));
    m_minConformation = m_conformation.min();
    if (isRoot() && !m_conformationLost && m_minConformation <= 0.0)
      Alert::Warning() << "[flow] the conformation tensor is no longer positive definite "
                          "at t = "
                       << m_t << " s: the stress is not that of an Oldroyd-B fluid from "
                       << "here on. Use LeftAtrium2D_viscous_logarithmic_implicit."
                       << Alert::Raise;
    m_conformationLost = m_conformationLost || m_minConformation <= 0.0;

    return converged;
  }

  void LeftAtrium2DViscous::projectStressTerms()
  {
    const auto& sigma = m_tau.getSolution();
    m_piDivSigma.project(Sqrt(m_alpha1) * divergence(sigma));
    // Tensors of degree one; voigt declares none, and the load would take one point.
    constexpr size_t LoadOrder = 2;
    m_piAdvTau.project(Sqrt(m_alpha3) * voigt(advection(sigma, m_uOld)), LoadOrder);
    m_piStretch.project(
      Sqrt(m_alpha3) * voigt(stretch(tensor(sigma), m_uOld)), LoadOrder);
  }

  std::vector<PlaneAtrium::Diagnostic> LeftAtrium2DViscous::getDiagnostics() const
  {
    return {{"maxSigma", m_stress}, {"minConformation", m_minConformation}};
  }
}

int main(int argc, char** argv)
{
  return Rodin::Examples::Heart::runPlaneAtrium<
    Rodin::Examples::Heart::LeftAtrium2DViscous>(argc, argv);
}

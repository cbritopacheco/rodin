/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous_logarithmic.h
 * @brief LeftAtrium2D_viscous in the log-conformation reformulation (LCR) of
 *        Castillo, Moreno, Baiges & Codina, Sec. 3.2, Eqs. (10)-(12), (19)-(21):
 *
 *   tau = lambda0 sigma/eta_p + I,  psi = log(tau),  lambda0 = max(k lambda, lambda0_min),
 *
 *   rho(du/dt + (u.grad)u) - (eta_p/lambda0) div exp(psi) - 2 eta_s div eps(u) + grad p = 0,
 *   div u = 0,
 *   f(psi) (exp(psi) - I)/(2 lambda0) - eps(u) + lambda/(2 lambda0) (d exp(psi)/dt
 *       + (u.grad) exp(psi) - L exp(psi) - exp(psi) L^T + 2 eps(u)) = 0,
 *
 * L = grad u. f is the simplified (xi = 0, upper-convected) linear
 * Phan-Thien-Tanner factor,
 *
 *   f(psi) = 1 + epsilon (lambda/lambda0) (tr exp(psi) - d),
 *
 * i.e. f = 1 + epsilon lambda tr(sigma)/eta_p; epsilon = 0 is Oldroyd-B.
 * Oldroyd-B has no bounded steady state where the velocity gradient has a
 * real eigenvalue above 1/(2 lambda) (8 1/s at lambda = 60 ms), and the
 * ostium/wall junctions sit at 40-80 1/s, so tau grows there without bound;
 * the PTT relaxation f/lambda grows with tr tau and caps it at about
 * 2 lambda |grad u|/epsilon. f is Picard-lagged at psi^k, which keeps the
 * step linear and only strengthens the relaxation. Only the formulation differs
 * from LeftAtrium2D_viscous: same mesh, data, P1 spaces, BDF1, lagged split-OSS
 * stabilisation (51)-(54) with sigma = (eta_p/lambda0)(exp(psi) - I), and the
 * test function chi is still a stress, as in the paper. The unknown is psi
 * (Voigt: xx, xy, yy).
 *
 * exp is treated semi-implicitly: linearised about psi^n (Sec. 7.2-7.3), with
 * the exact Frechet derivative (Daleckii-Krein), of which Eq. (75) is the
 * commuting approximation, and one linear solve per step:
 *
 *   exp(psi) ~ exp(psi^n) + Dexp_{psi^n}[psi - psi^n] = sum_j psi_j D_j + C,
 *   D_j = Dexp_{psi^n}[B_j],  C = exp(psi^n) - Dexp_{psi^n}[psi^n],
 *
 * B_j the Voigt basis tensors. exp and D_j are evaluated at the quadrature
 * points from the P1 field psi, as in the paper (nodal values, interpolated,
 * give a linearisation that is not the derivative of what is solved).
 * Derivatives of exp(psi) follow the chain rule, d exp(psi) = Dexp[d psi].
 * The products of u and exp(psi) in the Galerkin constitutive equation are
 * Picard-linearised: advection u^k . grad exp(psi) with psi unknown, stretching
 * grad u exp(psi^k) + exp(psi^k) grad u^T with u unknown, so that the elastic
 * response to the velocity stays implicit. The stabilisation terms are lagged
 * (Sec. 7.1).
 *
 * Picard iterations within the step (Sec. 7.3), from (u^n, psi^n), until
 * max|psi^{k+1} - psi^k| < tol or conformationIterations; a single one is the
 * semi-implicit scheme, O(dt^2) per step as BDF1. That scheme needs a Courant
 * number max|u| dt/h below 4: in a channel it blew up from 4.9 on, on three
 * meshes (benchmarks/README.md). The convective velocity of the momentum
 * equation and all stabilisation data stay at step n.
 *
 * The pressure is the physical one: the -I of sigma is kept, not absorbed.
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

    // ---- log-conformation ---------------------------------------------------

    /// @brief exp(psi) and D_j = Dexp_psi[B_j] for a symmetric 2x2 psi (Voigt),
    ///        by Daleckii-Krein: in the eigenbasis R of psi,
    ///        R^T Dexp[H] R = F o (R^T H R), F_ij = (e^li - e^lj)/(li - lj),
    ///        F_ii = e^li. Checked against finite differences of expm.
    struct MatrixExponential
    {
      Eigen::Matrix2d exp;
      std::array<Eigen::Matrix2d, 3> D;
    };

    template <class Voigt>
    MatrixExponential matrixExponential(const Voigt& v)
    {
      Eigen::Matrix2d psi;
      psi << v(0), v(1), v(1), v(2);
      const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(psi);
      const auto& l = eig.eigenvalues();
      const Eigen::Matrix2d& R = eig.eigenvectors();
      const Real e0 = std::exp(l(0)), e1 = std::exp(l(1)), d = l(1) - l(0);
      const Real f = std::abs(d) > 1e-12 ? e0 * std::expm1(d) / d : e0 * (1.0 + 0.5 * d);
      Eigen::Matrix2d F;
      F << e0, f, f, e1;

      MatrixExponential out;
      out.exp = R * Eigen::Vector2d(e0, e1).asDiagonal() * R.transpose();
      const std::array<Eigen::Matrix2d, 3> B = {
        (Eigen::Matrix2d() << 1, 0, 0, 0).finished(),
        (Eigen::Matrix2d() << 0, 1, 1, 0).finished(),
        (Eigen::Matrix2d() << 0, 0, 0, 1).finished() };
      for (size_t j = 0; j < 3; ++j)
        out.D[j] = R * F.cwiseProduct(R.transpose() * B[j] * R) * R.transpose();
      return out;
    }

    Math::SpatialVector<Real> pack(const Eigen::Matrix2d& m)
    {
      return Math::SpatialVector<Real>{{ m(0, 0), m(0, 1), m(1, 1) }};
    }

    /// @brief A 2x2 tensor field given by a callable, evaluated pointwise.
    template <class F>
    class PointwiseTensor final
      : public MatrixFunctionBase<Real, PointwiseTensor<F>>
    {
      public:
        using Parent = MatrixFunctionBase<Real, PointwiseTensor<F>>;

        explicit PointwiseTensor(F f) : m_f(std::move(f)) {}
        PointwiseTensor(const PointwiseTensor& other) : Parent(other), m_f(other.m_f) {}
        PointwiseTensor(PointwiseTensor&& other) : Parent(std::move(other)), m_f(std::move(other.m_f)) {}

        Math::Matrix<Real> getValue(const Point& p) const { return Math::Matrix<Real>(m_f(p)); }
        size_t getRows() const { return 2; }
        size_t getColumns() const { return 2; }
        /// Not a polynomial; quadratic is enough against P1 x P1.
        Optional<size_t> getOrder(const Geometry::Polytope&) const noexcept { return 2; }
        PointwiseTensor* copy() const noexcept override { return new PointwiseTensor(*this); }

      private:
        F m_f;
    };

    /// @brief matrixExponential(psi(x)), cached per quadrature point: the form
    ///        language evaluates a coefficient once per basis function, and
    ///        without the cache the eigen-decomposition dominates assembly.
    ///        Keyed by field, its revision (bumped on every change of psi),
    ///        cell and reference coordinates.
    template <class GF>
    const MatrixExponential& matrixExponentialAt(
      const GF& psi, std::uint64_t revision, const Point& p)
    {
      struct Entry
      {
        const void* field = nullptr;
        std::uint64_t revision = 0;
        Index cell = 0;
        Real r0 = 0, r1 = 0;
        MatrixExponential value;
      };
      thread_local std::array<Entry, 8> cache;
      thread_local size_t next = 0;

      const Index cell = p.getPolytope().getIndex();
      const auto& rc = p.getReferenceCoordinates();
      for (const auto& e : cache)
        if (e.field == &psi && e.revision == revision && e.cell == cell &&
            e.r0 == rc(0) && e.r1 == rc(1))
          return e.value;

      auto& e = cache[next];
      next = (next + 1) % cache.size();
      e = Entry{ &psi, revision, cell, rc(0), rc(1), matrixExponential(psi.getValue(p)) };
      return e.value;
    }

    /// @brief exp(psi(x)) of a P1 field psi, at the evaluation point.
    template <class GF>
    auto expOf(const GF& psi, const std::uint64_t& revision)
    {
      return PointwiseTensor([&psi, &revision](const Point& p) -> Eigen::Matrix2d {
        return matrixExponentialAt(psi, revision, p).exp; });
    }

    /// @brief Dexp_{psi(x)}[w] = sum_j w_j Dexp_{psi(x)}[B_j] for a Voigt w: psi
    ///        itself or a derivative of it (chain rule); trial, test or field.
    template <class GF, class W>
    auto dexp(const GF& psi, const std::uint64_t& revision, const W& w)
    {
      const auto D = [&psi, &revision](size_t j) {
        return PointwiseTensor([&psi, &revision, j](const Point& p) -> Eigen::Matrix2d {
          return matrixExponentialAt(psi, revision, p).D[j]; });
      };
      return D(0) * Component(w, 0) + D(1) * Component(w, 1) + D(2) * Component(w, 2);
    }

    /// @brief g(x) exp(psi(x)) for a pointwise scalar g (the PTT factor).
    template <class GF, class G>
    auto expOfScaled(const GF& psi, const std::uint64_t& revision, G g)
    {
      return PointwiseTensor([&psi, &revision, g](const Point& p) -> Eigen::Matrix2d {
        return g(p) * matrixExponentialAt(psi, revision, p).exp; });
    }

    /// @brief g(x) Dexp_{psi(x)}[w].
    template <class GF, class W, class G>
    auto dexpScaled(const GF& psi, const std::uint64_t& revision, const W& w, G g)
    {
      const auto D = [&psi, &revision, g](size_t j) {
        return PointwiseTensor([&psi, &revision, g, j](const Point& p) -> Eigen::Matrix2d {
          return g(p) * matrixExponentialAt(psi, revision, p).D[j]; });
      };
      return D(0) * Component(w, 0) + D(1) * Component(w, 1) + D(2) * Component(w, 2);
    }

    /// @brief g(x) I.
    template <class G>
    auto scaledIdentity(G g)
    {
      return PointwiseTensor([g](const Point& p) -> Eigen::Matrix2d {
        return g(p) * Eigen::Matrix2d::Identity(); });
    }
  }

  class LeftAtrium2DViscousLog final : public ViscoelasticPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscousLog(const Context::MPI& context);

    private:
      void setupFlow() override;
      bool solveFlow() override;
      void projectStressTerms() override;
      std::vector<Diagnostic> getDiagnostics() const override;
      Real getRelaxationFactor(const Point& p) const override;
      Real lambda0() const;
      void updateConformation();
      template <class GF>
      Real pttFactorAt(const GF& psi, const Point& p) const;

      Real m_lambda0Factor = 1.0;
      Real m_lambda0Min = 0.0;
      Real m_epsilon = 0.1;
      int m_iterations = 1;
      Real m_tolerance = 1.0e-4;
      VectorTrialFunctionType m_psi;
      VectorTestFunctionType m_chi;
      VectorGridFunctionType m_psiOld;
      VectorGridFunctionType m_uIt;
      VectorGridFunctionType m_psiIt;
      VectorGridFunctionType m_sigma;
      std::uint64_t m_psiRevision = 0;
      OrthogonalProjection<VectorFESType> m_piAdvSigma;
      OrthogonalProjection<VectorFESType> m_piStretch;
      int m_conformationIts = 0;
      Real m_psiIncrement = 0.0;
      Real m_stress = 0.0;
      FlowProblemType m_flow;
      Solver::KSP m_flowKSP;
  };

  LeftAtrium2DViscousLog::LeftAtrium2DViscousLog(const Context::MPI& context)
    : ViscoelasticPlaneAtrium(context, "LeftAtrium2D_viscous_logarithmic"),
      m_psi(m_tauh),
      m_chi(m_tauh),
      m_psiOld(m_tauh),
      m_uIt(m_vh),
      m_psiIt(m_tauh),
      m_sigma(m_tauh),
      m_piAdvSigma(m_tauh, "la2d_proj_"),
      m_piStretch(m_tauh, "la2d_proj_"),
      m_flow(m_u, m_p, m_psi, m_v, m_q, m_chi),
      m_flowKSP(m_flow)
  {
    using Copos::Run::readOption;
    readOption("-la2d_lambda0_factor", m_lambda0Factor);
    readOption("-la2d_lambda0_min", m_lambda0Min);
    readOption("-la2d_ptt_epsilon", m_epsilon, 0);
    readOption("-la2d_conformation_its", m_iterations, 1);
    readOption("-la2d_conformation_tol", m_tolerance, 0);
  }

  Real LeftAtrium2DViscousLog::lambda0() const
  {
    const Real l0 = std::max(m_lambda0Factor * m_fluid.lambda, m_lambda0Min);
    if (!(l0 > 0.0))
      throw std::runtime_error("lambda0 = max(k lambda, lambda0_min) must be positive.");
    return l0;
  }

  template <class GF>
  Real LeftAtrium2DViscousLog::pttFactorAt(const GF& psi, const Point& p) const
  {
    const auto& ob = m_fluid;
    if (m_epsilon == 0.0)
      return 1.0;
    const Real tr = matrixExponentialAt(psi, m_psiRevision, p).exp.trace();
    return 1.0 + m_epsilon * (ob.lambda / lambda0()) * (tr - 2.0);
  }

  Real LeftAtrium2DViscousLog::getRelaxationFactor(const Point& p) const
  {
    return pttFactorAt(m_psiOld, p);
  }

  void LeftAtrium2DViscousLog::updateConformation()
  {
    // Nodal (P1 interpolation), from psi^k; output and wall traction only.
    const Real s = m_fluid.etaP / lambda0();
    const auto at = [this](const Point& p) { return matrixExponential(m_psiIt.getValue(p)); };
    const auto field = [](auto f) { return VectorFunction(size_t(3), f); };

    m_sigma.project(field([&](const Point& p) -> Math::SpatialVector<Real> {
      return pack(s * (at(p).exp - Eigen::Matrix2d::Identity()));
    }));
  }

  void LeftAtrium2DViscousLog::setupFlow()
  {
    const size_t dim = m_mesh.getSpaceDimension();
    const Real rho = m_cfg.rho;
    const Real dt = m_cfg.dt;
    const auto& ob = m_fluid;
    const Real etaS = ob.etaS;
    const Real l0 = lambda0();
    const Real s = ob.etaP / l0;                  // sigma = s (exp(psi) - I)
    const Real kc = ob.lambda / (2.0 * l0);       // lambda/(2 lambda0), Eq. (21)
    const Real k = ob.lambda / (2.0 * ob.etaP);   // S3 as in the standard case

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));

    const auto convU = Mult(Jacobian(m_u), m_uOld);
    const auto temam = Div(m_uOld) * Dot(m_u, m_v);

    const auto streamV = Mult(Jacobian(m_v), m_uOld);  // (grad v) u^n
    const Copos::Flow::SubscaleFunction subscale(m_subscale, dim);
    const auto X = tensor(m_chi);
    const auto I = MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));
    const auto Dexp = [this](const auto& w) { return dexp(m_psiIt, m_psiRevision, w); };
    const auto divExp = [&](const auto& psi) {   // div exp(psi), chain rule
      return Mult(Dexp(Mult(Jacobian(psi), unit(0))), unit(0)) +
        Mult(Dexp(Mult(Jacobian(psi), unit(1))), unit(1));
    };

    // exp(psi) ~ exp(psi^k) + Dexp[psi - psi^k] = T + C, all at psi^k,
    // C = Tn - Dexp[psi^k] evaluated as an expression, so that T + C = Tn
    // pointwise at psi = psi^k. Built from nodal values instead, C would miss
    // the product psi_j D_j between nodes, and the time derivative would
    // drive psi at every step even at rest.
    const auto T = Dexp(m_psi);
    const auto Tn = expOf(m_psiIt, m_psiRevision);
    const auto C = Tn - Dexp(m_psiIt);
    const auto twoEpsN = Jacobian(m_uOld) + Transpose(Jacobian(m_uOld));  // L I + I L^T

    // sPTT: the relaxation coefficient 1/(2 lambda0) becomes f(psi^k)/(2 lambda0)
    // pointwise, so the relaxation terms are rebuilt with the scaled helpers:
    // g = f/(2 lambda0) + kc/dt on T and C, f/(2 lambda0) on I.
    const auto fRelax = [this, l0](const Point& p) {
      return pttFactorAt(m_psiIt, p) / (2.0 * l0); };
    const auto gRelax = [fRelax, kc, dt](const Point& p) { return fRelax(p) + kc / dt; };
    const auto gT = dexpScaled(m_psiIt, m_psiRevision, m_psi, gRelax);       // g Dexp[psi]
    const auto gC = expOfScaled(m_psiIt, m_psiRevision, gRelax) -
      dexpScaled(m_psiIt, m_psiRevision, m_psiIt, gRelax);                    // g C
    const auto fI = scaledIdentity(fRelax);

    m_flow =
      // ---- Momentum, Eq. (19), sigma = s (exp(psi) - I) ----------------------
        (rho / dt) * Integral(m_u, m_v) - (rho / dt) * Integral(m_uOld, m_v)
      + rho * Integral(Dot(convU, m_v)) + 0.5 * rho * Integral(temam)
      + 2.0 * etaS * Integral(symU, symV)
      + s * Integral(T, symV) + s * Integral(C, symV) - s * Integral(I, symV)
      - Integral(m_p, Div(m_v))

      // ---- Continuity, Eq. (20) -------------------------------------------
      + Integral(Div(m_u), m_q) + m_cfg.pressurePenalty * Integral(m_p, m_q)

      // ---- Constitutive, Eq. (21): BDF1, Picard about (u^k, psi^k) ----------
      // One integral per trial function: assembly time goes with their number.
      + Integral(gT                                              // psi: (f/(2 l0) + kc/dt) T
          + kc * Dexp(Mult(Jacobian(m_psi), m_uIt)), X)          //   u^k . grad exp(psi)
      + Integral((2.0 * kc - 1.0) * symU                         // u
          - kc * stretch(Tn, m_u), X)                            //   L exp(psi^k) + ...
      + Integral(gC                                              // known: (f/(2 l0) + kc/dt) C
          - (kc / dt) * expOf(m_psiOld, m_psiRevision), X)
      - Integral(fI, X)                                          //   f/(2 l0) I

      // ---- S1, momentum (Eqs. 52, 74) -------------------------------------
      + rho * rho * Integral(m_tauK * convU, streamV) -
      rho * rho * Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), streamV) +
      m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q)) -
      m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q)) +
      m_stressDivScale * s * Integral(m_alpha1 * divExp(m_psi), divergence(m_chi)) -
      m_stressDivScale * Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi))

      // ---- S2, continuity (Eq. 53) ----------------------------------------
      + Integral(m_alpha2 * Div(m_u), Div(m_v)) -
      Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v))

      // ---- S3, constitutive (Eq. 54), fixed point, sigma = s (exp(psi) - I) --
      + Integral(m_alpha3 * symU, symV) -
      Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV) +
      k * k * s *
        Integral(
          m_alpha3 * Dexp(Mult(Jacobian(m_psi), m_uOld)), advection(m_chi, m_uOld)) -
      k * k *
        Integral(Sqrt(m_alpha3) * tensor(m_piAdvSigma.get()), advection(m_chi, m_uOld)) -
      k * k * s * Integral(m_alpha3 * stretch(T, m_uOld), adjointStretch(X, m_uOld)) -
      k * k *
        Integral(
          m_alpha3 * (s * (stretch(C, m_uOld) - twoEpsN)), adjointStretch(X, m_uOld)) +
      k * k *
        Integral(Sqrt(m_alpha3) * tensor(m_piStretch.get()), adjointStretch(X, m_uOld));
    addBoundaryConditions(m_flow);
    m_psi.setName("logConformation");
    m_xdmf.add("logConformation", m_psi.getSolution());
    m_xdmf.add("elasticStress", m_sigma);
    m_wallShear.setStress(m_fluid.etaS, m_sigma);
  }

  bool LeftAtrium2DViscousLog::solveFlow()
  {
    updateParameters();
    // Picard about (u^k, psi^k), from (u^n, psi^n): one solve by default
    // (semi-implicit); every further iteration re-assembles everything.
    bool converged = false;
    PetscErrorCode ierr = PETSC_SUCCESS;
    ::Vec increment = PETSC_NULLPTR;
    ierr = VecDuplicate(m_psiIt.getData(), &increment);
    assert(ierr == PETSC_SUCCESS);
    m_conformationIts = 0;
    m_uIt.setData(m_uOld.getData());
    for (int k = 0; k < m_iterations; ++k)
    {
      converged = solveOnce(m_flow, m_flowKSP);
      if (!converged)
        break;

      // The increment of psi in the max norm.
      const ::Vec& solution = m_psi.getSolution().getData();
      ierr = VecWAXPY(increment, -1.0, m_psiIt.getData(), solution);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(increment, NORM_INFINITY, &m_psiIncrement);
      assert(ierr == PETSC_SUCCESS);
      // Relative to the size of psi (never below 1: psi = 0 is the rest state).
      Real psiScale = 0.0;
      ierr = VecNorm(m_psiIt.getData(), NORM_INFINITY, &psiScale);
      assert(ierr == PETSC_SUCCESS);
      m_psiIncrement /= std::max<Real>(1.0, psiScale);
      m_psiIt.setData(solution);
      ++m_psiRevision;
      m_uIt.setData(m_u.getSolution().getData());
      ++m_conformationIts;

      if (isRoot() && m_step < 3)
        Alert::Info() << "[flow] Picard " << m_conformationIts
                      << ": max|dpsi| = " << m_psiIncrement << Alert::Raise;
      if (!std::isfinite(m_psiIncrement) || m_psiIncrement < m_tolerance)
        break;
    }
    ierr = VecDestroy(&increment);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    // Only a real stall is worth a line: a fixed budget of iterations that ends
    // a decade above the tolerance is the normal semi-implicit regime.
    if (isRoot() && m_iterations > 1 && m_psiIncrement >= 100.0 * m_tolerance)
      Alert::Warning() << "[log] Picard stopped after " << m_conformationIts
                       << " iterations with max|dpsi| = " << m_psiIncrement << Alert::Raise;

    advanceSubscales();

    m_uOld.setData(m_u.getSolution().getData());
    m_psiOld.setData(m_psiIt.getData());
    ++m_psiRevision;
    updateConformation();

    m_stress = std::max(std::abs(m_sigma.max()), std::abs(m_sigma.min()));

    return converged;
  }

  void LeftAtrium2DViscousLog::projectStressTerms()
  {
    // sigma^{n+1} = s (exp(psi^{n+1}) - I), with the operators of setupFlow().
    const Real s = m_fluid.etaP / lambda0();
    const auto Dexp = [this](const auto& w) { return dexp(m_psiIt, m_psiRevision, w); };
    const auto twoEpsN = Jacobian(m_uOld) + Transpose(Jacobian(m_uOld));
    m_piDivSigma.project(Sqrt(m_alpha1) *
      (s *
        (Mult(Dexp(Mult(Jacobian(m_psiIt), unit(0))), unit(0)) +
          Mult(Dexp(Mult(Jacobian(m_psiIt), unit(1))), unit(1)))));
    // voigt declares no order, and the load would take one point.
    constexpr size_t LoadOrder = 2;
    m_piAdvSigma.project(
      Sqrt(m_alpha3) * voigt(s * Dexp(Mult(Jacobian(m_psiIt), m_uOld))), LoadOrder);
    m_piStretch.project(Sqrt(m_alpha3) *
        voigt(s * (stretch(expOf(m_psiIt, m_psiRevision), m_uOld) - twoEpsN)),
      LoadOrder);
  }

  std::vector<PlaneAtrium::Diagnostic> LeftAtrium2DViscousLog::getDiagnostics() const
  {
    return {{"maxSigma", m_stress}, {"iterations", Real(m_conformationIts)},
      {"dpsi", m_psiIncrement}};
  }
}

int main(int argc, char** argv)
{
  return Rodin::Examples::Heart::runPlaneAtrium<
    Rodin::Examples::Heart::LeftAtrium2DViscousLog>(argc, argv);
}

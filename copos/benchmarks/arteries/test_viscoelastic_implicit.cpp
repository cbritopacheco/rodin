/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_viscoelastic_implicit.cpp
 * @brief Convergence and energy of the fully implicit log-conformation step of
 *        solvers/atrium/cpu/viscoelastic/LeftAtrium2D_viscous_logarithmic_implicit.
 *
 * The weak form below copies that of the solver term by term (psi form, Newton,
 * P1/P1/P1, BDF1, lagged split-OSS: S1 convection, pressure and div sigma, S2
 * grad-div, S3 u-psi compatibility and psi advection) for an Oldroyd-B fluid:
 * no PTT factor, and lambda0 = lambda. The law of psi, the parameters of the
 * subscales and the update of the iterates are the code of the solver. Three studies
 * run in the channel (0, L) x (-H, H), inlet x = 0 (tag 1), outlet x = L (tag 2),
 * walls y = +-H (tag 3), on meshes built in the code:
 *
 * 1. space: Pacheco & Castillo, IJNME 124 (2023) 1908-1927, Sec. 5.1.4,
 *    "ramped up channel flow". nu_0 = 1, beta = 0.5, lambda = 0.1, U = 1,
 *    H = 1, L = 3, t* = 2, T = 10; inflow 1.5 U (1 - y^2/H^2) f(t) with the
 *    smooth step (29); h and dt refined together from dt = 1/24 and twelve
 *    triangles; relative errors of u (L2, H1), p (L2) and sigma (L2) at t = T
 *    against the stationary solution (their Fig. 5). The paper uses the
 *    half-channel with a symmetry line; here the full channel is meshed, which
 *    is the same problem. The stationary solution is re-derived: as printed
 *    it has p = 3 U nu0 (L - 2 x1)/H^2, sigma11 = 72 (...) and a lambda in
 *    sigma12, none of which satisfies (1)-(6); the Oldroyd-B solution is
 *      u1 = 1.5 U (1 - y^2/H^2),  gdot = -3 U y/H^2,
 *      sigma12 = eta_p gdot,  sigma11 = 2 lambda eta_p gdot^2,  sigma22 = 0,
 *      p = 3 U eta_0 (L - x)/H^2.
 *
 * 2. time: the paper's temporal test (Sec. 5.1.1) and its Taylor-Green test
 *    (5.1.2) use the closed-form family (27)-(28), for which the conformation
 *    I + (lambda/eta_p) sigma is IDENTICALLY ZERO: psi = log(c) does not exist
 *    and no log-conformation solver can run them. They are replaced by an
 *    exact, fully time-dependent Oldroyd-B solution with positive-definite
 *    conformation: pulsatile channel flow at q(t) = 1 + A sin(omega t).
 *    For unidirectional flow the upper-convected terms leave
 *      sigma12 + lambda d_t sigma12 = eta_p gdot     (Maxwell, linear),
 *      sigma11 + lambda (d_t sigma11 - 2 gdot sigma12) = 0,
 *    so u and sigma12 are Womersley modes with eta*(w) = eta_s + eta_p/(1 +
 *    i w lambda), and sigma11 is the finite Fourier sum (modes 0, +-1, +-2) of
 *    the product 2 lambda gdot sigma12 filtered by 1/(1 + i m w lambda).
 *    The run starts from the exact state at t = 0; dt is refined on a fixed
 *    mesh and each solution is compared both with the exact one (total error,
 *    which stalls at the spatial error) and with a reference computed with
 *    dt_min/4 on the same mesh (temporal error alone).
 *
 * Boundary data are exact: u and psi = log(I + (lambda/eta_p) sigma) on the
 * inlet (the psi equation is hyperbolic), u = 0 on the walls, and the exact
 * traction (2 eta_s eps(u) + sigma - p I) n on the outlet. The backflow term
 * of the solver is inconsistent with an exact solution and is off by default.
 *
 * 3. manufactured: a time-dependent flow with vortices, of any Weissenberg number
 *    Wi = lambda U/H with U = H = 1, see ManufacturedFlow. psi is chosen and its
 *    conformation is positive definite by construction, so the force of the momentum
 *    and the source of psi come from the equations. Both are compared with
 *    central differences before each run. dt is divided by four when h is halved.
 *    From 16 to 32 cells across the channel (dt from 1/32 to 1/128, T = 1) the orders
 *    are
 *
 *        Wi  beta    u L2  u H1  p L2  sigma L2  psi L2
 *       0.1   0.5    2.01  1.01  1.75      1.84    1.83
 *         1   0.5    2.00  1.02  1.76      1.84    1.87
 *        10   0.5    1.98  1.03  1.87      1.91    2.03
 *        30   0.5    1.03  1.00  1.62      1.55    1.55
 *       100   0.9    1.52  1.01  1.73      1.59    1.55
 *
 *    From 24 to 48 cells (dt from 1/72 to 1/288) the orders are
 *
 *        Wi  beta    u L2  u H1  p L2  sigma L2  psi L2
 *        10   0.5    2.03  1.02  1.81      1.84    1.91
 *        30   0.5    1.03  0.94  0.94      0.97    0.31
 *       100   0.9    2.17  1.02  1.66      1.57    1.09
 *
 *    With beta = 0.5 and Wi = 30 the order falls with the time: at t = 1/4 the error of
 *    psi is 0.0084 and 0.0037 with 32 and 48 cells, and at t = 1 it is 0.016 and 0.018,
 *    for a reason not known. No convergence at t = 1 is claimed there.
 *
 *    With beta = 0.5 and Wi = 100 the errors grow with the time and with the mesh. The
 *    flow itself is unstable there: the force holds the gradients of a stress
 *    of size 100, and the equations linearised at t = 1/4 have a mode that grows at
 *    a rate of 12.2, against 3.1 with Wi = 30 (Fourier-Legendre
 *    collocation, periodic in x, computed apart).
 *
 *    manufactured_time halves dt on a fixed mesh. The parameter of the pressure
 *    gradient goes to zero with dt, so the error of the pressure grows as dt falls
 *    below tau_1: with Wi = 0.1 and 8 cells, from 0.52 with dt = 1/10 to 1.33 with
 *    dt = 1/320, while that of u goes from 0.056 to 0.057. The orders in time are
 *    clean only with pressure_inertia 0, whose parameter does not depend on dt: with
 *    Wi = 100, beta = 0.9, 8 cells and dt from 1/80 to 1/160 they are 1.10 to 1.31. A
 *    method of order one gives log2(7/3) = 1.22 there, not 1, because the last step is
 *    only four times that of the reference.
 *
 * 4. Energy (-vt_study energy). A vortex decays in a closed box: no force acts,
 *    so the kinetic and elastic energies, that of the convective subscale and the
 *    part that the split terms keep from one step to the next must decrease at
 *    every step, whether the elasticity, the inertia or the relaxation dominates.
 *    No split term may give the next step more than it kept. The exit code is
 *    nonzero otherwise. The control own_parameters 0 projects the split terms
 *    with the parameters of the new step instead of their own, and the energy
 *    grows. The control own_velocity 0 projects the advection of psi with the new
 *    velocity instead of the convecting one, and that term gives too much.
 *
 * Run (sequential is enough; any number of ranks works):
 *   ./copos/bin/test_viscoelastic_implicit                 # all the studies
 *   ./copos/bin/test_viscoelastic_implicit -vt_study space -vt_levels 5
 *   ./copos/bin/test_viscoelastic_implicit -vt_study time  -vt_n 16
 *   ./copos/bin/test_viscoelastic_implicit -vt_study manufactured -vt_n0 4 -vt_dt0 0.5
 *       -vt_lambda 100 -vt_beta 0.9
 *   python3 ../copos/solvers/arteries/cpu/plot_test_viscoelastic.py        # -> PNG
 *
 * Options (prefix -vt_): study space|time|manufactured|manufactured_time|energy|all,
 * levels, n (mesh of the studies in time), n0 (coarsest mesh of those in space,
 * cells across 2H), dt0 (its step), steps0 (studies in time, steps of the coarsest
 * level), upper_convected (manufactured studies),
 * lambda, beta, amplitude, wo (time study), conformation_its,
 * conformation_tol, newton_max_step, backflow, vms, and the stabilisation
 * scales vms_scale, graddiv_scale, pressure_scale, stress_div_scale,
 * stress_scale.
 *
 * ctest runs the space study on two coarse meshes with order_slack: the exit
 * code is then nonzero if an observed order falls below the theoretical one, 2
 * for u in L2 and 1 for u in H1, p and sigma, by more than the slack. The
 * control sets inlet_stress 0: the fluid enters relaxed, psi = 0, the stress
 * near the inlet stays wrong at any h, and the check has to fail.
 *
 * It runs the time study too, with a step shorter than tau_1: order_slack then
 * applies to the errors against the reference, order 1. The control sets
 * pressure_inertia 0, the parameter tau_1/rho of a stationary problem for the
 * gradient of the pressure. Its projection is that of the previous step, and with
 * that parameter the error of the pressure does not decay.
 *
 * The manufactured study runs with Wi = 0.1 and 100. The control sets
 * upper_convected 0: the source lacks grad(u) c + c grad(u)^T, the
 * differences miss it by its whole size and no error decays. On these meshes the
 * errors of p, sigma and psi, 5 to 56 %, hide small mistakes: with the coupling of psi
 * to the new velocity 10 % smaller both runs fail, but with lambda or d(psi)/dt 10 %
 * larger both pass.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "../Box.h"
#include "../Maximum.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/CellSize.h"
#include "Copos/Flow/DampedNewton.h"
#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Flow/SubscaleFunction.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/GhostedVector.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin;
  using namespace Rodin::Math;
  using namespace Rodin::Solver;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  // Voigt operators and the pointwise law of the psi equation.
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  using Copos::Benchmarks::Maximum;
  using Copos::Run::readOption;

  constexpr int RootRank = 0;

  /// @brief Degree of the rule of the errors and the energies.
  constexpr size_t ErrorOrder = 5;

  /// @brief Degree of the force and the source, which multiply a P1 function.
  constexpr size_t SourceOrder = 4;

  // ==========================================================================
  // Exact solutions of the Oldroyd-B channel problem
  // ==========================================================================
  /// @brief Velocity, velocity gradient (grad u)_ij = du_i/dx_j, pressure and
  ///        polymeric stress sigma, as functions of (x, y, t).
  class ExactSolution
  {
    public:
      virtual ~ExactSolution() = default;
      virtual Eigen::Vector2d velocity(Real x, Real y, Real t) const = 0;
      virtual Eigen::Matrix2d velocityGradient(Real x, Real y, Real t) const = 0;
      virtual Real pressure(Real x, Real y, Real t) const = 0;
      virtual Eigen::Matrix2d stress(Real x, Real y, Real t) const = 0;

      /// @brief Force of the momentum equation, zero for a flow that needs none.
      virtual Eigen::Vector2d force(Real, Real, Real) const
      {
        return Eigen::Vector2d::Zero();
      }

      /// @brief Source of the equation of psi, zero as well.
      virtual Eigen::Matrix2d source(Real, Real, Real) const
      {
        return Eigen::Matrix2d::Zero();
      }
  };

  /**
   * @brief A vortex in a relaxed fluid that is at rest on the sides of the box
   *        (0, 1) x (-1/2, 1/2).
   *
   * No flow in closed form: only its state at t = 0 is used.
   */
  class ClosedVortex final : public ExactSolution
  {
    public:
      Eigen::Vector2d velocity(Real x, Real y, Real) const override
      {
        const Real a = std::sin(M_PI * x), b = std::cos(M_PI * y);
        return {
          -2.0 * a * a * b * std::sin(M_PI * y), -2.0 * a * std::cos(M_PI * x) * b * b};
      }

      Eigen::Matrix2d velocityGradient(Real, Real, Real) const override
      {
        return Eigen::Matrix2d::Zero();
      }

      Real pressure(Real, Real, Real) const override
      {
        return 0.0;
      }

      Eigen::Matrix2d stress(Real, Real, Real) const override
      {
        return Eigen::Matrix2d::Zero();
      }
  };

  /**
   * @brief Pacheco & Castillo (2023), Sec. 5.1.4: Poiseuille flow switched on
   *        by the smooth step f(t) of their Eq. (29).
   *
   * @details Exact (stationary) for t >= t* once the start-up has relaxed; for
   *          t < t* the same expressions scaled by f(t) are used as inlet and
   *          outlet data, as the paper does for the velocity. The error is
   *          only measured at T = 10 = 100 lambda, long after both.
   */
  class RampedChannel final : public ExactSolution
  {
    public:
      RampedChannel(Real U, Real H, Real L, Real etaS, Real etaP, Real lambda, Real tStar)
        : m_U(U),
          m_H(H),
          m_L(L),
          m_etaS(etaS),
          m_etaP(etaP),
          m_lambda(lambda),
          m_tStar(tStar)
      {}

      /// @brief f(t) = 6 s^5 - 15 s^4 + 10 s^3, s = t/t*, and 1 for t >= t*.
      Real ramp(Real t) const
      {
        if (t <= 0.0)
          return 0.0;
        if (t >= m_tStar)
          return 1.0;
        const Real s = t / m_tStar;
        return s * s * s * (10.0 - 15.0 * s + 6.0 * s * s);
      }

      Eigen::Vector2d velocity(Real, Real y, Real t) const override
      {
        return Eigen::Vector2d(1.5 * m_U * (1.0 - y * y / (m_H * m_H)) * ramp(t), 0.0);
      }

      Eigen::Matrix2d velocityGradient(Real, Real y, Real t) const override
      {
        Eigen::Matrix2d g = Eigen::Matrix2d::Zero();
        g(0, 1) = shearRate(y, t);
        return g;
      }

      Real pressure(Real x, Real, Real t) const override
      {
        return 3.0 * m_U * (m_etaS + m_etaP) * ramp(t) * (m_L - x) / (m_H * m_H);
      }

      Eigen::Matrix2d stress(Real, Real y, Real t) const override
      {
        const Real gd = shearRate(y, t);
        Eigen::Matrix2d s;
        s << 2.0 * m_lambda * m_etaP * gd * gd, m_etaP * gd, m_etaP * gd, 0.0;
        return s;
      }

    private:
      Real shearRate(Real y, Real t) const
      {
        return -3.0 * m_U * y * ramp(t) / (m_H * m_H);
      }

      Real m_U, m_H, m_L, m_etaS, m_etaP, m_lambda, m_tStar;
  };

  /**
   * @brief Fully developed pulsatile Oldroyd-B channel flow at the flow rate
   *        2 h U (1 + A sin(omega t)): an exact solution of the full problem.
   *
   * @details With X(t) = sum_m X_m e^{i m omega t}, X_{-m} = conj(X_m):
   *          u_0 = (3/2) U (1 - y^2/h^2), u_1 = a_1 (1 - cosh(ky)/cosh(kh)),
   *          k^2 = i omega rho/eta*, eta* = eta_s + eta_p/(1 + i omega lambda),
   *          a_1 = U c_1/(1 - tanh(kh)/(kh)), c_1 = -iA/2;
   *          sigma12_m = eta_p/(1 + i m omega lambda) du_m/dy;
   *          sigma11_m = [2 lambda sum_{a+b=m} sigma12_a du_b/dy]/(1 + i m omega lambda);
   *          sigma22 = 0; dp/dx = G_0 = -3 eta_0 U/h^2 and G_1 = -i omega rho a_1,
   *          p = G(t) (x - L). Every hyperbolic function is written with
   *          decaying exponentials only.
   */
  class MaxwellWomersley final : public ExactSolution
  {
    public:
      using Complex = std::complex<Real>;

      MaxwellWomersley(Real U, Real A, Real h, Real L, Real omega, Real rho, Real etaS,
        Real etaP, Real lambda)
        : m_U(U),
          m_h(h),
          m_L(L),
          m_omega(omega),
          m_etaP(etaP),
          m_lambda(lambda)
      {
        const Complex I(0.0, 1.0);
        const Complex etaStar = etaS + etaP / (1.0 + I * omega * lambda);
        m_k = std::sqrt(I * omega * rho / etaStar);
        m_e2 = std::exp(-2.0 * m_k * h);
        const Complex tanhKh = (1.0 - m_e2) / (1.0 + m_e2);
        m_a1 = U * (-0.5 * I * A) / (1.0 - tanhKh / (m_k * h));
        m_mu1 = etaP / (1.0 + I * omega * lambda);
        m_G0 = -3.0 * (etaS + etaP) * U / (h * h);
        m_G1 = -I * omega * rho * m_a1;
      }

      Eigen::Vector2d velocity(Real, Real y, Real t) const override
      {
        const Real u = 1.5 * m_U * (1.0 - y * y / (m_h * m_h)) +
          2.0 * (m_a1 * (1.0 - coshRatio(y)) * phase(1, t)).real();
        return Eigen::Vector2d(u, 0.0);
      }

      Eigen::Matrix2d velocityGradient(Real, Real y, Real t) const override
      {
        Eigen::Matrix2d g = Eigen::Matrix2d::Zero();
        g(0, 1) = shearRate0(y) + 2.0 * (shearRate1(y) * phase(1, t)).real();
        return g;
      }

      Real pressure(Real x, Real, Real t) const override
      {
        return (m_G0 + 2.0 * (m_G1 * phase(1, t)).real()) * (x - m_L);
      }

      Eigen::Matrix2d stress(Real, Real y, Real t) const override
      {
        const Complex I(0.0, 1.0);
        const Real g0 = shearRate0(y);
        const Complex g1 = shearRate1(y);
        const Real s0 = m_etaP * g0;
        const Complex s1 = m_mu1 * g1;
        const Real sigma12 = s0 + 2.0 * (s1 * phase(1, t)).real();
        // Modes 0, 1, 2 of 2 lambda sigma12 gdot, filtered by 1/(1 + i m w lambda).
        const Real p0 = 2.0 * m_lambda * (s0 * g0 + 2.0 * (s1 * std::conj(g1)).real());
        const Complex p1 = 2.0 * m_lambda * (s0 * g1 + s1 * g0);
        const Complex p2 = 2.0 * m_lambda * s1 * g1;
        const Real sigma11 = p0 +
          2.0 * (p1 / (1.0 + I * m_omega * m_lambda) * phase(1, t)).real() +
          2.0 * (p2 / (1.0 + 2.0 * I * m_omega * m_lambda) * phase(2, t)).real();
        Eigen::Matrix2d s;
        s << sigma11, sigma12, sigma12, 0.0;
        return s;
      }

      Real getPeriod() const
      {
        return 2.0 * M_PI / m_omega;
      }

    private:
      Complex phase(int m, Real t) const
      {
        const Real theta = m * m_omega * t;
        return Complex(std::cos(theta), std::sin(theta));
      }

      /// @brief cosh(ky)/cosh(kh), |y| <= h.
      Complex coshRatio(Real y) const
      {
        return (std::exp(m_k * (y - m_h)) + std::exp(-m_k * (y + m_h))) / (1.0 + m_e2);
      }

      /// @brief sinh(ky)/cosh(kh), |y| <= h.
      Complex sinhRatio(Real y) const
      {
        return (std::exp(m_k * (y - m_h)) - std::exp(-m_k * (y + m_h))) / (1.0 + m_e2);
      }

      Real shearRate0(Real y) const
      {
        return -3.0 * m_U * y / (m_h * m_h);
      }

      Complex shearRate1(Real y) const
      {
        return -m_a1 * m_k * sinhRatio(y);
      }

      Real m_U, m_h, m_L, m_omega, m_etaP, m_lambda;
      Complex m_k, m_e2, m_a1, m_mu1, m_G1;
      Real m_G0 = 0.0;
  };

  /**
   * @brief A smooth flow in (0, L) x (-1, 1), of any Weissenberg number, that
   *        solves the equations with a force and a source of psi.
   *
   * With k = 2 pi / L, g = (1 - y^2)^2, f = 1 + sin(t)/2 and r = (4 + cos(t))/5,
   *
   *   u     = f (3/2 (1 - y^2) + (a/k) g' sin kx,  -a g cos kx),
   *   p     = r (L - x + sin(pi y) cos(kx)/2),
   *   psi   = r M (3/4 + sin(kx + y)/4, sin(kx - 2y)/4, -1/4 + cos(kx - y)/4)
   *
   * in the order (xx, xy, yy). The velocity is solenoidal, vanishes on the walls and
   * leaves through all the outlet. exp(psi) is positive definite for any psi. exp(M) is
   * the largest eigenvalue of the conformation in a steady shear flow of rate one,
   * exp(M) = 1 + w^2 + w sqrt(1 + w^2) with w = lambda, so the stress grows with
   * the Weissenberg number as in that flow.
   *
   * The conformation c = exp(psi) obeys, with G = grad u,
   *
   *   dc/dt + (u . grad) c - G c - c G^T + (c - I)/lambda = Dexp_psi[source].
   *
   * Dexp_psi has the divided differences of the exponential in the basis of psi
   * (Daleckii and Krein). The solver uses another closed form, so the source does not
   * repeat an error of it.
   */
  class ManufacturedFlow final : public ExactSolution
  {
    public:
      /**
       * @brief Sets the fluid.
       * @param[in] length Length L of the channel.
       * @param[in] rho Density.
       * @param[in] etaS Viscosity of the solvent.
       * @param[in] etaP Viscosity of the polymer.
       * @param[in] lambda Relaxation time, equal to the Weissenberg number.
       * @param[in] upperConvected Off, the source lacks G c + c G^T: the control.
       */
      ManufacturedFlow(
        Real length, Real rho, Real etaS, Real etaP, Real lambda, bool upperConvected)
        : m_length(length),
          m_k(2.0 * M_PI / length),
          m_rho(rho),
          m_etaS(etaS),
          m_etaP(etaP),
          m_lambda(lambda),
          m_stretch(std::log(1.0 + lambda * (lambda + std::hypot(1.0, lambda)))),
          m_upperConvected(upperConvected)
      {}

      Eigen::Vector2d velocity(Real x, Real y, Real t) const override
      {
        return speed(t) * profile(x, y);
      }

      Eigen::Matrix2d velocityGradient(Real x, Real y, Real t) const override
      {
        const Real s = std::sin(m_k * x), c = std::cos(m_k * x), w = 1.0 - y * y;
        const Real g = w * w, g1 = -4.0 * y * w, g2 = 12.0 * y * y - 4.0;
        Eigen::Matrix2d G;
        G << Vortex * g1 * c, -3.0 * y + Vortex / m_k * g2 * s, Vortex * m_k * g * s,
          -Vortex * g1 * c;
        return speed(t) * G;
      }

      Real pressure(Real x, Real y, Real t) const override
      {
        return size(t) * (m_length - x + 0.5 * std::sin(M_PI * y) * std::cos(m_k * x));
      }

      Eigen::Matrix2d stress(Real x, Real y, Real t) const override
      {
        return m_etaP / m_lambda *
          (planarExp(psi(x, y, t)) - Eigen::Matrix2d::Identity());
      }

      Eigen::Vector2d force(Real x, Real y, Real t) const override
      {
        const Real s = std::sin(m_k * x), c = std::cos(m_k * x), w = 1.0 - y * y;
        const Real g = w * w, g1 = -4.0 * y * w, g2 = 12.0 * y * y - 4.0, g3 = 24.0 * y;
        const Eigen::Vector2d laplacian(
          -3.0 + Vortex * (g3 / m_k - m_k * g1) * s, Vortex * (m_k * m_k * g - g2) * c);
        const Eigen::Vector2d gradP = size(t) *
          Eigen::Vector2d(-1.0 - 0.5 * m_k * std::sin(M_PI * y) * s,
            0.5 * M_PI * std::cos(M_PI * y) * c);
        const Exponential exponential(psi(x, y, t));
        const Eigen::Vector2d divStress = m_etaP / m_lambda *
          (exponential.derive(size(t) * shapeX(x, y)).col(0) +
            exponential.derive(size(t) * shapeY(x, y)).col(1));
        return m_rho *
          (0.5 * std::cos(t) * profile(x, y) +
            velocityGradient(x, y, t) * velocity(x, y, t)) +
          gradP - m_etaS * speed(t) * laplacian - divStress;
      }

      Eigen::Matrix2d source(Real x, Real y, Real t) const override
      {
        const Eigen::Vector2d u = velocity(x, y, t);
        const Exponential exponential(psi(x, y, t));
        const Eigen::Matrix2d c = exponential.getValue();
        Eigen::Matrix2d gain = (Eigen::Matrix2d::Identity() - c) / m_lambda;
        if (m_upperConvected)
        {
          const Eigen::Matrix2d stretched = velocityGradient(x, y, t) * c;
          gain += stretched + stretched.transpose();
        }
        return -0.2 * std::sin(t) * shape(x, y) +
          size(t) * (u(0) * shapeX(x, y) + u(1) * shapeY(x, y)) -
          exponential.invert(gain);
      }

      /**
       * @brief Compares the force and the source with central differences of the
       *        equations of the momentum and of the conformation.
       *
       * They use the velocity, its gradient, the pressure and the stress alone. The
       * gradient is compared with the velocity too.
       *
       * @return Largest error over the largest term of its equation.
       */
      Real getSourceError() const
      {
        constexpr int Points = 7;
        const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();
        Real error = 0.0;
        for (int n = 0; n < Points * Points * Points; ++n)
        {
          const Real x = m_length * (n % Points + 0.5) / Points;
          const Real y = 2.0 * (n / Points % Points + 0.5) / Points - 1.0;
          const Real t = (n / (Points * Points) + 0.5) / Points;
          const Eigen::Vector2d u = velocity(x, y, t);
          const Eigen::Matrix2d G = velocityGradient(x, y, t);
          const auto total = [&](Real a, Real b) -> Eigen::Matrix2d {
            const Eigen::Matrix2d D = velocityGradient(a, b, t);
            return m_etaS * (D + D.transpose()) + stress(a, b, t) - pressure(a, b, t) * I;
          };
          const auto conformation = [&](Real a, Real b, Real c) -> Eigen::Matrix2d {
            return I + m_lambda / m_etaP * stress(a, b, c);
          };
          const auto compare = [&](const auto& value, const auto& exact, Real scale) {
            error = Maximum{}(error, (value - exact).norm() / scale);
          };

          Eigen::Matrix2d gradient;
          gradient << differentiate([&](Real e) { return velocity(x + e, y, t); }),
            differentiate([&](Real e) { return velocity(x, y + e, t); });
          compare(G, gradient, u.norm() + G.norm());

          const Eigen::Vector2d inertia = m_rho *
            (differentiate([&](Real e) { return velocity(x, y, t + e); }) + G * u);
          const Eigen::Matrix2d dx =
            differentiate([&](Real e) { return total(x + e, y); });
          const Eigen::Matrix2d dy =
            differentiate([&](Real e) { return total(x, y + e); });
          compare(force(x, y, t), inertia - dx.col(0) - dy.col(1),
            inertia.norm() + dx.norm() + dy.norm());

          const Eigen::Matrix2d c = conformation(x, y, t);
          const Eigen::Matrix2d rate =
            differentiate([&](Real e) { return conformation(x, y, t + e); }) +
            u(0) * differentiate([&](Real e) { return conformation(x + e, y, t); }) +
            u(1) * differentiate([&](Real e) { return conformation(x, y + e, t); });
          const Eigen::Matrix2d stretched = G * c + c * G.transpose();
          const Eigen::Matrix2d g = source(x, y, t);
          compare(differentiate([&](Real e) { return planarExp(psi(x, y, t) + e * g); }),
            rate - stretched + (c - I) / m_lambda, rate.norm() + stretched.norm());
        }
        return error;
      }

    private:
      /// @brief Size a of the vortices that the parabola carries.
      static constexpr Real Vortex = 0.8;

      /// @brief The exponential of a symmetric tensor and its derivative.
      class Exponential
      {
        public:
          /// @param[in] psi Symmetric tensor.
          explicit Exponential(const Eigen::Matrix2d& psi)
            : m_eig(psi)
          {
            const Eigen::Vector2d l = m_eig.eigenvalues();
            const Real gap = l(1) - l(0);
            const Real mixed = std::exp(l(0)) * (gap > 0.0 ? std::expm1(gap) / gap : 1.0);
            m_difference << std::exp(l(0)), mixed, mixed, std::exp(l(1));
          }

          /// @return exp(psi).
          Eigen::Matrix2d getValue() const
          {
            return rotate(m_difference.diagonal().asDiagonal());
          }

          /// @return The derivative of exp(psi) along a symmetric tensor.
          Eigen::Matrix2d derive(const Eigen::Matrix2d& direction) const
          {
            return rotate(m_difference.cwiseProduct(project(direction)));
          }

          /// @return The direction with the given derivative.
          Eigen::Matrix2d invert(const Eigen::Matrix2d& derivative) const
          {
            return rotate(project(derivative).cwiseQuotient(m_difference));
          }

        private:
          /// @brief Components in the basis of psi.
          Eigen::Matrix2d project(const Eigen::Matrix2d& m) const
          {
            return m_eig.eigenvectors().transpose() * m * m_eig.eigenvectors();
          }

          /// @brief The tensor with the given components in that basis.
          Eigen::Matrix2d rotate(const Eigen::Matrix2d& m) const
          {
            return m_eig.eigenvectors() * m * m_eig.eigenvectors().transpose();
          }

          Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> m_eig;
          Eigen::Matrix2d m_difference; ///< Divided differences.
      };

      /**
       * @brief Derivative at zero, with an error of the fourth power of the step.
       * @param[in] f Function of a real number.
       * @return The central difference.
       */
      template <class F>
      static std::invoke_result_t<F, Real> differentiate(const F& f)
      {
        constexpr Real Step = 1.0e-3;
        return (8.0 * (f(Step) - f(-Step)) - (f(2.0 * Step) - f(-2.0 * Step))) /
          (12.0 * Step);
      }

      /// @brief Factor f of the velocity.
      static Real speed(Real t)
      {
        return 1.0 + 0.5 * std::sin(t);
      }

      /// @brief Factor r of the pressure and of psi.
      static Real size(Real t)
      {
        return 0.8 + 0.2 * std::cos(t);
      }

      /// @brief Velocity over f.
      Eigen::Vector2d profile(Real x, Real y) const
      {
        const Real w = 1.0 - y * y;
        return {w * (1.5 - 4.0 * Vortex / m_k * y * std::sin(m_k * x)),
          -Vortex * w * w * std::cos(m_k * x)};
      }

      /// @brief The exact psi.
      Eigen::Matrix2d psi(Real x, Real y, Real t) const
      {
        return size(t) * shape(x, y);
      }

      /// @brief psi over r.
      Eigen::Matrix2d shape(Real x, Real y) const
      {
        return 0.25 * m_stretch *
          unpack(Eigen::Vector3d(3.0 + std::sin(m_k * x + y), std::sin(m_k * x - 2.0 * y),
            -1.0 + std::cos(m_k * x - y)));
      }

      /// @brief Derivative of @ref shape along x.
      Eigen::Matrix2d shapeX(Real x, Real y) const
      {
        return 0.25 * m_stretch * m_k *
          unpack(Eigen::Vector3d(
            std::cos(m_k * x + y), std::cos(m_k * x - 2.0 * y), -std::sin(m_k * x - y)));
      }

      /// @brief Derivative of @ref shape along y.
      Eigen::Matrix2d shapeY(Real x, Real y) const
      {
        return 0.25 * m_stretch *
          unpack(Eigen::Vector3d(std::cos(m_k * x + y),
            -2.0 * std::cos(m_k * x - 2.0 * y), std::sin(m_k * x - y)));
      }

      Real m_length, m_k, m_rho, m_etaS, m_etaP, m_lambda, m_stretch;
      bool m_upperConvected;
  };

  /// @brief psi = log(I + (lambda/eta_p) sigma), the log-conformation of an
  ///        exact stress sigma = (eta_p/lambda)(exp(psi) - I).
  Eigen::Matrix2d logConformation(const Eigen::Matrix2d& sigma, Real lambda, Real etaP)
  {
    const Eigen::Matrix2d tau = Eigen::Matrix2d::Identity() + (lambda / etaP) * sigma;
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(tau);
    if (!(eig.eigenvalues().minCoeff() > 0.0))
      throw std::runtime_error("The exact conformation is not positive definite.");
    return eig.eigenvectors() * eig.eigenvalues().array().log().matrix().asDiagonal() *
      eig.eigenvectors().transpose();
  }

  /// @brief The errors of a run.
  constexpr std::array ErrorName{"u L2", "u H1", "p L2", "sigma L2", "psi L2"};

  /// @brief One value per error.
  using ErrorArray = std::array<Real, ErrorName.size()>;

  // ==========================================================================
  // The solver under test
  // ==========================================================================
  class ViscoelasticChannelTest
  {
    public:
      using MeshType = Geometry::Mesh<Context::MPI>;

      using VectorFESType = H1<1, Math::SpatialVector<Real>, MeshType>;
      using ScalarFESType = H1<1, Real, MeshType>;
      using VectorGridFunctionType = PETSc::Variational::GridFunction<VectorFESType>;
      using ScalarGridFunctionType = PETSc::Variational::GridFunction<ScalarFESType>;
      using VectorTrialFunctionType =
        PETSc::Variational::TrialFunction<VectorGridFunctionType, VectorFESType>;
      using ScalarTrialFunctionType =
        PETSc::Variational::TrialFunction<ScalarGridFunctionType, ScalarFESType>;
      using VectorTestFunctionType = PETSc::Variational::TestFunction<VectorFESType>;
      using ScalarTestFunctionType = PETSc::Variational::TestFunction<ScalarFESType>;
      using LinearSystemType = PETSc::Math::LinearSystem;
      using FlowProblemType = Problem<LinearSystemType, VectorTrialFunctionType,
        ScalarTrialFunctionType, VectorTrialFunctionType, VectorTestFunctionType,
        ScalarTestFunctionType, VectorTestFunctionType>;
      using CellFESType = P0<Real, MeshType>;
      using CellGridFunctionType = PETSc::Variational::GridFunction<CellFESType>;

      static constexpr Attribute Inlet = 1;
      static constexpr Attribute Outlet = 2;
      static constexpr Attribute Wall = 3;

      struct OldroydB
      {
        Real etaS = 0.5; ///< Viscosity of the solvent.
        Real etaP = 0.5; ///< Viscosity of the polymer.
        Real lambda = 0.1; ///< Relaxation time.

        /// @return Modulus s = eta_p/lambda of sigma = s (exp(psi) - I).
        Real getModulus() const
        {
          return etaP / lambda;
        }

        /// @return Constants of the psi equation: no PTT factor and lambda0 = lambda.
        LogModel getModel() const
        {
          return {lambda, lambda};
        }
      };

      struct Config
      {
        Real length = 3.0; ///< L
        Real halfHeight = 1.0; ///< H
        size_t nx = 3;
        size_t ny = 2;
        Real rho = 1.0;
        OldroydB oldroydB;
        Real pressurePenalty = 1.0e-12;

        /// @brief Factor of the damping of the entering fluid at the outlet. The
        ///        damping is not consistent with an exact solution, hence 0.
        Real outletBackflowStabilization = 0.0;
        Real vmsScale = 1.0;
        Real gradDivScale = 1.0;
        Real pressureScale = 1.0;
        Real stressDivScale = 1.0;
        Real stressScale = 1.0;
        bool useVMS = true;
        int conformationIterations = 10;
        Real conformationTolerance = 1.0e-10;
        Real newtonMaxStep = 2.0;

        /// @brief All the sides are walls: a box that receives no energy.
        bool closedBox = false;

        /// @brief The split terms of step n are projected with the parameters
        ///        of step n. Off, with those of the new step: the control of the
        ///        energy study.
        bool ownParameters = true;

        /**
         * @brief The advection of psi is projected with the convecting velocity of
         * its step. Off, with the new velocity: a control of the energy study.
         */
        bool ownVelocity = true;

        /**
         * @brief The parameter of the pressure gradient holds the inertia. Off,
         * its error does not decay with dt: the control of the time study.
         */
        bool pressureInertia = true;

        /// @brief Off, the fluid enters relaxed, psi = 0: no convergence.
        bool inletStress = true;
      };

      /// @brief Squared L2 norms of the errors and of the reference field.
      struct Errors
      {
        Real u = 0, gradU = 0, p = 0, sigma = 0, psi = 0;
        Real uRef = 0, gradURef = 0, pRef = 0, sigmaRef = 0, psiRef = 0;

        /// @return Relative errors, in the order of @ref ErrorName.
        ErrorArray getRelative() const
        {
          return {std::sqrt(u / uRef), std::sqrt((u + gradU) / (uRef + gradURef)),
            std::sqrt(p / pRef), std::sqrt(sigma / sigmaRef), std::sqrt(psi / psiRef)};
        }
      };

      /// @brief A stored discrete state (u, p, psi) on this solver's spaces.
      struct Snapshot
      {
        VectorGridFunctionType u;
        ScalarGridFunctionType p;
        VectorGridFunctionType psi;
      };

      ViscoelasticChannelTest(const Context::MPI& context, const Config& cfg,
        std::shared_ptr<const ExactSolution> exact)
        : m_cfg(cfg),
          m_exact(std::move(exact)),
          m_mesh(makeMesh(context, m_cfg)),
          m_vh(std::integral_constant<size_t, 1>{}, m_mesh, m_mesh.getSpaceDimension()),
          m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
          m_tauh(std::integral_constant<size_t, 1>{}, m_mesh,
            m_mesh.getSpaceDimension() * (m_mesh.getSpaceDimension() + 1) / 2),
          m_ch(m_mesh),
          m_u(m_vh),
          m_p(m_sh),
          m_v(m_vh),
          m_q(m_sh),
          m_uOld(m_vh),
          m_uIt(m_vh),
          m_transport(m_vh),
          m_psi(m_tauh),
          m_chi(m_tauh),
          m_psiOld(m_tauh),
          m_psiIt(m_tauh),
          m_tauK(m_ch),
          m_alphaP(m_ch),
          m_alpha1(m_ch),
          m_alpha2(m_ch),
          m_alpha3(m_ch),
          m_piConv(m_vh, "vt_proj_"),
          m_subscale(m_mesh),
          m_piDiv(m_sh, "vt_proj_"),
          m_piGradP(m_vh, "vt_proj_"),
          m_piDivSigma(m_vh, "vt_proj_"),
          m_piEps(m_tauh, "vt_proj_"),
          m_piAdvPsi(m_tauh, "vt_proj_"),
          m_flow(m_u, m_p, m_psi, m_v, m_q, m_chi),
          m_flowKSP(m_flow)
      {
        m_h = std::hypot(m_cfg.length / m_cfg.nx, 2.0 * m_cfg.halfHeight / m_cfg.ny);
      }

      Real getMeshSize() const
      {
        return m_h;
      }

      /// @brief From the exact state at t = 0 to t = T with steps dt.
      bool run(Real dt, Real T)
      {
        return run(dt, T, [] {});
      }

      /**
       * @brief Same, with an observer.
       * @param dt Time step.
       * @param T Final time.
       * @param observe Called on the initial state and after every step.
       * @return False if a step failed.
       */
      template <class Observer>
      bool run(Real dt, Real T, Observer&& observe)
      {
        m_dt = dt;
        m_t = 0.0;
        setInitialState();
        setupFlow();
        // The first step receives the terms of the initial state.
        updateParameters();
        m_piConv.project(Mult(Jacobian(m_uOld), m_uOld));
        projectSplitTerms();
        m_transport.setData(m_uOld.getData());
        observe();
        m_flowFieldSplitsSet = false;
        const int steps = static_cast<int>(std::lround(T / dt));
        for (int n = 0; n < steps; ++n)
        {
          m_t += m_dt;
          if (!solveFlow())
          {
            if (isRoot())
              Alert::Warning() << "[test] the flow solve failed at t = " << m_t
                               << Alert::Raise;
            return false;
          }
          observe();
        }
        return true;
      }

      /// @brief The parts of the energy of a state, see getEnergy.
      struct Energy
      {
        Real kinetic; ///< rho/2 (|u|^2 + |u'|^2), u' the convective subscale
        Real elastic; ///< eta_p/(2 lambda) tr(c - log c - I), c = exp(psi)
        Real stored; ///< The split terms, which the next step receives.

        /// @return Their sum.
        Real getTotal() const
        {
          return kinetic + elastic + stored;
        }
      };

      /**
       * @brief Returns the energy of the current state.
       *
       * The free energy of an Oldroyd-B fluid in a closed box, kinetic plus
       * elastic, only decreases. The stabilization keeps a third part from one
       * step to the next, with b the terms that projectSplitTerms projects:
       *
       *   dt/2 (alphaP |grad p|^2 + alpha2 |div u|^2 + alpha3 |eps(u)|^2)
       *   + dt s/2 (alpha1 s |div exp(psi)|^2 + w alpha3/2 |(a . grad) psi|^2),
       *
       * s = eta_p/lambda, w = getAdvectionWeight and a the convecting velocity of the
       * step. alphaP is alpha1 with the inertia. The psi equation is tested with
       * exp(psi) s/2 to cancel the work of the stress, hence the factors of the last
       * two.
       */
      Energy getEnergy()
      {
        const auto& ob = m_cfg.oldroydB;
        const auto& psiSol = m_psi.getSolution();
        const auto gradU = Jacobian(m_uOld);
        const auto gradP = Grad(m_p.getSolution());
        const auto advected = Mult(Jacobian(m_psiOld), m_transport);
        const Real s = ob.getModulus();
        const Real weight = getAdvectionWeight(ob.etaP, ob.lambda, ob.lambda);
        const LogConformation law(m_psiOld, m_uOld, ob.getModel(), m_psiRevision);
        const auto divStress = law.divExp(m_psiOld);
        const Errors sum = integrate([&](const Point& p, Errors& e, Real w) {
          const Eigen::Matrix2d psi = unpack(psiSol.getValue(p));
          const auto& subscale = m_subscale[p.getPolytope().getIndex()];
          e.u += w * 0.5 * m_cfg.rho *
            (toEigen(m_uOld.getValue(p)).squaredNorm() + subscale[0] * subscale[0] +
              subscale[1] * subscale[1]);
          e.sigma += w * ob.etaP / (2.0 * ob.lambda) *
            (planarExp(psi).trace() - psi.trace() - 2.0);

          const auto g = gradU.getValue(p);
          const Real div = g(0, 0) + g(1, 1);
          const Real shear = 0.5 * (g(0, 1) + g(1, 0));
          const Real strain = g(0, 0) * g(0, 0) + g(1, 1) * g(1, 1) + 2.0 * shear * shear;
          const Real transport = unpack(advected.getValue(p)).squaredNorm();
          e.p += w * 0.5 * m_dt *
            (m_cfg.pressureScale * m_alphaP.getValue(p) *
                toEigen(gradP.getValue(p)).squaredNorm() +
              m_alpha2.getValue(p) * div * div + m_alpha3.getValue(p) * strain +
              m_cfg.stressDivScale * s * s * m_alpha1.getValue(p) *
                toEigen(divStress.getValue(p)).squaredNorm() +
              0.5 * s * weight * m_alpha3.getValue(p) * transport);
        });
        return {sum.u, sum.sigma, sum.p};
      }

      /**
       * @brief Returns the largest part of a split term that the next step receives.
       *
       * The step keeps dt/2 |sqrt(alpha) b|^2 of each term b and gives
       * dt/2 |Pi_h[sqrt(alpha) b]|^2. The quotient of the two is at most one if the
       * projection has the parameters and the convecting velocity of the step. The
       * sum of the energies can hide a term that breaks this.
       */
      Real getReceived()
      {
        const auto& ob = m_cfg.oldroydB;
        const Real s = ob.getModulus();
        const LogConformation law(m_psiOld, m_uOld, ob.getModel(), m_psiRevision);
        const auto divStress = law.divExp(m_psiOld);
        const auto gradU = Jacobian(m_uOld);
        const auto gradP = Grad(m_p.getSolution());
        const auto advected = Mult(Jacobian(m_psiOld), m_transport);

        constexpr size_t Terms = 5;
        std::array<Real, Terms> kept{}, given{};
        integrate([&](const Point& p, Errors&, Real w) {
          const auto g = gradU.getValue(p);
          Eigen::Matrix2d eps;
          eps << g(0, 0), 0.5 * (g(0, 1) + g(1, 0)), 0.5 * (g(0, 1) + g(1, 0)), g(1, 1);
          const Real div = eps.trace(), piDiv = m_piDiv.get().getValue(p);
          const std::array<Real, Terms> own{
            m_alphaP.getValue(p) * toEigen(gradP.getValue(p)).squaredNorm(),
            m_alpha2.getValue(p) * div * div, m_alpha3.getValue(p) * eps.squaredNorm(),
            m_alpha1.getValue(p) * s * s * toEigen(divStress.getValue(p)).squaredNorm(),
            m_alpha3.getValue(p) * unpack(advected.getValue(p)).squaredNorm()};
          const std::array<Real, Terms> projected{
            toEigen(m_piGradP.get().getValue(p)).squaredNorm(), piDiv * piDiv,
            unpack(m_piEps.get().getValue(p)).squaredNorm(),
            toEigen(m_piDivSigma.get().getValue(p)).squaredNorm(),
            unpack(m_piAdvPsi.get().getValue(p)).squaredNorm()};
          for (size_t i = 0; i < Terms; ++i)
          {
            kept[i] += w * own[i];
            given[i] += w * projected[i];
          }
        });
        const auto& comm = m_mesh.getContext().getCommunicator();
        Real worst = 0.0;
        for (size_t i = 0; i < Terms; ++i)
        {
          const Real own = boost::mpi::all_reduce(comm, kept[i], std::plus<Real>());
          const Real next = boost::mpi::all_reduce(comm, given[i], std::plus<Real>());
          // A term that vanishes gives nothing, up to the tolerance of its projection.
          if (own > std::numeric_limits<Real>::epsilon() || std::isnan(own))
            worst = Maximum{}(worst, next / own);
        }
        return worst;
      }

      Snapshot snapshot()
      {
        Snapshot s{VectorGridFunctionType(m_vh), ScalarGridFunctionType(m_sh),
          VectorGridFunctionType(m_tauh)};
        s.u.setData(m_u.getSolution().getData());
        s.p.setData(m_p.getSolution().getData());
        s.psi.setData(m_psi.getSolution().getData());
        return s;
      }

      /// @brief Errors of the current state against the exact solution at t.
      Errors errorToExact(Real t)
      {
        const Real s = m_cfg.oldroydB.getModulus();
        const auto& uSol = m_u.getSolution();
        const auto& pSol = m_p.getSolution();
        const auto& psiSol = m_psi.getSolution();
        const auto J = Jacobian(uSol);
        return integrate([&](const Point& pt, Errors& e, Real w) {
          const auto& x = pt.getPhysicalCoordinates();
          const Eigen::Vector2d uh = toEigen(uSol.getValue(pt));
          const auto Jh = J.getValue(pt);
          Eigen::Matrix2d gh;
          gh << Jh(0, 0), Jh(0, 1), Jh(1, 0), Jh(1, 1);
          const Real ph = pSol.getValue(pt);
          const Eigen::Matrix2d psih = unpack(psiSol.getValue(pt));
          const Eigen::Matrix2d sh = s * (planarExp(psih) - Eigen::Matrix2d::Identity());

          const Eigen::Vector2d ue = m_exact->velocity(x(0), x(1), t);
          const Eigen::Matrix2d ge = m_exact->velocityGradient(x(0), x(1), t);
          const Real pe = m_exact->pressure(x(0), x(1), t);
          const Eigen::Matrix2d se = m_exact->stress(x(0), x(1), t);
          const Eigen::Matrix2d psie =
            logConformation(se, m_cfg.oldroydB.lambda, m_cfg.oldroydB.etaP);
          accumulate(e, w, uh - ue, gh - ge, ph - pe, sh - se, ue, ge, pe, se);
          e.psi += w * (psih - psie).squaredNorm();
          e.psiRef += w * psie.squaredNorm();
        });
      }

      /// @brief Errors of the current state against a stored one.
      Errors errorTo(const Snapshot& ref)
      {
        const Real s = m_cfg.oldroydB.getModulus();
        const auto& uSol = m_u.getSolution();
        const auto& pSol = m_p.getSolution();
        const auto& psiSol = m_psi.getSolution();
        const auto J = Jacobian(uSol);
        const auto JRef = Jacobian(ref.u);
        return integrate([&](const Point& pt, Errors& e, Real w) {
          const auto toMatrix = [](const auto& M) {
            Eigen::Matrix2d g;
            g << M(0, 0), M(0, 1), M(1, 0), M(1, 1);
            return g;
          };
          const Eigen::Vector2d uh = toEigen(uSol.getValue(pt));
          const Eigen::Vector2d ur = toEigen(ref.u.getValue(pt));
          const Eigen::Matrix2d gh = toMatrix(J.getValue(pt));
          const Eigen::Matrix2d gr = toMatrix(JRef.getValue(pt));
          const Real ph = pSol.getValue(pt);
          const Real pr = ref.p.getValue(pt);
          const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();
          const Eigen::Matrix2d psih = unpack(psiSol.getValue(pt));
          const Eigen::Matrix2d psir = unpack(ref.psi.getValue(pt));
          const Eigen::Matrix2d sh = s * (planarExp(psih) - I);
          const Eigen::Matrix2d sr = s * (planarExp(psir) - I);
          accumulate(e, w, uh - ur, gh - gr, ph - pr, sh - sr, ur, gr, pr, sr);
          e.psi += w * (psih - psir).squaredNorm();
          e.psiRef += w * psir.squaredNorm();
        });
      }

    private:
      bool isRoot() const
      {
        return m_mesh.getContext().getCommunicator().rank() == RootRank;
      }

      static Eigen::Vector2d toEigen(const Math::SpatialVector<Real>& v)
      {
        return Eigen::Vector2d(v(0), v(1));
      }

      static void accumulate(Errors& e, Real w, const Eigen::Vector2d& du,
        const Eigen::Matrix2d& dg, Real dp, const Eigen::Matrix2d& ds,
        const Eigen::Vector2d& u, const Eigen::Matrix2d& g, Real p,
        const Eigen::Matrix2d& s)
      {
        e.u += w * du.squaredNorm();
        e.gradU += w * dg.squaredNorm();
        e.p += w * dp * dp;
        e.sigma += w * ds.squaredNorm();
        e.uRef += w * u.squaredNorm();
        e.gradURef += w * g.squaredNorm();
        e.pRef += w * p * p;
        e.sigmaRef += w * s.squaredNorm();
      }

      /// @brief Sum of f over the cells of all the processes.
      template <class F>
      Errors integrate(F&& f) const
      {
        Errors local;
        Copos::Benchmarks::visitQuadrature(
          m_mesh, ErrorOrder, [&](const IntegrationPoint& ip, Real weight) {
            f(ip.getPoint(), local, weight);
          });

        const auto& comm = m_mesh.getContext().getCommunicator();
        const auto sum = [&](Real v) {
          return boost::mpi::all_reduce(comm, v, std::plus<Real>());
        };
        Errors out;
        out.u = sum(local.u);
        out.gradU = sum(local.gradU);
        out.p = sum(local.p);
        out.sigma = sum(local.sigma);
        out.psi = sum(local.psi);
        out.uRef = sum(local.uRef);
        out.gradURef = sum(local.gradURef);
        out.pRef = sum(local.pRef);
        out.sigmaRef = sum(local.sigmaRef);
        out.psiRef = sum(local.psiRef);
        return out;
      }

      /// @brief The channel (0, L) x (-H, H), nx x ny squares cut in two.
      static MeshType makeMesh(const Context::MPI& context, const Config& cfg)
      {
        return Copos::Run::shareMesh(context, [&] {
          Geometry::Mesh<Context::Local> mesh;
          mesh = mesh.UniformGrid(Polytope::Type::Triangle, {cfg.nx + 1, cfg.ny + 1});
          for (auto it = mesh.getVertex(); it; ++it)
          {
            Math::SpatialPoint x = mesh.getVertexCoordinates(it->getIndex());
            x(0) = x(0) * cfg.length / static_cast<Real>(cfg.nx);
            x(1) =
              -cfg.halfHeight + x(1) * 2.0 * cfg.halfHeight / static_cast<Real>(cfg.ny);
            mesh.setVertexCoordinates(it->getIndex(), x);
          }
          mesh.flush();

          Copos::Run::computeConnectivity(mesh);

          const Real eps = 1.0e-9 * cfg.length;
          std::vector<std::pair<Index, Attribute>> tags;
          for (auto it = mesh.getBoundary(); it; ++it)
          {
            Math::SpatialPoint c(2);
            c.setZero();
            for (const auto& v : it->getVertices())
              c += mesh.getVertexCoordinates(v);
            c /= static_cast<Real>(it->getVertices().size());
            Attribute a = Wall;
            if (cfg.closedBox)
              a = Wall;
            else if (c(0) < eps)
              a = Inlet;
            else if (c(0) > cfg.length - eps)
              a = Outlet;
            tags.emplace_back(it->getIndex(), a);
          }
          for (const auto& [f, a] : tags)
            mesh.setAttribute({1, f}, a);
          return mesh;
        });
      }

      void setInitialState()
      {
        const size_t dim = m_mesh.getSpaceDimension();
        m_uOld.project(
          VectorFunction(dim, [this](const Point& p) -> Math::SpatialVector<Real> {
            const auto& x = p.getPhysicalCoordinates();
            const Eigen::Vector2d u = m_exact->velocity(x(0), x(1), 0.0);
            return Math::SpatialVector<Real>{{u(0), u(1)}};
          }));
        m_psiOld.project(
          VectorFunction(size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
            const auto& x = p.getPhysicalCoordinates();
            return pack(logConformation(m_exact->stress(x(0), x(1), 0.0),
              m_cfg.oldroydB.lambda, m_cfg.oldroydB.etaP));
          }));
        m_p.getSolution().project(RealFunction([this](const Point& p) {
          const auto& x = p.getPhysicalCoordinates();
          return m_exact->pressure(x(0), x(1), 0.0);
        }));
        m_uIt.setData(m_uOld.getData());
        m_u.getSolution().setData(m_uOld.getData());
        m_psiIt.setData(m_psiOld.getData());
        m_psi.getSolution().setData(m_psiOld.getData());
        ++m_psiRevision;
        m_subscale = ConvectiveSubscale(m_mesh);
      }

      // ---- The operators of the solver ---------------------------------------
      void setupFlow()
      {
        const size_t dim = m_mesh.getSpaceDimension();
        const auto normal = BoundaryNormal(m_mesh);
        const Real rho = m_cfg.rho;
        const Real dt = m_dt;
        const auto& ob = m_cfg.oldroydB;
        const Real etaS = ob.etaS;
        const Real s = ob.getModulus();
        const Real chiScale = 2.0;
        const Real weight = getAdvectionWeight(ob.etaP, ob.lambda, ob.lambda);

        const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
        const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
        const auto convU = Mult(Jacobian(m_u), m_uOld);
        const auto temam = Div(m_uOld) * Dot(m_u, m_v);
        const auto outletBackflow =
          0.5 * rho * m_cfg.outletBackflowStabilization * entering(m_uOld, normal);

        // Exact data at the current time m_t.
        VectorFunction inletVelocity(
          dim, [this](const Point& p) -> Math::SpatialVector<Real> {
            const auto& x = p.getPhysicalCoordinates();
            const Eigen::Vector2d u = m_exact->velocity(x(0), x(1), m_t);
            return Math::SpatialVector<Real>{{u(0), u(1)}};
          });
        VectorFunction inletPsi(
          size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
            if (!m_cfg.inletStress)
              return pack(Eigen::Matrix2d::Zero());
            const auto& x = p.getPhysicalCoordinates();
            return pack(logConformation(m_exact->stress(x(0), x(1), m_t),
              m_cfg.oldroydB.lambda, m_cfg.oldroydB.etaP));
          });
        // t = (2 eta_s eps(u) + sigma - p I) n, n = e_x on the outlet x = L.
        VectorFunction outletTraction(
          dim, [this, etaS](const Point& p) -> Math::SpatialVector<Real> {
            const auto& x = p.getPhysicalCoordinates();
            const Eigen::Matrix2d g = m_exact->velocityGradient(x(0), x(1), m_t);
            const Eigen::Matrix2d T = etaS * (g + g.transpose()) +
              m_exact->stress(x(0), x(1), m_t) -
              m_exact->pressure(x(0), x(1), m_t) * Eigen::Matrix2d::Identity();
            return Math::SpatialVector<Real>{{T(0, 0), T(1, 0)}};
          });

        // Force and source of psi, zero except for a manufactured flow.
        const PointwiseVector force(
          [this](const Point& p) {
            const auto& x = p.getPhysicalCoordinates();
            return m_exact->force(x(0), x(1), m_t);
          },
          SourceOrder);
        const PointwiseTensor source(
          [this](const Point& p) {
            const auto& x = p.getPhysicalCoordinates();
            return m_exact->source(x(0), x(1), m_t);
          },
          SourceOrder);

        const auto streamV = Mult(Jacobian(m_v), m_uOld);
        const SubscaleFunction subscale(m_subscale, dim);
        const auto X = tensor(m_chi);
        const auto I =
          MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

        const LogConformation law(m_psiIt, m_uIt, ob.getModel(), m_psiRevision);

        const auto T = law.dexp(m_psi);
        const auto C = law.exp() - law.dexp(m_psiIt);
        const auto known = law.N() - law.jacobianN(m_psiIt) - law.velocityMap(m_uIt) -
          (1.0 / dt) * tensor(m_psiOld) - advection(m_psiIt, m_uIt);

        m_flow =
          // ---- Momentum, sigma = s (exp(psi) - I) ----------------------------
          (rho / dt) * Integral(m_u, m_v) - (rho / dt) * Integral(m_uOld, m_v) +
          rho * Integral(Dot(convU, m_v)) + 0.5 * rho * Integral(temam) +
          2.0 * etaS * Integral(symU, symV) + s * Integral(T, symV) +
          s * Integral(C, symV) - s * Integral(I, symV) - Integral(m_p, Div(m_v)) -
          Integral(Dot(force, m_v))
          // ---- Continuity -----------------------------------------------------
          + Integral(Div(m_u), m_q) +
          m_cfg.pressurePenalty * Integral(m_p, m_q)
          // ---- Constitutive, psi form, BDF1, Newton ------------------------------
          + Integral(
              (1.0 / dt) * tensor(m_psi) + law.jacobianN(m_psi) + advection(m_psi, m_uIt),
              X) +
          Integral(advection(m_psiIt, m_u) + law.velocityMap(m_u), X) +
          Integral(known, X) -
          Integral(source, X)
          // ---- S1 ---------------------------------------------------------------
          + rho * rho * Integral(m_tauK * convU, streamV) -
          rho * rho *
            Integral(m_tauK * (m_piConv.get() + (1.0 / dt) * subscale), streamV) +
          m_cfg.pressureScale * Integral(m_alphaP * Grad(m_p), Grad(m_q)) -
          m_cfg.pressureScale * Integral(Sqrt(m_alphaP) * m_piGradP.get(), Grad(m_q)) +
          chiScale * m_cfg.stressDivScale * s *
            Integral(m_alpha1 * law.divExpDerivative(m_psi), divergence(m_chi)) -
          chiScale * m_cfg.stressDivScale * s *
            Integral(m_alpha1 * law.divExpKnown(), divergence(m_chi)) -
          chiScale * m_cfg.stressDivScale *
            Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi))
          // ---- S2 ---------------------------------------------------------------
          + Integral(m_alpha2 * Div(m_u), Div(m_v)) -
          Integral(Sqrt(m_alpha2) * m_piDiv.get(), Div(m_v))
          // ---- S3 ---------------------------------------------------------------
          + Integral(m_alpha3 * symU, symV) -
          Integral(Sqrt(m_alpha3) * tensor(m_piEps.get()), symV) +
          weight *
            Integral(m_alpha3 * advection(m_psi, m_uOld), advection(m_chi, m_uOld)) -
          weight *
            Integral(Sqrt(m_alpha3) * tensor(m_piAdvPsi.get()), advection(m_chi, m_uOld))
          // ---- Boundary: exact traction on the outlet ------------------------------
          - BoundaryIntegral(Dot(outletTraction, m_v)).over(Outlet) +
          BoundaryIntegral(outletBackflow * Dot(m_u, m_v)).over(Outlet) +
          DirichletBC(m_u, inletVelocity).on(Inlet) +
          DirichletBC(m_u, Zero(dim)).on(Wall) + DirichletBC(m_psi, inletPsi).on(Inlet);
      }

      /**
       * @brief Projects the split terms, Pi_h[sqrt(alpha) b], of the step just
       *        solved, as the solver does: its solution is (u^k, psi^k), its
       *        convecting velocity still u^n.
       */
      void projectSplitTerms()
      {
        m_piDiv.project(Sqrt(m_alpha2) * Div(m_uIt));
        m_piGradP.project(Sqrt(m_alphaP) * Grad(m_p.getSolution()));
        const auto& ob = m_cfg.oldroydB;
        const Real s = ob.getModulus();
        const LogConformation law(m_psiIt, m_uIt, ob.getModel(), m_psiRevision);
        const auto twoEps = Jacobian(m_uIt) + Transpose(Jacobian(m_uIt));
        m_piDivSigma.project(Sqrt(m_alpha1) * (s * law.divExp(m_psiIt)));
        m_piEps.project(Sqrt(m_alpha3) * voigt(0.5 * twoEps));
        const auto& a = m_cfg.ownVelocity ? m_uOld : m_uIt;
        m_piAdvPsi.project(Sqrt(m_alpha3) * Mult(Jacobian(m_psiIt), a));
      }

      /// @brief Evaluates the parameters at u^n, the convecting velocity of the step.
      void updateParameters()
      {
        const Real rho = m_cfg.rho;
        const auto& [etaS, etaP, lambda] = m_cfg.oldroydB;
        const auto speed = [this](const Point& p) {
          const auto u = m_uOld.getValue(p);
          return std::sqrt(Math::dot(u, u));
        };
        const auto tau1 = [=](const Point& p) {
          return getMomentumScale(cellSize(p), etaS / rho, speed(p));
        };
        projectParameters(m_tauK, m_alphaP, m_alpha1, m_alpha2, tau1,
          {rho, m_dt, m_cfg.useVMS ? m_cfg.vmsScale : 0.0,
            m_cfg.useVMS ? m_cfg.gradDivScale : 0.0});
        // tau_1/rho, the parameter of a stationary problem.
        if (!m_cfg.pressureInertia)
          m_alphaP.setData(m_alpha1.getData());
        m_alpha3.project(RealFunction([=, this](const Point& p) {
          return m_cfg.stressScale *
            getStressParameter(cellSize(p), 1.0, etaP, lambda, speed(p),
              Jacobian(m_uOld).getValue(p).norm());
        }));
        if (!m_cfg.ownParameters)
          projectSplitTerms();
      }

      /**
       * @brief Hands the subscales of the step just solved to the next one, before
       * u^n is overwritten.
       */
      void advanceSubscales()
      {
        const Real rho = m_cfg.rho;
        const size_t D = m_mesh.getDimension();
        m_subscale.advance(
          m_mesh, Mult(Jacobian(m_uIt), m_uOld) - m_piConv.get(),
          [&](Index cell) { return rho * m_tauK[m_ch.getGlobalIndex({D, cell}, 0)]; },
          m_dt);
        m_piConv.project(Mult(Jacobian(m_uIt), m_uIt));
        projectSplitTerms();
        m_transport.setData(m_uOld.getData());
      }

      bool solveFlow()
      {
        updateParameters();

        for (int k = 0; k < m_cfg.conformationIterations; ++k)
        {
          m_flow.assemble();
          if (!m_flowFieldSplitsSet)
          {
            m_flow.setFieldSplits();
            m_flowFieldSplitsSet = true;
          }
          m_flow.solve(m_flowKSP);

          if (!Copos::Run::hasConverged(m_flowKSP.getHandle()))
            return false;

          const auto [step, increment, part] =
            moveIterates({{&m_psi.getSolution().getData(), &m_psiIt.getData()}},
              {&m_u.getSolution().getData(), &m_uIt.getData()}, m_cfg.newtonMaxStep);
          if (!std::isfinite(increment))
            return false;
          ++m_psiRevision;
          if (part == 1.0 && increment < m_cfg.conformationTolerance)
            break;
        }

        advanceSubscales();
        m_uOld.setData(m_uIt.getData());
        m_u.getSolution().setData(m_uIt.getData());
        m_psiOld.setData(m_psiIt.getData());
        m_psi.getSolution().setData(m_psiIt.getData());
        ++m_psiRevision;

        return Copos::Run::getLargestEntry(m_uOld.getData()) < 1.0e3;
      }

      Config m_cfg;
      std::shared_ptr<const ExactSolution> m_exact;
      MeshType m_mesh;
      Real m_h = 0.0;

      VectorFESType m_vh;
      ScalarFESType m_sh;
      VectorFESType m_tauh;
      CellFESType m_ch;

      VectorTrialFunctionType m_u;
      ScalarTrialFunctionType m_p;
      VectorTestFunctionType m_v;
      ScalarTestFunctionType m_q;
      VectorGridFunctionType m_uOld;
      VectorGridFunctionType m_uIt;

      /// @brief The convecting velocity of the last step, for getEnergy.
      VectorGridFunctionType m_transport;
      VectorTrialFunctionType m_psi;
      VectorTestFunctionType m_chi;
      VectorGridFunctionType m_psiOld;
      VectorGridFunctionType m_psiIt;
      Copos::Flow::Planar::LogRevision m_psiRevision;

      CellGridFunctionType m_tauK;
      CellGridFunctionType m_alphaP;
      CellGridFunctionType m_alpha1;
      CellGridFunctionType m_alpha2;
      CellGridFunctionType m_alpha3;
      Heart::OrthogonalProjection<VectorFESType> m_piConv;
      ConvectiveSubscale m_subscale;
      Heart::OrthogonalProjection<ScalarFESType> m_piDiv;
      Heart::OrthogonalProjection<VectorFESType> m_piGradP;
      Heart::OrthogonalProjection<VectorFESType> m_piDivSigma;
      Heart::OrthogonalProjection<VectorFESType> m_piEps;
      Heart::OrthogonalProjection<VectorFESType> m_piAdvPsi;

      FlowProblemType m_flow;
      Solver::KSP m_flowKSP;

      Real m_t = 0.0;
      Real m_dt = 0.0;
      bool m_flowFieldSplitsSet = false;
  };

  // ==========================================================================
  // Studies
  // ==========================================================================
  struct Options
  {
    std::string study = "all";
    int levels = 4;
    int n0 = 2; ///< space study: cells across 2H on the coarsest mesh
    Real dt0 = 1.0 / 24.0; ///< space study: dt on the coarsest mesh
    int n = 16; ///< time study: cells across 2H
    int steps0 = 20; ///< time study: steps per period on the coarsest level
    Real amplitude = 0.5;
    Real womersley = std::sqrt(2.0 * M_PI);
    Real orderSlack = -1.0; ///< >= 0 checks the orders, see checkOrders
    bool upperConvected = true; ///< manufactured studies: off is the control
    ViscoelasticChannelTest::Config solver;
  };

  Real order(Real coarse, Real fine, Real ratio)
  {
    if (!(coarse > 0.0) || !(fine > 0.0))
      return std::numeric_limits<Real>::quiet_NaN();
    return std::log(coarse / fine) / std::log(ratio);
  }

  std::string ord(Real v)
  {
    std::ostringstream os;
    if (std::isnan(v))
      os << "   - ";
    else
      os << std::fixed << std::setprecision(2) << std::setw(5) << v;
    return os.str();
  }

  /// @brief Orders of equal-order P1 elements, see @ref ErrorName.
  constexpr ErrorArray SpaceOrder{2.0, 1.0, 1.0, 1.0, 1.0};

  /// @brief The same errors for backward Euler.
  constexpr ErrorArray TimeOrder{1.0, 1.0, 1.0, 1.0, 1.0};

  /// @brief Errors of the runs of a refinement, with the step or the size of each.
  using ErrorTable = std::vector<std::pair<Real, ErrorArray>>;

  /// @brief Observed orders of the run `i` with respect to the previous one.
  ErrorArray getObservedOrders(const ErrorTable& table, size_t i)
  {
    ErrorArray orders;
    orders.fill(std::numeric_limits<Real>::quiet_NaN());
    for (size_t k = 0; i > 0 && k < orders.size(); ++k)
      orders[k] = order(
        table[i - 1].second[k], table[i].second[k], table[i - 1].first / table[i].first);
    return orders;
  }

  /// @brief Prints the errors and their orders.
  void print(const ErrorTable& table, const std::string& refined)
  {
    std::cout << "   " << std::left << std::setw(8) << refined;
    for (const char* name : ErrorName)
      std::cout << "  " << std::setw(8) << name << "   ord";
    std::cout << std::right << '\n';
    for (size_t i = 0; i < table.size(); ++i)
    {
      const auto& [size, errors] = table[i];
      const ErrorArray orders = getObservedOrders(table, i);
      std::cout << "   " << std::scientific << std::setprecision(2) << size;
      for (size_t k = 0; k < errors.size(); ++k)
        std::cout << "  " << errors[k] << ' ' << ord(orders[k]);
      std::cout << '\n';
    }
    std::cout << std::defaultfloat << std::setprecision(6) << std::flush;
  }

  /**
   * @brief Writes tables of the same runs side by side.
   * @param[in] file File.
   * @param[in] refined Name of the first column.
   * @param[in] tables Prefix of the columns of each table, and the table.
   */
  void write(const std::string& file, const std::string& refined,
    const std::vector<std::pair<std::string, ErrorTable>>& tables)
  {
    std::ofstream csv(file);
    csv << refined;
    for (const auto& [prefix, table] : tables)
    {
      for (const char* name : {"u_L2", "u_H1", "p_L2", "sigma_L2", "psi_L2"})
        csv << ',' << prefix << name;
    }
    csv << '\n';
    for (size_t i = 0; i < tables.front().second.size(); ++i)
    {
      csv << tables.front().second[i].first;
      for (const auto& [prefix, table] : tables)
      {
        for (const Real e : table[i].second)
          csv << ',' << e;
      }
      csv << '\n';
    }
    std::cout << "Written " << file << std::endl;
  }

  /// @brief Whether the last orders reach the expected ones less `slack`, if it is set.
  bool checkOrders(const ErrorTable& table, const ErrorArray& expected, Real slack)
  {
    if (slack < 0.0)
      return true;
    if (table.size() < 2)
      throw std::runtime_error("-vt_order_slack needs two levels.");
    const ErrorArray observed = getObservedOrders(table, table.size() - 1);
    bool ok = true;
    for (size_t k = 0; k < observed.size(); ++k)
    {
      // A NaN has to fail as well.
      if (observed[k] >= expected[k] - slack)
        continue;
      ok = false;
      std::cout << "Order of " << ErrorName[k] << " is " << ord(observed[k])
                << ", expected " << ord(expected[k]) << std::endl;
    }
    return ok;
  }

  /**
   * @brief Halves h and compares each run with the exact solution at the end.
   * @param[in] context Processes.
   * @param[in] opt Options: coarsest mesh and step, levels and slack.
   * @param[in] cfg Fluid and channel. The mesh is that of each level.
   * @param[in] exact Exact solution.
   * @param[in] T Final time.
   * @param[in] stepRatio Division of dt when h is halved.
   * @param[in] file File of the errors.
   * @param[in] root Whether this process prints.
   * @return Zero if the runs end and the orders are the expected ones.
   */
  int refineMesh(const Context::MPI& context, const Options& opt,
    ViscoelasticChannelTest::Config cfg,
    const std::shared_ptr<const ExactSolution>& exact, Real T, int stepRatio,
    const std::string& file, bool root)
  {
    ErrorTable table;
    Real dt = opt.dt0;
    for (int l = 0; l < opt.levels; ++l, dt /= stepRatio)
    {
      const int n = opt.n0 << l;
      cfg.ny = static_cast<size_t>(n);
      cfg.nx = static_cast<size_t>(std::lround(n * cfg.length / (2.0 * cfg.halfHeight)));
      ViscoelasticChannelTest test(context, cfg, exact);
      if (root)
        std::cout << "  level " << l << ": " << cfg.nx << "x" << cfg.ny
                  << " squares, h=" << test.getMeshSize() << ", dt=" << dt << ", "
                  << std::lround(T / dt) << " steps ..." << std::endl;
      if (!test.run(dt, T))
        return 1;
      table.emplace_back(test.getMeshSize(), test.errorToExact(T).getRelative());
    }
    if (root)
    {
      std::cout << "\n  relative errors at t = T\n";
      print(table, "h");
      write(file, "h", {{"e_", table}});
    }
    return checkOrders(table, SpaceOrder, opt.orderSlack) ? 0 : 1;
  }

  /**
   * @brief Halves dt on the mesh opt.n and compares each run with one of a step four
   *        times shorter than the last, which leaves the error of the time alone.
   *
   * The parameters are those of @ref refineMesh.
   */
  int refineStep(const Context::MPI& context, const Options& opt,
    ViscoelasticChannelTest::Config cfg,
    const std::shared_ptr<const ExactSolution>& exact, Real T, const std::string& file,
    bool root)
  {
    cfg.ny = static_cast<size_t>(opt.n);
    cfg.nx =
      static_cast<size_t>(std::lround(opt.n * cfg.length / (2.0 * cfg.halfHeight)));
    ViscoelasticChannelTest test(context, cfg, exact);
    const Real dtRef = T / static_cast<Real>(4 * (opt.steps0 << (opt.levels - 1)));
    if (root)
      std::cout << "  mesh " << cfg.nx << "x" << cfg.ny << " (h=" << test.getMeshSize()
                << "), reference: dt = " << dtRef << " ..." << std::endl;
    if (!test.run(dtRef, T))
      return 1;
    const auto reference = test.snapshot();

    ErrorTable total, temporal;
    for (int l = 0; l < opt.levels; ++l)
    {
      const int steps = opt.steps0 << l;
      const Real dt = T / static_cast<Real>(steps);
      if (root)
        std::cout << "  level " << l << ": dt=" << dt << " (" << steps << " steps) ..."
                  << std::endl;
      if (!test.run(dt, T))
        return 1;
      total.emplace_back(dt, test.errorToExact(T).getRelative());
      temporal.emplace_back(dt, test.errorTo(reference).getRelative());
    }

    if (root)
    {
      std::cout << "\n  relative errors at t = T against the reference\n";
      print(temporal, "dt");
      std::cout << "\n  the same against the exact solution, with those of the mesh\n";
      print(total, "dt");
      write(file, "dt", {{"ex_", total}, {"ref_", temporal}});
    }
    return checkOrders(temporal, TimeOrder, opt.orderSlack) ? 0 : 1;
  }

  /// @brief Pacheco & Castillo, Sec. 5.1.4: h and dt halved together.
  int spaceStudy(const Context::MPI& context, const Options& opt, bool root)
  {
    const Real nu0 = 1.0, U = 1.0, H = 1.0, L = 3.0, tStar = 2.0, T = 10.0;
    Real beta = 0.5, lambda = 0.1;
    readOption("-vt_beta", beta, 0, 1);
    readOption("-vt_lambda", lambda, 0);

    auto cfg = opt.solver;
    cfg.length = L;
    cfg.halfHeight = H;
    cfg.rho = 1.0;
    cfg.oldroydB = {beta * nu0, (1.0 - beta) * nu0, lambda};
    const auto exact = std::make_shared<RampedChannel>(
      U, H, L, cfg.oldroydB.etaS, cfg.oldroydB.etaP, lambda, tStar);

    if (root)
      std::cout << "\n[space] ramped channel (Pacheco & Castillo 2023, Sec. 5.1.4): nu0="
                << nu0 << " beta=" << beta << " lambda=" << lambda << " U=" << U
                << " H=" << H << " L=" << L << " t*=" << tStar << " T=" << T
                << "  We=lambda U/H=" << lambda * U / H << "\n";
    return refineMesh(context, opt, cfg, exact, T, 2, "vt_space.csv", root);
  }

  /// @brief Exact pulsatile Oldroyd-B channel flow: dt halved on a fixed mesh.
  int timeStudy(const Context::MPI& context, const Options& opt, bool root)
  {
    const Real rho = 1.0, eta0 = 1.0, U = 1.0, h = 1.0, L = 2.0;
    Real beta = 0.5, lambda = 0.5;
    readOption("-vt_beta", beta, 0, 1);
    readOption("-vt_lambda", lambda, 0);
    // Wo = h sqrt(omega rho/eta_0)
    const Real omega = opt.womersley * opt.womersley * eta0 / (rho * h * h);

    auto cfg = opt.solver;
    cfg.length = L;
    cfg.halfHeight = h;
    cfg.rho = rho;
    cfg.oldroydB = {beta * eta0, (1.0 - beta) * eta0, lambda};
    const auto exact = std::make_shared<MaxwellWomersley>(
      U, opt.amplitude, h, L, omega, rho, cfg.oldroydB.etaS, cfg.oldroydB.etaP, lambda);
    const Real T = exact->getPeriod();
    if (root)
      std::cout << "\n[time] pulsatile Oldroyd-B channel (exact): beta=" << beta
                << " lambda=" << lambda << " Wo=" << opt.womersley
                << " A=" << opt.amplitude << "  period T=" << T
                << "  De=lambda/T=" << lambda / T
                << ", one period from the exact state\n";
    return refineStep(context, opt, cfg, exact, T, "vt_time.csv", root);
  }

  /**
   * @brief The manufactured flow at the Weissenberg number -vt_lambda, from its exact
   *        state to t = 1.
   * @param[in] context Processes.
   * @param[in] opt Options.
   * @param[in] inTime Halves dt on a fixed mesh. Otherwise halves h and divides dt by
   *            four.
   * @param[in] root Whether this process prints.
   * @return Zero if the sources are right and the orders are the expected ones.
   */
  int manufacturedStudy(
    const Context::MPI& context, const Options& opt, bool inTime, bool root)
  {
    // The differences leave 3e-11 with Wi = 0.1 and 4e-8 with Wi = 100.
    constexpr Real SourceTolerance = 1.0e-6;
    constexpr Real T = 1.0;
    Real beta = 0.5, lambda = 1.0;
    readOption("-vt_beta", beta, 0, 1);
    readOption("-vt_lambda", lambda, 0);

    auto cfg = opt.solver;
    cfg.length = 2.0;
    cfg.halfHeight = 1.0;
    cfg.rho = 1.0;
    cfg.oldroydB = {beta, 1.0 - beta, lambda};
    const auto exact = std::make_shared<ManufacturedFlow>(cfg.length, cfg.rho,
      cfg.oldroydB.etaS, cfg.oldroydB.etaP, lambda, opt.upperConvected);

    const Real sourceError = exact->getSourceError();
    const bool wrong = !(sourceError < SourceTolerance);
    if (root)
      std::cout << "\n[manufactured] beta=" << beta << " Wi=" << lambda
                << "; sources against differences of the equations: " << sourceError
                << (wrong ? "  WRONG SOURCE" : "") << '\n';
    const int status = inTime
      ? refineStep(context, opt, cfg, exact, T, "vt_manufactured_time.csv", root)
      : refineMesh(context, opt, cfg, exact, T, 4, "vt_manufactured.csv", root);
    return wrong ? 1 : status;
  }

  /**
   * @brief Energy of a vortex that decays in a closed box, in the regimes where
   *        the elasticity, the inertia or the relaxation dominate.
   *
   * No force acts, so the total energy has to decrease at every step. The
   * logarithm keeps the conformation positive but proves no bound for the
   * discrete step, hence the measure.
   *
   * @return Zero if no case gains energy in any step.
   */
  int energyStudy(const Context::MPI& context, const Options& opt, bool root)
  {
    struct Case
    {
      Real lambda; ///< Relaxation time.
      Real viscosity; ///< Total viscosity.
      Real beta; ///< Share of the solvent in it.
      Real timeStep; ///< Time step.
    };

    constexpr std::array<Case, 6> Cases{
      {{0.2, 1.0, 1.0e-3, 0.05}, {0.2, 1.0e-2, 1.0e-3, 0.5}, {2.0, 1.0, 1.0e-3, 0.5},
        {2.0, 100.0, 0.1, 0.5}, {20.0, 1.0, 1.0e-3, 0.5}, {20.0, 1.0e-2, 0.1, 0.05}}};
    constexpr int Steps = 15;
    constexpr size_t Cells = 4;
    // Newton stops at a relative increment of 1e-10, the projections at 1e-12.
    constexpr Real RoundOff = 1.0e-7;

    if (root)
      std::printf(
        "\n[energy] vortex in a closed box, %zux%zu squares, %d steps; energies over "
        "the initial total\n  lambda  viscosity   beta     dt   stored(0)  largest "
        "growth in a step  kinetic+elastic peak  final total  received/kept\n",
        Cells, Cells, Steps);
    int failures = 0;
    for (const auto& c : Cases)
    {
      auto cfg = opt.solver;
      cfg.closedBox = true;
      cfg.length = 1.0;
      cfg.halfHeight = 0.5;
      cfg.nx = cfg.ny = Cells;
      cfg.rho = 1.0;
      cfg.pressurePenalty = 1.0e-9;
      cfg.oldroydB.etaS = c.beta * c.viscosity;
      cfg.oldroydB.etaP = (1.0 - c.beta) * c.viscosity;
      cfg.oldroydB.lambda = c.lambda;

      ViscoelasticChannelTest test(context, cfg, std::make_shared<ClosedVortex>());
      std::vector<ViscoelasticChannelTest::Energy> energy;
      Real received = 0.0;
      const bool finished = test.run(c.timeStep, c.timeStep * Steps, [&] {
        energy.push_back(test.getEnergy());
        received = Maximum{}(received, test.getReceived());
      });
      const Real initial = energy.front().getTotal();
      Real growth = -1.0, peak = 0.0;
      for (size_t i = 0; i < energy.size(); ++i)
      {
        peak = Maximum{}(peak, (energy[i].kinetic + energy[i].elastic) / initial);
        if (i > 0)
        {
          growth = Maximum{}(
            growth, (energy[i].getTotal() - energy[i - 1].getTotal()) / initial);
        }
      }
      // Written so that a value that is not a number fails.
      const bool gained = !(growth <= RoundOff);
      const bool exceeded = !(received <= 1.0 + RoundOff);
      failures += gained || exceeded || !finished;
      if (root)
      {
        const char* verdict = "";
        if (!finished)
          verdict = "  STEP FAILED";
        else if (gained)
          verdict = "  GAINS ENERGY";
        else if (exceeded)
          verdict = "  A TERM GIVES MORE THAN IT KEPT";
        std::printf("%8.3g %10.3g %6.3g %6.3g %11.3f %+24.3e %21.3f %12.3e %14.6f%s\n",
          c.lambda, c.viscosity, c.beta, c.timeStep, energy.front().stored / initial,
          growth, peak, energy.back().getTotal() / initial, received, verdict);
      }
    }
    return failures == 0 ? 0 : 1;
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    using namespace Rodin::Examples::ViscoelasticFluids;

    Copos::Run::setDirectSolver();
    // The projections are mass solves: tight, so they do not pollute the rates.
    Copos::Run::setDefaultOption("-vt_proj_ksp_rtol", "1e-12");

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(env, world);
    const bool root = world.rank() == RootRank;

    Options opt;
    readOption("-vt_study", opt.study);
    readOption("-vt_levels", opt.levels, 1);
    readOption("-vt_n0", opt.n0, 1);
    readOption("-vt_dt0", opt.dt0, 0);
    readOption("-vt_order_slack", opt.orderSlack);
    readOption("-vt_n", opt.n, 1);
    readOption("-vt_steps0", opt.steps0, 1);
    readOption("-vt_amplitude", opt.amplitude);
    readOption("-vt_wo", opt.womersley, 0);
    readOption("-vt_conformation_its", opt.solver.conformationIterations, 1);
    readOption("-vt_conformation_tol", opt.solver.conformationTolerance, 0);
    readOption("-vt_newton_max_step", opt.solver.newtonMaxStep, 0);
    readOption("-vt_backflow", opt.solver.outletBackflowStabilization, 0);
    readOption("-vt_inlet_stress", opt.solver.inletStress);
    readOption("-vt_vms", opt.solver.useVMS);
    readOption("-vt_vms_scale", opt.solver.vmsScale, 0);
    readOption("-vt_graddiv_scale", opt.solver.gradDivScale, 0);
    readOption("-vt_pressure_scale", opt.solver.pressureScale, 0);
    readOption("-vt_stress_div_scale", opt.solver.stressDivScale, 0);
    readOption("-vt_stress_scale", opt.solver.stressScale, 0);
    readOption("-vt_own_parameters", opt.solver.ownParameters);
    readOption("-vt_own_velocity", opt.solver.ownVelocity);
    readOption("-vt_pressure_inertia", opt.solver.pressureInertia);
    readOption("-vt_upper_convected", opt.upperConvected);

    const std::array<std::pair<std::string, std::function<int()>>, 5> studies{
      {{"space", [&] { return spaceStudy(context, opt, root); }},
        {"time", [&] { return timeStudy(context, opt, root); }},
        {"manufactured", [&] { return manufacturedStudy(context, opt, false, root); }},
        {"manufactured_time",
          [&] { return manufacturedStudy(context, opt, true, root); }},
        {"energy", [&] { return energyStudy(context, opt, root); }}}};
    const bool all = opt.study == "all";
    if (!all && std::ranges::find(studies, opt.study, [](const auto& s) {
          return s.first;
        }) == studies.end())
      throw std::runtime_error(
        "-vt_study must be space, time, manufactured, manufactured_time, energy or all.");
    if (root)
      std::cout
        << "Log-conformation Oldroyd-B (psi form, Newton, P1/P1/P1, BDF1, split OSS): "
           "convergence tests"
        << std::endl;

    int status = 0;
    for (const auto& [name, run] : studies)
    {
      if (status == 0 && (all || opt.study == name))
        status = run();
    }
    return status;
  });
}

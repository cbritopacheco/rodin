/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file SubscaleParameters.h
 * @brief Parameters of the subscales of the viscoelastic flows.
 */
#ifndef COPOS_FLOW_SUBSCALEPARAMETERS_H
#define COPOS_FLOW_SUBSCALEPARAMETERS_H

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/CellSize.h"

namespace Copos::Flow
{
  /**
   * @brief Time scale tau_1 of the subscales of the velocity (Codina).
   * @param[in] h Length of the cell (m).
   * @param[in] nu Kinematic viscosity of the solvent (m^2/s).
   * @param[in] speed Speed of the flow (m/s).
   * @return @f$(4 \nu / h^2 + 2 |u| / h)^{-1}@f$ (s).
   */
  inline Rodin::Real getMomentumScale(Rodin::Real h, Rodin::Real nu, Rodin::Real speed)
  {
    return 1.0 / (4.0 * nu / (h * h) + 2.0 * speed / h);
  }

  /**
   * @brief Parameter alpha_3 of the subscales of the stress (Castillo and Codina).
   * @param[in] h Length of the cell (m).
   * @param[in] factor Factor f of the relaxation, 1 for Oldroyd-B.
   * @param[in] etaP Viscosity of the polymer (Pa s).
   * @param[in] lambda Relaxation time (s).
   * @param[in] speed Speed of the flow (m/s).
   * @param[in] gradient Norm of the gradient of the velocity (1/s).
   * @return @f$(4 f / (2 \eta_p) + (\lambda |u| / (2 \eta_p h) +
   *         \lambda |\nabla u| / \eta_p) / 4)^{-1}@f$ (Pa s).
   */
  inline Rodin::Real getStressParameter(Rodin::Real h, Rodin::Real factor,
    Rodin::Real etaP, Rodin::Real lambda, Rodin::Real speed, Rodin::Real gradient)
  {
    return 1.0 /
      (4.0 * factor / (2.0 * etaP) +
        0.25 * (lambda * speed / (2.0 * etaP * h) + lambda * gradient / etaP));
  }

  /**
   * @brief Weight of alpha_3 on the advection of psi in the subscale of the stress.
   *
   * It is @f$2 k^2 \eta_p/\lambda_0@f$ with @f$k = \lambda/(2 \eta_p)@f$, because the
   * stress is @f$(\eta_p/\lambda_0) \, \psi@f$ for a small psi.
   *
   * @param[in] etaP Viscosity of the polymer (Pa s).
   * @param[in] lambda Relaxation time (s).
   * @param[in] lambda0 Relaxation time of the modulus (s).
   * @return @f$\lambda^2/(2 \eta_p \lambda_0)@f$ (1/Pa).
   */
  inline Rodin::Real getAdvectionWeight(
    Rodin::Real etaP, Rodin::Real lambda, Rodin::Real lambda0)
  {
    return 0.5 * lambda * lambda / (etaP * lambda0);
  }

  /**
   * @brief Terms b of the split subscales, as bits of a sum.
   *
   * A step holds @f$ (\sqrt\alpha b - \Pi^*, \sqrt\alpha b) @f$ with @f$ \Pi^* @f$ made
   * of the projections @f$ \Pi^n = \Pi_h[\sqrt{\alpha^n} b^n] @f$ of the last steps. The
   * last one leaves an error of the length of the step times the weight of the term,
   * which spoils a scheme of higher order. One extrapolated to the new time does not.
   *
   * **Energy.** The last projection gives a step at most what the step before kept. No
   * other combination of the last ones does so with a higher order. With z the shift of
   * one step it would be a polynomial q(z) = 1 - c_1 z - c_2 z^2 - ... with
   * q(1) = q'(1) = 0 and Re q >= 0 in the unit disc, and the derivative of a harmonic
   * function at its minimum on the boundary is not zero (Hopf). By the identity of
   * Parseval the products of an extrapolated term add up to at least
   * @f$ -\frac12 \sum_n |\sqrt\alpha b^n|^2 @f$ with order two, the smallest real part of
   * (1 - z)^2 on the unit circle, and -2 times that sum with order three. The viscosity
   * of the solvent pays that of eps(u) if @f$ 4 \eta_s \ge \alpha_3 @f$, or
   * @f$ \eta_s \ge \alpha_3 @f$ with order three, where @f$ \alpha_3 \le \eta_p/2 @f$.
   * No term of the equations is sure to pay the others. This bounds the energy of a flow
   * that starts from rest, but it can still grow in a step.
   */
  enum SplitTerm : unsigned
  {
    SplitDivergence = 1u,     ///< div u
    SplitPressure = 2u,       ///< grad p
    SplitStress = 4u,         ///< div sigma
    SplitStrain = 8u,         ///< eps(u)
    SplitAdvection = 16u,     ///< (a . grad) psi, a the convecting velocity
    SplitHoopAdvection = 32u, ///< a . grad psi_t, in an axisymmetric flow
    SplitConvection = 64u     ///< (a . grad) u
  };

  /// @brief Data of the parameters of the momentum and of the continuity.
  struct FlowParameters
  {
    Rodin::Real density = 0.0;    ///< Density (kg/m^3).
    Rodin::Real dt = 0.0;         ///< Time step (s).
    Rodin::Real convection = 1.0; ///< Factor of the parameter of the convection.
    Rodin::Real divergence = 1.0; ///< Factor of the parameter of div u.
  };

  /**
   * @brief Computes the parameters of the subscales of the momentum and the continuity.
   *
   * The projection of grad p is that of the last step, which leaves
   * @f$ \alpha_P \, \Delta t \, d(\nabla p)/dt @f$ in the continuity equation. Without
   * the inertia this is not small when @f$ \Delta t < \tau_1 @f$, and the error of the
   * pressure does not decay with the step. div sigma enters the constitutive equation,
   * which has its own time derivative: there the inertia does not lower the error.
   *
   * @tparam Cells Type of a field that is constant on each cell.
   * @tparam Scale Type of the function tau_1.
   * @param[out] tauK @f$(\rho/\Delta t + \rho/\tau_1)^{-1}@f$, of the convection.
   * @param[out] alphaP The same, of grad p.
   * @param[out] alpha1 @f$\tau_1/\rho@f$, of div sigma.
   * @param[out] alpha2 @f$\rho h^2/(4 \tau_1)@f$, of div u.
   * @param[in] tau1 Function that gives tau_1 at a point.
   * @param[in] data Data of the flow.
   */
  template <class Cells, class Scale>
  void projectParameters(Cells& tauK, Cells& alphaP, Cells& alpha1, Cells& alpha2,
    const Scale& tau1, const FlowParameters& data)
  {
    using Rodin::Real;
    using Rodin::Geometry::Point;
    using Rodin::Variational::RealFunction;
    const auto [rho, dt, convection, divergence] = data;
    tauK.project(RealFunction(
      [=](const Point& p) { return convection / (rho / dt + rho / tau1(p)); }));
    alphaP.project(
      RealFunction([=](const Point& p) { return 1.0 / (rho / dt + rho / tau1(p)); }));
    alpha1.project(RealFunction([=](const Point& p) { return tau1(p) / rho; }));
    alpha2.project(RealFunction([=](const Point& p) {
      const Real h = cellSize(p);
      return divergence * rho * h * h / (4.0 * tau1(p));
    }));
  }
}

#endif

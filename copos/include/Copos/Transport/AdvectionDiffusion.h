/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_TRANSPORT_ADVECTIONDIFFUSION_H
#define COPOS_TRANSPORT_ADVECTIONDIFFUSION_H

/**
 * @file AdvectionDiffusion.h
 * @brief Stabilization coefficients of an advection-diffusion-reaction equation.
 */

#include <algorithm>
#include <cmath>

#include <Rodin/Types.h>

namespace Copos::Transport
{
  /**
   * @brief Intrinsic time of the streamline stabilization (SUPG).
   *
   * For @f$\partial_t c + a\cdot\nabla c - D\Delta c + k c = f@f$ it is
   * @f[
   *   \tau = \Bigl[\Bigl(\frac{2}{\Delta t}\Bigr)^2 + \Bigl(\frac{2|a|}{h}\Bigr)^2
   *     + \Bigl(\frac{4D}{h^2}\Bigr)^2 + k^2\Bigr]^{-1/2}.
   * @f]
   * It is no larger than any of @f$\Delta t/2@f$, @f$h/(2|a|)@f$,
   * @f$h^2/(4D)@f$ and @f$1/|k|@f$. The first bound is the one that keeps the
   * stabilized time derivative under the energy of the time step.
   *
   * @param[in] h Size of the cell.
   * @param[in] speed Norm of the velocity.
   * @param[in] diffusivity Diffusion coefficient @f$D@f$.
   * @param[in] reaction Rate @f$k@f$ of the term proportional to the unknown.
   * @param[in] dt Time step.
   * @return The parameter @f$\tau@f$, a time.
   */
  inline Rodin::Real supgParameter(Rodin::Real h, Rodin::Real speed,
    Rodin::Real diffusivity, Rodin::Real reaction, Rodin::Real dt)
  {
    const Rodin::Real transient = 2 / dt;
    const Rodin::Real advective = 2 * speed / h;
    const Rodin::Real diffusive = 4 * diffusivity / (h * h);
    return 1 /
      std::sqrt(transient * transient + advective * advective + diffusive * diffusive +
        reaction * reaction);
  }

  /**
   * @brief Gradient norm below which a field is taken as uniform.
   *
   * It only avoids a division by zero, because the flux of the term is bounded
   * for any gradient.
   */
  constexpr Rodin::Real UniformGradient = 1e-14;

  /**
   * @brief Discontinuity-capturing diffusivity of Codina.
   *
   * With @f$R@f$ the strong residual of the equation it is
   * @f[
   *   D_\perp = \max\Bigl(0, \frac{C\,|R|\,h}{2\,|\nabla c|} - D\Bigr),
   * @f]
   * and acts across the streamlines, through @f$I - a\otimes a/|a|^2@f$, where
   * SUPG adds nothing. Its flux obeys @f$D_\perp|\nabla c| \le C|R|h/2@f$, so it
   * vanishes with the residual, and it is zero where diffusion resolves the
   * field.
   *
   * @param[in] C Constant of the method, dimensionless.
   * @param[in] residual Strong residual @f$R@f$ at the point.
   * @param[in] h Size of the cell.
   * @param[in] gradientNorm Norm of the gradient of the field.
   * @param[in] diffusivity Diffusion coefficient @f$D@f$ already present.
   * @return The diffusivity @f$D_\perp@f$ to add.
   */
  inline Rodin::Real crosswindDiffusivity(Rodin::Real C, Rodin::Real residual,
    Rodin::Real h, Rodin::Real gradientNorm, Rodin::Real diffusivity)
  {
    if (gradientNorm < UniformGradient)
      return 0;
    return std::max<Rodin::Real>(
      0, C * std::abs(residual) * h / (2 * gradientNorm) - diffusivity);
  }
}

#endif

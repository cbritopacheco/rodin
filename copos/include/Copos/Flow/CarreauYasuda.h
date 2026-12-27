/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CarreauYasuda.h
 * @brief Viscosity of a generalized Newtonian fluid as a function of the shear rate.
 */
#ifndef COPOS_FLOW_CARREAUYASUDA_H
#define COPOS_FLOW_CARREAUYASUDA_H

#include <cmath>

#include <Rodin/Types.h>

namespace Copos::Flow
{
  /// @brief Viscosity and its derivative with respect to the square of the shear rate.
  struct Viscosity
  {
      Rodin::Real value = 0;
      Rodin::Real derivative = 0;
  };

  /**
   * @brief Evaluates the law of Carreau and Yasuda,
   * @f[
   *   \mu=\mu_\infty+(\mu_0-\mu_\infty)\,(1+(\lambda\dot\gamma)^a)^{(n-1)/a} ,\qquad
   *   \dot\gamma=\sqrt{\dot\gamma_0^2+2D:D} .
   * @f]
   * @tparam Law Type with `mu0`, `muInf`, `lambda`, `n`, `yasuda` and the floor of the
   * shear rate `gammaRegularization`, which is positive.
   * @param[in] law Parameters.
   * @param[in] squaredShear Square of the shear rate without the floor, @f$2D:D@f$.
   */
  template <class Law>
  Viscosity getCarreauYasuda(const Law& law, Rodin::Real squaredShear)
  {
    using Rodin::Real;
    const Real shear =
      std::sqrt(law.gammaRegularization * law.gammaRegularization + squaredShear);
    const Real power = std::pow(law.lambda * shear, law.yasuda);
    const Real excess =
      (law.mu0 - law.muInf) * std::pow(1 + power, (law.n - 1) / law.yasuda);
    return {law.muInf + excess,
      excess * (law.n - 1) * power / (2 * (1 + power) * shear * shear)};
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ResidualScales.h
 * @brief Row scales of the Newton residual shared by the 0D ventricular models.
 */
#ifndef RODIN_HEART_CCMLC2014_NUMERICS_RESIDUALSCALES_H
#define RODIN_HEART_CCMLC2014_NUMERICS_RESIDUALSCALES_H

#include <limits>
#include <numbers>

namespace Rodin::Heart::CCMLC2014::Numerics
{
  /**
   * @brief Scales of the cavity, Windkessel and active rows.
   *
   * The rows of the 0D systems carry different units (Pa, 1/s,
   * m@f$^3@f$/s, ...), so their raw Euclidean norm is dominated by the active
   * equations and leaves the flow balances uncontrolled. Dividing row
   * @f$ i @f$ by @p scales[i] makes the residual dimensionless: a rate
   * equation is measured by the increment it produces over one step relative
   * to the reference cavity volume or to the active coefficients, and the
   * algebraic fiber equilibrium by the series stiffness.
   *
   * @tparam Variable Enumeration of the unknowns of the model.
   * @param input Model input parameters.
   * @param stress Reference stress replacing null active coefficients.
   * @param dt Time-step size.
   * @param scales Vector of scales, sized by the caller.
   */
  template <class Variable, class Input, class DenseVector>
  void evaluateSharedResidualScales(const Input& input,
    typename DenseVector::Scalar stress, typename DenseVector::Scalar dt,
    DenseVector& scales)
  {
    using Scalar = typename DenseVector::Scalar;
    const auto stressOr = [&](
                            Scalar value) { return value > Scalar(0) ? value : stress; };
    const Scalar cavityVolume =
      Scalar(4) / Scalar(3) * std::numbers::pi_v<Scalar> * input.R0 * input.R0 * input.R0;

    scales[Variable::VentricularPressure] = cavityVolume / dt;
    scales[Variable::ArterialPressure] = cavityVolume / dt;
    scales[Variable::DistalPressure] = cavityVolume / dt;
    scales[Variable::FiberDeformation] = stressOr(input.Es);
    scales[Variable::ActiveStiffness] = stressOr(input.k0) / dt;
    scales[Variable::ActiveStress] = stressOr(input.sigma0) / dt;
    // Algebraic without relaxation time.
    scales[Variable::LoadDependentRelaxation] =
      (input.alphaR <= std::numeric_limits<Scalar>::epsilon()) ? Scalar(1)
                                                               : Scalar(1) / dt;
  }
}

#endif

/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ActiveRates.h
 * @brief Recruitment and decay rate of the active law, shared by the 0D
 * ventricular models.
 */
#ifndef RODIN_HEART_CCMLC2014_PHYSICS_ACTIVERATES_H
#define RODIN_HEART_CCMLC2014_PHYSICS_ACTIVERATES_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace Rodin::Heart::CCMLC2014::Physics
{
  /**
   * @brief Recruitment fraction and its derivative.
   *
   * @tparam Scalar Scalar numeric type.
   */
  template <class Scalar>
  struct RecruitmentData
  {
    Scalar value = 0.0; ///< @f$ n_0(e_c) @f$.
    Scalar derivative = 0.0; ///< @f$ n_0'(e_c) @f$.
  };

  /**
   * @brief Rates of the active stiffness and stress equations.
   *
   * @tparam Scalar Scalar numeric type.
   */
  template <class Scalar>
  struct ActiveRateData
  {
    Scalar uPositive = 0.0; ///< @f$ |u|_+ @f$.
    Scalar uNegative = 0.0; ///< @f$ |u|_- @f$.
    Scalar recruitment = 0.0; ///< @f$ n_0(e_c) @f$.
    Scalar dRecruitmentDEc = 0.0; ///< @f$ n_0'(e_c) @f$.
    Scalar rate = 0.0; ///< @f$ |u|_+ + w |u|_- + \alpha |\dot e_c| @f$.
    Scalar dRateDEcDot = 0.0; ///< Derivative of the rate wrt @f$ \dot e_c @f$.
  };

  /// @brief Contractile stretch factor. @param ec Contractile strain. @return @f$ 1 + 2 e_c @f$.
  template <class Scalar>
  Scalar activeStretch(Scalar ec)
  {
    return Scalar(1) + Scalar(2) * ec;
  }

  /**
   * @brief Piecewise-linear recruitment fraction @f$ n_0(e_c) @f$.
   * @param ec Contractile strain.
   * @return Recruitment fraction and its derivative.
   */
  template <class Scalar>
  RecruitmentData<Scalar> computeRecruitment(Scalar ec)
  {
    const Scalar x1 = Scalar(-0.4);
    const Scalar y1 = Scalar(0.0);
    const Scalar x2 = Scalar(0.3);
    const Scalar y2 = Scalar(0.38);
    const Scalar x3 = Scalar(0.73);
    const Scalar y3 = Scalar(0.74);
    const Scalar x4 = Scalar(1.0);
    const Scalar y4 = Scalar(1.0);
    const Scalar x5 = Scalar(1.3);
    const Scalar y5 = Scalar(1.0);
    const Scalar x6 = Scalar(2.4);
    const Scalar y6 = Scalar(0.0);

    RecruitmentData<Scalar> result;
    if (ec < x2)
    {
      result.derivative = (y2 - y1) / (x2 - x1);
      result.value = result.derivative * (ec - x2) + y2;
    }
    else if (ec < x3)
    {
      result.derivative = (y3 - y2) / (x3 - x2);
      result.value = result.derivative * (ec - x3) + y3;
    }
    else if (ec < x4)
    {
      result.derivative = (y4 - y3) / (x4 - x3);
      result.value = result.derivative * (ec - x4) + y4;
    }
    else if (ec < x5)
    {
      result.value = y4;
      result.derivative = Scalar(0);
    }
    else if (ec < x6)
    {
      result.derivative = (y6 - y5) / (x6 - x5);
      result.value = result.derivative * (ec - x6) + y6;
    }

    if (result.value <= Scalar(0))
    {
      result.value = Scalar(0);
      result.derivative = Scalar(0);
    }
    return result;
  }

  /**
   * @brief Evaluates the active rates at @f$ t_{n+1} @f$.
   *
   * The absolute value is regularized as
   * @f$ |\dot e_c| \approx \sqrt{\dot e_c^2 + \varepsilon^2} @f$.
   *
   * @param input Model input parameters.
   * @param data Evaluation data; reads @p tnp1, @p ec and @p w.
   * @param ecDot Discrete rate @f$ \dot e_c @f$.
   * @return Rates and their derivatives.
   */
  template <class Input, class EvalData, class Scalar>
  ActiveRateData<Scalar> evaluateActiveRates(
    const Input& input, const EvalData& data, Scalar ecDot)
  {
    ActiveRateData<Scalar> result;
    const Scalar u = input.u(data.tnp1);
    result.uPositive = std::max<Scalar>(u, Scalar(0));
    result.uNegative = std::max<Scalar>(-u, Scalar(0));

    const auto recruitment = computeRecruitment(data.ec);
    result.recruitment = recruitment.value;
    result.dRecruitmentDEc = recruitment.derivative;

    const Scalar eps = input.absRegularization;
    const Scalar absEcDot = std::sqrt(ecDot * ecDot + eps * eps);
    result.rate = result.uPositive + data.w * result.uNegative + input.alpha * absEcDot;
    if (absEcDot > std::numeric_limits<Scalar>::epsilon())
      result.dRateDEcDot = input.alpha * ecDot / absEcDot;
    return result;
  }
}

#endif

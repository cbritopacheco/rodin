/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TubeViscosity.h
 * @brief Apparent viscosity of a generalized Newtonian fluid in a tube.
 */
#ifndef COPOS_CORONARY_TUBEVISCOSITY_H
#define COPOS_CORONARY_TUBEVISCOSITY_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <Rodin/Types.h>

#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Table of the apparent viscosity of blood in a tube.
   *
   * Steady flow in a tube of radius @f$ R @f$ gives, for any law
   * @f$ \mu(\dot\gamma) @f$ (Weissenberg, Rabinowitsch, Mooney and Schofield),
   * @f[
   *   Q = \pi R^3 \, I(\tau_w) / \tau_w^3, \qquad
   *   I(\tau_w) = \int_0^{\tau_w} \tau^2 \dot\gamma(\tau) \, d\tau .
   * @f]
   * Hagen and Poiseuille give the same flow with the viscosity
   * @f$ \mu_{ap} = \tau_w^4 / (4 I) @f$. It depends on the nominal shear rate
   * @f$ 4 Q / (\pi R^3) = \tau_w / \mu_{ap} @f$ only, not on the radius nor on the
   * length, so one table serves all the vessels. A Newtonian fluid has
   * @f$ \mu_{ap} = \mu @f$.
   */
  class TubeViscosity
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Builds the table of a law given by two functions.
       * @tparam Viscosity Callable that gives the viscosity at a shear rate.
       * @tparam Slope Callable that gives its derivative.
       * @param[in] viscosity Viscosity of the fluid.
       * @param[in] slope Derivative of the viscosity with respect to the shear rate.
       * @param[in] lowest Lower bound of the viscosity.
       */
      template <class Viscosity, class Slope>
      TubeViscosity(const Viscosity& viscosity, const Slope& slope, Real lowest)
      {
        const Real logStressMin = std::log(StressMin);
        const Real logStressMax = std::log(StressMax);
        for (int i = 0; i < Nodes; ++i)
        {
          const Real stress = std::exp(logStressMin +
            (logStressMax - logStressMin) * static_cast<Real>(i) /
              static_cast<Real>(Nodes - 1));
          const Real I =
            integral(viscosity, slope, shearRate(viscosity, slope, lowest, stress));
          if (!(I > 0.0) || !std::isfinite(I))
            continue;
          const Real apparent = std::pow(stress, 4.0) / (4.0 * I);
          if (!(apparent > 0.0) || !std::isfinite(apparent))
            continue;
          // The nodes increase, as the search in the table needs.
          const Real logShear = std::log(stress / apparent);
          if (!m_logShear.empty() && logShear <= m_logShear.back())
            continue;
          m_logShear.push_back(logShear);
          m_logViscosity.push_back(std::log(apparent));
        }
        if (m_logShear.size() < 2)
          throw std::runtime_error("The viscosity law gives no flow in a tube.");
      }

      /**
       * @brief Builds the table of a Carreau-Yasuda law.
       * @param[in] blood Law of the blood.
       */
      explicit TubeViscosity(const Rodin::Examples::Heart::BloodRheology& blood)
        : TubeViscosity(
            blood,
            [&](Real g) {
              const Real base = 1.0 + std::pow(blood.lambda * g, blood.yasuda);
              return (blood.mu0 - blood.muInf) * (blood.n - 1.0) *
                std::pow(base, (blood.n - 1.0 - blood.yasuda) / blood.yasuda) *
                std::pow(blood.lambda, blood.yasuda) * std::pow(g, blood.yasuda - 1.0);
            },
            blood.muInf)
      {}

      /**
       * @brief Interpolates the table, in logarithms.
       * @param[in] shearRate Nominal shear rate @f$ 4 Q / (\pi R^3) @f$. Outside the
       *            table the viscosity keeps the value of the nearest end.
       * @return Apparent viscosity.
       */
      Real operator()(Real shearRate) const
      {
        const Real logShear = std::log(std::max(shearRate, 1e-300));
        if (logShear <= m_logShear.front())
          return std::exp(m_logViscosity.front());
        if (logShear >= m_logShear.back())
          return std::exp(m_logViscosity.back());
        const auto it = std::upper_bound(m_logShear.begin(), m_logShear.end(), logShear);
        const std::size_t i = static_cast<std::size_t>(it - m_logShear.begin()) - 1;
        const Real w = (logShear - m_logShear[i]) / (m_logShear[i + 1] - m_logShear[i]);
        return std::exp(
          m_logViscosity[i] + w * (m_logViscosity[i + 1] - m_logViscosity[i]));
      }

      /// @brief Returns the number of nodes of the table.
      std::size_t getSize() const
      {
        return m_logShear.size();
      }

    private:
      /// @brief Wall shear stresses of the ends of the table (Pa).
      static constexpr Real StressMin = 1.0e-6;
      static constexpr Real StressMax = 1.0e4;

      /// @brief Nodes of the table. The interpolation error is below 0.1 %.
      static constexpr int Nodes = 241;

      /// @brief Intervals of the Simpson rule for each node. It is even.
      static constexpr int Intervals = 2000;

      /// @brief Last step and largest number of steps of the search of the shear rate,
      /// in the logarithm of the shear rate.
      static constexpr Real StepTolerance = 1.0e-12;
      static constexpr int MaxIterations = 200;

      /**
       * @brief Finds the shear rate at the wall, where @f$ \mu(\dot\gamma)
       *        \dot\gamma = \tau_w @f$.
       *
       * The stress increases with the shear rate, so Newton with a bisection in the
       * logarithm always converges.
       *
       * @tparam Viscosity Callable that gives the viscosity at a shear rate.
       * @tparam Slope Callable that gives its derivative.
       * @param[in] viscosity Viscosity of the fluid.
       * @param[in] slope Derivative of the viscosity.
       * @param[in] lowest Lower bound of the viscosity.
       * @param[in] stress Shear stress at the wall.
       * @return Shear rate at the wall.
       */
      template <class Viscosity, class Slope>
      static Real shearRate(
        const Viscosity& viscosity, const Slope& slope, Real lowest, Real stress)
      {
        Real lo = std::log(1e-14);
        Real hi = std::log(std::max<Real>(stress / lowest, 1e-12)) + 1.0;
        Real s = 0.5 * (lo + hi);
        for (int it = 0; it < MaxIterations; ++it)
        {
          const Real g = std::exp(s);
          const Real f = viscosity(g) * g - stress;
          if (f < 0.0)
            lo = s;
          else
            hi = s;
          const Real df = (viscosity(g) + g * slope(g)) * g;
          Real next = (std::abs(df) > 0.0) ? s - f / df : 0.5 * (lo + hi);
          if (!(next > lo && next < hi))
            next = 0.5 * (lo + hi);
          const Real step = std::abs(next - s);
          s = next;
          if (step < StepTolerance)
            break;
        }
        return std::exp(s);
      }

      /**
       * @brief Integrates @f$ I(\tau_w) = \int_0^{\dot\gamma_w} \dot\gamma^3 \mu^2
       *        (\mu + \dot\gamma \mu') \, d\dot\gamma @f$ with the Simpson rule.
       * @tparam Viscosity Callable that gives the viscosity at a shear rate.
       * @tparam Slope Callable that gives its derivative.
       * @param[in] viscosity Viscosity of the fluid.
       * @param[in] slope Derivative of the viscosity.
       * @param[in] wall Shear rate at the wall.
       * @return Value of the integral.
       */
      template <class Viscosity, class Slope>
      static Real integral(const Viscosity& viscosity, const Slope& slope, Real wall)
      {
        const Real h = wall / static_cast<Real>(Intervals);
        const auto f = [&](Real g) -> Real {
          const Real mu = viscosity(g);
          return g * g * g * mu * mu * (mu + g * slope(g));
        };
        // The integrand is zero on the axis.
        Real sum = f(wall);
        for (int i = 1; i < Intervals; ++i)
          sum += ((i % 2 == 1) ? 4.0 : 2.0) * f(static_cast<Real>(i) * h);
        return sum * h / 3.0;
      }

      std::vector<Real> m_logShear;
      std::vector<Real> m_logViscosity;
  };
}

#endif

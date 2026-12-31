/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Windkessel.h
 * @brief Windkessel of three elements at an outlet, implicit in the flow of its step.
 */
#ifndef COPOS_ANEURYSM_WINDKESSEL_H
#define COPOS_ANEURYSM_WINDKESSEL_H

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Copos::Aneurysm
{
  /// @brief Elements of a windkessel, in SI units.
  struct WindkesselParameters
  {
    double proximal = 1.2e9; ///< Resistance @f$ R_p @f$ next to the artery (Pa s/m^3).
    double distal = 4.8e9; ///< Resistance @f$ R_d @f$ of the bed (Pa s/m^3).
    double compliance = 3.0e-10; ///< Compliance @f$ C @f$ of the bed (m^3/Pa).
    double venous = 0.0; ///< Pressure @f$ p_v @f$ beyond the bed (Pa).
  };

  /**
   * @brief Windkessel of three elements.
   *
   * With the flow @f$ Q @f$ that leaves the artery, positive outwards,
   * @f[
   *   p = p_c + R_p Q , \qquad C \dot p_c = Q - \frac{p_c - p_v}{R_d} .
   * @f]
   * Backward Euler makes the pressure of the outlet linear in the flow of the new step,
   * @f$ p^{n+1} = b + Z Q^{n+1} @f$ with
   * @f[
   *   b = \frac{(C / \Delta t) p_c^n + p_v / R_d}{C / \Delta t + 1 / R_d} , \qquad
   *   Z = R_p + \frac{1}{C / \Delta t + 1 / R_d} ,
   * @f]
   * so the blood takes @f$ b @f$ as a pressure and @f$ Z @f$ as a resistance of its
   * unknown, and no time step is unstable. The energy of a step obeys
   * @f[
   *   \frac{C}{2} \bigl( (p_c^{n+1})^2 - (p_c^n)^2 \bigr)
   *   + \frac{C}{2} (p_c^{n+1} - p_c^n)^2
   *   + \Delta t \frac{(p_c^{n+1} - p_v) p_c^{n+1}}{R_d} + \Delta t R_p Q^2
   *   = \Delta t \, p^{n+1} Q ,
   * @f]
   * where the second term is the dissipation of the scheme.
   */
  class Windkessel
  {
    public:
      /// @brief The pressure of an outlet as a function of its flow.
      struct Law
      {
        double base; ///< Pressure without flow @f$ b @f$ (Pa).
        double impedance; ///< Resistance @f$ Z @f$ of the flow of the step (Pa s/m^3).
      };

      /**
       * @brief Builds the windkessel.
       * @param[in] parameters Elements.
       * @param[in] pressure Pressure @f$ p_c @f$ of the start (Pa).
       */
      Windkessel(const WindkesselParameters& parameters, double pressure)
        : m_parameters(parameters),
          m_pressure(pressure)
      {
        if (!(parameters.proximal >= 0) || !(parameters.distal > 0) ||
          !(parameters.compliance > 0))
        {
          throw std::invalid_argument(
            "A windkessel needs a positive distal resistance and compliance, and a "
            "proximal resistance that is not negative.");
        }
      }

      /// @brief Elements. @return Parameters.
      const WindkesselParameters& getParameters() const
      {
        return m_parameters;
      }

      /// @brief Pressure of the compliance. @return @f$ p_c @f$ (Pa).
      double getPressure() const
      {
        return m_pressure;
      }

      /// @brief Flow of the last step. @return @f$ Q @f$ (m^3/s).
      double getFlow() const
      {
        return m_flow;
      }

      /// @brief Pressure of the outlet of the last step. @return @f$ p_c + R_p Q @f$.
      double getOutletPressure() const
      {
        return m_pressure + m_parameters.proximal * m_flow;
      }

      /// @brief Energy of the compliance. @return @f$ C p_c^2 / 2 @f$ (J).
      double getEnergy() const
      {
        return 0.5 * m_parameters.compliance * m_pressure * m_pressure;
      }

      /**
       * @brief Pressure of the outlet of the next step as a function of its flow.
       * @param[in] dt Time step (s).
       * @return @f$ b @f$ and @f$ Z @f$.
       */
      Law getLaw(double dt) const
      {
        const double storage = m_parameters.compliance / dt;
        const double leak = 1 / m_parameters.distal;
        return {(storage * m_pressure + leak * m_parameters.venous) / (storage + leak),
          m_parameters.proximal + 1 / (storage + leak)};
      }

      /**
       * @brief Ends a step with the flow that the blood found.
       * @param[in] flow Flow out of the artery (m^3/s).
       * @param[in] dt Time step (s).
       * @return Energy that the two resistances and the scheme took in the step (J).
       */
      double advance(double flow, double dt)
      {
        if (!std::isfinite(flow))
          throw std::runtime_error("The flow of an outlet is not a number.");
        const auto [base, impedance] = getLaw(dt);
        const double before = m_pressure;
        m_pressure = base + (impedance - m_parameters.proximal) * flow;
        m_flow = flow;
        return dt *
          (m_parameters.proximal * flow * flow +
            (m_pressure - m_parameters.venous) * m_pressure / m_parameters.distal) +
          0.5 * m_parameters.compliance * (m_pressure - before) * (m_pressure - before);
      }

    private:
      WindkesselParameters m_parameters; ///< Elements.
      double m_pressure; ///< Pressure of the compliance (Pa).
      double m_flow = 0; ///< Flow of the last step (m^3/s).
  };

  /**
   * @brief Factor of the profile of the velocity on an outlet.
   *
   * The resistance @f$ Z @f$ of the windkessel acts on the normal velocity of each point,
   * @f$ Z A (u \cdot n)(v \cdot n) @f$, which keeps the system of the blood local. The
   * power that it takes is @f$ \beta Z Q^2 @f$ with
   * @f[
   *   \beta = \frac{A}{Q^2} \int (u \cdot n)^2 ,
   * @f]
   * which is one for a flat profile only: the blood would feel the resistance of the
   * windkessel times @f$ \beta @f$. Dividing the resistance by the factor of the end of
   * the step before leaves that of the windkessel.
   */
  class OutletProfile
  {
    public:
      /**
       * @brief Takes the profile of the end of a step.
       * @param[in] area Area of the outlet (m^2).
       * @param[in] flow Flow through it (m^3/s).
       * @param[in] square Integral of the square of the normal velocity (m^4/s^2).
       */
      void update(double area, double flow, double square)
      {
        // A flow that is too small against the square of the velocity has no profile.
        if (square > 0 && flow * flow > SmallestFlow * area * square)
          m_factor = area * square / (flow * flow);
      }

      /// @brief Factor of the last profile. @return @f$ \beta @f$.
      double getFactor() const
      {
        return m_factor;
      }

      /// @brief What divides the resistance. @return @f$ \beta @f$ between bounds.
      double getDivisor() const
      {
        return std::clamp(m_factor, 1.0, LargestFactor);
      }

    private:
      static constexpr double SmallestFlow = 1.0e-3; ///< Least inverse of the factor.
      static constexpr double LargestFactor = 2.0; ///< That of a parabola is 4/3.
      double m_factor = 1.0; ///< Factor of the last profile.
  };
}

#endif

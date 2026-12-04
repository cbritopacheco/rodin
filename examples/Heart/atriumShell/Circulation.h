/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_CIRCULATION_H
#define RODIN_ATRIUMSHELL_CIRCULATION_H

#include <memory>

#include <Rodin/Heart.h>

#include "Parameters.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /**
   * @brief Lumped circulation closing the atrial cavity: pulmonary veins,
   * mitral valve and left ventricle.
   *
   * The blood of the cavity is incompressible and at the uniform pressure
   * @f$ P @f$. Its balance over a time step is
   * @f[
   *   \frac{V^{n+1} - V^n}{\Delta t}
   *     = \frac{p_{pv}(t^{n+1}) - P}{R_{pv}} - K(P)\,(P - p_v),\qquad
   *   K(P) = \begin{cases} K_{at}, & P \ge p_v,\\ K_p, & P < p_v,\end{cases}
   * @f]
   * with the prescribed venous pressure @f$ p_{pv} @f$ behind the resistance
   * @f$ R_{pv} @f$ and the valve law of the ventricular model
   * (Rodin::Heart::CCMLC2014): conductance @f$ K_{at} @f$ when open and the
   * leakage @f$ K_p @f$ when closed. The mitral flow is continuous and
   * increasing in @f$ P @f$, so the balance has one solution, which
   * getPressure() gives in closed form with the valve state it implies.
   *
   * The ventricle is the lumped model of the other atrial solvers
   * (Atrium::Fluid::makeInput). It is advanced once per time step, before
   * the wall, with the cavity pressure of the last accepted step as its
   * atrial pressure; @f$ p_v @f$ is then fixed during the Newton iterations
   * of the wall. Every rank advances the same model from the same data.
   */
  class Circulation
  {
    public:
      using Ventricle = Rodin::Heart::CCMLC2014T<>;

      /// @brief Cavity pressure balancing the flows, and the flows.
      struct Balance
      {
        Real pressure;    ///< Cavity pressure @f$ P @f$ (kPa).
        Real slope;       ///< @f$ dP/d\dot V @f$ (kPa s/mm^3), negative.
        Real venousFlow;  ///< Into the cavity (mm^3/s).
        Real mitralFlow;  ///< Out of the cavity (mm^3/s).
        bool mitralOpen;
      };

      /**
       * @brief Builds the circulation at rest.
       * @param parameters Venous waveform, resistance and cardiac period.
       */
      explicit Circulation(const Parameters& parameters);

      Circulation(const Circulation&) = delete;
      Circulation& operator=(const Circulation&) = delete;

      /**
       * @brief Evaluates the pulmonary venous pressure.
       * @param time Time (s).
       * @returns @f$ p_{pv} @f$ (kPa).
       */
      Real getVenousPressure(Real time) const;

      /**
       * @brief Cavity pressure at which the flows balance at the initial time.
       *
       * The ventricle starts at its initial offset from the cavity pressure;
       * at the returned pressure the venous inflow through the resistance
       * equals the mitral flow of that offset, so the cavity keeps its volume.
       * @returns The pressure (kPa).
       */
      Real getRestPressure() const;

      /**
       * @brief Sets the ventricle at its initial offset from a cavity pressure.
       * @param pressure Initial cavity pressure (kPa).
       */
      void initialize(Real pressure);

      /**
       * @brief Advances the ventricle one time step and the veins to its end.
       * @param timeStep Time step (s).
       */
      void advance(Real timeStep);

      /**
       * @brief Solves the flow balance for the cavity pressure.
       * @param volumeRate Rate of change of the cavity volume (mm^3/s).
       * @returns The pressure, its derivative and the flows.
       */
      Balance getBalance(Real volumeRate) const;

      /**
       * @brief Evaluates the flows of a given cavity pressure.
       * @param pressure Cavity pressure (kPa).
       * @returns The pressure, the slope of the balance at it and the flows.
       */
      Balance getFlows(Real pressure) const;

      /**
       * @brief Records the cavity pressure of the accepted step.
       * @param pressure Cavity pressure (kPa).
       */
      void accept(Real pressure);

      /// @returns Ventricular pressure (kPa).
      Real getVentricularPressure() const;

      /// @returns Aortic pressure of the ventricular model (kPa).
      Real getAorticPressure() const;

      /// @returns Venous pressure at the end of the current step (kPa).
      Real getVenousPressure() const noexcept
      {
        return m_venousPressure;
      }

    private:
      const Parameters::Veins m_veins;
      const Real m_period;

      /// Atrial pressure read by the ventricle (Pa), shared with its input.
      const std::shared_ptr<Real> m_atrialPressure;

      /// Initial ventricular pressure minus the cavity pressure (Pa).
      const Real m_initialOffset;
      Ventricle::Input m_input;
      Ventricle m_ventricle;

      /// Conductances (mm^3/(kPa s)) of the veins and of the open and closed valve.
      const Real m_venousConductance, m_openConductance, m_closedConductance;
      Real m_venousPressure;
  };
}

#endif

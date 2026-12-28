/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ClosedLoop.h
 * @brief Ventricle and small vessels that close the circulation of an artery.
 */
#ifndef COPOS_CORONARY_CLOSEDLOOP_H
#define COPOS_CORONARY_CLOSEDLOOP_H

#include <cstddef>
#include <map>
#include <ostream>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/TissueOutlet.h"
#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Run/Program.h"

namespace Copos::Coronary
{
  /**
   * @brief Everything around the artery: the poroelastic ventricle, its aorta and its
   *        tissue, and the small vessels after each outlet.
   *
   * A step of a program has three parts:
   * -# advance() solves the ventricle with the flows of the step before. It gives the
   *    motion of the heart and the pressures of the open faces,
   *    @f$ p_{in} = p_{ar}^{n+1} @f$ and @f$ p_{out,i} = p_{tm,i}^n + p_f^{n+1} @f$.
   * -# The program solves the blood and the wall with them.
   * -# finish() gives the flows of the artery to the small vessels and, through them, to
   *    the ventricle: the inlet empties the aorta and the venules feed the tissue.
   */
  class ClosedLoop
  {
    public:
      using Real = Rodin::Real;
      using Attribute = Rodin::Geometry::Attribute;

      /**
       * @brief Runs the ventricle alone until its beat repeats.
       * @param[in] cfg Parameters. They must outlive this object.
       * @param[in] scenario Case of the study.
       */
      ClosedLoop(
        const PoroelasticArtery& cfg, const Rodin::Examples::Heart::Scenario& scenario)
        : m_cfg(cfg),
          m_viscosity(cfg.viscosity),
          m_ventricle(scenario, cfg.lumpedSupplyConductance),
          m_start(m_ventricle.warmUp(cfg, scenario.bloodViscosity))
      {
        const auto& s = m_ventricle.getState();
        if (Run::isRoot())
          Rodin::Alert::Info() << "[0D] warm-up: " << cfg.zeroDWarmupCycles
                               << " cycle(s), p_ar=" << m_start.arterial
                               << " Pa  p~=" << m_start.tissue << " Pa  phi=" << s.phi
                               << "  y=" << s.y << " m" << Rodin::Alert::Raise;
      }

      /**
       * @brief Calibrates the small vessels and puts them, and the ventricle, at the
       *        resting flow. It lasts until the artery has flows of its own.
       * @param[in] areas Area of each outlet, by label (m^2).
       */
      void setOutlets(const std::map<Attribute, Real>& areas)
      {
        m_faces.pressure[BoundaryFluid::Inlet] = 0.0;
        for (const auto& [label, area] : areas)
        {
          m_outlets[label].area = area;
          m_faces.pressure[label] = m_faces.resistance[label] = 0.0;
        }
        calibrateOutlets(
          m_cfg, m_viscosity, getRestingPressures(m_cfg, m_start), m_start, m_outlets);
        m_ventricle.setFlows(m_cfg.lcaTargetFlow, m_outlets);
      }

      /**
       * @brief Pressure of the lumen when the time steps start.
       * @return Pressure of the prestress of the wall, zero without prestress (Pa).
       */
      Real getStartPressure() const
      {
        const StartLoad& load = m_cfg.load;
        return load.prestressSteps > 0 ? load.prestressFraction * m_start.arterial : 0.0;
      }

      /**
       * @brief Solves the ventricle and sets the data of the artery for the step.
       * @param[in] step Number of the step, from one.
       * @param[in] areas Present area of each outlet, by label (m^2).
       */
      void advance(std::size_t step, const std::map<Attribute, Real>& areas)
      {
        m_ventricle.advance(m_cfg.dt);
        const auto& s = m_ventricle.getState();
        const Real y = m_cfg.heartEpicardialDisplacement ? s.yEpi : s.y;
        if (step == 1 && m_cfg.subtractHeartHandoffOffset)
          m_heartStart = y;
        m_heartMotion = m_cfg.heartDisplacementScale * (y - m_heartStart);

        // The pressures go from the one of the prestressed lumen to their own values in
        // some steps, so the first ones see no jump against the wall at rest.
        const Real start = getStartPressure();
        const Real ramp = m_cfg.load.getRamp(step);
        const auto ramped = [&](Real target) { return start + ramp * (target - start); };
        m_faces.pressure[BoundaryFluid::Inlet] = ramped(s.par);
        for (const auto& [label, outlet] : m_outlets)
        {
          m_faces.pressure[label] = ramped(outlet.ptm + s.pf);
          m_faces.resistance[label] =
            m_cfg.outletResistanceScale * outlet.Ra * outlet.phiA * areas.at(label);
        }
      }

      /**
       * @brief Ends the step: advances the small vessels with the pressure of the tissue
       *        and keeps the flows for the next step of the ventricle.
       * @param[in] flows Flows of the artery.
       */
      void finish(const ArteryFlows& flows)
      {
        for (auto& [label, outlet] : m_outlets)
          outlet.advance(m_viscosity, m_cfg.newtonianCalibrationViscosity,
            m_ventricle.getState().pf, flows.byOutlet.at(label), m_cfg.dt);
        // The flow of the inlet is positive outwards, and the aorta loses what enters.
        m_ventricle.setFlows(-flows.inlet, m_outlets);
      }

      /// @brief Prints the state of the ventricle and the flows that it takes.
      void print() const
      {
        printState(m_ventricle, m_heartMotion);
      }

      /**
       * @brief Writes the common columns of the table, after finish().
       * @param[in,out] csv Table of the results. The line stays open.
       * @param[in] flows Flows of the artery.
       */
      void write(std::ostream& csv, const ArteryFlows& flows) const
      {
        writeValues(csv, m_ventricle, flows, m_outlets);
      }

      /// @brief Returns the time at the end of the step (s).
      Real getTime() const
      {
        return m_ventricle.getState().t;
      }

      /// @brief Returns the displacement that the heart gives to the wall (m).
      Real getHeartMotion() const
      {
        return m_heartMotion;
      }

      /// @brief Returns the pressures and the resistances of the open faces.
      const OpenFaces& getOpenFaces() const
      {
        return m_faces;
      }

    private:
      const PoroelasticArtery& m_cfg;
      TubeViscosity m_viscosity;
      CoupledVentricle m_ventricle;
      PerfusionPressures m_start; ///< Pressures at the start of the coupled run.
      std::map<Attribute, TissueOutlet> m_outlets;
      OpenFaces m_faces;
      Real m_heartStart = 0.0; ///< Displacement of the heart in the first step (m).
      Real m_heartMotion = 0.0;
  };
}

#endif

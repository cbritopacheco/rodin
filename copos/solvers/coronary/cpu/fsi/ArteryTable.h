/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArteryTable.h
 * @brief Table with the ventricle and the flows of a coronary tree at each time step.
 */
#ifndef COPOS_CORONARY_CPU_FSI_ARTERYTABLE_H
#define COPOS_CORONARY_CPU_FSI_ARTERYTABLE_H

#include <fstream>
#include <initializer_list>
#include <map>
#include <span>
#include <stdexcept>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

#include "Copos/Coronary/Ventricle.h"

namespace Copos::Coronary
{
  /**
   * @brief Writes a row per time step in a file with comma separated values.
   *
   * The columns are the time, the state of the ventricle, the flow of the inlet, the one
   * of all the outlets, the flow and the pressure of each outlet, and those that the
   * program adds. In SI units, with the flows positive outwards.
   */
  class ArteryTable
  {
    public:
      using Real = Rodin::Real;
      using Attribute = Rodin::Geometry::Attribute;

      /**
       * @brief Creates the file and writes the names of the columns.
       * @param[in] file Name of the file.
       * @param[in] outlets Labels of the outlets in the order of their columns. This
       *            object refers to them.
       * @param[in] pressure Start of the names of the columns with the pressures.
       * @param[in] others Names of the columns that the program adds, after a comma.
       */
      ArteryTable(const std::string& file, std::span<const Attribute> outlets,
        const std::string& pressure, const std::string& others = "")
        : m_outlets(outlets),
          m_csv(file)
      {
        if (!m_csv)
          throw std::runtime_error("The file " + file + " cannot be written.");
        m_csv.exceptions(std::ios::failbit | std::ios::badbit);
        m_csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
        for (const Attribute outlet : m_outlets)
          m_csv << ",q_out_" << outlet << ',' << pressure << outlet;
        m_csv << others << std::endl;
      }

      /**
       * @brief Writes the row of a step.
       * @tparam Pressure Function that gives the pressure of the outlet of a label.
       * @param[in] heart State of the ventricle.
       * @param[in] inflow Flow of the inlet.
       * @param[in] outflow Flow of all the outlets.
       * @param[in] flows Flow of each outlet.
       * @param[in] pressure Pressure of each outlet.
       * @param[in] others Values of the columns that the program adds.
       */
      template <class Pressure>
      void write(const Ventricle::State& heart, Real inflow, Real outflow,
        const std::map<Attribute, Real>& flows, const Pressure& pressure,
        std::initializer_list<Real> others = {})
      {
        m_csv << heart.t << ',' << heart.y << ',' << heart.v << ',' << heart.pv << ','
              << heart.par << ',' << heart.pd << ',' << inflow << ',' << outflow;
        for (const Attribute outlet : m_outlets)
          m_csv << ',' << flows.at(outlet) << ',' << pressure(outlet);
        for (const Real value : others)
          m_csv << ',' << value;
        m_csv << std::endl;
      }

    private:
      std::span<const Attribute> m_outlets;
      std::ofstream m_csv;
  };
}

#endif

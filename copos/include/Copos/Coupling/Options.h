/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Options.h
 * @brief Options of the command line for the coupling of a fluid and a wall.
 */
#ifndef COPOS_COUPLING_OPTIONS_H
#define COPOS_COUPLING_OPTIONS_H

#include <string>

#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/InterfaceQuasiNewton.h"
#include "Copos/Run/Options.h"

namespace Copos::Coupling
{
  /**
   * @brief Reads the data of the coupling.
   *
   * With the prefix `coronary_` the options are `-coronary_coupling` (`robin` or
   * `theta`), `-coronary_coupling_iterations`, `-coronary_coupling_tolerance`,
   * `-coronary_robin_alpha` (the coefficient) and `-coronary_robin_gamma` (its scale).
   *
   * @param[in,out] parameters Data. They keep their value when the option is absent.
   * @param[in] prefix Start of the names of the options, without the leading dash.
   */
  inline void readOptions(Parameters& parameters, const std::string& prefix)
  {
    const std::string name = "-" + prefix;
    std::string scheme;
    if (Run::readOption(name + "coupling", scheme))
      parameters.scheme = getScheme(scheme);
    Run::readOption(name + "coupling_iterations", parameters.iterations, 1);
    Run::readOption(name + "coupling_tolerance", parameters.tolerance, 0.0);
    Run::readOption(name + "robin_alpha", parameters.coefficient, 0.0);
    Run::readOption(name + "robin_gamma", parameters.scale, 0.0);
  }

  /**
   * @brief Reads the data of the acceleration of the coupling.
   *
   * With the prefix `coronary_` the options are `-coronary_coupling_iqn` (zero for plain
   * iterations), `-coronary_coupling_iqn_reuse` and `-coronary_coupling_iqn_columns`.
   *
   * @param[in,out] parameters Data. They keep their value when the option is absent.
   * @param[in] prefix Start of the names of the options, without the leading dash.
   */
  inline void readOptions(QuasiNewtonParameters& parameters, const std::string& prefix)
  {
    const std::string name = "-" + prefix + "coupling_iqn";
    Run::readOption(name, parameters.isOn);
    Run::readOption(name + "_reuse", parameters.reusedSteps);
    Run::readOption(name + "_columns", parameters.columns, 1);
  }
}

#endif

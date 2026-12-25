/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file NewmarkOptions.h
 * @brief Options of the command line for the Newmark scheme of the wall.
 */
#ifndef COPOS_CORONARY_NEWMARKOPTIONS_H
#define COPOS_CORONARY_NEWMARKOPTIONS_H

#include <string>

#include <Rodin/Types.h>

#include "Copos/Coronary/Newmark.h"
#include "Copos/Run/Options.h"

namespace Copos::Coronary
{
  /**
   * @brief Reads the parameters.
   *
   * With the prefix `coronary_` the options are `-coronary_newmark_gamma`, which also
   * changes the other parameter, and `-coronary_newmark_beta`. A @f$ \beta @f$ below
   * @f$ \gamma / 2 @f$ throws, because then the scheme is stable only for short steps.
   *
   * @param[in,out] parameters Parameters. They keep their value when the option is absent
   *                and @f$ \gamma @f$ is large enough.
   * @param[in] prefix Start of the names of the options, without the leading dash.
   * @param[in] smallestGamma Smallest @f$ \gamma @f$ that the coupling admits. A smaller
   *            one in the command line throws.
   */
  inline void readNewmarkOptions(NewmarkParameters& parameters, const std::string& prefix,
    Rodin::Real smallestGamma = 0.5)
  {
    const std::string name = "-" + prefix + "newmark_";
    if (parameters.gamma < smallestGamma)
      parameters = getNewmarkParameters(smallestGamma);
    if (Run::readOption(name + "gamma", parameters.gamma, smallestGamma))
      parameters = getNewmarkParameters(parameters.gamma);
    Run::readOption(name + "beta", parameters.beta, 0.5 * parameters.gamma);
  }
}

#endif

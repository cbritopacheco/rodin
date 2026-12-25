/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallLayers.h
 * @brief Stiffness of the layers of an artery.
 */
#ifndef COPOS_CORONARY_WALLLAYERS_H
#define COPOS_CORONARY_WALLLAYERS_H

#include <algorithm>

#include <Rodin/Types.h>

#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Factor of the Yeoh energy across the wall.
   *
   * The coordinate @f$ \xi @f$ goes from 0 on the lumen to 1 on the outer face. The
   * intima takes the first third, the media the second and the adventitia the last one,
   * with smooth steps between them.
   */
  struct WallLayers
  {
    using Real = Rodin::Real;

    Real intima = 0.5;     ///< Factor of the intima.
    Real media = 1.0;      ///< Factor of the media.
    Real adventitia = 1.5; ///< Factor of the adventitia.
    Real halfWidth = 0.08; ///< Half of the width of each smooth step.

    /**
     * @brief Evaluates the factor.
     * @param[in] xi Coordinate across the wall.
     * @return Factor of the energy.
     */
    Real operator()(Real xi) const
    {
      using Rodin::Examples::Heart::smoothstep;
      const Real s = std::clamp<Real>(xi, 0.0, 1.0);
      const Real toMedia =
        smoothstep((s - (1.0 / 3.0 - halfWidth)) / (2.0 * halfWidth));
      const Real toAdventitia =
        smoothstep((s - (2.0 / 3.0 - halfWidth)) / (2.0 * halfWidth));
      return intima + (media - intima) * toMedia + (adventitia - media) * toAdventitia;
    }
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CellSize.h
 * @brief Length of a cell, for the parameters of the stabilization.
 */
#ifndef COPOS_FLOW_CELLSIZE_H
#define COPOS_FLOW_CELLSIZE_H

#include <cmath>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

namespace Copos::Flow
{
  /// @brief Length of the cell that holds a point.
  /// @param[in] p Point of the cell.
  /// @return @f$|K|^{1/d}@f$, with d the dimension of the cell.
  inline Rodin::Real cellSize(const Rodin::Geometry::Point& p)
  {
    const auto& cell = p.getPolytope();
    return std::pow(cell.getMeasure(), 1.0 / cell.getDimension());
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArteryLabels.h
 * @brief Labels of the faces in the meshes of the coronary tree.
 *
 * The blood has the same labels in every mesh. The wall has two meshes: one with a
 * single material and one with layers, which has springs in its outlets.
 */
#ifndef COPOS_CORONARY_ARTERYLABELS_H
#define COPOS_CORONARY_ARTERYLABELS_H

#include <array>
#include <map>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

namespace Copos::Coronary
{
  /// @brief Labels of the mesh of the fluid.
  struct BoundaryFluid
  {
    using Attribute = Rodin::Geometry::Attribute;
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{7, 8, 9, 10, 14, 15}};
    static constexpr Attribute FSIRing = 99; ///< Given by the program, see tagRing().
  };

  /// @brief Labels of the mesh of the wall with layers, such as Prismatic80.mesh.
  struct BoundarySolid
  {
    using Attribute = Rodin::Geometry::Attribute;
    static constexpr Attribute FSI = 1;
    static constexpr Attribute Inlet = 150;
    static constexpr std::array<Attribute, 6> Outlets{{151, 152, 153, 154, 155, 156}};
    static constexpr Attribute FSIRing = 99; ///< Given by the program, see tagRing().
    static constexpr Attribute Contact = 101; ///< Contact with the heart.
    static constexpr std::array<Attribute, 2> Outer{{2, 101}};
  };

  /// @brief Labels of the mesh of the wall with one material, such as FSISolid.mesh.
  struct BoundaryUniformSolid
  {
    using Attribute = Rodin::Geometry::Attribute;
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 17;
    static constexpr std::array<Attribute, 6> Outlets{{18, 19, 20, 21, 22, 31}};
    static constexpr Attribute FSIRing = 99; ///< Given by the program, see tagRing().

    /// Contact with the heart.
    static constexpr std::array<Attribute, 11> Contact{
      {110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120}};
  };

  /// @brief Weight of the contact with the heart on the ends of the wall with layers.
  inline const std::map<Rodin::Geometry::Attribute, Rodin::Real> ContactWeights{
    {BoundarySolid::Inlet, 0.0},
    {BoundarySolid::Outlets[0], 0.75},
    {BoundarySolid::Outlets[1], 0.75},
    {BoundarySolid::Outlets[2], 0.75},
    {BoundarySolid::Outlets[3], 0.95},
    {BoundarySolid::Outlets[4], 0.85},
    {BoundarySolid::Outlets[5], 0.45},
  };

  /// @brief Coordinate across the wall with layers: zero on the inner face and one on the
  ///        outer one.
  inline const std::map<Rodin::Geometry::Attribute, Rodin::Real> TransmuralCoordinates{
    {BoundarySolid::FSI, 0.0},
    {BoundarySolid::FSIRing, 0.0},
    {BoundarySolid::Outer[0], 1.0},
    {BoundarySolid::Outer[1], 1.0},
  };
}

#endif

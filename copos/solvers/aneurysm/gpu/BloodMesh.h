/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodMesh.h
 * @brief Mesh of the blood of an artery with an aneurysm on the host, as the device
 *        program reads it from its file.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_GPU_BLOODMESH_H
#define COPOS_SOLVERS_ANEURYSM_GPU_BLOODMESH_H

#include <array>
#include <string>
#include <vector>

namespace Copos::Aneurysm::Device
{
  /// Floating-point type of the device program.
  using Real = double;

  /// Most openings of a mesh: the inlet and two outlets.
  inline constexpr int MaxOpenings = 3;

  /// Kind of a face of the boundary: the index of its opening, or this one on the wall.
  inline constexpr int WallFace = MaxOpenings;

  /**
   * @brief Tetrahedra of the blood and the faces of their boundary.
   *
   * The vertices keep the numbers of the file, so vertex `i` of the mesh is the one
   * that Copos::Aneurysm::Lumen::vertex names. A field with three components keeps
   * component `k` of vertex `i` at `i + k * nodes`, as the device solvers of the atrium
   * do.
   */
  struct BloodMesh
  {
    int nodes = 0; ///< Number of vertices.
    int cells = 0; ///< Number of tetrahedra.
    int faces = 0; ///< Number of faces of the boundary.
    int openings = 0; ///< Number of openings: the inlet and the outlets.

    std::vector<Real>
      coordinates; ///< Component `k` of vertex `i` at `i + k * nodes` (m).
    std::vector<int> cellVertices; ///< Four vertices per cell.

    /**
     * Cell across the face opposite to each vertex of a cell; -1 beyond the wall and
     * -2 beyond an opening.
     */
    std::vector<int> cellNeighbours;

    std::vector<int> nodeOffsets; ///< Start of the cells of each vertex in nodeCells.
    std::vector<int> nodeCells; ///< Cells of each vertex.

    std::vector<int>
      faceVertices; ///< Three vertices per face, counter-clockwise from outside.
    std::vector<int> faceKind; ///< Opening of each face, or WallFace.

    std::vector<int> onWall; ///< One at the vertices of the faces of the wall.

    /// Opening on whose cap each vertex lies, rims included, or -1.
    std::vector<int> cap;

    /// Unit normal of the plane of each opening, out of the blood.
    std::array<std::array<Real, 3>, MaxOpenings> axes{};
  };

  /**
   * @brief Reads a MEDIT text file of tetrahedra and builds what the solver needs of it.
   * @param[in] path File.
   * @param[in] scale Factor of the coordinates, 1e-3 for a file in millimetres.
   * @param[in] openings Labels of the faces of the inlet and of the outlets, in this
   *            order.
   * @param[in] walls Labels of the faces of the wall.
   * @return Mesh. A face of the boundary with another label, a mesh without cells or
   *         an opening without faces throw.
   */
  BloodMesh readBloodMesh(const std::string& path, Real scale,
    const std::vector<int>& openings, const std::vector<int>& walls);
}

#endif

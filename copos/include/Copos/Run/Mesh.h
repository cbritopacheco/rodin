/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Mesh.h
 * @brief Reading of a mesh.
 */
#ifndef COPOS_RUN_MESH_H
#define COPOS_RUN_MESH_H

#include <cstddef>
#include <stdexcept>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

namespace Copos::Run
{
  /// @brief Mesh that one process holds whole.
  using LocalMesh = Rodin::Geometry::Mesh<Rodin::Context::Local>;

  /**
   * @brief Computes the incidences that the integrals over cells and faces use.
   * @tparam MeshType Type of the mesh.
   * @param[in,out] mesh Mesh.
   */
  template <class MeshType>
  void computeConnectivity(MeshType& mesh)
  {
    const std::size_t D = mesh.getDimension();
    auto& connectivity = mesh.getConnectivity();
    connectivity.compute(D, D);
    connectivity.compute(D, 0);
    connectivity.compute(D, D - 1);
    connectivity.compute(D - 1, D);
    connectivity.compute(D - 1, 0);
    if (D == 3)
    {
      connectivity.compute(2, 1);
      connectivity.compute(1, 0);
    }
  }

  /**
   * @brief Reads a mesh and numbers it along space.
   *
   * A mesher leaves vertices and cells in an order unrelated to their positions,
   * and every loop over the cells then jumps through the memory. Along a Morton
   * curve the neighbours are near: a step of Atrium on its mesh of 684 000 cells
   * goes from 37 to 23 s. The fields are written with the mesh of the run, so
   * they keep their own numbering; to compare them with those of another one,
   * match the positions of the vertices.
   *
   * @param[in] path File in MEDIT format.
   * @param[in] scale Length, in metres, of the unit of the file.
   * @param[in] dimension Dimension that the mesh and its space must have.
   * @return Mesh with the incidences computed.
   */
  inline LocalMesh loadMesh(
    const std::string& path, Rodin::Real scale, std::size_t dimension)
  {
    LocalMesh mesh;
    mesh.load(path, Rodin::IO::FileFormat::MEDIT);
    if (mesh.getDimension() != dimension || mesh.getSpaceDimension() != dimension)
    {
      const std::string d = std::to_string(dimension);
      throw std::runtime_error(path + " must be a mesh of dimension " + d +
        " written as \"Dimension " + d + "\".");
    }
    mesh.scale(scale);
    mesh = mesh.renumber(Rodin::Geometry::Ordering::Morton{});
    computeConnectivity(mesh);
    return mesh;
  }
}

#endif

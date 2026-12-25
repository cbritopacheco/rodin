/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Mesh.h
 * @brief Meshes of the coronary programs: reading, ring of the caps and motion.
 */
#ifndef COPOS_CORONARY_MESH_H
#define COPOS_CORONARY_MESH_H

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/Types.h>

namespace Copos::Coronary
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
    mesh.getConnectivity().compute(D, D);
    mesh.getConnectivity().compute(D, 0);
    mesh.getConnectivity().compute(D, D - 1);
    mesh.getConnectivity().compute(D - 1, D);
    mesh.getConnectivity().compute(D - 1, 0);
    mesh.getConnectivity().compute(D - 1, 1);
    mesh.getConnectivity().compute(1, 0);
  }

  /**
   * @brief Reads a mesh of a volume.
   * @param[in] path File in MEDIT format.
   * @param[in] scale Factor of the coordinates, 1e-3 for a mesh in millimetres.
   * @return Mesh with the incidences computed.
   */
  inline LocalMesh loadMesh(const std::string& path, Rodin::Real scale)
  {
    LocalMesh mesh;
    mesh.load(path, Rodin::IO::FileFormat::MEDIT);
    if (mesh.getSpaceDimension() != 3)
      throw std::runtime_error("The mesh " + path + " is not in three dimensions.");
    mesh.scale(scale);
    computeConnectivity(mesh);
    return mesh;
  }

  /**
   * @brief Labels that the faces of a mesh have.
   * @tparam MeshType Type of the mesh.
   * @param[in] mesh Mesh. This process must hold the whole of it.
   * @return Set of the labels.
   */
  template <class MeshType>
  Rodin::FlatSet<Rodin::Geometry::Attribute> getFaceLabels(const MeshType& mesh)
  {
    Rodin::FlatSet<Rodin::Geometry::Attribute> labels;
    for (auto it = mesh.getFace(); it; ++it)
      if (const auto label = it->getAttribute())
        labels.insert(*label);
    return labels;
  }

  /**
   * @brief Warns about the boundary conditions without faces.
   *
   * Such a condition has no effect, and no other part of a program tells it.
   *
   * @tparam MeshType Type of the mesh.
   * @param[in] mesh Mesh. This process must hold the whole of it.
   * @param[in] conditions Labels of the faces of each condition, by its name.
   */
  template <class MeshType>
  void warnAboutEmptyConditions(const MeshType& mesh,
    const std::map<std::string, Rodin::FlatSet<Rodin::Geometry::Attribute>>& conditions)
  {
    const auto present = getFaceLabels(mesh);
    for (const auto& [name, labels] : conditions)
    {
      if (std::ranges::none_of(
            labels, [&](const auto label) { return present.contains(label); }))
      {
        Rodin::Alert::Warning()
          << "No face of the mesh has the labels of the " << name
          << ". This boundary condition has no effect." << Rodin::Alert::Raise;
      }
    }
  }

  /**
   * @brief Stops the program when no face has one of the labels.
   * @tparam MeshType Type of the mesh.
   * @param[in] mesh Mesh. This process must hold the whole of it.
   * @param[in] labels Labels that the boundary conditions use.
   */
  template <class MeshType>
  void requireFaces(
    const MeshType& mesh, std::initializer_list<Rodin::Geometry::Attribute> labels)
  {
    const auto present = getFaceLabels(mesh);
    for (const Rodin::Geometry::Attribute label : labels)
      if (!present.contains(label))
        throw std::runtime_error(
          "No face of the mesh has the label " + std::to_string(label) + ".");
  }

  /**
   * @brief Gives another label to the faces of the wall that touch a cap.
   *
   * The programs clamp this ring, one face wide, and couple the rest of the wall.
   *
   * @param[in,out] mesh Mesh.
   * @param[in] wall Label of the wall.
   * @param[in] ring Label of the ring.
   * @param[in] inlet Label of the inlet cap.
   * @param[in] outlets Labels of the outlet caps that also have a ring.
   * @return Number of faces of the ring.
   */
  inline std::size_t tagRing(LocalMesh& mesh, Rodin::Geometry::Attribute wall,
    Rodin::Geometry::Attribute ring, Rodin::Geometry::Attribute inlet,
    std::span<const Rodin::Geometry::Attribute> outlets = {})
  {
    using Rodin::Index;
    std::unordered_set<Index> capVertices;
    std::vector<Index> wallFaces;
    for (auto it = mesh.getFace(); it; ++it)
    {
      const auto label = it->getAttribute();
      if (label == wall)
        wallFaces.push_back(it->getIndex());
      else if (label &&
        (*label == inlet || std::ranges::find(outlets, *label) != outlets.end()))
        capVertices.insert(it->getVertices().begin(), it->getVertices().end());
    }

    const std::size_t D = mesh.getDimension() - 1;
    std::size_t count = 0;
    for (const Index face : wallFaces)
    {
      const auto polytope = mesh.getPolytope(D, face);
      if (std::ranges::any_of(polytope->getVertices(),
            [&](Index vertex) { return capVertices.contains(vertex); }))
      {
        mesh.setAttribute({D, face}, ring);
        ++count;
      }
    }
    return count;
  }

  /**
   * @brief Copies the coordinates of the vertices.
   * @tparam MeshType Type of the mesh. A distributed mesh gives the vertices of its
   *         part, the ghosts included.
   * @param[in] mesh Mesh.
   * @return Coordinates, by index of the vertex.
   */
  template <class MeshType>
  std::vector<Rodin::Math::SpatialPoint> getVertices(const MeshType& mesh)
  {
    std::vector<Rodin::Math::SpatialPoint> vertices;
    for (auto it = mesh.getVertex(); it; ++it)
    {
      assert(it->getIndex() == vertices.size());
      vertices.push_back(mesh.getVertexCoordinates(it->getIndex()));
    }
    return vertices;
  }

  /**
   * @brief Moves the vertices to given positions.
   * @tparam MeshType Type of the mesh.
   * @param[in,out] mesh Mesh.
   * @param[in] vertices Coordinates, as `getVertices` gives them.
   */
  template <class MeshType>
  void setVertices(MeshType& mesh, const std::vector<Rodin::Math::SpatialPoint>& vertices)
  {
    for (Rodin::Index vertex = 0; vertex < vertices.size(); ++vertex)
      mesh.setVertexCoordinates(vertex, vertices[vertex]);
    mesh.flush();
  }

  /**
   * @brief Moves the vertices from given positions by a displacement.
   * @tparam MeshType Type of the mesh.
   * @tparam Displacement Vector field of PETSc of degree one on this mesh. A
   *         distributed field needs the values of its ghosts.
   * @param[in,out] mesh Mesh.
   * @param[in] vertices Coordinates before the displacement.
   * @param[in] displacement Displacement of the vertices.
   */
  template <class MeshType, class Displacement>
  void displaceVertices(MeshType& mesh,
    const std::vector<Rodin::Math::SpatialPoint>& vertices,
    const Displacement& displacement)
  {
    using Rodin::Index;
    const auto& space = displacement.getFiniteElementSpace();
    for (Index vertex = 0; vertex < vertices.size(); ++vertex)
    {
      auto x = vertices[vertex];
      for (Index c = 0; c < static_cast<Index>(mesh.getSpaceDimension()); ++c)
        x(c) += displacement[space.getGlobalIndex({0, vertex}, c)];
      mesh.setVertexCoordinates(vertex, x);
    }
    displacement.flush();
    mesh.flush();
  }
}

#endif

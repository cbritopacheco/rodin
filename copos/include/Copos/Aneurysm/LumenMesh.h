/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LumenMesh.h
 * @brief Surface of the lumen of an artery with an aneurysm, from the faces of the mesh
 *        of the blood and their labels.
 */
#ifndef COPOS_ANEURYSM_LUMENMESH_H
#define COPOS_ANEURYSM_LUMENMESH_H

#include <fstream>
#include <map>
#include <numbers>
#include <string>

#include "Copos/Aneurysm/ShellWall.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Labels of the faces of the mesh of the blood.
   *
   * They are those that make_aneurysm_mesh.py writes. The first opening is the inlet,
   * which also holds the rigid motions of the wall.
   */
  struct LumenLabels
  {
    int inlet = 1; ///< Cap of the parent artery.
    std::vector<int> outlets{2, 3}; ///< Caps of the branches.
    int artery = 4; ///< Wall of the parent artery and of its branches.
    int sac = 5; ///< Wall of the sac.

    /// @brief Labels of the openings. @return The inlet and then the outlets.
    std::vector<int> getOpenings() const
    {
      std::vector<int> openings{inlet};
      openings.insert(openings.end(), outlets.begin(), outlets.end());
      return openings;
    }
  };

  /// @brief Faces of the boundary of a mesh of tetrahedra, with their labels.
  struct BoundaryFaces
  {
    std::vector<Vector3> points; ///< Vertices of the mesh (m).
    std::vector<std::array<int, 3>> triangles; ///< Faces of the boundary.
    std::vector<int> labels; ///< Label of each face.

    /**
     * Vertex of the cell of each face that is not on it, or empty when the faces are
     * already oriented out of the cells.
     */
    std::vector<int> inside;
  };

  /// @brief The wall of a mesh and what the solver needs of its openings.
  struct Lumen
  {
    LumenSurface surface; ///< Surface of the wall, oriented out of the lumen.
    std::vector<int> vertex; ///< Vertex of the mesh of each vertex of the wall.
    std::vector<Real> openingArea; ///< Area of each opening (m^2).
    std::vector<Vector3> openingCentre; ///< Centre of each opening (m).

    /// @brief Diameter of the inlet. @return That of the disc of its area (m).
    Real getDiameter() const
    {
      return 2 * std::sqrt(openingArea.at(0) / std::numbers::pi);
    }
  };

  /**
   * @brief Reads the vertices, the triangles and the tetrahedra of a MEDIT text file.
   * @param[in] path File.
   * @param[in] scale Factor of the coordinates, 1e-3 for a file in millimetres.
   * @return Faces of the boundary with the inner vertex of each one.
   */
  inline BoundaryFaces readMedit(const std::string& path, Real scale)
  {
    std::ifstream file(path);
    if (!file)
      throw std::runtime_error("The mesh " + path + " cannot be read.");
    BoundaryFaces faces;
    std::vector<std::array<int, 4>> cells;
    std::string word;
    while (file >> word)
    {
      if (word == "Vertices")
      {
        std::size_t count = 0;
        file >> count;
        faces.points.resize(count);
        Real label = 0;
        for (auto& point : faces.points)
        {
          file >> point(0) >> point(1) >> point(2) >> label;
          point *= scale;
        }
      }
      else if (word == "Triangles")
      {
        std::size_t count = 0;
        file >> count;
        faces.triangles.resize(count);
        faces.labels.resize(count);
        for (std::size_t t = 0; t < count; ++t)
        {
          auto& [a, b, c] = faces.triangles[t];
          file >> a >> b >> c >> faces.labels[t];
          --a, --b, --c;
        }
      }
      else if (word == "Tetrahedra")
      {
        std::size_t count = 0;
        file >> count;
        cells.resize(count);
        int label = 0;
        for (auto& cell : cells)
        {
          file >> cell[0] >> cell[1] >> cell[2] >> cell[3] >> label;
          for (int& v : cell)
            --v;
        }
      }
      else if (word == "End")
      {
        break;
      }
    }
    if (!file || faces.points.empty() || faces.triangles.empty())
      throw std::runtime_error("The mesh " + path + " has no vertices or no triangles.");

    // Inner vertex of each face of the boundary: that of the cell that has the face.
    std::map<std::array<int, 3>, int> opposite;
    for (const auto& cell : cells)
    {
      for (int skipped = 0; skipped < 4; ++skipped)
      {
        std::array<int, 3> face{};
        int k = 0;
        for (int a = 0; a < 4; ++a)
        {
          if (a != skipped)
            face[k++] = cell[a];
        }
        std::sort(face.begin(), face.end());
        opposite[face] = cell[skipped];
      }
    }
    if (!cells.empty())
    {
      for (auto face : faces.triangles)
      {
        std::sort(face.begin(), face.end());
        const auto found = opposite.find(face);
        if (found == opposite.end())
          throw std::runtime_error("A triangle of " + path + " is on no tetrahedron.");
        faces.inside.push_back(found->second);
      }
    }
    return faces;
  }

  /**
   * @brief Takes the wall out of the faces of a mesh.
   *
   * A face of the wall is turned so that its normal leaves the lumen. A vertex of the
   * wall that is also on a cap is on the rim of that opening, whose axis is the mean
   * normal of the cap.
   *
   * @param[in] faces Faces of the boundary.
   * @param[in] labels Labels of the openings and of the two regions of the wall.
   * @return Wall and openings.
   */
  inline Lumen extractLumen(const BoundaryFaces& faces, const LumenLabels& labels)
  {
    Lumen lumen;
    const auto openings = labels.getOpenings();
    lumen.surface.axes.assign(openings.size(), Vector3::Zero());
    lumen.openingArea.assign(openings.size(), 0.0);
    lumen.openingCentre.assign(openings.size(), Vector3::Zero());
    std::vector<int> local(faces.points.size(), -1);
    std::vector<int> rim(faces.points.size(), -1);
    const auto getArea = [&](std::size_t t) {
      const auto& [a, b, c] = faces.triangles[t];
      Vector3 area = 0.5 *
        (faces.points[b] - faces.points[a]).cross(faces.points[c] - faces.points[a]);
      if (!faces.inside.empty() &&
        area.dot(faces.points[faces.inside[t]] - faces.points[a]) > 0)
        area = -area;
      return area;
    };
    for (std::size_t t = 0; t < faces.triangles.size(); ++t)
    {
      const auto found = std::find(openings.begin(), openings.end(), faces.labels[t]);
      if (found == openings.end())
        continue;
      const auto opening = static_cast<std::size_t>(found - openings.begin());
      const Vector3 area = getArea(t);
      Vector3 centre = Vector3::Zero();
      for (const int v : faces.triangles[t])
      {
        rim[v] = static_cast<int>(opening);
        centre += faces.points[v] / 3;
      }
      lumen.surface.axes[opening] += area;
      lumen.openingArea[opening] += area.norm();
      lumen.openingCentre[opening] += area.norm() * centre;
    }
    for (std::size_t k = 0; k < openings.size(); ++k)
    {
      if (lumen.openingArea[k] <= 0)
      {
        throw std::runtime_error("No face of the mesh has the label " +
          std::to_string(openings[k]) + " of an opening.");
      }
      lumen.surface.axes[k].normalize();
      lumen.openingCentre[k] /= lumen.openingArea[k];
    }
    for (std::size_t t = 0; t < faces.triangles.size(); ++t)
    {
      const int label = faces.labels[t];
      if (label != labels.artery && label != labels.sac)
        continue;
      std::array<int, 3> triangle = faces.triangles[t];
      const auto& [a, b, c] = triangle;
      const Vector3 raw =
        (faces.points[b] - faces.points[a]).cross(faces.points[c] - faces.points[a]);
      if (raw.dot(getArea(t)) < 0)
        std::swap(triangle[1], triangle[2]);
      for (int& v : triangle)
      {
        if (local[v] < 0)
        {
          local[v] = static_cast<int>(lumen.vertex.size());
          lumen.vertex.push_back(v);
          lumen.surface.points.push_back(faces.points[v]);
          lumen.surface.opening.push_back(rim[v]);
        }
        v = local[v];
      }
      lumen.surface.triangles.push_back(triangle);
      lumen.surface.region.push_back(label == labels.sac ? Region::Sac : Region::Artery);
    }
    if (lumen.surface.triangles.empty())
    {
      throw std::runtime_error("No face of the mesh has the label " +
        std::to_string(labels.artery) + " or " + std::to_string(labels.sac) +
        " of the wall.");
    }
    return lumen;
  }
}

#endif

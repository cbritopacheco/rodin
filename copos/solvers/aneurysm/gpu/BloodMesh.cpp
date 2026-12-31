/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodMesh.cpp
 * @brief Reads the mesh of the blood and finds its neighbours and its boundary.
 */
#include "BloodMesh.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <unordered_map>

namespace Copos::Aneurysm::Device
{
  namespace
  {
    /// Most vertices whose three indices fit the key of a face.
    constexpr std::uint64_t KeyBits = 21;

    /// @brief Key of a face. @return Its sorted vertices packed in one integer.
    std::uint64_t getFaceKey(std::uint64_t a, std::uint64_t b, std::uint64_t c)
    {
      if (a > b)
        std::swap(a, b);
      if (b > c)
        std::swap(b, c);
      if (a > b)
        std::swap(a, b);
      return (a << (2 * KeyBits)) | (b << KeyBits) | c;
    }

    /// @brief What the file holds.
    struct MeditFile
    {
      std::vector<std::array<Real, 3>> points; ///< Vertices (m).
      std::vector<std::array<int, 3>> triangles; ///< Faces with a label.
      std::vector<int> labels; ///< Label of each face.
      std::vector<std::array<int, 4>> cells; ///< Tetrahedra.
    };

    /// @brief Reads the file. @return Its vertices, triangles and tetrahedra.
    MeditFile readMeditFile(const std::string& path, Real scale)
    {
      std::ifstream file(path);
      if (!file)
        throw std::runtime_error("The mesh " + path + " cannot be read.");
      MeditFile mesh;
      std::string word;
      while (file >> word)
      {
        std::size_t count = 0;
        if (word == "Vertices")
        {
          file >> count;
          mesh.points.resize(count);
          Real label = 0;
          for (auto& point : mesh.points)
          {
            file >> point[0] >> point[1] >> point[2] >> label;
            for (Real& x : point)
              x *= scale;
          }
        }
        else if (word == "Triangles")
        {
          file >> count;
          mesh.triangles.resize(count);
          mesh.labels.resize(count);
          for (std::size_t t = 0; t < count; ++t)
          {
            auto& [a, b, c] = mesh.triangles[t];
            file >> a >> b >> c >> mesh.labels[t];
            --a, --b, --c;
          }
        }
        else if (word == "Tetrahedra")
        {
          file >> count;
          mesh.cells.resize(count);
          int label = 0;
          for (auto& cell : mesh.cells)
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
      if (!file || mesh.points.empty() || mesh.triangles.empty() || mesh.cells.empty())
      {
        throw std::runtime_error(
          "The mesh " + path + " has no vertices, no triangles or no tetrahedra.");
      }
      if (mesh.points.size() >= (std::uint64_t(1) << KeyBits))
        throw std::runtime_error("The mesh " + path + " has more than 2^21 vertices.");
      return mesh;
    }
  }

  BloodMesh readBloodMesh(const std::string& path, Real scale,
    const std::vector<int>& openings, const std::vector<int>& walls)
  {
    const MeditFile file = readMeditFile(path, scale);
    BloodMesh mesh;
    mesh.nodes = static_cast<int>(file.points.size());
    mesh.cells = static_cast<int>(file.cells.size());
    mesh.openings = static_cast<int>(openings.size());
    if (mesh.openings < 2 || mesh.openings > MaxOpenings)
    {
      throw std::invalid_argument(
        "A mesh of the blood has an inlet and one or two outlets.");
    }
    const int N = mesh.nodes;
    mesh.coordinates.resize(3 * static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i)
    {
      for (int k = 0; k < 3; ++k)
        mesh.coordinates[i + k * N] = file.points[i][k];
    }
    const auto getEdge = [&](int from, int to) {
      return std::array<Real, 3>{file.points[to][0] - file.points[from][0],
        file.points[to][1] - file.points[from][1],
        file.points[to][2] - file.points[from][2]};
    };
    const auto getCross = [](const std::array<Real, 3>& a, const std::array<Real, 3>& b) {
      return std::array<Real, 3>{
        a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    };
    const auto getDot = [](const std::array<Real, 3>& a, const std::array<Real, 3>& b) {
      return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    };

    // Cells with a positive volume, the cells of each vertex and the cell across each
    // face: two cells share a face when its sorted vertices are the same.
    mesh.cellVertices.resize(4 * file.cells.size());
    mesh.nodeOffsets.assign(N + 1, 0);
    for (std::size_t c = 0; c < file.cells.size(); ++c)
    {
      std::array<int, 4> cell = file.cells[c];
      const Real volume = getDot(getEdge(cell[0], cell[1]),
        getCross(getEdge(cell[0], cell[2]), getEdge(cell[0], cell[3])));
      if (volume == 0 || !std::isfinite(volume))
        throw std::runtime_error("The mesh " + path + " has a cell without volume.");
      if (volume < 0)
        std::swap(cell[2], cell[3]);
      for (int a = 0; a < 4; ++a)
      {
        mesh.cellVertices[4 * c + a] = cell[a];
        ++mesh.nodeOffsets[cell[a] + 1];
      }
    }
    for (int i = 0; i < N; ++i)
    {
      if (mesh.nodeOffsets[i + 1] == 0)
        throw std::runtime_error("The mesh " + path + " has a vertex without cells.");
      mesh.nodeOffsets[i + 1] += mesh.nodeOffsets[i];
    }
    mesh.nodeCells.resize(mesh.cellVertices.size());
    {
      std::vector<int> next(mesh.nodeOffsets.begin(), mesh.nodeOffsets.end() - 1);
      for (std::size_t e = 0; e < mesh.cellVertices.size(); ++e)
        mesh.nodeCells[next[mesh.cellVertices[e]]++] = static_cast<int>(e / 4);
    }
    mesh.cellNeighbours.assign(mesh.cellVertices.size(), -1);
    std::unordered_map<std::uint64_t, int> open;
    open.reserve(2 * file.cells.size());
    for (std::size_t c = 0; c < file.cells.size(); ++c)
    {
      const int* d = &mesh.cellVertices[4 * c];
      for (int a = 0; a < 4; ++a)
      {
        const std::uint64_t key =
          getFaceKey(d[(a + 1) % 4], d[(a + 2) % 4], d[(a + 3) % 4]);
        const auto found = open.find(key);
        if (found == open.end())
        {
          open.emplace(key, static_cast<int>(4 * c + a));
        }
        else
        {
          mesh.cellNeighbours[4 * c + a] = found->second / 4;
          mesh.cellNeighbours[found->second] = static_cast<int>(c);
          open.erase(found);
        }
      }
    }

    // The faces of the boundary are the triangles of the file that only one cell has.
    // Each one is turned so that its normal leaves that cell.
    mesh.onWall.assign(N, 0);
    mesh.cap.assign(N, -1);
    std::array<Real, MaxOpenings> area{};
    for (std::size_t t = 0; t < file.triangles.size(); ++t)
    {
      std::array<int, 3> face = file.triangles[t];
      const auto found = open.find(getFaceKey(face[0], face[1], face[2]));
      if (found == open.end())
        continue; // A triangle inside the blood: not a face of its boundary.
      const int label = file.labels[t];
      const auto opening = std::find(openings.begin(), openings.end(), label);
      const bool isWall = std::find(walls.begin(), walls.end(), label) != walls.end();
      if (opening == openings.end() && !isWall)
      {
        throw std::runtime_error("A face of the boundary of " + path + " has the label " +
          std::to_string(label) + ", which is neither an opening nor the wall.");
      }
      const int inner = mesh.cellVertices[found->second];
      std::array<Real, 3> normal =
        getCross(getEdge(face[0], face[1]), getEdge(face[0], face[2]));
      if (getDot(normal, getEdge(inner, face[0])) < 0)
      {
        std::swap(face[1], face[2]);
        for (Real& x : normal)
          x = -x;
      }
      const int kind =
        isWall ? WallFace : static_cast<int>(std::distance(openings.begin(), opening));
      mesh.faceVertices.insert(mesh.faceVertices.end(), face.begin(), face.end());
      mesh.faceKind.push_back(kind);
      if (isWall)
      {
        for (const int v : face)
          mesh.onWall[v] = 1;
      }
      else
      {
        mesh.cellNeighbours[found->second] = -2;
        for (const int v : face)
          mesh.cap[v] = kind;
        for (int k = 0; k < 3; ++k)
          mesh.axes[kind][k] += 0.5 * normal[k];
        area[kind] += 0.5 * std::sqrt(getDot(normal, normal));
      }
      open.erase(found);
    }
    if (!open.empty())
    {
      throw std::runtime_error("The mesh " + path + " has " +
        std::to_string(open.size()) +
        " faces of its boundary without a triangle and a label.");
    }
    mesh.faces = static_cast<int>(mesh.faceKind.size());
    for (int k = 0; k < mesh.openings; ++k)
    {
      const Real length = std::sqrt(getDot(mesh.axes[k], mesh.axes[k]));
      // The faces of a cap lie in one plane: their normals add up to its area.
      static constexpr Real Planar = 1.0e-6;
      if (!(area[k] > 0))
      {
        throw std::runtime_error(
          "No face of the mesh has the label " + std::to_string(openings[k]) + ".");
      }
      if (std::abs(length - area[k]) > Planar * area[k])
      {
        throw std::runtime_error("The opening of label " + std::to_string(openings[k]) +
          " is not plane: its vertices could not slide in it.");
      }
      for (Real& x : mesh.axes[k])
        x /= length;
    }
    return mesh;
  }
}

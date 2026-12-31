/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MeshMover.cpp
 * @brief Motion of the mesh of the blood: the wall is given, the caps slide in their
 *        planes and the rest follows by the harmonic extension of the atrial FSI.
 */
#include <map>

#include "AtriumPieces.h"

namespace
{
  COPOS_ANEURYSM_ATRIUM_TYPES
  using namespace ::Copos::Aneurysm::Device;

#include "rheology/base.inc"
#include "fsi/mesh.inc"

  /**
   * Relative tolerance of the two extensions. The velocity of the mesh is the change
   * of the displacement over the time step, so the error of the first one is divided
   * by it: the tolerance of the atrium, 1e-5, would leave a velocity of the mesh of
   * 1e-5 of the displacement over the time step in blood at rest.
   */
  constexpr Real ExtensionTolerance = 1e-9;

  /**
   * @brief Laplacian of the caps as a surface, in the structure of the extension.
   *
   * The entry of two vertices of a triangle is the product of the edges opposite to
   * them over four times its area. The unknowns are the vertices of the caps that are
   * not on the wall; the rows of the other vertices are empty.
   *
   * @param[in] mesh Mesh on the host.
   * @return Laplacian and work vectors.
   */
  MeshMotion makeCapMotion(const BloodMesh& mesh)
  {
    const int N = mesh.nodes;
    std::vector<std::map<int, Real>> rows(N);
    for (int f = 0; f < mesh.faces; ++f)
    {
      if (mesh.faceKind[f] == WallFace)
        continue;
      const int* d = &mesh.faceVertices[3 * f];
      Real edge[3][3];
      for (int a = 0; a < 3; ++a)
      {
        const int from = d[(a + 1) % 3], to = d[(a + 2) % 3];
        for (int k = 0; k < 3; ++k)
          edge[a][k] = mesh.coordinates[to + k * N] - mesh.coordinates[from + k * N];
      }
      const Real n[3] = {edge[0][1] * edge[1][2] - edge[0][2] * edge[1][1],
        edge[0][2] * edge[1][0] - edge[0][0] * edge[1][2],
        edge[0][0] * edge[1][1] - edge[0][1] * edge[1][0]};
      const Real area = 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      for (int a = 0; a < 3; ++a)
      {
        for (int b = 0; b < 3; ++b)
        {
          rows[d[a]][d[b]] += (edge[a][0] * edge[b][0] + edge[a][1] * edge[b][1] +
                                edge[a][2] * edge[b][2]) /
            (4 * area);
        }
      }
    }
    std::vector<int> offsets(N + 1, 0), columns, interior(N, 0);
    std::vector<Real> values, inverse(N, 1);
    for (int i = 0; i < N; ++i)
    {
      for (const auto& [column, value] : rows[i])
      {
        columns.push_back(column);
        values.push_back(value);
        if (column == i)
          inverse[i] = 1 / value;
      }
      offsets[i + 1] = static_cast<int>(columns.size());
      interior[i] = mesh.cap[i] >= 0 && !mesh.onWall[i] ? 1 : 0;
    }
    const size_t nodes = static_cast<size_t>(N);
    MeshMotion res;
    res.nodes = N;
    res.offsets = upload("CapMotion::offsets", offsets.data(), offsets.size());
    res.columns = upload("CapMotion::columns", columns.data(), columns.size());
    res.values = upload("CapMotion::values", values.data(), values.size());
    res.inverseDiagonal = upload("CapMotion::inverseDiagonal", inverse.data(), nodes);
    res.interior = upload("CapMotion::interior", interior.data(), nodes);
    res.residual = RealView("CapMotion::residual", 3 * nodes);
    res.direction = RealView("CapMotion::direction", 3 * nodes);
    res.directionProduct = RealView("CapMotion::directionProduct", 3 * nodes);
    res.preconditioned = RealView("CapMotion::preconditioned", 3 * nodes);
    res.product = RealView("CapMotion::product", 3 * nodes);
    return res;
  }
}

namespace Copos::Aneurysm::Device
{
  /// @brief The two Laplacians of the motion.
  struct MeshMover::Data
  {
    MeshMotion caps; ///< Over the caps, as surfaces.
    MeshMotion blood; ///< Over the blood.
  };

  MeshMover::MeshMover(const BloodMesh& mesh)
    : m_data(std::make_unique<Data>())
  {
    const size_t nodes = static_cast<size_t>(mesh.nodes);
    std::vector<char> boundary(nodes, 0);
    for (const int v : mesh.faceVertices)
      boundary[v] = 1;
    Rodin::Math::Vector<Real> x(3 * nodes);
    for (size_t e = 0; e < 3 * nodes; ++e)
      x(e) = mesh.coordinates[e];
    m_data->blood = makeMeshMotion(mesh.cellVertices, x, boundary);
    m_data->caps = makeCapMotion(mesh);
    m_data->blood.tolerance = ExtensionTolerance;
    m_data->caps.tolerance = ExtensionTolerance;
  }

  MeshMover::~MeshMover() = default;

  MeshReport MeshMover::move(const BloodState& state, Real dt)
  {
    MeshReport report;
    const int N = state.nodes;
    const auto onWall = state.onWall;
    const auto cap = state.cap;
    const auto axes = state.axes;
    const auto given = state.wallDisplacement;
    const auto d = state.displacement;
    const auto old = state.displacementOld;
    const auto velocity = state.meshVelocity;
    const auto reference = state.reference;
    const auto x = state.coordinates;
    const auto cellVertices = state.cellVertices;
    // The wall, and how far its rims are from the planes of their openings.
    Real axial = 0;
    ::Kokkos::parallel_reduce(
      "MeshMover::wall", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i, Real& most) {
        if (!onWall(i))
          return;
        for (int k = 0; k < 3; ++k)
          d(i + k * N) = given(i + k * N);
        if (cap(i) >= 0)
        {
          Real along = 0;
          for (int k = 0; k < 3; ++k)
            along += d(i + k * N) * axes(3 * cap(i) + k);
          most = ::Kokkos::max(most, ::Kokkos::abs(along));
        }
      },
      ::Kokkos::Max<Real>(axial));
    report.axial = axial;
    // The caps: harmonic over each one, and then without the part along its axis.
    report.capIterations = extend(m_data->caps, d);
    ::Kokkos::parallel_for(
      "MeshMover::caps", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        if (cap(i) < 0 || onWall(i))
          return;
        Real along = 0;
        for (int k = 0; k < 3; ++k)
          along += d(i + k * N) * axes(3 * cap(i) + k);
        for (int k = 0; k < 3; ++k)
          d(i + k * N) -= along * axes(3 * cap(i) + k);
      });
    report.iterations = extend(m_data->blood, d);
    Real largest = 0;
    ::Kokkos::parallel_reduce(
      "MeshMover::move", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
      KOKKOS_LAMBDA(const int e, Real& most) {
        velocity(e) = (d(e) - old(e)) / dt;
        x(e) = reference(e) + d(e);
        most = ::Kokkos::max(most, ::Kokkos::abs(d(e)));
      },
      ::Kokkos::Max<Real>(largest));
    report.largest = largest;
    Real volume = 0, worst = 0;
    ::Kokkos::parallel_reduce(
      "MeshMover::quality", ::Kokkos::RangePolicy<Exec>(0, state.cells),
      KOKKOS_LAMBDA(const int c, Real& sum, Real& low) {
        Real det[2];
        for (int s = 0; s < 2; ++s)
        {
          Real J[3][3];
          for (int k = 0; k < 3; ++k)
          {
            for (int a = 0; a < 3; ++a)
            {
              const int i = cellVertices(4 * c + a + 1) + k * N;
              const int o = cellVertices(4 * c) + k * N;
              J[k][a] = s == 0 ? reference(i) - reference(o) : x(i) - x(o);
            }
          }
          det[s] = determinant(J);
        }
        sum += ::Kokkos::abs(det[1]) / 6;
        low = ::Kokkos::min(low, det[1] / det[0]);
      },
      volume, ::Kokkos::Min<Real>(worst));
    report.volume = volume;
    report.worst = worst;
    if (!(worst > SmallestRatio))
    {
      throw std::runtime_error("The mesh of the blood folds: a cell is at " +
        std::to_string(worst) +
        " of its observed volume. Shorten the time step, or remesh the blood: the "
        "extension of the motion of the wall cannot follow a displacement this large.");
    }
    return report;
  }
}

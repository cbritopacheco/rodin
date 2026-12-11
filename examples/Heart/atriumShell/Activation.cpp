/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Activation.h"
#include "Courtemanche1998.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include <boost/mpi/collectives.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>

#include <Rodin/Eikonal/FIM.h>
#include <Rodin/IO/MEDIT.h>
#include <Rodin/Variational.h>

using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace Rodin::Examples::Heart::AtriumShell
{
  namespace
  {
    /// Vertex coordinates of a wedge, sorted: the same key on every mesh.
    using CellKey = std::array<Real, 18>;

    /// Values sent per cell: its key and its fiber.
    constexpr size_t CellRecord = 21;

    template <class Mesh>
    CellKey makeKey(const Mesh& mesh, const Polytope& cell)
    {
      std::array<std::array<Real, 3>, 6> corners;
      const auto& vertices = cell.getVertices();
      for (size_t j = 0; j < corners.size(); ++j)
      {
        const auto x = mesh.getVertexCoordinates(vertices(j));
        corners[j] = {x(0), x(1), x(2)};
      }
      std::sort(corners.begin(), corners.end());
      CellKey key;
      for (size_t j = 0; j < corners.size(); ++j)
        std::copy(corners[j].begin(), corners[j].end(), key.begin() + 3 * j);
      return key;
    }


    /**
     * @brief Wedge mesh refined once, whose vertices are the nodes of the
     * quadratic wedges of the parent, and its split into tetrahedra.
     *
     * A node is identified by the parent vertices it lies between: one for a
     * vertex, two for an edge midpoint and four for the centre of a
     * quadrilateral face. Every child wedge is split into three tetrahedra
     * whose quadrilateral diagonals start at the node of smallest index, so
     * that the split is conforming (Dompierre et al. 1999); the eikonal
     * solver then has only triangular traces, with exact local updates.
     * Tetrahedron k of cell c has index Tetrahedra c + k.
     */
    struct Refinement
    {
      static constexpr size_t Children = 8;
      static constexpr size_t Tetrahedra = 3 * Children;

      /// Parent vertices of the six nodes of the triangle: (0, 0), (1, 0),
      /// (0, 1), (1/2, 0), (1/2, 1/2) and (0, 1/2) in reference coordinates.
      static constexpr std::array<std::array<int, 2>, 6> Between{
        {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};

      /// Triangle nodes of the four children of the triangle, counterclockwise.
      static constexpr std::array<std::array<size_t, 3>, 4> Triangles{
        {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}, {4, 5, 3}}};

      explicit Refinement(const LocalMesh& parent)
      {
        std::map<std::vector<Index>, Index> index;
        std::vector<Math::SpatialPoint> coordinates;
        children.resize(Children * parent.getCellCount());
        for (auto cell = parent.getCell(); cell; ++cell)
        {
          const auto& vertices = cell->getVertices();
          // Node of triangle position k at level 0 (inner), 1 (middle) or 2 (outer).
          std::array<std::array<Index, 3>, 6> node;
          for (size_t k = 0; k < Between.size(); ++k)
          {
            for (size_t level = 0; level < 3; ++level)
            {
              std::vector<Index> key;
              for (const int corner : Between[k])
              {
                if (level != 2)
                  key.push_back(vertices(corner));
                if (level != 0)
                  key.push_back(vertices(corner + 3));
              }
              std::sort(key.begin(), key.end());
              key.erase(std::unique(key.begin(), key.end()), key.end());
              const auto [it, inserted] = index.try_emplace(key, coordinates.size());
              if (inserted)
              {
                Math::SpatialPoint x = parent.getVertexCoordinates(key[0]);
                for (size_t j = 1; j < key.size(); ++j)
                  x += parent.getVertexCoordinates(key[j]);
                coordinates.push_back(x / static_cast<Real>(key.size()));
              }
              node[k][level] = it->second;
            }
          }
          for (size_t t = 0; t < Triangles.size(); ++t)
          {
            for (size_t layer = 0; layer < 2; ++layer)
            {
              auto& child = children[Children * cell->getIndex() + 2 * t + layer];
              for (size_t j = 0; j < 3; ++j)
              {
                child[j] = node[Triangles[t][j]][layer];
                child[j + 3] = node[Triangles[t][j]][layer + 1];
              }
            }
          }
        }
        LocalMesh::Builder builder;
        builder.initialize(3).nodes(coordinates.size());
        for (const auto& x : coordinates)
          builder.vertex(x);
        for (const auto& child : children)
        {
          for (auto tetrahedron : split(child))
          {
            // Positive orientation.
            const auto edge = [&](size_t k) {
              const auto& a = coordinates[tetrahedron[k]];
              const auto& b = coordinates[tetrahedron[0]];
              return Atrium::Vec(a(0) - b(0), a(1) - b(1), a(2) - b(2));
            };
            if (edge(1).cross(edge(2)).dot(edge(3)) < 0)
              std::swap(tetrahedron[2], tetrahedron[3]);
            builder.polytope(Polytope::Type::Tetrahedron,
              IndexArray{{tetrahedron[0], tetrahedron[1], tetrahedron[2], tetrahedron[3]}});
          }
        }
        mesh = builder.finalize();
        mesh.getConnectivity().compute(3, 0);
        mesh.getConnectivity().compute(0, 3);
      }

      /// @returns The conforming split of a wedge into three tetrahedra.
      static std::array<std::array<Index, 4>, 3> split(const std::array<Index, 6>& wedge)
      {
        // Symmetries of the wedge that bring each vertex to position 0.
        static constexpr std::array<std::array<size_t, 6>, 6> Symmetry{{{0, 1, 2, 3, 4, 5},
          {1, 2, 0, 4, 5, 3}, {2, 0, 1, 5, 3, 4}, {3, 5, 4, 0, 2, 1}, {4, 3, 5, 1, 0, 2},
          {5, 4, 3, 2, 1, 0}}};
        const size_t first = static_cast<size_t>(
          std::min_element(wedge.begin(), wedge.end()) - wedge.begin());
        std::array<Index, 6> v;
        for (size_t k = 0; k < 6; ++k)
          v[k] = wedge[Symmetry[first][k]];
        if (std::min(v[1], v[5]) < std::min(v[2], v[4]))
          return {{{v[0], v[1], v[2], v[5]}, {v[0], v[1], v[5], v[4]}, {v[0], v[4], v[5], v[3]}}};
        return {{{v[0], v[1], v[2], v[4]}, {v[0], v[4], v[2], v[5]}, {v[0], v[4], v[5], v[3]}}};
      }

      /**
       * @brief Evaluates the linear interpolant of vertex values of the
       * refined mesh at a point of a parent cell.
       */
      Real evaluate(const std::vector<Real>& values, const Point& point) const
      {
        const auto& x = point.getReferenceCoordinates();
        const Real r = x(0), s = x(1), z = x(2);
        // Child triangle and its local coordinates (rho, sigma).
        size_t t = 0;
        Real rho = 2 * r, sigma = 2 * s;
        if (r >= 0.5)
        {
          t = 1;
          rho = 2 * r - 1;
        }
        else if (s >= 0.5)
        {
          t = 2;
          sigma = 2 * s - 1;
        }
        else if (r + s > 0.5)
        {
          t = 3;
          rho = 1 - 2 * r;
          sigma = 1 - 2 * s;
        }
        const size_t layer = z <= 0.5 ? 0 : 1;
        const Real height = 2 * z - static_cast<Real>(layer);
        const auto& child =
          children[Children * point.getPolytope().getIndex() + 2 * t + layer];
        const std::array<Real, 3> weight{1 - rho - sigma, rho, sigma};
        Real value = 0;
        for (size_t j = 0; j < 3; ++j)
          value += weight[j] * ((1 - height) * values[child[j]] + height * values[child[j + 3]]);
        return value;
      }

      LocalMesh mesh;
      std::vector<std::array<Index, 6>> children;
    };
  }

  Activation::Activation(const Parameters& parameters, const Atrium::ProblemData& data)
    : m_onset(parameters.activationOnset),
      m_period(parameters.period),
      m_potential(paceCell(parameters.period)),
      m_arrival(data.scalarSpace),
      m_total(0)
  {
    const auto& mesh = data.mesh;
    m_arrival.setName("ArrivalTime");
    if (parameters.conduction.model == Parameters::ActivationModel::Plane)
    {
      const Real speed = parameters.wall.speed;
      m_arrival = [&](const Point& point) { return data.waveCoordinate(point) / speed; };
    }
    else
    {
      // The root broadcasts (x, y, z, T) of every vertex; each rank picks its
      // own vertices by their exact coordinates, read from the same file.
      const auto& comm = mesh.getContext().getCommunicator();
      std::vector<Real> vertices;
      std::string failure;
      try
      {
        vertices = solveEikonal(parameters, data);
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
      boost::mpi::broadcast(comm, failure, 0);
      if (!failure.empty())
        Alert::Exception() << failure << Alert::Raise;
      boost::mpi::broadcast(comm, vertices, 0);
      std::map<std::array<Real, 3>, Real> arrival;
      for (size_t k = 0; k + 3 < vertices.size(); k += 4)
        arrival[{vertices[k], vertices[k + 1], vertices[k + 2]}] = vertices[k + 3];
      const auto& space = m_arrival.getFiniteElementSpace();
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const auto x = vertex->getCoordinates();
        const auto found = arrival.find({x(0), x(1), x(2)});
        if (found == arrival.end())
        {
          Alert::Exception() << "Vertex " << vertex->getIndex()
                             << " of the wall is not in the eikonal mesh" << Alert::Raise;
        }
        m_arrival[space.getDOFs(0, vertex->getIndex())[0]] = found->second;
      }
      m_arrival.flush();
    }
    Index index;
    m_total = m_arrival.max(index) - m_arrival.min(index);
  }

  std::vector<Real> Activation::solveEikonal(
    const Parameters& parameters, const Atrium::ProblemData& data)
  {
    const auto& mesh = data.mesh;
    const auto& comm = mesh.getContext().getCommunicator();
    constexpr int Root = 0;

    // Fibers of the owned cells, keyed by their vertices, gathered on the root.
    std::vector<Real> records;
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      if (!mesh.getShard().isOwned(3, cell->getIndex()))
        continue;
      const CellKey key = makeKey(mesh, *cell);
      const auto& fiber = data.directions[cell->getIndex()];
      records.insert(records.end(), key.begin(), key.end());
      records.insert(records.end(), fiber.data(), fiber.data() + 3);
    }
    std::vector<std::vector<Real>> gathered;
    boost::mpi::gather(comm, records, gathered, Root);
    if (comm.rank() != Root)
      return {};

    std::map<CellKey, Atrium::Vec> fibers;
    for (const auto& part : gathered)
    {
      for (size_t k = 0; k + CellRecord <= part.size(); k += CellRecord)
      {
        CellKey key;
        std::copy(part.begin() + k, part.begin() + k + key.size(), key.begin());
        fibers[key] = Atrium::Vec(part[k + 18], part[k + 19], part[k + 20]);
      }
    }

    LocalMesh wall;
    wall.load(parameters.meshPath, IO::FileFormat::MEDIT);
    for (size_t d = 1; d <= 3; ++d)
    {
      wall.getConnectivity().compute(d, d - 1);
      wall.getConnectivity().compute(d, 0);
      wall.getConnectivity().compute(0, d);
    }
    const size_t cells = wall.getCellCount();
    if (fibers.size() != cells)
    {
      Alert::Exception() << "The eikonal mesh has " << cells << " cells and the wall "
                         << fibers.size() << Alert::Raise;
    }

    // Squared-velocity tensor of every cell: c_t^2 I + (c_l^2 - c_t^2) f f^T.
    const auto& conduction = parameters.conduction;
    const Real transverse = conduction.transverseSpeed * conduction.transverseSpeed;
    const Real longitudinal = conduction.longitudinalSpeed * conduction.longitudinalSpeed;
    std::vector<Math::SpatialMatrix<Real>> tensors(cells);
    for (auto cell = wall.getCell(); cell; ++cell)
    {
      const auto found = fibers.find(makeKey(wall, *cell));
      if (found == fibers.end())
      {
        Alert::Exception() << "Cell " << cell->getIndex() << " of the eikonal mesh has no fiber"
                           << Alert::Raise;
      }
      const Atrium::Vec& f = found->second;
      auto& value = tensors[cell->getIndex()];
      value.resize(3, 3);
      for (size_t i = 0; i < 3; ++i)
      {
        for (size_t j = 0; j < 3; ++j)
          value(i, j) = (i == j ? transverse : 0) + (longitudinal - transverse) * f(i) * f(j);
      }
    }

    // The nodes of the quadratic wedge (vertices, edge midpoints, centres of
    // the quadrilateral faces) are the vertices of the wall refined once:
    // every wedge is split into four in the triangle and two across the
    // wall, and then into tetrahedra.
    const Refinement refined(wall);
    const MatrixFunction tensor(3, 3, [&](const Point& point) {
      return tensors[point.getPolytope().getIndex() / Refinement::Tetrahedra];
    });
    const auto solve = [&](const Atrium::Vec& site) {
      IndexVector seeds;
      for (auto vertex = refined.mesh.getVertex(); vertex; ++vertex)
      {
        const auto x = vertex->getCoordinates();
        if ((Atrium::Vec(x(0), x(1), x(2)) - site).norm() <= conduction.siteRadius)
          seeds.push_back(vertex->getIndex());
      }
      if (seeds.empty())
      {
        Alert::Exception() << "No vertex within " << conduction.siteRadius
                           << " mm of the site (" << site.transpose() << ")"
                           << Alert::Raise;
      }
      P1 space(refined.mesh);
      GridFunction arrival(space);
      Eikonal::FIM(arrival, tensor).seed(seeds).solve();
      std::vector<Real> values(refined.mesh.getVertexCount());
      for (Index vertex = 0; vertex < values.size(); ++vertex)
        values[vertex] = arrival[space.getDOFs(0, vertex)[0]];
      return values;
    };
    const auto bachmann = solve(conduction.bachmannSite);
    const auto septal = solve(conduction.septalSite);
    std::vector<Real> nodal(bachmann.size());
    for (size_t k = 0; k < nodal.size(); ++k)
      nodal[k] = std::min(bachmann[k], septal[k] + conduction.septalDelay);

    // Quadratic arrival time on the wall, interpolated at its nodes from the
    // refined solution, and its interpolant in the linear space of the mechanics.
    H1 quadraticSpace(std::integral_constant<size_t, 2>{}, wall);
    GridFunction quadratic(quadraticSpace);
    quadratic = RealFunction([&](const Point& point) { return refined.evaluate(nodal, point); });
    P1 linearSpace(wall);
    GridFunction linear(linearSpace);
    linear = quadratic;

    std::vector<Real> vertices;
    vertices.reserve(4 * wall.getVertexCount());
    for (auto vertex = wall.getVertex(); vertex; ++vertex)
    {
      const Real time = linear[linearSpace.getDOFs(0, vertex->getIndex())[0]];
      if (!std::isfinite(time))
      {
        Alert::Exception() << "The activation does not reach vertex " << vertex->getIndex()
                           << Alert::Raise;
      }
      const auto x = vertex->getCoordinates();
      vertices.insert(vertices.end(), {x(0), x(1), x(2), time});
    }
    return vertices;
  }

  std::vector<Real> Activation::paceCell(Real period)
  {
    // Stimulus of 20 pA/pF for 2 ms at the start of every beat; steps of
    // 0.01 ms. The last of the beats is kept.
    static constexpr Real Step = 1e-2, Stimulus = 20, Duration = 2;
    static constexpr size_t Beats = 10;
    const size_t steps = static_cast<size_t>(std::llround(1e3 * period / Step));
    const size_t stride = static_cast<size_t>(std::llround(1e3 * SampleStep / Step));
    auto state = Courtemanche1998::initialState();
    std::vector<Real> potential;
    potential.reserve(steps / stride + 1);
    for (size_t beat = 0; beat < Beats; ++beat)
    {
      for (size_t k = 0; k < steps; ++k)
      {
        if (beat + 1 == Beats && k % stride == 0)
          potential.push_back(state[Courtemanche1998::V]);
        state = Courtemanche1998::step(state, Step, k * Step < Duration ? Stimulus : 0);
      }
    }
    potential.push_back(state[Courtemanche1998::V]);
    for (Real v : potential)
    {
      if (!std::isfinite(v))
        Alert::Exception() << "The paced action potential is not finite" << Alert::Raise;
    }
    return potential;
  }

  Real Activation::electricalAt(const Point& point, Real time) const
  {
    // Time since the arrival at the point, within its cycle.
    const Real elapsed = time - m_onset - m_arrival(point);
    const Real phase = (elapsed - m_period * std::floor(elapsed / m_period)) / SampleStep;
    const size_t k = std::min(static_cast<size_t>(phase), m_potential.size() - 2);
    const Real weight = std::min(phase - static_cast<Real>(k), Real(1));
    return (1 - weight) * m_potential[k] + weight * m_potential[k + 1];
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodState.cpp
 * @brief Fields of the blood in the memory of the device and their copies.
 */
#include <Rodin/Geometry.h>
#include <Rodin/QF.h>

#include "AneurysmDevice.h"

namespace Copos::Aneurysm::Device
{
  namespace
  {
    /**
     * Order of the rule of the stabilisation time, that of the device solvers of the
     * atrium.
     */
    constexpr std::size_t TauOrder = 2;

    /// @brief Sends host values to the device. @return View with them.
    template <class T>
    ::Kokkos::View<T*, Memory> send(const char* name, const std::vector<T>& host)
    {
      ::Kokkos::View<T*, Memory> device(
        ::Kokkos::view_alloc(std::string(name), ::Kokkos::WithoutInitializing),
        host.size());
      ::Kokkos::deep_copy(device,
        ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
          host.data(), host.size()));
      return device;
    }
  }

  void sendToDevice(const std::vector<Real>& host, const RealView& device)
  {
    if (host.size() != device.extent(0))
      throw std::invalid_argument("The values do not have the size of their view.");
    ::Kokkos::deep_copy(device,
      ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
        host.data(), host.size()));
  }

  std::vector<Real> fetchToHost(const RealView& device)
  {
    std::vector<Real> host(device.extent(0));
    ::Kokkos::deep_copy(
      ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
        host.data(), host.size()),
      device);
    return host;
  }

  BloodState makeBloodState(const BloodMesh& mesh)
  {
    BloodState s;
    s.nodes = mesh.nodes;
    s.cells = mesh.cells;
    s.faces = mesh.faces;
    s.openings = mesh.openings;
    s.cellVertices = send("Blood::cellVertices", mesh.cellVertices);
    s.cellNeighbours = send("Blood::cellNeighbours", mesh.cellNeighbours);
    s.nodeOffsets = send("Blood::nodeOffsets", mesh.nodeOffsets);
    s.nodeCells = send("Blood::nodeCells", mesh.nodeCells);
    s.faceVertices = send("Blood::faceVertices", mesh.faceVertices);
    s.faceKind = send("Blood::faceKind", mesh.faceKind);
    s.onWall = send("Blood::onWall", mesh.onWall);
    s.cap = send("Blood::cap", mesh.cap);
    std::vector<Real> axes;
    for (const auto& axis : mesh.axes)
      axes.insert(axes.end(), axis.begin(), axis.end());
    s.axes = send("Blood::axes", axes);
    // The reference tetrahedron has its vertices 1, 2 and 3 on the axes.
    const auto& formula = Rodin::QF::QuadratureFormula::get(
      TauOrder, Rodin::Geometry::Polytope::Type::Tetrahedron);
    std::vector<Real> rule;
    for (std::size_t q = 0; q < formula.getSize(); ++q)
    {
      const auto& r = formula.getPoint(q);
      rule.insert(
        rule.end(), {1 - r(0) - r(1) - r(2), r(0), r(1), r(2), formula.getWeight(q)});
    }
    s.points = static_cast<int>(formula.getSize());
    s.rule = send("Blood::rule", rule);
    s.reference = send("Blood::reference", mesh.coordinates);
    s.coordinates = send("Blood::coordinates", mesh.coordinates);
    const std::size_t nodes = static_cast<std::size_t>(mesh.nodes);
    const std::size_t cells = static_cast<std::size_t>(mesh.cells);
    s.displacement = RealView("Blood::displacement", 3 * nodes);
    s.displacementOld = RealView("Blood::displacementOld", 3 * nodes);
    s.meshVelocity = RealView("Blood::meshVelocity", 3 * nodes);
    s.wallDisplacement = RealView("Blood::wallDisplacement", 3 * nodes);
    s.volumeOld = RealView("Blood::volumeOld", cells);
    s.volumeNew = RealView("Blood::volumeNew", cells);
    s.velocity = RealView("Blood::velocity", 3 * nodes);
    s.next = RealView("Blood::next", 3 * nodes);
    s.pressure = RealView("Blood::pressure", nodes);
    s.pressureNext = RealView("Blood::pressureNext", nodes);
    s.viscosity = RealView("Blood::viscosity", nodes);
    s.increment = RealView("Blood::increment", nodes);
    s.extra0 = RealView("Blood::extra0", 3 * nodes);
    s.extra1 = RealView("Blood::extra1", 3 * nodes);
    s.extra2 = RealView("Blood::extra2", 3 * nodes);
    s.wallVelocity = RealView("Blood::wallVelocity", 3 * nodes);
    s.traction = RealView("Blood::traction", 3 * nodes);
    setCellVolumes(s, s.volumeOld);
    return s;
  }

  void setCellVolumes(const BloodState& state, const RealView& volumes)
  {
    const int N = state.nodes;
    const auto cv = state.cellVertices;
    const auto x = state.coordinates;
    ::Kokkos::parallel_for(
      "Blood::volumes", ::Kokkos::RangePolicy<Exec>(0, state.cells),
      KOKKOS_LAMBDA(const int c) {
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int a = 0; a < 3; ++a)
            J[k][a] = x(cv(4 * c + a + 1) + k * N) - x(cv(4 * c) + k * N);
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        volumes(c) = ::Kokkos::abs(det) / 6;
      });
  }
}

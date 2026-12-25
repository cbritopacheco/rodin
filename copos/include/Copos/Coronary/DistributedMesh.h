/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DistributedMesh.h
 * @brief Reading of a coronary mesh for several processes.
 */
#ifndef COPOS_CORONARY_DISTRIBUTEDMESH_H
#define COPOS_CORONARY_DISTRIBUTEDMESH_H

#include <string>

#include <Rodin/Geometry/BalancedCompactPartitioner.h>
#include <Rodin/MPI.h>
#include <Rodin/MPI/Context/MPI.h>
#include <Rodin/MPI/Geometry/Mesh.h>
#include <Rodin/MPI/Geometry/Sharder.h>
#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

#include "Copos/Coronary/Mesh.h"

namespace Copos::Coronary
{
  /// @brief Mesh of which each process holds a part.
  using DistributedMesh = Rodin::Geometry::Mesh<Rodin::Context::MPI>;

  /**
   * @brief Reads a mesh of a volume in the first process and shares it.
   * @tparam Prepare Callable that takes the whole mesh by reference.
   * @param[in] context Processes that share the mesh.
   * @param[in] path File in MEDIT format.
   * @param[in] scale Factor of the coordinates, 1e-3 for a mesh in millimetres.
   * @param[in] prepare Changes the whole mesh before it is divided. Only the first
   *            process calls it.
   * @return Part of this process, with the incidences computed.
   */
  template <class Prepare>
  DistributedMesh loadMesh(const Rodin::Context::MPI& context, const std::string& path,
    Rodin::Real scale, const Prepare& prepare)
  {
    constexpr int Root = 0;
    const auto& comm = context.getCommunicator();
    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == Root)
    {
      LocalMesh whole = loadMesh(path, scale);
      prepare(whole);
#ifdef RODIN_USE_SCOTCH
      Rodin::Scotch::Partitioner partitioner(whole);
#else
      Rodin::Geometry::BalancedCompactPartitioner partitioner(whole);
#endif
      partitioner.partition(static_cast<std::size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(Root);
    }
    DistributedMesh mesh = sharder.gather(Root);
    computeConnectivity(mesh);
    mesh.reconcile(2);
    mesh.reconcile(1);
    return mesh;
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DistributedMesh.h
 * @brief A mesh that one process reads and all of them share.
 */
#ifndef COPOS_RUN_DISTRIBUTEDMESH_H
#define COPOS_RUN_DISTRIBUTEDMESH_H

#include <cstddef>
#include <string>

#include <Rodin/Configure.h>
#include <Rodin/Geometry/BalancedCompactPartitioner.h>
#include <Rodin/MPI.h>
#include <Rodin/MPI/Context/MPI.h>
#include <Rodin/MPI/Geometry/Mesh.h>
#include <Rodin/MPI/Geometry/Sharder.h>
#include <Rodin/Types.h>
#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

#include "Copos/Run/Mesh.h"

namespace Copos::Run
{
  /// @brief Mesh of which each process holds a part.
  using DistributedMesh = Rodin::Geometry::Mesh<Rodin::Context::MPI>;

  /**
   * @brief Divides a mesh among the processes.
   * @tparam Make Callable that returns the whole mesh with its incidences.
   * @param[in] context Processes that share the mesh.
   * @param[in] make Gives the whole mesh. Only the first process calls it.
   * @return Part of this process, with the incidences computed.
   */
  template <class Make>
  DistributedMesh shareMesh(const Rodin::Context::MPI& context, const Make& make)
  {
    constexpr int Root = 0;
    const auto& processes = context.getCommunicator();
    Rodin::MPI::Sharder sharder(context);
    if (processes.rank() == Root)
    {
      const LocalMesh whole = make();
#ifdef RODIN_USE_SCOTCH
      Rodin::Scotch::Partitioner partitioner(whole);
#else
      Rodin::Geometry::BalancedCompactPartitioner partitioner(whole);
#endif
      partitioner.partition(static_cast<std::size_t>(processes.size()));
      sharder.shard(partitioner);
      sharder.scatter(Root);
    }
    DistributedMesh mesh = sharder.gather(Root);
    computeConnectivity(mesh);
    for (std::size_t d = mesh.getDimension() - 1; d > 0; --d)
      mesh.reconcile(d);
    return mesh;
  }

  /**
   * @brief Reads a mesh in the first process and divides it among all.
   * @tparam Prepare Callable that takes the whole mesh by reference.
   * @param[in] context Processes that share the mesh.
   * @param[in] path File in MEDIT format.
   * @param[in] scale Length, in metres, of the unit of the file.
   * @param[in] dimension Dimension that the mesh and its space must have.
   * @param[in] prepare Checks or changes the whole mesh before it is divided. Only the
   *            first process calls it.
   * @return Part of this process, with the incidences computed.
   */
  template <class Prepare>
  DistributedMesh loadMesh(const Rodin::Context::MPI& context, const std::string& path,
    Rodin::Real scale, std::size_t dimension, const Prepare& prepare)
  {
    return shareMesh(context, [&] {
      LocalMesh mesh = loadMesh(path, scale, dimension);
      prepare(mesh);
      return mesh;
    });
  }

  /**
   * @brief Reads a mesh in the first process and divides it among all.
   * @param[in] context Processes that share the mesh.
   * @param[in] path File in MEDIT format.
   * @param[in] scale Length, in metres, of the unit of the file.
   * @param[in] dimension Dimension that the mesh and its space must have.
   * @return Part of this process, with the incidences computed.
   */
  inline DistributedMesh loadMesh(const Rodin::Context::MPI& context,
    const std::string& path, Rodin::Real scale, std::size_t dimension)
  {
    return shareMesh(context, [&] { return loadMesh(path, scale, dimension); });
  }
}

#endif

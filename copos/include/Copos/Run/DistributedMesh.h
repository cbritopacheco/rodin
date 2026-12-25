/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DistributedMesh.h
 * @brief A mesh read by one process and shared among all of them.
 */
#ifndef COPOS_RUN_DISTRIBUTEDMESH_H
#define COPOS_RUN_DISTRIBUTEDMESH_H

#include <cstddef>
#include <stdexcept>
#include <string>

#include <Rodin/Configure.h>
#include <Rodin/Geometry.h>
#include <Rodin/MPI.h>
#include <Rodin/Types.h>

#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

namespace Copos::Run
{
  /**
   * @brief Reads a MEDIT mesh and gives a part of it to each process.
   * @param[in] context Processes of the run.
   * @param[in] path Name of the file.
   * @param[in] scale Length, in metres, of the unit of the file.
   * @param[in] dimension Dimension that the mesh and its space must have.
   * @return The mesh, with the incidences that the forms need.
   */
  inline Rodin::Geometry::Mesh<Rodin::Context::MPI> readDistributedMesh(
    const Rodin::Context::MPI& context, const std::string& path, Rodin::Real scale,
    std::size_t dimension)
  {
    const auto computeIncidences = [dimension](auto& mesh) {
      auto& connectivity = mesh.getConnectivity();
      connectivity.compute(dimension, dimension);
      connectivity.compute(dimension, 0);
      connectivity.compute(dimension, dimension - 1);
      connectivity.compute(dimension - 1, dimension);
      connectivity.compute(dimension - 1, 0);
    };

    constexpr int Root = 0;
    const auto& processes = context.getCommunicator();
    Rodin::MPI::Sharder sharder(context);
    if (processes.rank() == Root)
    {
      Rodin::Geometry::Mesh<Rodin::Context::Local> mesh;
      mesh.load(path, Rodin::IO::FileFormat::MEDIT);
      if (mesh.getDimension() != dimension || mesh.getSpaceDimension() != dimension)
        throw std::runtime_error(path + " must be a mesh of dimension " +
          std::to_string(dimension) + " written as \"Dimension " +
          std::to_string(dimension) + "\".");
      computeIncidences(mesh);

#ifdef RODIN_USE_SCOTCH
      Rodin::Scotch::Partitioner partitioner(mesh);
#else
      Rodin::Geometry::BalancedCompactPartitioner partitioner(mesh);
#endif
      partitioner.partition(static_cast<std::size_t>(processes.size()));
      sharder.shard(partitioner);
      sharder.scatter(Root);
    }

    auto mesh = sharder.gather(Root);
    mesh.scale(scale);
    computeIncidences(mesh);
    mesh.reconcile(1);
    return mesh;
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file InterfaceScatter.h
 * @brief Transfer of nodal fields between the distributed meshes of fluid and wall.
 */
#ifndef COPOS_CORONARY_INTERFACESCATTER_H
#define COPOS_CORONARY_INTERFACESCATTER_H

#include <array>
#include <cassert>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <boost/mpi/collectives.hpp>
#include <petscvec.h>

#include <Rodin/Types.h>

#include "Copos/Coronary/Interface.h"
#include "Copos/Run/DistributedMesh.h"

namespace Copos::Coronary
{
  /**
   * @brief Copies the values of the nodes of the interface from one mesh to the other.
   *
   * The two meshes are divided among the processes in an independent way, so the twin
   * of a vertex can be in another process. The fields are vector fields of degree one.
   */
  class InterfaceScatter
  {
    public:
      /**
       * @brief Pairs the vertices of the interface, with the meshes in the reference
       *        position.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @param[in] solid Any field of the space of the wall.
       * @param[in] solidLabels Labels of the interface in the mesh of the wall.
       * @param[in] fluid Any field of the space of the fluid.
       * @param[in] fluidLabels Labels of the interface in the mesh of the fluid.
       */
      template <class SolidField, class FluidField>
      InterfaceScatter(const SolidField& solid, const InterfaceLabels& solidLabels,
        const FluidField& fluid, const InterfaceLabels& fluidLabels)
      {
        using Rodin::Index;
        const auto& solidSpace = solid.getFiniteElementSpace();
        const auto& fluidSpace = fluid.getFiniteElementSpace();
        const Run::DistributedMesh& solidMesh = solidSpace.getMesh();
        const Run::DistributedMesh& fluidMesh = fluidSpace.getMesh();
        const auto& comm = fluidMesh.getContext().getCommunicator();

        // Every process gets the whole interface of the wall. A vertex that several
        // processes have comes once, by its global index.
        std::vector<Index> numbers;
        std::vector<Rodin::Real> coordinates;
        for (const Index v :
          getSurfaceVertices(solidMesh, solidLabels.coupled, solidLabels.ring))
        {
          numbers.push_back(getGlobalVertex(solidMesh, v));
          const auto x = solidMesh.getVertexCoordinates(v);
          for (Index c = 0; c < 3; ++c)
          {
            numbers.push_back(solidSpace.getGlobalIndex({0, v}, c));
            coordinates.push_back(x(c));
          }
        }
        numbers = gather(comm, numbers);
        coordinates = gather(comm, coordinates);
        std::unordered_set<Index> found;
        std::vector<std::array<Index, 3>> wallRows;
        std::vector<Rodin::Math::SpatialPoint> wall;
        for (std::size_t k = 0; k < numbers.size() / 4; ++k)
        {
          if (!found.insert(numbers[4 * k]).second)
            continue;
          wallRows.push_back(
            {numbers[4 * k + 1], numbers[4 * k + 2], numbers[4 * k + 3]});
          wall.push_back(Rodin::Math::SpatialPoint{
            {coordinates[3 * k], coordinates[3 * k + 1], coordinates[3 * k + 2]}});
        }

        // Each process pairs the vertices of the fluid that it owns, so each node of
        // the wall appears once and the scatter also works backwards.
        std::vector<Index> owned;
        std::vector<Rodin::Math::SpatialPoint> positions;
        for (auto it = fluidMesh.getVertex(); it; ++it)
        {
          if (!fluidMesh.getShard().isOwned(0, it->getIndex()))
            continue;
          owned.push_back(it->getIndex());
          positions.push_back(fluidMesh.getVertexCoordinates(it->getIndex()));
        }
        const auto twins = matchPoints(positions, wall);
        std::vector<PetscInt> solidRows;
        for (std::size_t k = 0; k < owned.size(); ++k)
        {
          if (!twins[k])
            continue;
          for (Index c = 0; c < 3; ++c)
          {
            solidRows.push_back(static_cast<PetscInt>(wallRows[*twins[k]][c]));
            m_fluidRows.push_back(
              static_cast<PetscInt>(fluidSpace.getGlobalIndex({0, owned[k]}, c)));
          }
        }

        std::vector<Index> wet;
        for (const Index v :
          getSurfaceVertices(fluidMesh, fluidLabels.coupled, fluidLabels.ring))
          wet.push_back(getGlobalVertex(fluidMesh, v));
        wet = gather(comm, wet);
        const std::size_t wetCount =
          std::unordered_set<Index>(wet.begin(), wet.end()).size();
        m_size =
          boost::mpi::all_reduce(comm, m_fluidRows.size() / 3, std::plus<std::size_t>());
        if (m_size != wall.size() || m_size != wetCount)
        {
          throw std::runtime_error("Only " + std::to_string(m_size) +
            " vertices of the interface have a twin. The fluid has " +
            std::to_string(wetCount) + " and the wall " + std::to_string(wall.size()) +
            ".");
        }

        ::IS from = PETSC_NULLPTR;
        ::IS to = PETSC_NULLPTR;
        PetscErrorCode ierr =
          ISCreateGeneral(comm, static_cast<PetscInt>(solidRows.size()), solidRows.data(),
            PETSC_COPY_VALUES, &from);
        assert(ierr == PETSC_SUCCESS);
        ierr = ISCreateGeneral(comm, static_cast<PetscInt>(m_fluidRows.size()),
          m_fluidRows.data(), PETSC_COPY_VALUES, &to);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecScatterCreate(solid.getData(), from, fluid.getData(), to, &m_scatter);
        assert(ierr == PETSC_SUCCESS);
        ierr = ISDestroy(&from);
        assert(ierr == PETSC_SUCCESS);
        ierr = ISDestroy(&to);
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;
      }

      InterfaceScatter(const InterfaceScatter&) = delete;
      InterfaceScatter& operator=(const InterfaceScatter&) = delete;

      /// @brief Destroys the scatter of PETSc.
      ~InterfaceScatter()
      {
        VecScatterDestroy(&m_scatter);
      }

      /**
       * @brief Copies the values of the wall to the fluid.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @param[in] solid Field of the wall.
       * @param[out] fluid Field of the fluid. It is zero outside the interface.
       */
      template <class SolidField, class FluidField>
      void copyToFluid(const SolidField& solid, FluidField& fluid) const
      {
        copy(solid, fluid, SCATTER_FORWARD);
      }

      /**
       * @brief Copies the values of the fluid to the wall.
       * @tparam FluidField Vector field of PETSc on the mesh of the fluid.
       * @tparam SolidField Vector field of PETSc on the mesh of the wall.
       * @param[in] fluid Field of the fluid.
       * @param[out] solid Field of the wall. It is zero outside the interface.
       */
      template <class FluidField, class SolidField>
      void copyToSolid(const FluidField& fluid, SolidField& solid) const
      {
        copy(fluid, solid, SCATTER_REVERSE);
      }

      /// @brief Returns the number of pairs of vertices, in all the processes.
      std::size_t getSize() const
      {
        return m_size;
      }

      /// @brief Returns the degrees of freedom of the fluid on the interface that this
      /// process owns.
      const std::vector<PetscInt>& getFluidRows() const
      {
        return m_fluidRows;
      }

      /// @brief Returns the scatter of PETSc, forward from the wall to the fluid.
      ::VecScatter getScatter() const
      {
        return m_scatter;
      }

    private:
      /**
       * @brief Returns the global index of a vertex.
       * @param[in] mesh Mesh.
       * @param[in] vertex Index in this process.
       * @return Global index.
       */
      static Rodin::Index getGlobalVertex(
        const Run::DistributedMesh& mesh, Rodin::Index vertex)
      {
        return mesh.getShard().getPolytopeMap(0).left.at(vertex);
      }

      /**
       * @brief Joins the values of all the processes, by order of process.
       * @tparam T Type of the values.
       * @param[in] comm Processes.
       * @param[in] part Values of this process.
       * @return Values of all the processes.
       */
      template <class T>
      static std::vector<T> gather(
        const boost::mpi::communicator& comm, const std::vector<T>& part)
      {
        std::vector<std::vector<T>> parts;
        boost::mpi::all_gather(comm, part, parts);
        std::vector<T> whole;
        for (const auto& values : parts)
          whole.insert(whole.end(), values.begin(), values.end());
        return whole;
      }

      /**
       * @brief Copies the nodes of the interface.
       * @tparam Source Vector field of PETSc.
       * @tparam Target Vector field of PETSc.
       * @param[in] source Field to copy.
       * @param[out] target Field that takes the values, with its ghosts up to date.
       * @param[in] mode Forward from the wall to the fluid, or reverse.
       */
      template <class Source, class Target>
      void copy(const Source& source, Target& target, ::ScatterMode mode) const
      {
        source.flush();
        std::as_const(target).flush();
        target.flush();
        PetscErrorCode ierr = VecSet(target.getData(), 0.0);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecScatterBegin(
          m_scatter, source.getData(), target.getData(), INSERT_VALUES, mode);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecScatterEnd(
          m_scatter, source.getData(), target.getData(), INSERT_VALUES, mode);
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;
        // An operation on the field brings its ghosts up to date.
        target *= Rodin::Real(1.0);
      }

      std::size_t m_size = 0;
      std::vector<PetscInt> m_fluidRows;
      ::VecScatter m_scatter = PETSC_NULLPTR;
  };
}

#endif

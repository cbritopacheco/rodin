/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DirichletBlood.h
 * @brief Blood of the monolithic coupling: the velocity of the wall gives its load.
 */
#ifndef COPOS_CORONARY_DIRICHLETBLOOD_H
#define COPOS_CORONARY_DIRICHLETBLOOD_H

#include <vector>

#include <petscksp.h>
#include <petscmat.h>
#include <petscvec.h>

#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryWall.h"
#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"

namespace Copos::Coronary
{
  /**
   * @brief Map F from the increment of the wall in a step to the load of the blood.
   *
   * The weak form of the blood gives @f$ A x = b @f$. For an increment @f$ \delta @f$ of
   * the displacement, the velocity on the interface is @f$ \delta / \Delta t @f$, which
   * replaces the rows of the interface. The load on the wall is then the opposite of the
   * reaction of these rows, @f$ -(A x - b) @f$. It is zero on the nodes where the wall is
   * clamped.
   *
   * The mesh is fixed between two calls of assemble(), so the map is linear up to a
   * constant and its tangent uses the same matrix without @f$ b @f$.
   */
  class DirichletBlood
  {
    public:
      using Real = Rodin::Real;
      using Blood = ArteryBlood<Run::DistributedMesh>;
      using Wall = ArteryWall<Run::DistributedMesh>;

      /**
       * @brief Finds the rows of the interface.
       * @param[in] cfg Parameters.
       * @param[in,out] blood Blood. Its weak form is complete.
       * @param[in] wall Wall.
       * @param[in] interface Nodes that the two meshes share.
       */
      DirichletBlood(const PoroelasticArtery& cfg, Blood& blood, const Wall& wall,
        const InterfaceScatter& interface)
        : m_blood(blood),
          m_interface(interface),
          m_timeStep(cfg.dt),
          m_velocity(blood.velocity.getFiniteElementSpace()),
          m_isFree(wall.displacement.getFiniteElementSpace())
      {
        using Run::checkPETSc;
        const auto& space = wall.displacement.getFiniteElementSpace();
        m_isFree = Rodin::Variational::VectorFunction(1.0, 1.0, 1.0);
        std::vector<PetscInt> fixed;
        for (const Rodin::Index vertex : getSurfaceVertices(
               space.getMesh(), BoundarySolid::Inlet, BoundarySolid::FSIRing))
          for (Rodin::Index c = 0; c < 3; ++c)
            fixed.push_back(static_cast<PetscInt>(space.getGlobalIndex({0, vertex}, c)));
        const std::vector<PetscScalar> zeros(fixed.size(), 0.0);
        checkPETSc(VecSetValues(m_isFree.getData(), static_cast<PetscInt>(fixed.size()),
          fixed.data(), zeros.data(), INSERT_VALUES));
        checkPETSc(VecAssemblyBegin(m_isFree.getData()));
        checkPETSc(VecAssemblyEnd(m_isFree.getData()));

        blood.flow.assemble();
        ::Vec rhs = blood.flow.getLinearSystem().getVector();
        checkPETSc(VecDuplicate(rhs, &m_work));
        checkPETSc(VecDuplicate(rhs, &m_state));
        checkPETSc(VecDuplicate(rhs, &m_tangent));

        // The rows of the velocity in the system come after an offset.
        const PetscInt offset = blood.flow.getFieldOffset(0, m_velocity.getData());
        for (const PetscInt row : interface.getFluidRows())
          m_rows.push_back(offset + row);
        MPI_Comm processes = PetscObjectComm(reinterpret_cast<PetscObject>(rhs));
        const auto count = static_cast<PetscInt>(m_rows.size());
        ::IS inSystem = nullptr, inField = nullptr;
        checkPETSc(
          ISCreateGeneral(processes, count, m_rows.data(), PETSC_USE_POINTER, &inSystem));
        checkPETSc(ISCreateGeneral(processes, count, interface.getFluidRows().data(),
          PETSC_USE_POINTER, &inField));
        checkPETSc(
          VecScatterCreate(rhs, inSystem, m_velocity.getData(), inField, &m_scatter));
        checkPETSc(ISDestroy(&inSystem));
        checkPETSc(ISDestroy(&inField));

        checkPETSc(KSPCreate(processes, &m_solver));
        checkPETSc(KSPSetOptionsPrefix(m_solver, "coronary_fluid_"));
        checkPETSc(KSPSetFromOptions(m_solver));
      }

      DirichletBlood(const DirichletBlood&) = delete;
      DirichletBlood& operator=(const DirichletBlood&) = delete;

      /// @brief Destroys the objects of PETSc.
      ~DirichletBlood()
      {
        KSPDestroy(&m_solver);
        MatDestroy(&m_matrix);
        VecScatterDestroy(&m_scatter);
        for (::Vec* vector : {&m_work, &m_state, &m_tangent})
          VecDestroy(vector);
      }

      /// @brief Assembles the blood in the present mesh.
      void assemble()
      {
        using Run::checkPETSc;
        ::Mat matrix = m_blood.assemble().getLinearSystem().getOperator();
        // The matrix is always the same one, so the solver orders its factors only once.
        if (m_matrix)
          checkPETSc(MatCopy(matrix, m_matrix, SAME_NONZERO_PATTERN));
        else
        {
          checkPETSc(MatDuplicate(matrix, MAT_COPY_VALUES, &m_matrix));
          checkPETSc(MatSetOption(m_matrix, MAT_KEEP_NONZERO_PATTERN, PETSC_TRUE));
        }
        checkPETSc(MatZeroRows(m_matrix, static_cast<PetscInt>(m_rows.size()),
          m_rows.data(), 1.0, PETSC_NULLPTR, PETSC_NULLPTR));
        checkPETSc(KSPSetOperators(m_solver, m_matrix, m_matrix));
      }

      /**
       * @brief Computes the load of the blood, F.
       * @param[in] increment Increment of the displacement of the wall in the step (m).
       * @param[out] load Load on the nodes of the wall (N).
       */
      void apply(::Vec increment, ::Vec load)
      {
        ::Vec rhs = m_blood.flow.getLinearSystem().getVector();
        Run::checkPETSc(VecCopy(rhs, m_work));
        solve(increment, m_state);
        Run::checkPETSc(VecAXPY(m_work, -1.0, rhs));
        getLoad(load);
      }

      /**
       * @brief Computes the change of the load, dF.
       * @param[in] change Change of the displacement of the wall (m).
       * @param[out] load Change of the load on the nodes of the wall (N).
       */
      void applyTangent(::Vec change, ::Vec load)
      {
        Run::checkPETSc(VecSet(m_work, 0.0));
        solve(change, m_tangent);
        getLoad(load);
      }

      /// @brief Gives the blood the velocity and the pressure of the last apply().
      void store()
      {
        auto& flow = m_blood.flow;
        m_blood.velocity.setData(
          m_state, flow.getFieldOffset(0, m_blood.velocity.getData()));
        m_blood.pressure.setData(
          m_state, flow.getFieldOffset(1, m_blood.pressure.getData()));
      }

    private:
      /**
       * @brief Solves with the velocity of the interface, and leaves A x in the work
       *        vector.
       *
       * The work vector has the right-hand side of the other rows.
       *
       * @param[in] increment Increment of the displacement of the wall (m).
       * @param[out] x Velocity and pressure.
       */
      void solve(::Vec increment, ::Vec x)
      {
        ::Vec velocity = m_velocity.getData();
        copy(m_interface.getScatter(), increment, velocity, SCATTER_FORWARD);
        Run::checkPETSc(VecScale(velocity, 1.0 / m_timeStep));
        copy(m_scatter, velocity, m_work, SCATTER_REVERSE);
        Run::solve(m_solver, m_work, x);
        Run::checkPETSc(MatMult(m_blood.flow.getLinearSystem().getOperator(), x, m_work));
      }

      /**
       * @brief Takes the reaction of the interface from the work vector to the wall.
       * @param[out] load Load on the nodes of the wall (N).
       */
      void getLoad(::Vec load)
      {
        ::Vec reaction = m_velocity.getData();
        copy(m_scatter, m_work, reaction, SCATTER_FORWARD);
        Run::checkPETSc(VecSet(load, 0.0));
        copy(m_interface.getScatter(), reaction, load, SCATTER_REVERSE);
        Run::checkPETSc(VecScale(load, -1.0));
        Run::checkPETSc(VecPointwiseMult(load, load, m_isFree.getData()));
      }

      /**
       * @brief Copies the rows of the interface between two vectors.
       * @param[in] scatter Pairs of rows.
       * @param[in] from Source.
       * @param[in,out] to Target. It keeps the other rows.
       * @param[in] mode Direction of the copy.
       */
      static void copy(::VecScatter scatter, ::Vec from, ::Vec to, ::ScatterMode mode)
      {
        Run::checkPETSc(VecScatterBegin(scatter, from, to, INSERT_VALUES, mode));
        Run::checkPETSc(VecScatterEnd(scatter, from, to, INSERT_VALUES, mode));
      }

      Blood& m_blood;
      const InterfaceScatter& m_interface;
      const Real m_timeStep;
      Blood::VectorField
        m_velocity; ///< Values of the interface, in the mesh of the blood.
      Wall::VectorField m_isFree; ///< Zero where the wall is clamped and one elsewhere.
      std::vector<PetscInt> m_rows; ///< Rows of the interface in the system.
      ::VecScatter m_scatter = nullptr; ///< Forward from the system to a field.
      ::Mat m_matrix = nullptr; ///< A with the rows of the identity in the interface.
      ::KSP m_solver = nullptr;
      ::Vec m_work = nullptr;
      ::Vec m_state = nullptr; ///< Solution of the last apply().
      ::Vec m_tangent = nullptr;
  };
}

#endif

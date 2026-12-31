/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FlowSolver.cpp
 * @brief Solver of the system of a step of the blood, with the preconditioner by vertex
 *        blocks of the atrial FSI.
 */
#include "AtriumPieces.h"

namespace
{
  COPOS_ANEURYSM_ATRIUM_TYPES
  using namespace ::Copos::Aneurysm::Device;

#include "rheology/base.inc"
#include "rheology/fused.inc"
#include "fsi/wallblock.inc"
#include "fsi/blockjacobi.inc"

  /// Relative tolerance of the residual, unless -ksp_rtol gives another.
  constexpr Real Tolerance = 1e-10;

  /// Most iterations of a solve, unless -ksp_max_it gives another.
  constexpr PetscInt MaxIterations = 5000;

  /// Vectors that the second attempt, with GMRES, keeps.
  constexpr PetscInt Restart = 100;

  /// @brief Stops when a call of PETSc fails.
  void checkCall(PetscErrorCode code)
  {
    if (code != PETSC_SUCCESS)
      throw std::runtime_error("A call of PETSc failed in the solver of the blood.");
  }
}

namespace Copos::Aneurysm::Device
{
  /// @brief Solver of PETSc and the blocks of its preconditioner.
  struct FlowSolver::Data
  {
    ::KSP solver = nullptr; ///< Solver.
    VertexJacobi blocks; ///< Inverses of the vertex blocks.
    std::string method; ///< Method that the options left.
    std::size_t solves = 0; ///< Solves done.
    std::size_t retries = 0; ///< Solves done again with GMRES.
  };

  FlowSolver::FlowSolver(const FlowSystem& system, int nodes)
    : m_data(std::make_unique<Data>())
  {
    ::KSP& solver = m_data->solver;
    checkCall(KSPCreate(PETSC_COMM_SELF, &solver));
    checkCall(KSPSetOperators(solver, system.getOperator(), system.getOperator()));
    checkCall(KSPSetType(solver, KSPBCGSL));
    // BiCGStab(4), as the device solvers of the atrium, unless the options choose.
    PetscBool given = PETSC_FALSE;
    checkCall(
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_bcgsl_ell", &given));
    if (!given)
      checkCall(PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_bcgsl_ell", "4"));
    // No divergence tolerance: the intermediate residuals of BiCGStab(l) spike in
    // solves that converge.
    static constexpr Real Never = 1e30;
    static constexpr Real Tiny = 1e-50;
    checkCall(KSPSetTolerances(solver, Tolerance, Tiny, Never, MaxIterations));
    checkCall(KSPSetInitialGuessNonzero(solver, PETSC_TRUE));
    // The Robin term and the resistances couple the components at a vertex of the
    // boundary: the preconditioner inverts the block of each vertex.
    useVertexJacobi(solver, m_data->blocks, nodes);
    checkCall(KSPSetFromOptions(solver));
    ::KSPType method = nullptr;
    checkCall(KSPGetType(solver, &method));
    m_data->method = method;
  }

  FlowSolver::~FlowSolver()
  {
    KSPDestroy(&m_data->solver);
  }

  int FlowSolver::solve(const FlowSystem& system)
  {
    ::KSP solver = m_data->solver;
    ++m_data->solves;
    checkCall(KSPSetOperators(solver, system.getOperator(), system.getOperator()));
    checkCall(KSPSolve(solver, system.getVector(), system.getSolution()));
    KSPConvergedReason reason;
    checkCall(KSPGetConvergedReason(solver, &reason));
    if (reason < 0)
    {
      // BiCGStab(l) can break down: one more attempt, GMRES from a zero guess.
      std::cerr << "Solve " << m_data->solves
                << " of the blood: " << KSPConvergedReasons[reason]
                << ", solving again with GMRES" << std::endl;
      ++m_data->retries;
      checkCall(KSPSetType(solver, KSPGMRES));
      checkCall(KSPGMRESSetRestart(solver, Restart));
      checkCall(VecSet(system.getSolution(), 0));
      checkCall(KSPSolve(solver, system.getVector(), system.getSolution()));
      checkCall(KSPGetConvergedReason(solver, &reason));
      // The type comes back without its data: the options set them again.
      checkCall(KSPSetType(solver, m_data->method.c_str()));
      checkCall(KSPSetFromOptions(solver));
    }
    PetscInt iterations = 0;
    checkCall(KSPGetIterationNumber(solver, &iterations));
    if (reason < 0)
    {
      throw std::runtime_error("The linear solver of the blood failed at its solve " +
        std::to_string(m_data->solves) + ": " + KSPConvergedReasons[reason] + " after " +
        std::to_string(iterations) +
        " iterations. Shorten the time step (-aneurysm_dt), or look at the system with "
        "-ksp_monitor and try -ksp_type gmres or a looser -ksp_rtol.");
    }
    return static_cast<int>(iterations);
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MassSolver.h
 * @brief PETSc options of the solvers that invert a mass matrix.
 */
#ifndef COPOS_FLOW_MASSSOLVER_H
#define COPOS_FLOW_MASSSOLVER_H

#include <string>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

#include "Copos/Run/Options.h"

namespace Copos::Flow
{
  /**
   * @brief Makes a mass matrix store only the entries that are not zero.
   *
   * The components of a vector do not mix in a mass matrix, so in three dimensions
   * two of each three entries of its blocks are zeros. Without them the product, and
   * the solver with it, does a third of the work for the same result.
   *
   * It is for the matrices whose zeros do not depend on the state. A distributed matrix
   * takes the option only once it has sizes, so this leaves it among the options that
   * PETSc reads when the assembly gives them. The assembly of one process reads no
   * options, but its matrix takes this one as soon as it has a type. It has no effect
   * once the matrix is assembled, nor on the matrices of a device.
   *
   * @param[in,out] matrix Matrix before its first assembly.
   * @param[in] prefix Prefix of its options.
   */
  inline void dropZeroEntries(::Mat matrix, const std::string& prefix)
  {
    Run::checkPETSc(MatSetOptionsPrefix(matrix, prefix.c_str()));
    Run::setDefaultOption("-" + prefix + "mat_ignore_zero_entries", "true");

    int processes = 0;
    MPI_Comm_size(PetscObjectComm(reinterpret_cast<PetscObject>(matrix)), &processes);
    PetscBool assembled = PETSC_FALSE;
    Run::checkPETSc(MatAssembled(matrix, &assembled));
    if (processes == 1 && !assembled)
    {
      Run::checkPETSc(MatSetType(matrix, MATSEQAIJ));
      Run::checkPETSc(MatSetOption(matrix, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
    }
  }

  /**
   * @brief Prepares the solver of a projection: CG and Jacobi, never the direct
   *        solver of the coupled flow.
   *
   * One unknown serves several loads, and a solve starts from the solution of the
   * last one. If the new load is far smaller, the test for divergence stops at once
   * and leaves the old values without a message. CG on a mass matrix does not
   * diverge, so the test is turned off.
   *
   * @param[in,out] ksp Solver of the mass matrix.
   * @param[in] prefix Prefix of its options, which the command line can override.
   */
  inline void configureMassSolver(Rodin::Solver::KSP& ksp, const std::string& prefix)
  {
    Run::setDefaultOption("-" + prefix + "ksp_type", "cg");
    Run::setDefaultOption("-" + prefix + "pc_type", "jacobi");
    Run::setDefaultOption("-" + prefix + "ksp_divtol", "1e30");
    ksp.setPrefix(prefix);
    dropZeroEntries(ksp.getProblem().getLinearSystem().getOperator(), prefix);
  }
}

#endif

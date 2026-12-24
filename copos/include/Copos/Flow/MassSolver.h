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

#include <cassert>
#include <string>

#include <petscsys.h>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

namespace Copos::Flow
{
  /**
   * @brief Sets a PETSc option unless the command line already gives it.
   * @param[in] prefix Prefix of the solver, without the leading dash.
   * @param[in] suffix Name of the option after the prefix.
   * @param[in] value Default value.
   */
  inline void setPrefixedDefault(
    const std::string& prefix, const char* suffix, const char* value)
  {
    const std::string name = "-" + prefix + suffix;
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr =
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &set);
    assert(ierr == PETSC_SUCCESS);
    if (!set)
    {
      ierr = PetscOptionsSetValue(PETSC_NULLPTR, name.c_str(), value);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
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
    setPrefixedDefault(prefix, "ksp_type", "cg");
    setPrefixedDefault(prefix, "pc_type", "jacobi");
    setPrefixedDefault(prefix, "ksp_divtol", "1e30");
    ksp.setPrefix(prefix);
  }
}

#endif

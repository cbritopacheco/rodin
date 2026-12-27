/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LinearSolve.h
 * @brief Linear solves that stop the program when they fail.
 */
#ifndef COPOS_RUN_LINEARSOLVE_H
#define COPOS_RUN_LINEARSOLVE_H

#include <chrono>
#include <stdexcept>
#include <string>

#include <petscksp.h>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>

#include "Copos/Run/Options.h"

namespace Copos::Run
{
  /**
   * @brief Tells whether the last solve of a solver converged.
   * @param[in] ksp Solver, after a solve.
   * @return False also when the solve ended with an error, which gives no reason.
   */
  inline bool hasConverged(::KSP ksp)
  {
    ::KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    checkPETSc(KSPGetConvergedReason(ksp, &reason));
    return reason > 0;
  }

  /**
   * @brief Stops the program when the last solve of a solver did not converge.
   *
   * PETSc keeps the last iterate and says nothing, so the program would go on with a
   * field that solves no equation. A solve that ends with an error has no reason.
   *
   * @param[in] ksp Solver, after a solve.
   */
  inline void checkConverged(::KSP ksp)
  {
    if (hasConverged(ksp))
      return;
    ::KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    checkPETSc(KSPGetConvergedReason(ksp, &reason));
    const char* prefix = nullptr;
    checkPETSc(KSPGetOptionsPrefix(ksp, &prefix));
    PetscInt iterations = 0;
    checkPETSc(KSPGetIterationNumber(ksp, &iterations));
    throw std::runtime_error("The linear solver '" + std::string(prefix ? prefix : "") +
      "' did not converge (" + KSPConvergedReasons[reason] + ") in " +
      std::to_string(iterations) + " iterations.");
  }

  /**
   * @brief Solves a system with a solver of PETSc and checks that it converged.
   * @param[in,out] ksp Solver, with its matrix.
   * @param[in] rhs Right hand side.
   * @param[out] solution Solution.
   */
  inline void solve(::KSP ksp, ::Vec rhs, ::Vec solution)
  {
    if (KSPSolve(ksp, rhs, solution) != PETSC_SUCCESS)
      throw std::runtime_error("A linear solver of PETSc stopped with an error.");
    checkConverged(ksp);
  }

  /**
   * @brief Solves an assembled system and checks that the solver converged.
   * @param[in,out] solver Solver of the system.
   */
  inline void solve(Rodin::Solver::KSP& solver)
  {
    solver.solve();
    checkConverged(solver.getHandle());
  }

  /**
   * @brief Solves an assembled problem and checks that the solver converged.
   * @tparam Problem Type of the problem.
   * @param[in,out] problem Assembled problem.
   * @param[in,out] solver Its linear solver.
   */
  template <class Problem>
  void solve(Problem& problem, Rodin::Solver::KSP& solver)
  {
    problem.solve(solver);
    checkConverged(solver.getHandle());
  }

  /**
   * @brief Solves an assembled problem once, with a solver of its own.
   *
   * It is for the systems of the start. The solver, its factors and its starting guess
   * die with the call, so a system of the time loop needs one that lives outside.
   *
   * @tparam Problem Type of the problem.
   * @param[in,out] problem Assembled problem.
   * @param[in] prefix Prefix of the options of the solver.
   */
  template <class Problem>
  void solve(Problem& problem, const std::string& prefix)
  {
    Rodin::Solver::KSP solver(problem);
    solver.setPrefix(prefix);
    solve(solver);
  }

  /**
   * @brief Assembles a problem and solves it, and adds the times of the two parts.
   * @tparam Problem Type of the problem.
   * @tparam Timing Type of the times, with the members assembly and solve (s).
   * @param[in,out] problem Problem.
   * @param[in,out] solver Its linear solver.
   * @param[in,out] hasFieldSplits Whether the solver knows the blocks of the unknowns.
   *                They do not change, so it learns them once.
   * @param[in,out] timing Times.
   * @return Whether the solver converged.
   */
  template <class Problem, class Timing>
  bool assembleAndSolve(
    Problem& problem, Rodin::Solver::KSP& solver, bool& hasFieldSplits, Timing& timing)
  {
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<Rodin::Real>;
    const auto start = Clock::now();
    problem.assemble();
    const auto assembled = Clock::now();
    timing.assembly += Seconds(assembled - start).count();
    if (!hasFieldSplits)
      problem.setFieldSplits();
    hasFieldSplits = true;
    problem.solve(solver);
    timing.solve += Seconds(Clock::now() - assembled).count();
    return hasConverged(solver.getHandle());
  }
}

#endif

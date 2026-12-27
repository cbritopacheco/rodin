/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ReusedSolve.h
 * @brief Solves that keep the tangent or the factors of an earlier system.
 *
 * In a coupled step the same system is solved several times with matrices that
 * hardly change, and most of the time goes to building and factorizing them.
 * Both classes keep the old matrix or factors as an approximation and still solve
 * the current equations to their tolerance: only the number of iterations
 * changes. They build it again when the iterations grow, and repeat the solve
 * when it fails.
 */
#ifndef COPOS_RUN_REUSEDSOLVE_H
#define COPOS_RUN_REUSEDSOLVE_H

#include <algorithm>
#include <vector>

#include <petscksp.h>
#include <petscsnes.h>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

#include "Copos/Run/JacobianCheck.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"

namespace Copos::Run
{
  /**
   * @brief Tells whether a solver applies its factors once, without iterations.
   * @param[in] ksp Solver.
   */
  inline bool isDirect(::KSP ksp)
  {
    PetscBool direct = PETSC_FALSE;
    checkPETSc(
      PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp), KSPPREONLY, &direct));
    return direct == PETSC_TRUE;
  }

  /**
   * @brief Newton's method with the tangent, or the factors, of an earlier solve.
   *
   * The residual is always the current one, so the solution is that of Newton within
   * its tolerance.
   *
   * It is for the time steps. The increments of a prestress change the stiffness too
   * much.
   *
   * -copos_jacobian_check N compares the tangent with finite differences after the
   * solve number N, see @ref checkJacobian.
   */
  class ReusedNewton
  {
    public:
      /// What the next solves keep.
      enum class Kept
      {
        /// The tangent and its factors. Newton converges linearly instead of
        /// quadratically, and fast while the state is near the one of the tangent.
        Tangent,

        /// The factors only. The tangent is the current one, and the factors
        /// precondition an iterative linear solver.
        Factors
      };

      /**
       * @brief Binds a solver.
       * @param[in,out] newton Solver. It must outlive this object.
       * @param[in] kept What the solves keep. The factors alone need an iterative linear
       *            solver: with a direct one they are built each time.
       */
      ReusedNewton(Rodin::Solver::SNES& newton, Kept kept)
        : m_newton(newton),
          m_kept(kept)
      {
        readOption("-copos_jacobian_check", m_checked, 0);
      }

      ReusedNewton(const ReusedNewton&) = delete;
      ReusedNewton& operator=(const ReusedNewton&) = delete;

      ~ReusedNewton()
      {
        if (m_start)
          VecDestroy(&m_start);
      }

      /**
       * @brief Solves from the current solution of the linear system.
       * @return Whether the solver converged.
       */
      bool solve()
      {
        ::Vec x = m_newton.getProblem().getLinearSystem().getSolution();
        if (!m_start)
          checkPETSc(VecDuplicate(x, &m_start));
        checkPETSc(VecCopy(x, m_start));
        // Minus one keeps the matrix, minus two builds it once and then keeps it.
        setLag(m_isReady ? -1 : -2);
        m_newton.solve();
        m_isReady = m_newton.converged() && isFast();
        if (!m_newton.converged())
        {
          checkPETSc(VecCopy(m_start, x));
          setLag(1);
          m_newton.solve();
        }
        const bool converged = m_newton.converged();
        if (converged && ++m_solves == m_checked)
        {
          std::vector<::IS> fields;
          for (const auto& split :
            m_newton.getProblem().getLinearSystem().getFieldSplits().getSplits())
          {
            fields.push_back(split.is);
          }
          checkJacobian(m_newton.getHandle(), x, fields);
          m_isReady = false;
        }
        return converged;
      }

    private:
      /// Newton iterations of a solve after which the next one builds the tangent.
      static constexpr PetscInt MaxNewton = 5;

      /// Linear iterations of a system after which the next solve factorizes.
      static constexpr PetscInt MaxLinear = 15;

      /**
       * @brief Sets how often the matrix, or its factors, are built.
       * @param[in] lag Value of PETSc.
       */
      void setLag(PetscInt lag)
      {
        ::SNES snes = m_newton.getHandle();
        if (m_kept == Kept::Tangent)
        {
          checkPETSc(SNESSetLagJacobian(snes, lag));
          return;
        }
        ::KSP ksp = nullptr;
        checkPETSc(SNESGetKSP(snes, &ksp));
        // Before the first solve the type is still only an option.
        ::KSPType type = nullptr;
        checkPETSc(KSPGetType(ksp, &type));
        if (!type)
          checkPETSc(KSPSetFromOptions(ksp));
        checkPETSc(SNESSetLagPreconditioner(snes, isDirect(ksp) ? 1 : lag));
      }

      /// @brief Tells whether the last solve took few iterations.
      bool isFast() const
      {
        const PetscInt iterations = m_newton.getIterationNumber();
        if (m_kept == Kept::Tangent)
          return iterations <= MaxNewton;
        PetscInt linear = 0;
        checkPETSc(SNESGetLinearSolveIterations(m_newton.getHandle(), &linear));
        return linear <= MaxLinear * iterations;
      }

      Rodin::Solver::SNES& m_newton;
      Kept m_kept;
      bool m_isReady = false;
      size_t m_solves = 0; ///< Solves that converged.
      size_t m_checked = 0; ///< Solve after which the tangent is checked, zero for none.
      ::Vec m_start = nullptr;
  };

  /**
   * @brief Iterative solves with the factors, or the preconditioner, of an earlier
   *        matrix.
   *
   * A solve that takes more iterations than a limit makes the next one build them
   * again. The limit is @ref DefaultLimit or, for a preconditioner that needs more
   * iterations with its own matrix, @ref Growth times those.
   *
   * A direct solver of one step (preonly) must not use old factors: it would solve
   * the old system and report that it converged. With it, each solve factorizes.
   */
  class ReusedFactors
  {
    public:
      /// Iterations of a solve after which the next one factorizes.
      static constexpr PetscInt DefaultLimit = 15;

      /// The same limit, over the iterations with the factors of the own matrix.
      static constexpr PetscReal Growth = 1.5;

      /**
       * @brief Binds a solver.
       * @param[in,out] solver Solver. It must outlive this object.
       * @param[in] limit Iterations after which the matrix is factorized again.
       */
      explicit ReusedFactors(Rodin::Solver::KSP& solver, PetscInt limit = DefaultLimit)
        : m_solver(solver),
          m_limit(limit)
      {}

      ReusedFactors(const ReusedFactors&) = delete;
      ReusedFactors& operator=(const ReusedFactors&) = delete;

      ~ReusedFactors()
      {
        if (m_start)
          VecDestroy(&m_start);
      }

      /**
       * @brief Makes the next solve build the factors, for a matrix that jumps.
       *
       * It also forgets what the preconditioner keeps from one matrix to the next, such
       * as the interpolation of the algebraic multigrid.
       */
      void reset()
      {
        m_isReady = false;
        ::PC pc = nullptr;
        checkPETSc(KSPGetPC(m_solver.getHandle(), &pc));
        checkPETSc(PCReset(pc));
      }

      /**
       * @brief Solves the assembled system.
       * @return Whether the solver converged.
       */
      bool solve()
      {
        ::KSP ksp = m_solver.getHandle();
        ::Vec x = m_solver.getProblem().getLinearSystem().getSolution();
        if (m_isReady && !isDirect(ksp))
        {
          if (!m_start)
            checkPETSc(VecDuplicate(x, &m_start));
          checkPETSc(VecCopy(x, m_start));
          checkPETSc(KSPSetReusePreconditioner(ksp, PETSC_TRUE));
          m_solver.solve();
          if (hasConverged(ksp))
          {
            m_isReady = getIterations() <= std::max(m_limit, m_fresh);
            return true;
          }
          checkPETSc(VecCopy(m_start, x));
        }
        checkPETSc(KSPSetReusePreconditioner(ksp, PETSC_FALSE));
        m_solver.solve();
        m_isReady = hasConverged(ksp);
        m_fresh = static_cast<PetscInt>(Growth * getIterations());
        return m_isReady;
      }

    private:
      /// @brief Iterations of the last solve.
      PetscInt getIterations() const
      {
        return static_cast<PetscInt>(m_solver.getIterationNumber());
      }

      Rodin::Solver::KSP& m_solver;
      PetscInt m_limit;
      PetscInt m_fresh = 0; ///< Limit from the last solve that built the factors.
      bool m_isReady = false;
      ::Vec m_start = nullptr;
  };
}

#endif

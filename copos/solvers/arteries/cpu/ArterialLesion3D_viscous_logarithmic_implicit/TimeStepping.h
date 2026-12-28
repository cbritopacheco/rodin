/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TimeStepping.h
 * @brief The scheme in time of the lesion in space, and what it does to spend less: the
 *        size of the step, the end of Newton and the reuse of the preconditioner.
 */
#ifndef COPOS_ARTERIALLESION3D_TIMESTEPPING_H
#define COPOS_ARTERIALLESION3D_TIMESTEPPING_H

#include <algorithm>
#include <cmath>
#include <vector>

#include <petscksp.h>

#include <Rodin/Types.h>

#include "Copos/Run/Options.h"
#include "Copos/Run/ReusedSolve.h"

#include "Fields.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /// @brief The coefficients of d_t x ~ (x - x_hist)/massStep: BDF1, or BDF2 with a step
  ///        that changes.
  struct TimeScheme
  {
      int order = 1;
      Real ratio = 1.0; ///< w = dt_{n+1}/dt_n.
      Real massStep = 0.0; ///< dt, or dt (1 + w)/(1 + 2 w): 2 dt/3 at w = 1.
      Real now = 1.0; ///< Factor of x^n in x_hist.
      Real before = 0.0; ///< Factor of x^{n-1}.

      TimeScheme() = default;

      /**
       * @param[in] order 1 or 2.
       * @param[in] dt Step to take.
       * @param[in] last The step before. In the first one x^{-1} = x^0 and w does not enter
       *            x_hist: any value that is not positive gives w = 1.
       */
      TimeScheme(int order, Real dt, Real last)
        : order(order),
          massStep(dt)
      {
        if (order != 2)
          return;
        // (1 + 2 w)/(1 + w) x^{n+1} - (1 + w) x^n + w^2/(1 + w) x^{n-1}, over dt.
        const Real w = ratio = last > 0.0 ? dt / last : 1.0;
        massStep = (1.0 + w) * dt / (1.0 + 2.0 * w);
        now = (1.0 + w) * (1.0 + w) / (1.0 + 2.0 * w);
        before = -w * w / (1.0 + 2.0 * w);
      }
  };

  /// @brief A field at the last two steps, and its history in the scheme.
  template <class Field>
  class FieldHistory
  {
    public:
      Field now; ///< x^n.
      Field before; ///< x^{n-1}.
      Field history; ///< x_hist of TimeScheme.

      template <class Space>
      explicit FieldHistory(const Space& space)
        : now(space),
          before(space),
          history(space)
      {}

      void prepare(const TimeScheme& scheme)
      {
        if (scheme.order == 2)
          combineFields(scheme.now, now, scheme.before, before, history);
        else
          copyField(now, history);
      }

      /// @brief The value at the end of the step to take, (1 + w) x^n - w x^{n-1} with
      ///        BDF2 and x^n with BDF1.
      void extrapolate(const TimeScheme& scheme, Field& next) const
      {
        if (scheme.order == 2)
          combineFields(1.0 + scheme.ratio, now, -scheme.ratio, before, next);
        else
          copyField(now, next);
      }

      /// @brief Moves to the next step.
      void advance(const Field& next)
      {
        copyField(now, before);
        copyField(next, now);
      }
  };

  /**
   * @brief Size of the time step.
   *
   * A step is rejected, and retried from the same x^n with dt * shrink, when Newton does
   * not converge or its undamped increment grows, when the linear solver fails or when
   * the divergence guard trips. After growAfter consecutive steps of at most easy
   * iterations dt grows, never above the nominal T/stepsPerCycle; a step of hard or more
   * iterations shrinks the next one. Iterations count undamped ones only. Steps end on
   * the cycle boundaries, and BDF2 is then variable-step.
   */
  class StepControl
  {
    public:
      struct Settings
      {
          /// @brief Without it, a step whose Newton does not converge is accepted with a
          ///        warning and any other failure stops the run.
          bool isAdaptive = true;

          int maxRetries = 6; ///< The smallest dt is dt0 shrink^maxRetries.
          Real shrink = 0.5;

          /// @brief BDF2 with variable steps is zero-stable for
          ///        dt_{n+1}/dt_n < 1 + sqrt(2), so it stays well below that.
          Real grow = 1.5;
          int growAfter = 10;
          int easy = 2;
          int hard = 5;
      };

      /// @brief A time within Roundoff dt0 of another one is the same: far below any
      ///        step, far above the rounding of t summed over a run.
      static constexpr Real Roundoff = 1.0e-6;

      StepControl(const Settings& settings, Real nominal)
        : m_settings(settings),
          m_nominal(nominal),
          m_smallest(nominal * std::pow(settings.shrink, settings.maxRetries)),
          m_target(nominal)
      {}

      Real getNominal() const
      {
        return m_nominal;
      }

      Real getSmallest() const
      {
        return m_smallest;
      }

      /**
       * @brief The step to take.
       *
       * Within two steps of the end of the cycle the remainder is split in two equal ones,
       * so that no sliver of a step is left.
       *
       * @param[in] remaining Time to the end of the cycle.
       */
      Real getStep(Real remaining) const
      {
        const Real ratio = remaining / m_target;
        if (ratio <= 1.0 + Roundoff)
          return ratio >= 1.0 - Roundoff ? m_target : remaining;
        return ratio < 2.0 - Roundoff ? 0.5 * remaining : m_target;
      }

      /// @brief The step that follows a rejected one, or 0 if the run has to stop.
      /// @param[in] dt Rejected step.
      /// @param[in] retries Times that this step has been retried.
      Real getRetry(Real dt, int retries) const
      {
        const Real next = m_settings.shrink * dt;
        const bool isPossible = m_settings.isAdaptive &&
          retries < m_settings.maxRetries && next >= (1.0 - Roundoff) * m_smallest;
        return isPossible ? next : 0.0;
      }

      /// @brief Chooses the next step after an accepted one.
      /// @param[in] dt Accepted step.
      /// @param[in] retries Times that it was retried.
      /// @param[in] iterations Undamped iterations of Newton.
      void accept(Real dt, int retries, int iterations)
      {
        if (!m_settings.isAdaptive)
          return;
        const bool isEasy = retries == 0 && iterations < m_settings.hard &&
          iterations <= m_settings.easy && m_target < m_nominal;
        m_easySteps = isEasy ? m_easySteps + 1 : 0;
        if (retries > 0)
          m_target = dt; // The step that worked.
        else if (iterations >= m_settings.hard)
          m_target = std::max(m_settings.shrink * m_target, m_smallest);
        else if (isEasy && m_easySteps >= m_settings.growAfter)
        {
          m_target = std::min(m_settings.grow * m_target, m_nominal);
          m_easySteps = 0;
        }
      }

    private:
      Settings m_settings;
      Real m_nominal;
      Real m_smallest;
      Real m_target; ///< Step that the control wants.
      int m_easySteps = 0;
  };

  /**
   * @brief Ends Newton one iteration earlier.
   *
   * After an undamped increment d_k the next one is ~ C d_k^2, with C measured in the last
   * steps. The iterate is accepted when C d_k^2 is far below the tolerance, which saves
   * the iteration that would confirm it, one assembly and one solve.
   */
  class NewtonPrediction
  {
    public:
      struct Settings
      {
          bool isUsed = true;
          Real safety = 0.1; ///< C d_k^2 must be below this part of the tolerance.

          /// @brief Every so many steps the prediction is not used, so that C keeps being
          ///        measured.
          int calibrateEvery = 20;
      };

      explicit NewtonPrediction(const Settings& settings)
        : m_settings(settings)
      {}

      /// @brief Starts a step with the largest C of the last ones.
      /// @param[in] step Number of accepted steps.
      void start(int step)
      {
        m_step = step;
        m_contraction = -1.0;
        for (const Real c : m_samples)
          m_contraction = std::max(m_contraction, c);
        const bool calibrates =
          m_settings.calibrateEvery > 0 && step % m_settings.calibrateEvery == 0;
        m_isActive = m_settings.isUsed && !calibrates && m_contraction > 0.0;
      }

      /// @brief Measures C with two consecutive undamped increments.
      void record(Real previous, Real increment)
      {
        // A zero increment is a Krylov solve that stopped on its initial residual: it
        // says nothing. Neither does the first step, a start from rest with a jump at
        // the inlet.
        if (!(previous > 0.0) || !(increment > 0.0) || m_step == 0)
          return;
        constexpr size_t Samples = 16;
        const Real c = increment / (previous * previous);
        if (m_samples.size() < Samples)
          m_samples.push_back(c);
        else
          m_samples[m_next] = c;
        m_next = (m_next + 1) % Samples;
        // It counts at once: in a hard step it is the one that matters.
        m_contraction = std::max(m_contraction, c);
      }

      /// @brief The increment that would follow.
      Real predict(Real increment) const
      {
        return m_contraction * increment * increment;
      }

      /// @brief Whether the iterate can be accepted.
      bool accepts(Real increment, Real tolerance) const
      {
        return m_isActive && predict(increment) < m_settings.safety * tolerance;
      }

    private:
      Settings m_settings;
      std::vector<Real> m_samples; ///< Last values of C, a ring.
      size_t m_next = 0;
      int m_step = 0;
      Real m_contraction = -1.0; ///< C of this step.
      bool m_isActive = false;
  };

  /**
   * @brief Linear solver that keeps its preconditioner (ILU blocks or LU factors) across
   *        Newton iterations and steps.
   *
   * A solve with it that needs more iterations than Run::ReusedFactors::DefaultLimit, and
   * than growth times those of the first Newton solve after the last build, is kept, and
   * the next solve builds it again. One that fails is repeated, from the same guess, with
   * a fresh one. A direct method would solve the system of an earlier matrix, so with it
   * nothing is reused.
   */
  class LaggedPreconditioner
  {
    public:
      struct Settings
      {
          int maxSolves = 20; ///< Solves with one preconditioner; 1 never reuses it.
          Real growth = 2.0;
      };

      /// @brief How a solve ended.
      struct Result
      {
          ::KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
          int iterations = 0; ///< Of the last attempt.
          int totalIterations = 0; ///< Of the two.
          bool isReused = false;
      };

      explicit LaggedPreconditioner(const Settings& settings)
        : m_settings(settings)
      {}

      LaggedPreconditioner(const LaggedPreconditioner&) = delete;
      LaggedPreconditioner& operator=(const LaggedPreconditioner&) = delete;

      ~LaggedPreconditioner()
      {
        VecDestroy(&m_guess);
      }

      /// @brief The matrix is another one: the next solve builds the preconditioner.
      void discard()
      {
        m_isStale = true;
      }

      /**
       * @brief Solves an assembled problem.
       * @param[in,out] problem Problem.
       * @param[in,out] solver Its solver.
       * @param[in] isFirst Whether it is the first iteration of a step. It starts from the
       *            predictor and gives the reference of the iterations; the others start
       *            next to the solution and need few.
       */
      template <class Problem>
      Result solve(Problem& problem, Rodin::Solver::KSP& solver, bool isFirst)
      {
        using Copos::Run::checkPETSc;
        const ::KSP ksp = solver.getHandle();
        const ::Vec x = problem.getLinearSystem().getSolution();
        Result result;
        const auto attempt = [&](bool isReused) {
          checkPETSc(KSPSetReusePreconditioner(ksp, isReused ? PETSC_TRUE : PETSC_FALSE));
          problem.solve(solver);
          PetscInt iterations = 0;
          checkPETSc(KSPGetConvergedReason(ksp, &result.reason));
          checkPETSc(KSPGetIterationNumber(ksp, &iterations));
          result.iterations = static_cast<int>(iterations);
          result.totalIterations += result.iterations;
          result.isReused = isReused;
        };

        if (!m_isStale && m_solves < m_settings.maxSolves && !Copos::Run::isDirect(ksp))
        {
          if (!m_guess)
            checkPETSc(VecDuplicate(x, &m_guess));
          checkPETSc(VecCopy(x, m_guess));
          attempt(true);
          if (result.reason <= 0)
          {
            checkPETSc(VecCopy(m_guess, x));
            attempt(false);
          }
        }
        else
          attempt(false);

        if (!result.isReused)
        {
          m_isStale = false;
          m_solves = 0;
          m_reference = isFirst ? result.iterations : -1;
        }
        else if (m_reference < 0)
          m_reference = isFirst ? result.iterations : -1;
        else if (result.iterations >
          std::max<Real>(
            Copos::Run::ReusedFactors::DefaultLimit, m_settings.growth * m_reference))
          m_isStale = true;
        ++m_solves;
        return result;
      }

    private:
      Settings m_settings;
      bool m_isStale = true;
      int m_solves = 0; ///< Since the last build.
      int m_reference = -1; ///< Iterations to compare with, negative until measured.
      ::Vec m_guess = PETSC_NULLPTR;
  };
}

#endif

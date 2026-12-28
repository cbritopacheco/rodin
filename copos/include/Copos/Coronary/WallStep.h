/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallStep.h
 * @brief Newton solves of a wall in the coupling iterations of a time step.
 */
#ifndef COPOS_CORONARY_WALLSTEP_H
#define COPOS_CORONARY_WALLSTEP_H

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <petscsnes.h>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>

#include "Copos/Run/Options.h"
#include "Copos/Run/ReusedSolve.h"

namespace Copos::Coronary
{
  /**
   * @brief Solves the wall in each coupling iteration of a time step.
   *
   * The weak form of the program is linear about the displacement at hand, and its unknown
   * is the change @f$ d - d^n @f$ of the displacement in the step. After each correction
   * of Newton the scheme in time of the program gives the velocity and the acceleration
   * that the weak form uses. The tangent stays for the next solves while Newton is fast,
   * see Copos::Run::ReusedNewton.
   *
   * @tparam Field Vector grid function of PETSc.
   */
  template <class Field>
  class WallStep
  {
    public:
      using Real = Rodin::Real;

      /// Function that receives the displacement. The identity keeps it out of the
      /// deduction of the class, so a lambda converts to it.
      using Update = std::type_identity_t<std::function<void(const Field&)>>;

      /**
       * @brief Assembles the weak form and prepares Newton.
       *
       * This object keeps references to the weak form and to the fields.
       *
       * @tparam Problem Type of the weak form.
       * @param[in,out] wall Tangent and residual of the wall.
       * @param[in,out] state Displacement that Newton solves for.
       * @param[in] start Displacement @f$ d^n @f$ at the start of the step.
       * @param[in,out] iterate Displacement of the last coupling iteration.
       * @param[in] update Computes the velocity and the acceleration of the scheme from
       *            the displacement that it receives.
       * @param[in] prefix Prefix of the options of the nonlinear solver.
       */
      template <class Problem>
      WallStep(Problem& wall, Field& state, const Field& start, Field& iterate,
        Update update, const std::string& prefix = "")
        : m_state(state),
          m_start(start),
          m_iterate(iterate),
          m_update(std::move(update)),
          m_solver(wall.assemble()),
          m_newton(m_solver),
          m_reused(m_newton, Run::ReusedNewton::Kept::Tangent)
      {
        constexpr Real AbsoluteTolerance = 1.0e-10;
        constexpr Real RelativeTolerance = 1.0e-8;
        constexpr Real StepTolerance = 1.0e-10;
        constexpr int MaxIterations = 50;
        constexpr int MaxEvaluations = 10000;
        if (!prefix.empty())
          Run::checkPETSc(SNESSetOptionsPrefix(m_newton.getHandle(), prefix.c_str()));
        m_newton.setTolerances(AbsoluteTolerance, RelativeTolerance, StepTolerance,
          MaxIterations, MaxEvaluations);
        m_newton.setStateUpdate([this](const Rodin::PETSc::Math::Vector& change) {
          m_state.setData(change, 0);
          m_state += m_start;
          m_update(m_state);
        });
      }

      WallStep(const WallStep&) = delete;
      WallStep& operator=(const WallStep&) = delete;

      /**
       * @brief Starts a time step.
       * @param[in] predictor First iterate of the coupling.
       */
      void begin(const Field& predictor)
      {
        ++m_step;
        m_iteration = 0;
        m_iterate = predictor;
      }

      /// @brief Solves the wall with the data of the blood at hand. It throws when Newton
      ///        does not converge.
      void solve()
      {
        ++m_iteration;
        if (!m_reused.solve())
        {
          throw std::runtime_error("Newton of the wall did not converge in step " +
            std::to_string(m_step) + ", iteration " + std::to_string(m_iteration) + ".");
        }
      }

      /**
       * @brief Takes the new displacement as the last iterate, without relaxation.
       * @return Norm of its change over the norm of the displacement.
       */
      Real accept()
      {
        m_iterate -= m_state;
        const Real size = m_state.norm();
        const Real change = size > 0.0 ? m_iterate.norm() / size : 0.0;
        m_iterate = m_state;
        return change;
      }

    private:
      Field& m_state;
      const Field& m_start;
      Field& m_iterate;
      Update m_update;
      Rodin::Solver::KSP m_solver;
      Rodin::Solver::SNES m_newton;
      Run::ReusedNewton m_reused;
      std::size_t m_step = 0; ///< Time steps started.
      std::size_t m_iteration = 0; ///< Solves in this step.
  };
}

#endif

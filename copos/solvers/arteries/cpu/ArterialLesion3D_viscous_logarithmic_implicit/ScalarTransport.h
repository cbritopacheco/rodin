/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ScalarTransport.h
 * @brief A quantity carried by the flow, solved after each accepted step.
 */
#ifndef COPOS_ARTERIALLESION3D_SCALARTRANSPORT_H
#define COPOS_ARTERIALLESION3D_SCALARTRANSPORT_H

#include <algorithm>
#include <string>

#include <Rodin/Solver.h>

#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"

#include "Fields.h"
#include "TimeStepping.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /**
   * @brief Unknown, history and linear problem of a scalar transport equation.
   *
   * The coefficients of the equation are read when it is assembled, so the form is
   * assigned once. SUPG does not keep the bounds of the solution: advance() does.
   */
  class ScalarTransport
  {
    public:
      using Trial = PETSc::Variational::TrialFunction<ScalarField, ScalarSpace>;
      using Test = PETSc::Variational::TestFunction<ScalarSpace>;

      /// @param[in] prefix Prefix of the options of the solver.
      ScalarTransport(const ScalarSpace& space, const std::string& prefix)
        : trial(space),
          test(space),
          value(space),
          equation(trial, test),
          m_solver(equation)
      {
        // The matrix is not symmetric.
        Copos::Run::setDefaultOption("-" + prefix + "ksp_type", "gmres");
        Copos::Run::setDefaultOption("-" + prefix + "pc_type", "bjacobi");
        Copos::Run::setDefaultOption("-" + prefix + "ksp_rtol", "1e-10");
        m_solver.setPrefix(prefix);
      }

      ScalarTransport(const ScalarTransport&) = delete;
      ScalarTransport& operator=(const ScalarTransport&) = delete;

      /// @brief Solves a step, and keeps the values between low and high.
      void advance(const TimeScheme& scheme, Real low, Real high)
      {
        using Copos::Run::checkPETSc;
        value.prepare(scheme);
        equation.assemble();
        Copos::Run::solve(equation, m_solver);

        const ::Vec solution = trial.getSolution().getData();
        PetscInt size = 0;
        PetscScalar* data = nullptr;
        checkPETSc(VecGetLocalSize(solution, &size));
        checkPETSc(VecGetArray(solution, &data));
        for (PetscInt i = 0; i < size; ++i)
          data[i] = std::clamp<Real>(data[i], low, high);
        checkPETSc(VecRestoreArray(solution, &data));
        value.advance(trial.getSolution());
      }

      Trial trial;
      Test test;
      FieldHistory<ScalarField> value; ///< At the last steps.
      Problem<PETSc::Math::LinearSystem, Trial, Test> equation;

    private:
      Rodin::Solver::KSP m_solver;
  };
}

#endif

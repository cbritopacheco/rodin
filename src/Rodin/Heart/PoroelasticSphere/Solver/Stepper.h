/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Stepper.h
 * @brief Nonlinear time-stepper for the 0D poroelastic sphere.
 *
 * Wraps the DynamicSystem assembler inside a Variational::ProblemBase
 * and drives the Newton solver, advancing the coupled system state
 * from one time step to the next. Same interface as the CCMLC2014 stepper,
 * so it can be driven standalone or as the 0D cavity of a 3D coupling.
 */
#ifndef RODIN_HEART_POROELASTICSPHERE_SOLVER_STEPPER_H
#define RODIN_HEART_POROELASTICSPHERE_SOLVER_STEPPER_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <optional>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Alert/Raise.h"
#include "Rodin/Math/LinearSystem.h"
#include "Rodin/Math/Matrix.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/Solver/ForwardDecls.h"
#include "Rodin/Solver/NewtonSolver.h"
#include "Rodin/Solver/PartialPivLU.h"
#include "Rodin/Types.h"
#include "Rodin/Variational/Problem.h"
#include "Rodin/Heart/CCMLC2014/Model/History.h"
#include "Rodin/Heart/PoroelasticSphere/Model/State.h"
#include "Rodin/Heart/PoroelasticSphere/Numerics/DynamicSystem.h"

namespace Rodin::Heart::PoroelasticSphere::Solver
{
  /**
   * @brief Time-stepper for the coupled 0D poroelastic sphere.
   *
   * Manages the Newton iteration for one time step, delegating residual and
   * Jacobian assembly to the Numerics::DynamicSystem class, and updating
   * the model state on convergence.
   *
   * @tparam PassiveEnergyLaw Passive-energy law used by the constitutive response.
   * @tparam PassiveLaw Passive stress operator using passive-energy derivatives.
   */
  template <class PassiveEnergyLaw, class PassiveLaw>
  class StepperT
  {
    public:
      /// @brief Scalar type used by the reduced model.
      using Scalar = Real;

      /// @brief Dense matrix type used for Newton systems.
      using DenseMatrix = Math::Matrix<Scalar>;

      /// @brief Dense vector type used for states and residuals.
      using DenseVector = Math::Vector<Scalar>;

      /// @brief Dense linear system assembled by the reduced model.
      using DenseLinearSystem = Math::LinearSystem<DenseMatrix, DenseVector>;

      /// @brief Dynamic state type.
      using State = Model::StateT<Scalar>;

      /// @brief Model input and parameter type.
      using Input = Model::InputT<Scalar, PassiveEnergyLaw>;

      /// @brief Nonlinear solve report type.
      using Report = Model::ReportT<Scalar, DenseLinearSystem>;

      /// @brief Residual/Jacobian evaluation cache type.
      using EvalData = Model::EvalDataT<Scalar>;

      /// @brief Time-history type.
      using History = CCMLC2014::Model::HistoryT<State>;

      /**
       * @brief Variational problem adapter for Newton iteration.
       *
       * Bridges the Numerics::DynamicSystem assembler into the
       * Rodin::Variational::ProblemBase interface expected by the
       * Newton solver.
       */
      class Problem final : public Variational::ProblemBase<DenseLinearSystem>
      {
        public:
          /// @brief Parent class type.
          using Parent = Variational::ProblemBase<DenseLinearSystem>;

          /// @brief Problem body type accepted by the variational interface.
          using ProblemBodyType = typename Parent::ProblemBodyType;

          /**
           * @brief Constructs the problem adapter from model inputs.
           * @param in Model input parameters (must outlive the problem).
           */
          explicit Problem(const Input& in)
            : m_dynamicSystem(in)
          {
            m_system.getOperator().resize(
              Model::NumberOfVariables, Model::NumberOfVariables);
            m_system.getVector().resize(Model::NumberOfVariables);
            m_system.getSolution().resize(Model::NumberOfVariables);
          }

          /**
           * @param[in] body Unused because the ventricular equations are fixed.
           * @return This problem with its original body unchanged.
           */
          Parent& operator=(const ProblemBodyType& body) override
          {
            static_cast<void>(body);
            return *this;
          }

          /**
           * @brief Assembles the dense linear system for one step.
           *
           * The rows are divided by
           * Numerics::DynamicSystem::evaluateResidualScales, so the Newton
           * residual norm and its tolerances are dimensionless.
           * @return This problem with the scaled Newton system assembled.
           */
          Problem& assemble() override
          {
            assert(m_xCurrent);

            auto& operatorMatrix = m_system.getOperator();
            auto& rightHandSide = m_system.getVector();
            auto& solutionIncrement = m_system.getSolution();
            solutionIncrement.setZero();

            const EvalData& evalData = evaluate(*m_xCurrent);
            m_dynamicSystem.evaluateResidual(evalData, rightHandSide);
            rightHandSide = -rightHandSide;
            m_dynamicSystem.evaluateJacobian(evalData, operatorMatrix, m_dt);

            m_dynamicSystem.evaluateResidualScales(m_dt, m_scales);
            rightHandSide.array() /= m_scales.array();
            operatorMatrix.array().colwise() /= m_scales.array();
            return *this;
          }

          /**
           * @brief Solves the assembled dense linear system.
           * @param solver Linear solver used for the Newton correction.
           */
          void solve(
            ::Rodin::Solver::LinearSolverBase<DenseLinearSystem>& solver) override
          {
            solver.solve(m_system);
          }

          /// @return Mutable linear system for the current Newton step.
          DenseLinearSystem& getLinearSystem() override
          {
            return m_system;
          }

          /// @return Read-only linear system for the current Newton step.
          const DenseLinearSystem& getLinearSystem() const override
          {
            return m_system;
          }

          /// @return A newly allocated copy of this stepper problem.
          Problem* copy() const noexcept override
          {
            return new Problem(*this);
          }

          /**
           * @brief Sets the current nonlinear unknown vector.
           * @param xCurrent Current unknown vector.
           */
          void setCurrent(DenseVector& xCurrent)
          {
            m_xCurrent = &xCurrent;
          }

          /**
           * @brief Sets state history and time-step data for assembly.
           * @param history Previous state history.
           * @param time Target time for the step.
           * @param dt Time-step size.
           */
          void setStepData(const History& history, Scalar time, Scalar dt)
          {
            m_history = history;
            m_time = time;
            m_dt = dt;
            m_xEvaluated.reset();
          }

          /**
           * @brief Evaluates the intermediate data at an unknown vector for
           * the current step data.
           *
           * The last evaluation is kept: a solve that stops on the residual
           * accepts the vector where that residual was taken.
           *
           * @param x Unknown vector.
           * @return Evaluation data at @p x.
           */
          const EvalData& evaluate(const DenseVector& x)
          {
            if (!m_xEvaluated || *m_xEvaluated != x)
            {
              m_dynamicSystem.buildEvalData(
                x, m_history.n, m_history.nm1, m_time, m_dt, m_evalData);
              m_xEvaluated = x;
            }
            return m_evalData;
          }

        private:
          Numerics::DynamicSystem<PassiveLaw, Input> m_dynamicSystem;
          DenseVector* m_xCurrent = nullptr;
          DenseLinearSystem m_system;
          DenseVector m_scales;

          History m_history;
          Scalar m_time = 0.0;
          Scalar m_dt = 0.0;

          EvalData m_evalData;
          Optional<DenseVector> m_xEvaluated; ///< Where m_evalData was taken.
      };

      /**
       * @brief Constructs a stepper from model input parameters.
       *
       * The setters below change the Newton solver. Until they are called it
       * keeps its own defaults: an absolute tolerance of 1e-12, a relative one
       * of 1e-8, no step test, 100 iterations and no damping.
       *
       * @param input Model input parameters (copied).
       */
      explicit StepperT(const Input& input)
        : m_input(input),
          m_problem(m_input),
          m_solver(m_problem),
          m_newton(m_solver)
      {
        m_x = pack(m_state);
      }

      /**
       * @brief Not copyable: the problem and solvers refer to their owner.
       * @param[in] other Source whose internal references cannot be copied.
       */
      StepperT(const StepperT& other) = delete;

      /**
       * @brief Not copyable: the problem and solvers refer to their owner.
       * @param[in] other Source whose internal references cannot be copied.
       */
      StepperT& operator=(const StepperT& other) = delete;

      /**
       * @brief Sets the Newton absolute residual tolerance.
       * @param atol Absolute tolerance (dimensionless, see Problem::assemble).
       * @return Reference to this stepper.
       */
      StepperT& setAbsoluteTolerance(const Scalar atol)
      {
        m_newton.setAbsoluteTolerance(atol);
        return *this;
      }

      /**
       * @brief Sets the Newton relative residual tolerance.
       * @param rtol Relative tolerance.
       * @return Reference to this stepper.
       */
      StepperT& setRelativeTolerance(const Scalar rtol)
      {
        m_newton.setRelativeTolerance(rtol);
        return *this;
      }

      /**
       * @brief Sets the Newton step tolerance.
       * @param stol Step tolerance.
       * @return Reference to this stepper.
       */
      StepperT& setStepTolerance(const Scalar stol)
      {
        m_newton.setStepTolerance(stol);
        return *this;
      }

      /**
       * @brief Sets the maximum number of Newton iterations.
       * @param maxIt Maximum iteration count.
       * @return Reference to this stepper.
       */
      StepperT& setMaxIterations(const size_t maxIt)
      {
        m_newton.setMaxIterations(maxIt);
        return *this;
      }

      /**
       * @brief Sets the Newton damping factor.
       * @param alpha Damping factor.
       * @return Reference to this stepper.
       */
      StepperT& setDampingFactor(const Scalar alpha)
      {
        m_newton.setDampingFactor(alpha);
        return *this;
      }

      /**
       * @brief Initializes the dynamic state and history.
       *
       * A zero initial porosity is replaced by the reference porosity
       * @f$ \phi_0 @f$; the active defaults follow CCMLC2014. The explicit
       * quantities (pore pressure, multiplier, thickness, flows) are evaluated
       * for the initial unknowns at rest.
       *
       * @param initial Initial state.
       */
      void initialize(const State& initial)
      {
        m_state = initial;
        m_x = pack(m_state);
        m_report = {};

        if (initial.phi <= Scalar(0))
          m_state.phi = m_input.phi0;

        if (initial.gamma > Scalar(0))
        {
          m_state.gamma = initial.gamma;
          m_state.beta = initial.beta;
          m_state.kc = initial.gamma * initial.gamma;
          m_state.tauc = initial.gamma * initial.beta;
        }
        else
        {
          if (initial.kc > Scalar(0))
          {
            m_state.gamma = std::sqrt(initial.kc);
            m_state.beta =
              (m_state.gamma > Scalar(0)) ? (initial.tauc / m_state.gamma) : Scalar(0);
          }
          else
          {
            m_state.gamma =
              std::sqrt(std::max<Scalar>(m_input.initActiveStiffness, Scalar(0)));
            m_state.beta = (m_state.gamma > Scalar(0))
              ? (m_input.initActiveStress / m_state.gamma)
              : Scalar(0);
            m_state.kc = m_state.gamma * m_state.gamma;
            m_state.tauc = m_state.gamma * m_state.beta;
          }
        }

        if (std::abs(initial.ec) > Scalar(0))
          m_state.ec = initial.ec;
        else
          m_state.ec = m_input.initFibDef;

        if (initial.w > Scalar(0))
          m_state.w = initial.w;
        else
          m_state.w = std::max<Scalar>(m_input.m0(m_state.ec), Scalar(0));

        m_x = pack(m_state);

        // Zero rates: both history levels equal the state, for any step size.
        m_history = {m_state, m_state, std::nullopt};
        m_problem.setStepData(m_history, m_state.t, Scalar(1));
        updateExplicitQuantities();

        m_history = {m_state, m_state, std::nullopt};
      }

      /**
       * @brief Advances the model by one time step.
       * @param dt Time-step size.
       * @return Report for the nonlinear solve.
       */
      Report step(const Scalar dt)
      {
        if (!(dt > 0) || !std::isfinite(dt))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "The time step must be finite and positive." << Alert::Raise;
        }

        m_history.n = m_state;

        m_x = pack(m_history.n);

        m_problem.setCurrent(m_x);
        m_problem.setStepData(m_history, m_history.n.t + dt, dt);

        m_newton.solve(m_x);

        const auto& nr = m_newton.getReport();
        m_report.converged = nr.converged;
        m_report.iterations = nr.iterations;
        m_report.finalResidual = nr.finalResidual;
        m_report.finalStepNorm = nr.finalStepNorm;
        m_report.reason = nr.reason;

        if (nr.converged)
        {
          m_history.nm2 = m_history.nm1;
          m_history.nm1 = m_history.n;
          m_state = unpack(m_x, m_state, m_history.n.t + dt);
          updateExplicitQuantities();
        }

        return m_report;
      }

      /// @return Model input parameters.
      const Input& getInput() const noexcept
      {
        return m_input;
      }

      /// @return Current state.
      const State& getState() const noexcept
      {
        return m_state;
      }

      /// @return Stored time history.
      const History& getHistory() const noexcept
      {
        return m_history;
      }

      /// @return Most recent nonlinear solve report.
      const Report& getReport() const noexcept
      {
        return m_report;
      }

      /// @return Packed unknown vector.
      const DenseVector& getUnknowns() const noexcept
      {
        return m_x;
      }

      /**
       * @brief Restores a previously saved stepper state.
       * @param state Current dynamic state.
       * @param history Stored time history.
       * @param unknowns Packed unknown vector.
       * @param report Last nonlinear solve report.
       */
      void restore(const State& state, const History& history,
        const DenseVector& unknowns, const Report& report)
      {
        m_state = state;
        m_history = history;
        m_x = unknowns;
        m_report = report;
      }

    private:
      // Evaluates the explicit quantities of m_state at m_x for the current
      // step data of the problem.
      void updateExplicitQuantities()
      {
        const EvalData& evalData = m_problem.evaluate(m_x);
        m_state.lambdaBar = evalData.lambdaBar;
        m_state.pf = evalData.pf;
        m_state.pP = evalData.pP;
        m_state.thickness = evalData.thickness;
        m_state.yEpi = m_state.y + Scalar(0.5) * (evalData.thickness - m_input.d0);
        m_state.qArterial = evalData.qArterial;
        m_state.qVenous = evalData.qVenous;
        m_state.shearRate = evalData.shearRate;
        m_state.poreViscosity = evalData.poreViscosity;
      }

      /**
       * @param[in] s State to pack.
       * @return State variables in the nonlinear solver ordering.
       */
      static DenseVector pack(const State& s)
      {
        DenseVector x(Model::NumberOfVariables);
        x[Model::RadialDisplacement] = s.y;
        x[Model::Porosity] = s.phi;
        x[Model::VentricularPressure] = s.pv;
        x[Model::ArterialPressure] = s.par;
        x[Model::DistalPressure] = s.pd;
        x[Model::FiberDeformation] = s.ec;
        x[Model::ActiveStiffness] = s.kc;
        x[Model::ActiveStress] = s.tauc;
        x[Model::LoadDependentRelaxation] = s.w;
        return x;
      }

      /**
       * @param[in] x Packed unknowns.
       * @param[in] base State supplying the remaining fields.
       * @param[in] t Time of the new state.
       * @return Updated state at the requested time.
       */
      static State unpack(const DenseVector& x, const State& base, Scalar t)
      {
        State s = base;
        s.y = x[Model::RadialDisplacement];
        s.phi = x[Model::Porosity];
        s.pv = x[Model::VentricularPressure];
        s.par = x[Model::ArterialPressure];
        s.pd = x[Model::DistalPressure];
        s.ec = x[Model::FiberDeformation];
        // Clip negative roundoff only, in active-stiffness units.
        constexpr Scalar Roundoff = Scalar(1e-14);
        s.kc = x[Model::ActiveStiffness];
        if (s.kc < Scalar(0) && s.kc > -Roundoff)
          s.kc = Scalar(0);
        s.tauc = x[Model::ActiveStress];
        s.w = x[Model::LoadDependentRelaxation];
        s.gamma = std::sqrt(std::max<Scalar>(s.kc, Scalar(0)));
        s.beta = (s.gamma > Scalar(0)) ? (s.tauc / s.gamma) : Scalar(0);
        s.t = t;
        return s;
      }

    private:
      Input m_input;
      State m_state;
      History m_history;

      Report m_report;
      DenseVector m_x;

      Problem m_problem;
      ::Rodin::Solver::PartialPivLU<DenseLinearSystem> m_solver;
      ::Rodin::Solver::NewtonSolver<::Rodin::Solver::PartialPivLU<DenseLinearSystem>>
        m_newton;
  };
}

#endif

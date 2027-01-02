/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_PETSC_VARIATIONAL_PROBLEM_H
#define RODIN_PETSC_VARIATIONAL_PROBLEM_H

/**
 * @file Problem.h
 * @brief PETSc specialization of variational problems.
 *
 * Provides two partial specializations of @ref Rodin::Variational::Problem
 * that assemble into a @ref Rodin::PETSc::Math::LinearSystem "PETSc::Math::LinearSystem":
 *
 * 1. **Two-field** (`Problem<LinearSystem, U, V>`): A single trial / test
 *    function pair producing a scalar linear system @f$ A\mathbf{x} = \mathbf{b} @f$.
 * 2. **Multi-field** (`Problem<LinearSystem, U1, U2, U3, Us...>`): An
 *    arbitrary number of coupled trial / test functions producing a
 *    block-structured linear system suitable for field-split
 *    preconditioning.
 *
 * Both specializations support `Context::Local` (sequential) and
 * `Context::MPI` (distributed) mesh contexts.
 *
 * @see <a href="class_rodin_1_1_p_e_t_sc_1_1_variational_1_1_trial_function.html">Rodin::PETSc::Variational::TrialFunction</a>
 * @see <a href="class_rodin_1_1_p_e_t_sc_1_1_variational_1_1_test_function.html">Rodin::PETSc::Variational::TestFunction</a>
 * @see <a href="class_rodin_1_1_math_1_1_linear_system_3_1_1_mat_00_01_1_1_vec_01_4.html">Rodin::PETSc::Math::LinearSystem</a>
 * @see <a href="class_rodin_1_1_solver_1_1_k_s_p.html">Rodin::Solver::KSP</a>
 */

#include <mpi.h>
#include <petsc.h>
#include <petscsys.h>
#include <memory>
#include <type_traits>
#include <utility>

#include <petscmat.h>
#include <petscvec.h>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Alert/Raise.h"
#include "Rodin/Context/ForwardDecls.h"
#include "Rodin/Context/Local.h"
#include "Rodin/MPI/Context/MPI.h"
#include "Rodin/PETSc/Variational/TestFunction.h"
#include "Rodin/PETSc/Variational/TrialFunction.h"
#include "Rodin/Variational/Problem.h"

#include "Rodin/Assembly/Default.h"
#include "Rodin/PETSc/Math/LinearSystem.h"

#include "Rodin/PETSc/Assembly/Sequential.h"
#include "Rodin/Variational/TestFunction.h"

namespace Rodin::Variational
{
  /**
   * @brief Subtracts an owned PETSc bilinear-form snapshot.
   * @param pb Variational problem to operate on.
   * @param bf Bilinear form.
   * @returns Difference of the operands, or the negated operand for the unary overload.
   */
  template <class Vector, class Scalar>
  auto operator-(
    const ProblemBody<::Mat, Vector, Scalar>& pb, const BilinearFormBase<::Mat>& bf)
  {
    ProblemBody<::Mat, Vector, Scalar> res(pb);
    std::unique_ptr<BilinearFormBase<::Mat>> negative(bf.copy());
    const auto ierr = MatScale(negative->getOperator(), -1);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    res.getBFs().add(*negative);
    return res;
  }

  /**
   * @brief Adds a PETSc linear form to the residual, hence negates its load.
   * @param pb Variational problem to operate on.
   * @param lf Linear form.
   * @returns Sum of the operands.
   */
  template <class Operator, class Scalar>
  auto operator+(
    const ProblemBody<Operator, ::Vec, Scalar>& pb, const LinearFormBase<::Vec>& lf)
  {
    ProblemBody<Operator, ::Vec, Scalar> res(pb);
    std::unique_ptr<LinearFormBase<::Vec>> negative(lf.copy());
    const auto ierr = VecScale(negative->getVector(), -1);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    res.getLFs().add(*negative);
    return res;
  }

  /**
   * @brief PETSc variational problem for a single trial / test function pair.
   *
   * Assembles a variational formulation into a
   * @ref Rodin::PETSc::Math::LinearSystem containing the system matrix
   * @f$ A @f$, the right-hand side @f$ \mathbf{b} @f$, and the solution
   * @f$ \mathbf{x} @f$.  After calling `solve()`, the solution is
   * automatically scattered back into the trial function's grid function.
   *
   * @tparam U Trial function type (e.g.
   *           `TrialFunction<GridFunction<P1<…>>, P1<…>>`).
   * @tparam V Test function type (e.g. `TestFunction<P1<…>>`).
   *
   * @see <a href="class_rodin_1_1_variational_1_1_problem_3_01_p_e_t_sc_1_1_math_1_1_linear_system_00_01_u_00_01_v_01_4.html">Rodin::PETSc::Variational::Problem</a> convenience alias
   * @see <a href="class_rodin_1_1_solver_1_1_k_s_p.html">Rodin::Solver::KSP</a>
   */
  template <class U, class V>
  class Problem<PETSc::Math::LinearSystem, U, V>
    : public Variational::ProblemUVBase<PETSc::Math::LinearSystem, U, V>
  {
    public:
      /// @brief Type of the PETSc linear system.
      using LinearSystemType = PETSc::Math::LinearSystem;

      /// @brief Base solver type for this problem.
      using SolverBaseType = Solver::LinearSolverBase<LinearSystemType>;

      /// @brief PETSc matrix operator type.
      using OperatorType = typename FormLanguage::Traits<LinearSystemType>::OperatorType;

      /// @brief PETSc vector type.
      using VectorType = typename FormLanguage::Traits<LinearSystemType>::VectorType;

      /// @brief PETSc scalar type.
      using ScalarType = typename FormLanguage::Traits<LinearSystemType>::ScalarType;

      /// @brief Problem body type encapsulating bilinear/linear forms.
      using ProblemBodyType =
        Variational::ProblemBody<OperatorType, VectorType, ScalarType>;

      /// @brief Finite element space type for the trial function.
      using TrialFESType = typename FormLanguage::Traits<U>::FESType;

      /// @brief Finite element space type for the test function.
      using TestFESType = typename FormLanguage::Traits<V>::FESType;

      /// @brief Mesh type for the trial finite element space.
      using TrialFESMeshType = typename FormLanguage::Traits<TrialFESType>::MeshType;

      /// @brief Context type (Local or MPI) for the trial mesh.
      using TrialFESMeshContextType =
        typename FormLanguage::Traits<TrialFESMeshType>::ContextType;

      /// @brief Mesh type for the test finite element space.
      using TestFESMeshType = typename FormLanguage::Traits<TestFESType>::MeshType;

      /// @brief Context type (Local or MPI) for the test mesh.
      using TestFESMeshContextType =
        typename FormLanguage::Traits<TestFESMeshType>::ContextType;

      /// @brief Parent class type.
      using Parent = Variational::ProblemUVBase<LinearSystemType, U, V>;

      /// @brief Assembly type for this problem.
      using AssemblyType = typename Assembly::Default<TrialFESMeshContextType,
        TestFESMeshContextType>::template Type<LinearSystemType, Problem>;

      static_assert(std::is_same_v<TrialFESMeshContextType, TestFESMeshContextType>);

      /**
       * @brief Constructs the problem from a trial and test function pair.
       * @param u Trial function.
       * @param v Test function.
       */
      Problem(U& u, V& v)
        : Parent(u, v),
          m_assembled(false),
          m_axb([&]() -> MPI_Comm {
            if constexpr (Context::IsLocal<TrialFESMeshContextType>::value)
            {
              return PETSC_COMM_SELF;
            }
            else if constexpr (Context::IsMPI<TrialFESMeshContextType>::value)
            {
              const auto& fes = u.getFiniteElementSpace();
              const auto& mesh = fes.getMesh();
              const auto& ctx = mesh.getContext();
              const MPI_Comm comm = ctx.getCommunicator();
              return comm;
            }
            else
            {
              assert(false);
            }
          }())
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      constexpr Problem(const Problem& other)
        : Parent(other),
          m_assembled(other.m_assembled),
          m_pb(other.m_pb),
          m_axb(other.m_axb)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      constexpr Problem(Problem&& other) noexcept
        : Parent(std::move(other)),
          m_assembled(std::exchange(other.m_assembled, false)),
          m_pb(std::move(other.m_pb)),
          m_axb(std::move(other.m_axb))
      {}

      /**
       * @brief Copy assignment operator.
       * @param[in] other Problem to copy.
       * @return Reference to this problem.
       */
      Problem& operator=(const Problem& other)
      {
        if (this != &other)
        {
          Parent::operator=(other);
          m_assembled = other.m_assembled;
          m_pb = other.m_pb;
          m_axb = other.m_axb;
        }
        return *this;
      }

      /**
       * @brief Move assignment operator.
       * @param[in] other Problem to move from.
       * @return Reference to this problem.
       */
      Problem& operator=(Problem&& other) noexcept
      {
        if (this != &other)
        {
          Parent::operator=(std::move(other));
          m_assembled = std::exchange(other.m_assembled, false);
          m_pb = std::move(other.m_pb);
          m_axb = std::move(other.m_axb);
        }
        return *this;
      }

      /**
       * @brief Assigns a problem body (bilinear and linear forms).
       * @param[in] rhs Problem body to assign.
       * @return Reference to this problem.
       */
      Problem& operator=(const ProblemBodyType& rhs) override
      {
        m_pb = rhs;
        m_assembled = false;
        return *this;
      }

      const ProblemBodyType& getBody() const override
      {
        return m_pb;
      }

      /**
       * @brief Assembles the variational formulation and establishes the
       *        initial guess.
       *
       * After assembly, the linear system's solution vector holds the trial
       * function data as the initial guess. On entry to a linear solver the
       * solution vector is the guess, on exit it is the solution. Trial
       * functions are zero-initialized, so the guess is zero unless set.
       * @returns Reference to this object after the operation.
       */
      Problem& assemble() override
      {
        m_assembly.execute(
          m_axb, {m_pb, this->getTrialFunction(), this->getTestFunction()});

        const auto& u = this->getTrialFunction().getSolution();
        u.flush();
        PetscErrorCode ierr = VecCopy(u.getData(), m_axb.getSolution());
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;

        m_assembled = true;
        return *this;
      }

      /**
       * @brief Assembles only the requested target into the linear system.
       * @param[in] target Assembly target to update.
       * @returns Reference to this problem.
       */
      Problem& assemble(AssemblyTarget target) override
      {
        m_assembly.execute(
          m_axb, {m_pb, this->getTrialFunction(), this->getTestFunction()}, target);
        m_assembled = true;
        return *this;
      }

      /**
       * @brief Assembles if stale, solves the linear system, and writes the
       *        result to the trial function solution.
       *
       * Assigning a new problem body with operator=() marks the current
       * assembly stale. If that happens, or if assemble() has not been called
       * yet, this function calls assemble() before invoking the linear solver.
       *
       * @param[in] solver Linear solver to use.
       */
      void solve(SolverBaseType& solver) override
      {
        auto& axb = this->getLinearSystem();
        if (!m_assembled)
          this->assemble();
        solver.solve(axb);
        this->getTrialFunction().getSolution().setData(axb.getSolution());
      }

      /**
       * @brief Returns a mutable reference to the linear system.
       * @returns A mutable reference to the linear system.
       */
      LinearSystemType& getLinearSystem() override
      {
        return m_axb;
      }

      /**
       * @brief Returns a read-only reference to the linear system.
       * @returns A read-only reference to the linear system.
       */
      const LinearSystemType& getLinearSystem() const override
      {
        return m_axb;
      }

      /**
       * @brief Returns the assembly strategy, to set its options.
       * @returns A reference to the assembly strategy.
       */
      AssemblyType& getAssembly()
      {
        return m_assembly;
      }

      /**
       * @brief Creates a heap-allocated copy of this problem.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      Problem* copy() const noexcept override
      {
        return new Problem(*this);
      }

    private:
      Boolean m_assembled =
        false; ///< Whether the current problem body has been assembled.
      ProblemBodyType m_pb;      ///< The problem body (bilinear/linear forms).
      LinearSystemType m_axb;    ///< The assembled linear system.
      AssemblyType m_assembly;   ///< The assembly strategy.
  };

  /**
   * @ingroup RodinCTAD
   * @brief Deduction guide for two-field PETSc Problem.
   * @param u Trial function.
   * @param v Test function.
   */
  template <class Solution, class TrialFES, class TestFES>
  Problem(PETSc::Variational::TrialFunction<Solution, TrialFES>& u,
    PETSc::Variational::TestFunction<TestFES>& v)
    -> Problem<PETSc::Math::LinearSystem, TrialFunction<Solution, TrialFES>,
      TestFunction<TestFES>>;

  /**
   * @brief PETSc variational problem for multiple coupled trial / test
   *        functions.
   *
   * Supports coupled multi-physics systems (e.g. Stokes, fluid-structure
   * interaction) by accepting an arbitrary number of PETSc trial and test
   * function arguments.  Assembles a block-structured
   * @ref Rodin::PETSc::Math::LinearSystem whose global matrix and vectors
   * are partitioned by field DOF offsets.
   *
   * After calling `solve()`, the global solution vector is sliced and
   * scattered back into each trial function's grid function using the
   * precomputed offset arrays.
   *
   * A distributed assembly, on the host or on the device, instead lays out
   * the owned rows of a process field after field, so that the rows of a
   * process stay those of its part of the mesh, and sets the first row of
   * each field on the process, see PETSc::Math::LinearSystem::getFieldStarts.
   * The offsets then still number the constraints and the problem, but not
   * the rows of the PETSc system.
   *
   * # Block Structure
   *
   * For @f$ K @f$ trial fields with sizes @f$ N_1, \ldots, N_K @f$, the
   * global system has size @f$ N = \sum_{k=1}^K N_k @f$.  The DOF
   * offset of the @f$ k @f$-th field is @f$ O_k = \sum_{j=1}^{k-1} N_j @f$
   * (with @f$ O_1 = 0 @f$).
   *
   * # Field-Split Preconditioning
   *
   * Call `setFieldSplits()` after `assemble()` to create PETSc `IS`
   * objects for each trial field.  These are passed to `PCFIELDSPLIT` so
   * that the preconditioner can be configured per-block from the command
   * line or programmatically.
   *
   * @tparam U1  First function type (trial or test).
   * @tparam U2  Second function type.
   * @tparam U3  Third function type.
   * @tparam Us  Additional function types.
   *
   * @see <a href="class_rodin_1_1_variational_1_1_problem_3_01_p_e_t_sc_1_1_math_1_1_linear_system_00_01_u1_00_01_u2_00_01_u3_00_01_us_8_8_8_01_4.html">Rodin::PETSc::Variational::Problem</a> convenience alias
   * @see <a href="class_rodin_1_1_math_1_1_linear_system_3_1_1_mat_00_01_1_1_vec_01_4_1_1_field_splits.html">Rodin::PETSc::Math::LinearSystem::FieldSplits</a>
   */
  template <class U1, class U2, class U3, class... Us>
  class Problem<PETSc::Math::LinearSystem, U1, U2, U3, Us...>
    : public ProblemBase<PETSc::Math::LinearSystem>
  {
    private:
      template <class T>
      struct IsTrialOrTestFunction
      {
        static constexpr Boolean Value =
          IsTrialFunction<T>::Value || IsTestFunction<T>::Value;
      };

      static_assert(Utility::ParameterPack<U1, U2, U3,
        Us...>::template All<IsTrialOrTestFunction>::Value);

    public:
      /// @brief Type of the PETSc linear system.
      using LinearSystemType = PETSc::Math::LinearSystem;

      /// @brief PETSc matrix operator type.
      using OperatorType =
        typename FormLanguage::Traits<LinearSystemType>::OperatorType; // ::Mat

      /// @brief PETSc vector type.
      using VectorType =
        typename FormLanguage::Traits<LinearSystemType>::VectorType;   // ::Vec

      /// @brief PETSc scalar type.
      using ScalarType =
        typename FormLanguage::Traits<LinearSystemType>::ScalarType;   // PetscScalar

      /// @brief Problem body type encapsulating forms.
      using ProblemBodyType = ProblemBody<OperatorType, VectorType, ScalarType>;

      /// @brief Parent class type.
      using Parent = ProblemBase<LinearSystemType>;

    private:
      // --------------------------
      // Helpers to build tuples
      // --------------------------
      template <class T>
      struct GetFES;

      template <class T>
      struct GetFES<std::reference_wrapper<T>>
      {
        using Type = typename FormLanguage::Traits<T>::FESType;
      };

      template <class T>
      struct GetSolution;

      template <class T>
      struct GetSolution<std::reference_wrapper<T>>
      {
        using Type = typename FormLanguage::Traits<T>::SolutionType;
      };

      template <class T>
      struct IsTrialFunctionReferenceWrapper
      {
        static constexpr Boolean Value = false;
      };

      template <class T>
      struct IsTrialFunctionReferenceWrapper<std::reference_wrapper<T>>
      {
        static constexpr Boolean Value = IsTrialFunction<T>::Value;
      };

      template <class T>
      struct IsTestFunctionReferenceWrapper
      {
        static constexpr Boolean Value = false;
      };

      template <class T>
      struct IsTestFunctionReferenceWrapper<std::reference_wrapper<T>>
      {
        static constexpr Boolean Value = IsTestFunction<T>::Value;
      };

      using AllTuple = Tuple<std::reference_wrapper<U1>, std::reference_wrapper<U2>,
        std::reference_wrapper<U3>, std::reference_wrapper<Us>...>;

      using TrialFunctionTuple =
        decltype(std::declval<AllTuple>()
                   .template filter<IsTrialFunctionReferenceWrapper>());

      using TestFunctionTuple =
        decltype(std::declval<AllTuple>()
                   .template filter<IsTestFunctionReferenceWrapper>());

      using TrialFESTuple =
        typename Utility::Extract<TrialFunctionTuple>::template Type<GetFES>;

      using TestFESTuple =
        typename Utility::Extract<TestFunctionTuple>::template Type<GetFES>;

      using SolutionTuple =
        typename Utility::Extract<TrialFunctionTuple>::template Type<GetSolution>;

      using U1FESType = typename GetFES<std::reference_wrapper<U1>>::Type;

      using U2FESType = typename GetFES<std::reference_wrapper<U2>>::Type;

      using U3FESType = typename GetFES<std::reference_wrapper<U3>>::Type;

      using U1FESMeshType = typename FormLanguage::Traits<U1FESType>::MeshType;

      using U1FESMeshContextType =
        typename FormLanguage::Traits<U1FESMeshType>::ContextType;

      using U2FESMeshType = typename FormLanguage::Traits<U2FESType>::MeshType;

      using U2FESMeshContextType =
        typename FormLanguage::Traits<U2FESMeshType>::ContextType;

    public:
      /// @brief Assembly type for this problem.
      using AssemblyType = typename Assembly::Default<U1FESMeshContextType,
        U2FESMeshContextType>::template Type<LinearSystemType, Problem>;

      /// @brief Base solver type for this problem.
      using SolverBaseType = Solver::LinearSolverBase<LinearSystemType>;

      /// @brief Input data structure for the assembly pipeline.
      using AssemblyInput =
        Assembly::ProblemAssemblyInput<ProblemBodyType, U1, U2, U3, Us...>;

      /**
       * @brief Constructs a multi-field problem from trial and test functions.
       * @param u1 First function (trial or test).
       * @param u2 Second function.
       * @param u3 Third function.
       * @param us Additional functions.
       */
      Problem(U1& u1, U2& u2, U3& u3, Us&... us)
        : m_assembled(false),
          m_us(AllTuple{std::ref(u1), std::ref(u2), std::ref(u3), std::ref(us)...}
                 .template filter<IsTrialFunctionReferenceWrapper>()),
          m_vs(AllTuple{std::ref(u1), std::ref(u2), std::ref(u3), std::ref(us)...}
                 .template filter<IsTestFunctionReferenceWrapper>()),
          m_axb(deduceCommunicator()),
          m_assembly(std::make_unique<AssemblyType>())
      {
        buildUUIDMaps();
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      Problem(const Problem& other)
        : Parent(other),
          m_assembled(other.m_assembled),
          m_us(other.m_us),
          m_vs(other.m_vs),
          m_pb(other.m_pb),
          m_trialOffsets(other.m_trialOffsets),
          m_testOffsets(other.m_testOffsets),
          m_trialUUIDMap(other.m_trialUUIDMap),
          m_testUUIDMap(other.m_testUUIDMap),
          m_totalTrial(other.m_totalTrial),
          m_totalTest(other.m_totalTest),
          m_axb(other.m_axb),
          m_assembly(std::make_unique<AssemblyType>(*other.m_assembly))
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      Problem(Problem&& other) noexcept
        : Parent(std::move(other)),
          m_assembled(std::exchange(other.m_assembled, false)),
          m_us(std::move(other.m_us)),
          m_vs(std::move(other.m_vs)),
          m_pb(std::move(other.m_pb)),
          m_trialOffsets(std::move(other.m_trialOffsets)),
          m_testOffsets(std::move(other.m_testOffsets)),
          m_trialUUIDMap(std::move(other.m_trialUUIDMap)),
          m_testUUIDMap(std::move(other.m_testUUIDMap)),
          m_totalTrial(std::exchange(other.m_totalTrial, 0)),
          m_totalTest(std::exchange(other.m_totalTest, 0)),
          m_axb(std::move(other.m_axb)),
          m_assembly(std::move(other.m_assembly))
      {}

      /**
       * @brief Copy assignment operator.
       * @param[in] other Problem to copy.
       * @return Reference to this problem.
       */
      Problem& operator=(const Problem& other)
      {
        if (this != &other)
        {
          m_assembled = other.m_assembled;
          m_us = other.m_us;
          m_vs = other.m_vs;
          m_pb = other.m_pb;
          m_trialOffsets = other.m_trialOffsets;
          m_testOffsets = other.m_testOffsets;
          m_trialUUIDMap = other.m_trialUUIDMap;
          m_testUUIDMap = other.m_testUUIDMap;
          m_totalTrial = other.m_totalTrial;
          m_totalTest = other.m_totalTest;
          m_axb = other.m_axb;
          m_assembly = std::make_unique<AssemblyType>(*other.m_assembly);
        }
        return *this;
      }

      /**
       * @brief Move assignment operator.
       * @param[in] other Problem to move from.
       * @return Reference to this problem.
       */
      Problem& operator=(Problem&& other) noexcept
      {
        if (this != &other)
        {
          m_assembled = std::exchange(other.m_assembled, false);
          m_us = std::move(other.m_us);
          m_vs = std::move(other.m_vs);
          m_pb = std::move(other.m_pb);
          m_trialOffsets = std::move(other.m_trialOffsets);
          m_testOffsets = std::move(other.m_testOffsets);
          m_trialUUIDMap = std::move(other.m_trialUUIDMap);
          m_testUUIDMap = std::move(other.m_testUUIDMap);
          m_totalTrial = std::exchange(other.m_totalTrial, 0);
          m_totalTest = std::exchange(other.m_totalTest, 0);
          m_axb = std::move(other.m_axb);
          m_assembly = std::move(other.m_assembly);
        }
        return *this;
      }

      /**
       * @brief Assigns a problem body (bilinear and linear forms).
       * @param[in] rhs Problem body to assign.
       * @return Reference to this problem.
       */
      Problem& operator=(const ProblemBodyType& rhs) override
      {
        m_pb = rhs;
        m_assembled = false;
        return *this;
      }

      const ProblemBodyType& getBody() const override
      {
        return m_pb;
      }

      /**
       * @brief Assembles the block-structured variational formulation and
       *        establishes the initial guess.
       *
       * After assembly, the linear system's solution vector holds the trial
       * function data, gathered at the trial offsets, as the initial guess.
       * On entry to a linear solver the solution vector is the guess, on
       * exit it is the solution.
       * @returns Reference to this object after the operation.
       */
      Problem& assemble() override
      {
        computeOffsets();

        AssemblyInput in{m_pb, m_us, m_vs, m_trialOffsets, m_testOffsets, m_trialUUIDMap,
          m_testUUIDMap, m_totalTrial, m_totalTest};

        m_assembly->execute(m_axb, in);

        // Gather each trial field's data into the block solution vector, so
        // it holds the initial guess. This is the reverse of the scatter-back
        // in solve() and mirrors GridFunction::setData: the IS local size must
        // match the field vector's owned range, not the global field size, or
        // the copy is invalid in the distributed case.
        PetscErrorCode ierr;
        m_us.iapply([&](size_t i, const auto& uref) {
          const auto& u = uref.get().getSolution();
          u.flush();

          const PetscInt off = getFieldOffset(i, u.getData());

          PetscInt rb = 0, re = 0;
          ierr = VecGetOwnershipRange(u.getData(), &rb, &re);
          assert(ierr == PETSC_SUCCESS);
          const PetscInt nLocal = re - rb;

          MPI_Comm comm;
          ierr = PetscObjectGetComm((PetscObject)m_axb.getSolution(), &comm);
          assert(ierr == PETSC_SUCCESS);

          ::IS is = PETSC_NULLPTR;
          ierr = ISCreateStride(comm, nLocal, off + rb, 1, &is);
          assert(ierr == PETSC_SUCCESS);

          ::Vec sub = PETSC_NULLPTR;
          ierr = VecGetSubVector(m_axb.getSolution(), is, &sub);
          assert(ierr == PETSC_SUCCESS);

          // sub and u.getData() now share a local layout, so copy the owned
          // field values into the block sub-vector.
          ierr = VecCopy(u.getData(), sub);
          assert(ierr == PETSC_SUCCESS);

          ierr = VecRestoreSubVector(m_axb.getSolution(), is, &sub);
          assert(ierr == PETSC_SUCCESS);

          ierr = ISDestroy(&is);
          assert(ierr == PETSC_SUCCESS);
        });
        (void)ierr;

        m_assembled = true;
        return *this;
      }

      /**
       * @brief Assembles only the requested target into the block linear system.
       * @param[in] target Assembly target to update.
       * @returns Reference to this problem.
       */
      Problem& assemble(AssemblyTarget target) override
      {
        computeOffsets();

        AssemblyInput in{m_pb, m_us, m_vs, m_trialOffsets, m_testOffsets, m_trialUUIDMap,
          m_testUUIDMap, m_totalTrial, m_totalTest};

        m_assembly->execute(m_axb, in, target);

        m_assembled = true;
        return *this;
      }

      /**
       * @brief Assembles if stale, solves the block linear system, and scatters
       *        sub-solutions into their trial functions.
       *
       * Assigning a new problem body with operator=() marks the current
       * assembly stale. If that happens, or if assemble() has not been called
       * yet, this function calls assemble() before invoking the linear solver.
       *
       * @param[in] solver Linear solver to use.
       */
      void solve(SolverBaseType& solver) override
      {
        auto& axb = getLinearSystem();
        if (!m_assembled)
          assemble();

        solver.solve(axb);

        // Scatter global solution back into each trial function solution
        m_us.iapply([&](size_t i, auto& u) {
          auto& gf = u.get().getSolution();
          gf.setData(
            axb.getSolution(), static_cast<size_t>(getFieldOffset(i, gf.getData())));
        });
      }

      /**
       * @brief Returns a mutable reference to the linear system.
       * @returns A mutable reference to the linear system.
       */
      LinearSystemType& getLinearSystem() override
      {
        return m_axb;
      }

      /**
       * @brief Returns a read-only reference to the linear system.
       * @returns A read-only reference to the linear system.
       */
      const LinearSystemType& getLinearSystem() const override
      {
        return m_axb;
      }

      /**
       * @brief Returns the assembly strategy, to set its options.
       * @returns A reference to the assembly strategy.
       */
      AssemblyType& getAssembly()
      {
        return *m_assembly;
      }

      /**
       * @brief Returns the DOF offset array for trial fields.
       *
       * A distributed assembly does not number the rows of the system from
       * these offsets: the rows of a field on a process start at
       * PETSc::Math::LinearSystem::getFieldStarts.
       * @returns The DOF offset array for trial fields.
       */
      const auto& getTrialOffsets() const
      {
        return m_trialOffsets;
      }

      /**
       * @brief Returns the DOF offset array for test fields.
       * @returns The DOF offset array for test fields.
       */
      const auto& getTestOffsets() const
      {
        return m_testOffsets;
      }

      /**
       * @brief Gets the offset from which a trial field is read in the
       * system, as GridFunction::setData takes it.
       *
       * The process owns the entries @f$ [o + b, o + e) @f$ of the system,
       * where @f$ [b, e) @f$ is the owned range of the field and @f$ o @f$
       * its offset, unless the assembly laid out the owned rows of the
       * process field after field: @f$ o @f$ is then the first row of the
       * field on the process minus @f$ b @f$, and differs between processes.
       *
       * Callbacks that receive the block vector, such as a nonlinear state
       * update, must read each field from this offset. The arrays returned by
       * @ref getTrialOffsets are only equivalent on a single process.
       * @param i Index of the trial field.
       * @param field Vector of the grid function of the field.
       * @return Offset of the field.
       */
      PetscInt getFieldOffset(size_t i, ::Vec field) const
      {
        const auto& starts = m_axb.getFieldStarts();
        if (starts.empty())
          return static_cast<PetscInt>(m_trialOffsets[i]);
        PetscInt rb = 0, re = 0;
        [[maybe_unused]] const PetscErrorCode ierr =
          VecGetOwnershipRange(field, &rb, &re);
        assert(ierr == PETSC_SUCCESS);
        return starts[i] - rb;
      }

      /**
       * @brief Returns the total number of trial DOFs across all fields.
       * @returns The total number of trial DOFs across all fields.
       */
      size_t getTotalTrialSize() const
      {
        return m_totalTrial;
      }

      /**
       * @brief Returns the total number of test DOFs across all fields.
       * @returns The total number of test DOFs across all fields.
       */
      size_t getTotalTestSize() const
      {
        return m_totalTest;
      }

      /**
       * @brief Returns the UUID-to-index map for trial functions.
       * @returns The UUID-to-index map for trial functions.
       */
      const auto& getTrialUUIDMap() const
      {
        return m_trialUUIDMap;
      }

      /**
       * @brief Returns the UUID-to-index map for test functions.
       * @returns The UUID-to-index map for test functions.
       */
      const auto& getTestUUIDMap() const
      {
        return m_testUUIDMap;
      }

      /**
       * @brief Creates a heap-allocated copy of this problem.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      Problem* copy() const noexcept override
      {
        return new Problem(*this);
      }

      /**
       * @brief Configures PETSc field-split index sets for block preconditioning.
       *
       * Must be called after assemble(). Creates one `IS` per trial field
       * using the computed DOF offsets.
       */
      void setFieldSplits()
      {
        if (!m_assembled)
        {
          Alert::MemberFunctionException(*this, __func__)
            << "setFieldSplits() can only be called after assemble()." << Alert::Raise;
        }

        assert(m_assembled);

        PetscErrorCode ierr;

        using Split = typename LinearSystemType::FieldSplits::Split;

        std::vector<Split> splits;
        splits.reserve(TrialFunctionTuple::Size);

        // Sizes in the same order as m_us (== offsets order)
        std::array<PetscInt, TrialFunctionTuple::Size> sz{};
        m_us
          .map([](const auto& u) {
            return static_cast<PetscInt>(u.get().getFiniteElementSpace().getSize());
          })
          .iapply([&](const Index i, const PetscInt s) { sz[i] = s; });

        PetscInt ownershipBegin, ownershipEnd;
        ierr = MatGetOwnershipRange(m_axb.getOperator(), &ownershipBegin, &ownershipEnd);
        assert(ierr == PETSC_SUCCESS);

        // Owned size of each trial field on this process.
        std::array<PetscInt, TrialFunctionTuple::Size> owned{};
        m_us.iapply([&](size_t i, const auto& u) {
          ierr = VecGetLocalSize(u.get().getSolution().getData(), &owned[i]);
          assert(ierr == PETSC_SUCCESS);
        });
        const auto& starts = m_axb.getFieldStarts();

        // Build one IS per trial field (block layout: [u][p][lambda]...)
        for (size_t k = 0; k < TrialFunctionTuple::Size; ++k)
        {
          const PetscInt n = sz[k];
          const PetscInt start = static_cast<PetscInt>(m_trialOffsets[k]);

          // Without field starts, each field is numbered from its offset.
          const PetscInt begin =
            starts.empty() ? std::max(start, ownershipBegin) : starts[k];
          const PetscInt end =
            starts.empty() ? std::min(start + n, ownershipEnd) : starts[k] + owned[k];
          const PetscInt count = std::max(PetscInt(0), end - begin);
          ::IS is = PETSC_NULLPTR;
          ierr = ISCreateStride(m_axb.getCommunicator(), count, begin, 1, &is);
          assert(ierr == PETSC_SUCCESS);

          std::string name;
          // Fetch the name from the k-th trial function (same order as splits)
          m_us.iapply([&](size_t i, const auto& uref) {
            if (i != k)
              return;

            const auto opt = uref.get().getName(); // Optional<StringView>
            if (opt.has_value())
              name = std::string(opt->data(), opt->size());
          });

          if (name.empty())
          {
            name = std::to_string(k); // deterministic fallback
          }

          splits.push_back(Split{std::move(name), is});
        }

        // Store (takes ownership of IS handles)
        m_axb.setFieldSplits(typename LinearSystemType::FieldSplits{std::move(splits)});

        (void)ierr;
      }

    private:
      /// @brief Builds UUID-to-index maps for all trial and test functions.
      void buildUUIDMaps()
      {
        m_trialUUIDMap.clear();
        m_testUUIDMap.clear();

        m_us.iapply([&](size_t i, const auto& u) {
          m_trialUUIDMap.right.insert({i, u.get().getUUID()});
        });

        m_vs.iapply([&](size_t i, const auto& v) {
          m_testUUIDMap.right.insert({i, v.get().getUUID()});
        });
      }

      /// @brief Computes DOF offset arrays and totals for trial/test fields.
      void computeOffsets()
      {
        // Trial offsets + total
        {
          std::array<size_t, TrialFunctionTuple::Size> sz{};
          m_us
            .map([](const auto& u) {
              return static_cast<size_t>(u.get().getFiniteElementSpace().getSize());
            })
            .iapply([&](const Index i, const size_t s) { sz[i] = s; });

          m_trialOffsets[0] = 0;
          for (size_t i = 0; i + 1 < TrialFunctionTuple::Size; ++i)
            m_trialOffsets[i + 1] = m_trialOffsets[i] + sz[i];

          m_totalTrial = 0;
          for (size_t i = 0; i < TrialFunctionTuple::Size; ++i)
            m_totalTrial += sz[i];
        }

        // Test offsets + total
        {
          std::array<size_t, TestFunctionTuple::Size> sz{};
          m_vs
            .map([](const auto& v) {
              return static_cast<size_t>(v.get().getFiniteElementSpace().getSize());
            })
            .iapply([&](const Index i, const size_t s) { sz[i] = s; });

          m_testOffsets[0] = 0;
          for (size_t i = 0; i + 1 < TestFunctionTuple::Size; ++i)
            m_testOffsets[i + 1] = m_testOffsets[i] + sz[i];

          m_totalTest = 0;
          for (size_t i = 0; i < TestFunctionTuple::Size; ++i)
            m_totalTest += sz[i];
        }
      }

      /**
       * @brief Deduces the MPI communicator from the trial mesh contexts.
       * @returns MPI communicator shared by the trial mesh contexts.
       */
      MPI_Comm deduceCommunicator() const
      {
        // Take mesh context from the first trial function in the tuple.
        MPI_Comm comm = PETSC_COMM_SELF;

        m_us.apply([&](const auto& uref) {
          if (comm != PETSC_COMM_SELF)
            return;

          const auto& fes = uref.get().getFiniteElementSpace();
          const auto& mesh = fes.getMesh();

          /// @brief Mesh type.
          using MeshType = std::decay_t<decltype(mesh)>;
          using Ctx = typename FormLanguage::Traits<MeshType>::ContextType;

          if constexpr (Context::IsLocal<Ctx>::value)
          {
            comm = PETSC_COMM_SELF;
          }
          else if constexpr (Context::IsMPI<Ctx>::value)
          {
            comm = mesh.getContext().getCommunicator();
          }
          else
          {
            static_assert(!sizeof(Ctx), "Unsupported mesh context for PETSc Problem.");
          }
        });

        return comm;
      }

    private:
      Boolean m_assembled = false; ///< Whether the problem has been assembled.

      TrialFunctionTuple m_us; ///< Tuple of trial function references.
      TestFunctionTuple m_vs; ///< Tuple of test function references.

      ProblemBodyType m_pb; ///< The problem body (bilinear/linear forms).

      std::array<size_t, TrialFunctionTuple::Size>
        m_trialOffsets{}; ///< DOF offsets for trial fields.
      std::array<size_t, TestFunctionTuple::Size>
        m_testOffsets{}; ///< DOF offsets for test fields.

      boost::bimap<FormLanguage::Base::UUID, size_t>
        m_trialUUIDMap; ///< Trial UUID-to-index map.
      boost::bimap<FormLanguage::Base::UUID, size_t>
        m_testUUIDMap; ///< Test UUID-to-index map.

      size_t m_totalTrial = 0; ///< Total trial DOF count.
      size_t m_totalTest = 0; ///< Total test DOF count.

      LinearSystemType m_axb; ///< The assembled linear system.
      std::unique_ptr<AssemblyType>
        m_assembly; ///< Independently owned assembly strategy.
  };

  template <class T>
  struct IsPETScTrialFunction : std::false_type
  {};

  template <class Sol, class FES>
  struct IsPETScTrialFunction<Rodin::PETSc::Variational::TrialFunction<Sol, FES>>
    : std::true_type
  {};

  template <class T>
  struct IsPETScTestFunction : std::false_type
  {};

  template <class FES>
  struct IsPETScTestFunction<Rodin::PETSc::Variational::TestFunction<FES>>
    : std::true_type
  {};

  template <class... Ts>
  struct AllPETScTrialOrTest;

  template <>
  struct AllPETScTrialOrTest<> : std::true_type
  {};

  template <class T, class... Ts>
  struct AllPETScTrialOrTest<T, Ts...>
    : std::bool_constant<(IsPETScTrialFunction<std::decay_t<T>>::value ||
                           IsPETScTestFunction<std::decay_t<T>>::value) &&
        AllPETScTrialOrTest<Ts...>::value>
  {};

  /**
   * @ingroup RodinCTAD
   * @brief Deduction guide for multi-field PETSc Problem.
   *
   * This guide is enabled only when all arguments are PETSc trial or test wrappers.
   *
   * @param u1 First function (trial or test).
   * @param u2 Second function.
   * @param u3 Third function.
   * @param us Additional functions.
   */
  template <class U1, class U2, class U3, class... Us>
    requires AllPETScTrialOrTest<U1, U2, U3, Us...>::value
  Problem(U1& u1, U2& u2, U3& u3,
    Us&... us) -> Problem<Rodin::PETSc::Math::LinearSystem, U1, U2, U3, Us...>;
}

namespace Rodin::PETSc::Variational
{
  /// @brief Convenient PETSc alias for Rodin::Variational::Problem.
  template <class... Us>
  using Problem = Rodin::Variational::Problem<PETSc::Math::LinearSystem, Us...>;
}

#endif

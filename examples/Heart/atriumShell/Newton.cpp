/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Newton.h"

#include <cassert>
#include <cstring>

#include <Rodin/Alert.h>

namespace Rodin::Examples::Heart::AtriumShell
{
  Newton::Newton(Problem& problem, const std::string& prefix,
    const std::vector<size_t>& primary, const Parameters::Newton& parameters)
    : m_problem(problem),
      m_parameters(parameters),
      m_snes(PETSC_NULLPTR),
      m_jacobian(PETSC_NULLPTR),
      m_load(PETSC_NULLPTR),
      m_column(PETSC_NULLPTR),
      m_row(PETSC_NULLPTR),
      m_initial(PETSC_NULLPTR),
      m_primary(PETSC_NULLPTR),
      m_eliminated(PETSC_NULLPTR),
      m_admissible(true),
      m_rebuild(true),
      m_age(0),
      m_factorizations(0)
  {
    auto& system = m_problem.getLinearSystem();
    const ::Mat A = system.getOperator();
    const MPI_Comm comm = system.getCommunicator();
    PetscErrorCode ierr;

    // Defaults of this solver, kept out of the way of options given at run time.
    const auto setDefault = [&](const std::string& name, const char* value) {
      const std::string option = "-" + prefix + name;
      PetscBool set = PETSC_FALSE;
      ierr = PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, option.c_str(), &set);
      assert(ierr == PETSC_SUCCESS);
      if (!set)
      {
        ierr = PetscOptionsSetValue(PETSC_NULLPTR, option.c_str(), value);
        assert(ierr == PETSC_SUCCESS);
      }
    };
    // Flexible GMRES on J: the preconditioner is a lagged Schur field split.
    setDefault("ksp_type", "fgmres");
    setDefault("ksp_gmres_restart", "100");
    setDefault("ksp_max_it", "100");
    setDefault("ksp_rtol", "1e-8");
    setDefault("pc_type", "fieldsplit");
    setDefault("pc_fieldsplit_type", "schur");
    setDefault("pc_fieldsplit_schur_fact_type", "full");
    setDefault("pc_fieldsplit_schur_precondition", "selfp");
    // Eliminated fields: cell-local blocks, inverted by their diagonal.
    setDefault("fieldsplit_local_ksp_type", "preonly");
    setDefault("fieldsplit_local_pc_type", "jacobi");
    // Primary fields: sparse factorization of the approximate Schur complement.
    setDefault("fieldsplit_primary_ksp_type", "preonly");
    setDefault("fieldsplit_primary_pc_type", "lu");
#if defined(PETSC_HAVE_MUMPS)
    setDefault("fieldsplit_primary_pc_factor_mat_solver_type", "mumps");
    // Centralized right-hand side: the distributed one (ICNTL(20) = 10, the
    // PETSc default) crashes in MUMPS 5.8 on this Schur complement.
    setDefault("fieldsplit_primary_mat_mumps_icntl_20", "0");
#elif defined(PETSC_HAVE_SUPERLU_DIST)
    setDefault("fieldsplit_primary_pc_factor_mat_solver_type", "superlu_dist");
#endif

    ierr = MatCreateVecs(A, &m_column, PETSC_NULLPTR);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDuplicate(m_column, &m_row);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDuplicate(m_column, &m_initial);
    assert(ierr == PETSC_SUCCESS);

    PetscInt localRows, localColumns, rows, columns;
    ierr = MatGetLocalSize(A, &localRows, &localColumns);
    assert(ierr == PETSC_SUCCESS);
    ierr = MatGetSize(A, &rows, &columns);
    assert(ierr == PETSC_SUCCESS);
    ierr =
      MatCreateShell(comm, localRows, localColumns, rows, columns, this, &m_jacobian);
    assert(ierr == PETSC_SUCCESS);
    ierr = MatShellSetOperation(
      m_jacobian, MATOP_MULT, reinterpret_cast<void (*)(void)>(&Newton::Multiply));
    assert(ierr == PETSC_SUCCESS);

    ierr = SNESCreate(comm, &m_snes);
    assert(ierr == PETSC_SUCCESS);
    ierr = SNESSetOptionsPrefix(m_snes, prefix.c_str());
    assert(ierr == PETSC_SUCCESS);
    ierr = SNESSetFunction(m_snes, PETSC_NULLPTR, &Newton::Residual, this);
    assert(ierr == PETSC_SUCCESS);
    ierr = SNESSetJacobian(m_snes, m_jacobian, A, &Newton::Jacobian, this);
    assert(ierr == PETSC_SUCCESS);
    ierr = SNESSetTolerances(m_snes, m_parameters.absoluteTolerance,
      m_parameters.relativeTolerance, 0,
      static_cast<PetscInt>(m_parameters.maximumIterations), PETSC_DEFAULT);
    assert(ierr == PETSC_SUCCESS);
    ierr = SNESSetFromOptions(m_snes);
    assert(ierr == PETSC_SUCCESS);

    // Index sets of the fields, and of the two groups of the field split.
    std::vector<::IS> kept, eliminated;
    const auto& splits = system.getFieldSplits().getSplits();
    for (size_t k = 0; k < splits.size(); ++k)
    {
      m_fields.push_back(splits[k].is);
      const bool isPrimary =
        std::find(primary.begin(), primary.end(), k) != primary.end();
      (isPrimary ? kept : eliminated).push_back(splits[k].is);
    }
    if (kept.empty() || eliminated.empty())
    {
      Alert::Exception() << "The field split needs kept and eliminated fields"
                         << Alert::Raise;
    }
    ierr =
      ISConcatenate(comm, static_cast<PetscInt>(kept.size()), kept.data(), &m_primary);
    assert(ierr == PETSC_SUCCESS);
    ierr = ISConcatenate(
      comm, static_cast<PetscInt>(eliminated.size()), eliminated.data(), &m_eliminated);
    assert(ierr == PETSC_SUCCESS);
    ::KSP ksp;
    ierr = SNESGetKSP(m_snes, &ksp);
    assert(ierr == PETSC_SUCCESS);
    ::PC pc;
    ierr = KSPGetPC(ksp, &pc);
    assert(ierr == PETSC_SUCCESS);
    const char* type = nullptr;
    ierr = PCGetType(pc, &type);
    assert(ierr == PETSC_SUCCESS);
    if (type && std::strcmp(type, PCFIELDSPLIT) == 0)
    {
      // The first split is the block eliminated by the Schur factorization.
      ierr = PCFieldSplitSetIS(pc, "local", m_eliminated);
      assert(ierr == PETSC_SUCCESS);
      ierr = PCFieldSplitSetIS(pc, "primary", m_primary);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
  }

  Newton::~Newton()
  {
    PetscErrorCode ierr = SNESDestroy(&m_snes);
    assert(ierr == PETSC_SUCCESS);
    ierr = MatDestroy(&m_jacobian);
    assert(ierr == PETSC_SUCCESS);
    for (::Vec* vector : {&m_load, &m_column, &m_row, &m_initial})
    {
      ierr = VecDestroy(vector);
      assert(ierr == PETSC_SUCCESS);
    }
    for (::IS* set : {&m_primary, &m_eliminated})
    {
      ierr = ISDestroy(set);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
  }

  Newton& Newton::setStateUpdate(StateUpdate update)
  {
    m_update = std::move(update);
    return *this;
  }

  Newton& Newton::setStateValidation(StateValidation validation)
  {
    m_validation = std::move(validation);
    return *this;
  }

  Newton& Newton::setCoupling(Coupling coupling)
  {
    m_coupling = std::move(coupling);
    return *this;
  }

  Newton& Newton::setLoad(::Vec load)
  {
    PetscErrorCode ierr;
    if (!m_load)
    {
      ierr = VecDuplicate(m_column, &m_load);
      assert(ierr == PETSC_SUCCESS);
    }
    ierr = VecCopy(load, m_load);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return *this;
  }

  ::Vec Newton::createVector() const
  {
    ::Vec vector;
    PetscErrorCode ierr = VecDuplicate(m_column, &vector);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecZeroEntries(vector);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return vector;
  }

  void Newton::update(::Vec x)
  {
#if PETSC_VERSION_GE(3, 20, 0)
    // The state counter belongs to one vector object: both identify an iterate.
    PetscObjectId id;
    PetscErrorCode ierr = PetscObjectGetId(reinterpret_cast<PetscObject>(x), &id);
    assert(ierr == PETSC_SUCCESS);
    PetscObjectState state;
    ierr = VecGetState(x, &state);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    const auto key = std::make_pair(id, state);
    if (m_synchronized && *m_synchronized == key)
      return;
    m_synchronized = key;
#endif
    if (m_update)
      m_update(x);
    m_admissible = !m_validation || m_validation();
  }

  bool Newton::evaluate(::Vec x, ::Vec f)
  {
    update(x);
    if (!m_admissible)
      return false;
    m_problem.assemble(Variational::AssemblyTarget::RHS);
    // The problem is K dx + R = 0, so its right-hand side is -R.
    PetscErrorCode ierr = VecCopy(m_problem.getLinearSystem().getVector(), f);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecScale(f, -1);
    assert(ierr == PETSC_SUCCESS);
    if (m_load)
    {
      ierr = VecAXPY(f, -1, m_load);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
    return true;
  }

  bool Newton::linearize(::Vec x)
  {
    update(x);
    if (!m_admissible)
      return false;
    m_problem.assemble(Variational::AssemblyTarget::LHS);
    m_factor = m_coupling ? m_coupling(m_column, m_row) : Optional<Real>();
    return true;
  }

  PetscErrorCode Newton::Residual(::SNES snes, ::Vec x, ::Vec f, void* context)
  {
    auto* self = static_cast<Newton*>(context);
    if (!self->evaluate(x, f))
      return SNESSetFunctionDomainError(snes);
    return PETSC_SUCCESS;
  }

  PetscErrorCode Newton::Jacobian(::SNES snes, ::Vec x, ::Mat, ::Mat, void* context)
  {
    auto* self = static_cast<Newton*>(context);
    // Keep the preconditioner while the last solve converged quickly with it.
    ::KSP ksp;
    PetscErrorCode ierr = SNESGetKSP(snes, &ksp);
    if (ierr)
      return ierr;
    PetscInt iterations;
    ierr = KSPGetIterationNumber(ksp, &iterations);
    if (ierr)
      return ierr;
    const bool rebuild = self->m_rebuild ||
      iterations > static_cast<PetscInt>(self->m_parameters.preconditionerIterations);
    // Keep the matrix for jacobianLag iterations (a modified Newton method),
    // and assemble it with every new preconditioner.
    if (rebuild || ++self->m_age >= self->m_parameters.jacobianLag)
    {
      if (!self->linearize(x))
        return SNESSetJacobianDomainError(snes);
      self->m_age = 0;
    }
    self->m_rebuild = false;
    self->m_factorizations += rebuild;
    // SNES sets the reuse flag of the KSP from its preconditioner lag after
    // this callback, so the decision is passed as that lag: -2 rebuilds once,
    // -1 keeps the preconditioner.
    return SNESSetLagPreconditioner(snes, rebuild ? -2 : -1);
  }

  PetscErrorCode Newton::Multiply(::Mat J, ::Vec x, ::Vec y)
  {
    Newton* self;
    PetscErrorCode ierr = MatShellGetContext(J, &self);
    if (ierr)
      return ierr;
    ierr = MatMult(self->m_problem.getLinearSystem().getOperator(), x, y);
    if (ierr || !self->m_factor)
      return ierr;
    PetscScalar projection;
    ierr = VecDot(x, self->m_row, &projection);
    if (ierr)
      return ierr;
    return VecAXPY(y, *self->m_factor * projection, self->m_column);
  }

  bool Newton::solve()
  {
    ::Vec x = m_problem.getLinearSystem().getSolution();
    PetscErrorCode ierr = VecCopy(x, m_initial);
    assert(ierr == PETSC_SUCCESS);
    const auto attempt = [&] {
      m_synchronized.reset();
      ierr = SNESSolve(m_snes, PETSC_NULLPTR, x);
      assert(ierr == PETSC_SUCCESS);
      return getReason() > 0;
    };
    // A linear solve that fails with a kept preconditioner is repeated with a
    // new one, from the initial state.
    const bool kept = !m_rebuild;
    bool converged = attempt();
    if (!converged && kept && getReason() == SNES_DIVERGED_LINEAR_SOLVE)
    {
      ierr = VecCopy(m_initial, x);
      assert(ierr == PETSC_SUCCESS);
      m_rebuild = true;
      converged = attempt();
    }
    if (!converged)
    {
      ierr = VecCopy(m_initial, x);
      assert(ierr == PETSC_SUCCESS);
      m_rebuild = true;
    }
    (void)ierr;
    m_synchronized.reset();
    update(x);
    return converged;
  }

  PetscInt Newton::getIterations() const
  {
    PetscInt iterations;
    const PetscErrorCode ierr = SNESGetIterationNumber(m_snes, &iterations);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return iterations;
  }

  PetscInt Newton::getLinearIterations() const
  {
    PetscInt iterations;
    const PetscErrorCode ierr = SNESGetLinearSolveIterations(m_snes, &iterations);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return iterations;
  }

  Real Newton::getResidualNorm() const
  {
    PetscReal norm;
    const PetscErrorCode ierr = SNESGetFunctionNorm(m_snes, &norm);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return norm;
  }

  SNESConvergedReason Newton::getReason() const
  {
    SNESConvergedReason reason;
    const PetscErrorCode ierr = SNESGetConvergedReason(m_snes, &reason);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    return reason;
  }

  std::vector<Newton::TaylorRemainder> Newton::testTaylor(
    ::Vec direction, const std::vector<Real>& sizes)
  {
    ::Vec x = m_problem.getLinearSystem().getSolution();
    ::Vec trial = createVector(), reference = createVector(), value = createVector(),
          action = createVector();
    m_synchronized.reset();
    if (!evaluate(x, reference) || !linearize(x))
    {
      Alert::Exception() << "The Taylor test needs an admissible state" << Alert::Raise;
    }
    PetscErrorCode ierr = MatMult(m_jacobian, direction, action);
    assert(ierr == PETSC_SUCCESS);
    std::vector<TaylorRemainder> rows;
    for (const Real size : sizes)
    {
      ierr = VecWAXPY(trial, size, direction, x);
      assert(ierr == PETSC_SUCCESS);
      if (!evaluate(trial, value))
      {
        Alert::Exception() << "Inadmissible Taylor increment " << size << Alert::Raise;
      }
      TaylorRemainder row;
      row.size = size;
      ierr = VecAXPY(value, -1, reference);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(value, NORM_2, &row.zeroth);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAXPY(value, -size, action);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(value, NORM_2, &row.first);
      assert(ierr == PETSC_SUCCESS);
      for (const ::IS field : m_fields)
      {
        ::Vec block;
        ierr = VecGetSubVector(value, field, &block);
        assert(ierr == PETSC_SUCCESS);
        PetscReal norm;
        ierr = VecNorm(block, NORM_2, &norm);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecRestoreSubVector(value, field, &block);
        assert(ierr == PETSC_SUCCESS);
        row.fields.push_back(norm);
      }
      rows.push_back(row);
    }
    for (::Vec* vector : {&trial, &reference, &value, &action})
    {
      ierr = VecDestroy(vector);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
    m_synchronized.reset();
    update(x);
    return rows;
  }
}

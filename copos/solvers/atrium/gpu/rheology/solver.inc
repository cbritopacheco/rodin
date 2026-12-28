// The linear system of a step, shared by the flow programs of the atrium on a
// device: the solver and its preconditioner, and the choice between the fused
// and the generic assembly. Included verbatim after the anonymous namespace of
// the drivers, after rheology/fused.inc and fsi/wallblock.inc.

/**
 * @brief solver=schur: the solver of Copos/Run/SchurSolver.h with an upper
 *        factorisation and the velocity block of fsi/wallblock.inc.
 *
 * The key is a choice of the run, and PETSC_OPTIONS often carries the method of
 * another one: -ksp_type and -pc_type are replaced, and the program says so,
 * unless -pc_type is fieldsplit. The other options that are already set stand.
 */
inline void setSchurOptions()
{
  std::string preconditioner;
  Copos::Run::readOption("-pc_type", preconditioner);
  if (preconditioner != PCFIELDSPLIT)
  {
    for (const std::string option : {"-pc_type", "-ksp_type"})
    {
      std::string value;
      if (!Copos::Run::readOption(option, value))
        continue;
      std::cout << "[solver] solver=schur replaces " << option << " " << value
                << std::endl;
      Copos::Run::checkPETSc(PetscOptionsClearValue(PETSC_NULLPTR, option.c_str()));
    }
  }
  Copos::Run::checkPETSc(PCRegister("wall", createWallBlock));
  Copos::Run::setSchurSolver("",
    {.velocity = "u", .pressure = "p", .factorization = "upper", .velocityPC = "wall"});
  // The smoother of the multigrid of the pressure. The convection of a filling
  // atrium gives its matrix complex eigenvalues (1.0 + 0.8i), and Chebyshev, the
  // default, diverges on them: FGMRES went from 20 to 900 iterations. Two
  // iterations of GMRES never increase the residual.
  const std::string smoother = "-fieldsplit_p_mg_levels_";
  Copos::Run::setDefaultOption(smoother + "ksp_type", "gmres");
  Copos::Run::setDefaultOption(smoother + "ksp_max_it", "2");
  Copos::Run::setDefaultOption(smoother + "pc_type", "jacobi");
  Copos::Run::setDefaultOption("-ksp_gmres_restart", "100");
}

/**
 * @brief Relative tolerance with solver=schur, unless the run gives one.
 *
 * FGMRES tests the residual as it is and BiCGStab the preconditioned one. The
 * rows of a stiff wall dominate the first: at 1e-8 the flow rates carried an
 * error a hundred times that of Jacobi at 1e-8, and at 1e-10 the same one.
 */
constexpr Rodin::Real schurTolerance = 1e-10;

/**
 * @brief Decides at each step whether the preconditioner of the flow is kept.
 *
 * It is set up again every pc_lag steps, when the valve switches (the
 * impedance of the mitral plane changes the matrix) and after a solve that
 * needed more than growth times the iterations of the one that followed the
 * last set-up.
 */
class KeptPreconditioner
{
  public:
    /// Steps between two set-ups with solver=schur, unless pc_lag is given.
    static constexpr size_t schurLag = 50;

    /// @param lag Most steps between two set-ups; 1 never keeps it.
    explicit KeptPreconditioner(size_t lag)
      : m_lag(lag)
    {}

    /// @brief Before the solve of a step. @param valveOpen State of the valve.
    void prepare(::KSP ksp, bool valveOpen)
    {
      if (m_lag <= 1)
        return;
      m_kept = m_age > 0 && m_age < m_lag && valveOpen == m_valveOpen && !m_stale;
      if (!m_kept)
        m_age = 0;
      ++m_age;
      m_valveOpen = valveOpen;
      reuse(ksp, m_kept);
    }

    /// @brief After a solve. @param iterations Those that it took.
    void record(PetscInt iterations)
    {
      if (!m_kept)
        m_fresh = iterations;
      m_stale = static_cast<Rodin::Real>(iterations) >
        growth * static_cast<Rodin::Real>(std::max<PetscInt>(m_fresh, minimum));
    }

    /// @brief After a solve that failed: asks for a set-up now.
    /// @return Whether the preconditioner was an old one, so that the solve is
    ///         worth doing again.
    bool renew(::KSP ksp)
    {
      if (!m_kept)
        return false;
      m_kept = false;
      m_age = 1;
      reuse(ksp, false);
      return true;
    }

  private:
    /// Growth of the iterations that asks for a new set-up.
    static constexpr Rodin::Real growth = 1.5;
    /// Below this many iterations a growth is not worth a set-up.
    static constexpr PetscInt minimum = 10;

    static void reuse(::KSP ksp, bool kept)
    {
      PetscCallAbort(
        PETSC_COMM_SELF, KSPSetReusePreconditioner(ksp, kept ? PETSC_TRUE : PETSC_FALSE));
    }

    size_t m_lag;
    size_t m_age = 0;
    PetscInt m_fresh = 0;
    bool m_kept = false;
    bool m_stale = false;
    bool m_valveOpen = true;
};

/**
 * @brief The linear solver of the flow: BiCGStab(4) with Jacobi unless the
 *        PETSc options say otherwise, from the guess in the solution vector.
 * @param solver Solver of the flow problem.
 * @param tolerance Relative tolerance. @param iterations Most iterations.
 */
template <class Solver>
void configureSolver(Solver& solver, Rodin::Real tolerance, size_t iterations)
{
  solver.setType(KSPBCGSL);
  // No divergence tolerance: PETSc tests the intermediate residuals of the
  // BiCG part of BiCGStab(l), which spike by many orders of magnitude in
  // solves that converge.
  solver.setTolerances(
    tolerance, Rodin::Real(1e-50), Rodin::Real(1e30), static_cast<PetscInt>(iterations));
  {
    ::PC pc;
    // BiCGStab(4) unless the options choose a method or its degree.
    char type[64] = "";
    PetscBool typed = PETSC_FALSE, given = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsGetString(
        PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_type", type, sizeof(type), &typed));
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_bcgsl_ell", &given));
    if (!given && (!typed || std::string(type) == KSPBCGSL))
    {
      PetscCallAbort(
        PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_bcgsl_ell", "4"));
    }
    PetscCallAbort(PETSC_COMM_SELF, KSPGetPC(solver.getHandle(), &pc));
    PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, PCJACOBI));
    // Each step starts from the guess the driver leaves in the solution.
    PetscCallAbort(
      PETSC_COMM_SELF, KSPSetInitialGuessNonzero(solver.getHandle(), PETSC_TRUE));
  }
}

/**
 * @brief Solves the flow problem; a solve that breaks down is done again with
 *        GMRES from a zero guess, with as many vectors as a GiB takes (100 at
 *        most). One that failed with a kept preconditioner first tries a new one.
 *        The preconditioner of solver=schur is not a fixed operator, so there the
 *        method stays FGMRES.
 * @param kept The preconditioner policy, prepared for this step.
 * @param fallbacks Counts the solves done again.
 * @return The reason of the last solve and its iterations.
 */
template <class Problem, class Solver>
std::pair<KSPConvergedReason, PetscInt> solveFlow(
  Problem& flow, Solver& solver, KeptPreconditioner& kept, size_t step, size_t& fallbacks)
{
  flow.solve(solver);
  PetscInt iterations = 0;
  KSPConvergedReason reason;
  PetscCallAbort(PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
  if (reason < 0 && kept.renew(solver.getHandle()))
  {
    PetscCallAbort(PETSC_COMM_SELF, VecSet(flow.getLinearSystem().getSolution(), 0));
    flow.solve(solver);
    PetscCallAbort(PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
  }
  if (reason < 0)
  {
    // BiCGStab(l) can break down: one more attempt, GMRES from a zero guess.
    char type[64] = "";
    PetscBool given = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsGetString(
        PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_type", type, sizeof(type), &given));
    std::cerr << "Step " << step << ": " << KSPConvergedReasons[reason]
              << ", solving again with GMRES" << std::endl;
    const ::KSPType method =
      std::string(type) == KSPFGMRES ? KSPFGMRES : KSPGMRES;
    PetscCallAbort(
      PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", method));
    PetscBool restart = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_gmres_restart", &restart));
    if (!restart)
    {
      // GMRES(m) keeps m vectors of the system. On a fine mesh the 100 of
      // GMRES(100) are several GB, which the device does not give: the solve
      // that follows a breakdown would abort the run where the first one only
      // failed. At most a GiB of them, and never fewer than ten.
      PetscInt unknowns = 0;
      PetscCallAbort(
        PETSC_COMM_SELF, VecGetSize(flow.getLinearSystem().getSolution(), &unknowns));
      const double vector = static_cast<double>(unknowns) * sizeof(PetscScalar);
      const auto vectors = static_cast<int>(std::min(
        100.0, std::max(10.0, std::floor(1073741824.0 / std::max(vector, 1.0)))));
      PetscCallAbort(PETSC_COMM_SELF,
        PetscOptionsSetValue(
          PETSC_NULLPTR, "-ksp_gmres_restart", std::to_string(vectors).c_str()));
    }
    PetscCallAbort(PETSC_COMM_SELF, VecSet(flow.getLinearSystem().getSolution(), 0));
    solver.setType(method);
    flow.solve(solver);
    solver.setType(KSPBCGSL);
    if (given)
    {
      PetscCallAbort(
        PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", type));
    }
    else
    {
      PetscCallAbort(PETSC_COMM_SELF, PetscOptionsClearValue(PETSC_NULLPTR, "-ksp_type"));
    }
    PetscCallAbort(PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
    ++fallbacks;
  }
  PetscCallAbort(PETSC_COMM_SELF, KSPGetIterationNumber(solver.getHandle(), &iterations));
  kept.record(iterations);
  return {reason, iterations};
}

/**
 * @brief Assembles the flow problem of a step: with the fused assembly of
 *        rheology/fused.inc or, if fused is empty, the generic way
 *        (assembleFlow()). A matrix that is not of the sequential Kokkos type,
 *        or an entry out of its pattern, empties fused.
 * @param first Whether this is the first assembly of the run.
 * @param check Whether to compare the fused system with the generic one.
 * @param prepare Sizes the system, of type and size those of the problem.
 * @param generic Assembles the generic way.
 * @param fields Fields read by the fused assembly. @param pressure p^n, the guess.
 */
template <class Problem, class Prepare, class Generic>
void assembleStep(Problem& flow, std::optional<FusedFlow>& fused, bool first, bool check,
  Prepare&& prepare, Generic&& generic, const FusedFields& fields,
  const RealView& pressure, const FlowCoefficients& k)
{
  auto& system = flow.getLinearSystem();
  // The generic assembly has no moving mesh: a moving wall cannot fall back.
  const auto noFallback = [&](const char* why) {
    if (fused && fused->moving)
    {
      std::cerr << "wall=membrane needs the fused assembly, but " << why << std::endl;
      std::exit(EXIT_FAILURE);
    }
  };
  if (first && fused)
  {
    prepare();
    if (fusable(system.getOperator()))
      setFusedPattern(*fused, system.getOperator());
    else
    {
      noFallback("the matrix is not of type " MATSEQAIJKOKKOS);
      std::cout << "[assembly] the matrix is not of type " << MATSEQAIJKOKKOS
                << ": generic assembly" << std::endl;
      fused.reset();
    }
  }
  if (!fused)
  {
    generic();
    return;
  }
  std::optional<std::pair<RealView, RealView>> reference;
  if (check)
  {
    generic();
    reference = copySystem(system.getOperator(), system.getVector());
  }
  if (!assembleFused(*fused, system.getOperator(), system.getVector(),
        system.getSolution(), fields, pressure, k))
  {
    noFallback("an entry of the fused assembly is not in the pattern of the matrix");
    std::cerr << "An entry of the fused assembly is not in the pattern of the matrix; "
              << "the generic assembly takes over." << std::endl;
    fused.reset();
    generic();
    return;
  }
  if (reference)
  {
    compareSystems(system.getOperator(), system.getVector(), reference->first,
      reference->second, fused->nodes);
  }
}

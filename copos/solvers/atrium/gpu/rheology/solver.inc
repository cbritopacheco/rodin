// The linear system of a step, shared by the flow programs of the atrium on a
// device: the solver and its preconditioner, and the choice between the fused
// and the generic assembly (FlowSolver). Included verbatim after the anonymous namespace
// of the drivers, after rheology/run.inc, rheology/fused.inc and fsi/wallblock.inc.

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

    /// @return Most steps between two set-ups.
    size_t getLag() const
    {
      return m_lag;
    }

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
 * @brief The linear system of the flow along a run: it assembles and solves each step.
 *
 * The solver starts from the guess that the driver gives, and the sparsity pattern is the
 * same at every step.
 *
 * @tparam Problem Problem of the velocity and the pressure. @tparam Trial Velocity.
 * @tparam PressureTrial Pressure. @tparam PressureTest Its test function.
 */
template <class Problem, class Trial, class PressureTrial, class PressureTest>
class FlowSolver
{
  public:
    /**
     * @brief Sets the solver that the settings choose.
     * @param flow Problem. @param u Velocity. @param p Pressure.
     * @param q Test function of the pressure. @param P Settings of the run.
     */
    FlowSolver(
      Problem& flow, Trial& u, PressureTrial& p, PressureTest& q, const RunParameters& P)
      : m_flow(flow),
        m_u(u),
        m_p(p),
        m_q(q),
        m_checkAssembly(P.checkAssembly),
        m_solver(prepareOptions(flow, P.schur)),
        m_kept(P.preconditionerLag > 0 ? P.preconditionerLag
            : P.schur                  ? KeptPreconditioner::schurLag
                                       : 1)
    {
      const Real tolerance = P.tolerance > 0 ? P.tolerance
        : P.schur                            ? schurTolerance
                                             : jacobiTolerance;
      configureSolver(m_solver, tolerance, P.maxIterations);
      std::cout << "[solver] " << (P.schur ? "schur" : "jacobi") << ", tolerance "
                << tolerance << ", pc_lag " << m_kept.getLag() << std::endl;
    }

    /**
     * @brief Assembles a step: with the fused assembly of rheology/fused.inc or, if fused
     *        is empty, the generic way.
     *
     * A matrix that is not of the sequential Kokkos type, or an entry out of its pattern,
     * empties fused.
     *
     * @param step Number of the step.
     * @param fused Fused assembly. @param generic Assembles the generic way.
     * @param fields Fields that the fused assembly reads. @param pressure p^n.
     * @param k Scalars of the step.
     */
    template <class Generic>
    void assemble(size_t step, std::optional<FusedFlow>& fused, const Generic& generic,
      const FusedFields& fields, const RealView& pressure, const FlowCoefficients& k)
    {
      auto& system = m_flow.getLinearSystem();
      // The guess of the solver: u* and p^n.
      copy(fields.advecting, m_u.getSolution().getData());
      copy(pressure, m_p.getSolution().getData());
      if (m_first && fused)
      {
        // Few terms: only the vectors, the type and the size of the matrix.
        m_flow = Rodin::Variational::BoundaryIntegral(m_p, m_q).over(mitral);
        m_flow.assemble();
        if (fusable(system.getOperator()))
          setFusedPattern(*fused, system.getOperator());
        else
          leaveFused(fused, "the matrix is not of type " MATSEQAIJKOKKOS);
      }
      std::optional<std::pair<RealView, RealView>> reference;
      if (!fused || step == m_checkAssembly)
        generic();
      if (fused && step == m_checkAssembly)
        reference = copySystem(system.getOperator(), system.getVector());
      if (fused &&
        !assembleFused(*fused, system.getOperator(), system.getVector(),
          system.getSolution(), fields, pressure, k))
      {
        leaveFused(fused, "an entry is not in the pattern of the matrix");
        generic();
      }
      else if (reference)
      {
        compareSystems(system.getOperator(), system.getVector(), reference->first,
          reference->second, fused->nodes);
      }
      if (m_first)
        m_flow.setFieldSplits(); // Splits u and p for -pc_type fieldsplit.
      m_first = false;
    }

    /**
     * @brief Solves a step. A solve that fails stops the program.
     * @param step Number of the step. @param valveOpen State of the mitral valve.
     * @param[out] velocity u^{n+1}. @param[out] pressure p^{n+1}.
     * @return Iterations.
     */
    PetscInt solve(
      size_t step, bool valveOpen, const RealView& velocity, const RealView& pressure)
    {
      m_kept.prepare(m_solver.getHandle(), valveOpen);
      const auto [reason, iterations] =
        solveFlow(m_flow, m_solver, m_kept, step, m_fallbacks);
      if (reason < 0)
      {
        throw std::runtime_error("The linear solver failed at step " +
          std::to_string(step) + ": " + KSPConvergedReasons[reason] + " after " +
          std::to_string(iterations) + " iterations.");
      }
      copy(m_u.getSolution().getData(), velocity);
      copy(m_p.getSolution().getData(), pressure);
      return iterations;
    }

    /// @return Handle of PETSc.
    ::KSP getHandle()
    {
      return m_solver.getHandle();
    }

    /// @return Solves done again with GMRES.
    size_t getFallbacks() const
    {
      return m_fallbacks;
    }

  private:
    static constexpr Rodin::Real jacobiTolerance = 1e-8;

    /// @brief Sets the options of solver=schur, which the solver reads when it starts.
    static Problem& prepareOptions(Problem& flow, bool schur)
    {
      if (schur)
        setSchurOptions();
      return flow;
    }

    /// @brief Goes on with the generic assembly. It has no moving mesh: a moving wall
    ///        stops the program.
    static void leaveFused(std::optional<FusedFlow>& fused, const std::string& why)
    {
      if (fused->moving)
      {
        throw std::runtime_error(
          "wall=membrane needs the fused assembly, but " + why + ".");
      }
      std::cerr << "[assembly] " << why << ": generic assembly" << std::endl;
      fused.reset();
    }

    Problem& m_flow;
    Trial& m_u;
    PressureTrial& m_p;
    PressureTest& m_q;
    size_t m_checkAssembly;
    Rodin::PETSc::Solver::KSP m_solver;
    KeptPreconditioner m_kept;
    size_t m_fallbacks = 0;
    bool m_first = true;
};

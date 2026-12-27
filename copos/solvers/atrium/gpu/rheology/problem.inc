// The flow problem of AtriumRheology.cpp, shared with AtriumThrombosis.cpp:
// the stress of the weak form, the checkpoint, the linear solver and the
// variational problem of a step. Included verbatim after the anonymous
// namespace of the drivers (NVCC wants StressEntry at namespace scope), after
// rheology/flow.inc.

/**
   * @brief Entry (i, k) of E - eta_d grad u^n at a point: E from the vertex
   *        values of its row i, grad u^n that of the cell.
   */
template <class VectorField, class ScalarField>
struct StressEntry
{
    VectorField row; ///< Row i of E.
    ScalarField etaD; ///< eta_d.
    VectorField old; ///< u^n.
    ::Rodin::Index i, k;

    KOKKOS_INLINE_FUNCTION Real operator()(
      const ::Rodin::Kokkos::View<::Rodin::Geometry::Point>& point) const
    {
      return row.getValue(point)(k) -
        etaD.getValue(point) * old.u.interpolateJacobian(point)(i, k);
    }
};

/**
 * @brief The first eight bytes of the files that a run reads back: the kind of
 *        file and the numbering of its vertices.
 *
 * A run numbers the vertices and the cells of its mesh along a Morton curve, so
 * that those near in space are near in memory. A file holds them as the run that
 * wrote it did: 1 as in the mesh file, 2 along the curve. The run that reads it
 * takes its numbering, and so do the files that it writes.
 */
struct Signature
{
    /// @brief The bytes of a file. @param kind Seven letters.
    static std::string of(const std::string& kind, bool renumbered)
    {
      return kind + (renumbered ? '2' : '1');
    }

    /// @brief Whether the stream starts with the bytes of such a file.
    static bool check(std::ifstream& f, const std::string& kind, bool renumbered)
    {
      std::string bytes(kind.size() + 1, ' ');
      f.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
      return f && bytes == of(kind, renumbered);
    }

    /// @brief Numbering of a file. @param otherwise That of a run with no such
    ///        file, or with one that is of another kind.
    static bool numbering(
      const std::string& path, const std::string& kind, bool otherwise)
    {
      for (const bool renumbered : {false, true})
      {
        std::ifstream f(path, std::ios::binary);
        if (check(f, kind, renumbered))
          return renumbered;
      }
      return otherwise;
    }
};

/// @brief Writes and reads the checkpoint of a run (see the file header).
struct Checkpoint
{
    static constexpr const char* kind = "ATRCKPT";

    template <class T>
    static void put(std::ofstream& f, const T& x)
    {
      static_assert(std::is_trivially_copyable_v<T>);
      f.write(reinterpret_cast<const char*>(&x), sizeof(T));
    }

    template <class T>
    static void get(std::ifstream& f, T& x)
    {
      static_assert(std::is_trivially_copyable_v<T>);
      f.read(reinterpret_cast<char*>(&x), sizeof(T));
    }

    static void putVector(std::ofstream& f, const Real* x, std::uint64_t n)
    {
      put(f, n);
      f.write(
        reinterpret_cast<const char*>(x), static_cast<std::streamsize>(n * sizeof(Real)));
    }

    /// @brief Reads a block of whole multiples of n values, at most @p blocks.
    static bool getBlocks(std::ifstream& f, Rodin::Math::Vector<Real>& x,
      std::uint64_t n, std::uint64_t blocks)
    {
      std::uint64_t m = 0;
      get(f, m);
      if (!f || m % n != 0 || m > blocks * n)
        return false;
      x.resize(static_cast<Eigen::Index>(m));
      f.read(reinterpret_cast<char*>(x.data()),
        static_cast<std::streamsize>(m * sizeof(Real)));
      return static_cast<bool>(f);
    }

    static bool getVector(std::ifstream& f, Real* x, std::uint64_t n)
    {
      std::uint64_t m = 0;
      get(f, m);
      if (m != n)
        return false;
      f.read(reinterpret_cast<char*>(x), static_cast<std::streamsize>(n * sizeof(Real)));
      return static_cast<bool>(f);
    }
};

/// @brief File of a stored cycle (cycle_out, cycle): the vertex and snapshot
///        counts, the period, whether the wall moved, then the TAWSS, the
///        mean wall shear rate and the snapshots of the velocity.
struct Cycle
{
    static constexpr const char* kind = "ATRCYCL";
};

/**
 * @brief solver=schur: the solver of Copos/Run/SchurSolver.h with an upper
 *        factorisation.
 *
 * The key is a choice of the run, and PETSC_OPTIONS often carries the method of
 * another one: -ksp_type and -pc_type are replaced, and the program says so,
 * unless -pc_type is fieldsplit. The other options that are already set stand.
 *
 * @param velocity Preconditioner of the velocity block: jacobi, or wall
 *        (fsi/wallblock.inc) with a moving wall.
 */
inline void setSchurOptions(const char* velocity)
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
      std::cout << "[solver] solver=schur replaces " << option << " " << value << std::endl;
      Copos::Run::checkPETSc(PetscOptionsClearValue(PETSC_NULLPTR, option.c_str()));
    }
  }
  Copos::Run::setSchurSolver("",
    {.velocity = "u", .pressure = "p", .factorization = "upper", .velocityPC = velocity});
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
    PetscCallAbort(
      PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", KSPGMRES));
    PetscBool restart = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsHasName(
        PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_gmres_restart", &restart));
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
      const auto vectors = static_cast<int>(
        std::min(100.0, std::max(10.0, std::floor(1073741824.0 / std::max(vector, 1.0)))));
      PetscCallAbort(PETSC_COMM_SELF,
        PetscOptionsSetValue(
          PETSC_NULLPTR, "-ksp_gmres_restart", std::to_string(vectors).c_str()));
    }
    PetscCallAbort(PETSC_COMM_SELF, VecSet(flow.getLinearSystem().getSolution(), 0));
    solver.setType(KSPGMRES);
    flow.solve(solver);
    solver.setType(KSPBCGSL);
    if (given)
    {
      PetscCallAbort(
        PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", type));
    }
    else
    {
      PetscCallAbort(
        PETSC_COMM_SELF, PetscOptionsClearValue(PETSC_NULLPTR, "-ksp_type"));
    }
    PetscCallAbort(
      PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
    ++fallbacks;
  }
  PetscCallAbort(
    PETSC_COMM_SELF, KSPGetIterationNumber(solver.getHandle(), &iterations));
  kept.record(iterations);
  return {reason, iterations};
}


/**
 * @brief Sets and assembles the problem of step 4 (file header of
 *        AtriumRheology.cpp) for (u^{n+1}, p^{n+1}).
 *
 * The grid functions are read where they are, on the device: u* (advecting),
 * the history of the time derivative (past), u^n (velocity), the rows of the
 * explicit stress E, the implicit viscosity and eta_d (increment).
 */
template <class Problem, class Trial, class PressureTrial, class Test, class PressureTest,
  class VectorField, class ScalarField, class Normal>
void assembleFlow(Problem& flow, Trial& u, PressureTrial& p, Test& v, PressureTest& q,
  VectorField& advecting, VectorField& past, VectorField& velocity, VectorField& extra0,
  VectorField& extra1, VectorField& extra2, ScalarField& viscosity, ScalarField& increment,
  const Normal& normal, const FlowCoefficients& k)
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using PointView = ::Rodin::Kokkos::View<::Rodin::Geometry::Point>;
  const VectorFunction axis0{Real(1), Real(0), Real(0)};
  const VectorFunction axis1{Real(0), Real(1), Real(0)};
  const VectorFunction axis2{Real(0), Real(0), Real(1)};
  const Real rho = k.rho;
  // Step 4. tau by cell, from u*, the viscosity and the cell volume
  // |det J|/6 of a tetrahedron.
  using VectorView =
    ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(velocity)>>;
  using ScalarView =
    ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(viscosity)>>;
  const VectorView w(advecting);
  const VectorView old(velocity);
  const VectorView row0(extra0);
  const VectorView row1(extra1);
  const VectorView row2(extra2);
  const ScalarView eta(viscosity);
  const ScalarView etaD(increment);
  RealFunction tau(KOKKOS_LAMBDA(const PointView& point)->Real {
    const auto wp = w.getValue(point);
    Real speed2 = 0;
    for (Index i = 0; i < 3; ++i)
      speed2 += wp(i) * wp(i);
    const Real hk = ::Kokkos::cbrt(point.getDistortion() / 6);
    const Real b2 = 4 * speed2 / (hk * hk);
    const Real c = 4 * eta.getValue(point) / (rho * hk * hk);
    return 1 / ::Kokkos::sqrt(b2 + c * c);
  });
  RealFunction pressureTau(KOKKOS_LAMBDA(const PointView& point)->Real {
    const auto wp = w.getValue(point);
    Real speed2 = 0;
    for (Index i = 0; i < 3; ++i)
      speed2 += wp(i) * wp(i);
    const Real hk = ::Kokkos::cbrt(point.getDistortion() / 6);
    const Real b2 = 4 * speed2 / (hk * hk);
    const Real c = 4 * eta.getValue(point) / (rho * hk * hk);
    return 1 / (rho * ::Kokkos::sqrt(b2 + c * c));
  });
  // div E, constant by cell: the force of the residual of the subscales.
  VectorFunction force(
    KOKKOS_LAMBDA(const PointView& point)->Real {
      return row0.u.interpolateDivergence(point);
    },
    KOKKOS_LAMBDA(const PointView& point)->Real {
      return row1.u.interpolateDivergence(point);
    },
    KOKKOS_LAMBDA(const PointView& point)->Real {
      return row2.u.interpolateDivergence(point);
    });
  // Column k of E - eta_d grad u^n, with the cell gradient of u^n.
  using Entry = StressEntry<VectorView, ScalarView>;
  VectorFunction column0(Entry{row0, etaD, old, 0, 0}, Entry{row1, etaD, old, 1, 0},
    Entry{row2, etaD, old, 2, 0});
  VectorFunction column1(Entry{row0, etaD, old, 0, 1}, Entry{row1, etaD, old, 1, 1},
    Entry{row2, etaD, old, 2, 1});
  VectorFunction column2(Entry{row0, etaD, old, 0, 2}, Entry{row1, etaD, old, 1, 2},
    Entry{row2, etaD, old, 2, 2});

  // Galerkin terms, openings and history; then the two diagonal terms of
  // the stabilisation and the two that complete the residual; then the
  // terms of the explicit stress, which each fluid assembles or not.
  const auto galerkin = (k.rho / k.dtEff) * Integral(u, v) +
    (0.5 * k.rho) * Integral(Dot(Mult(Jacobian(u), advecting), v)) -
    (0.5 * k.rho) * Integral(Dot(u, Mult(Jacobian(v), advecting))) +
    Integral(Mult(viscosity, Jacobian(u)), Jacobian(v)) - Integral(p, Div(v)) +
    Integral(Div(u), q) +
    k.pIn * BoundaryIntegral(normal, v).over(veins[0], veins[1], veins[2], veins[3]) +
    k.pOut * BoundaryIntegral(normal, v).over(mitral) +
    k.inletImpedance *
      BoundaryIntegral(u, v).over(veins[0], veins[1], veins[2], veins[3]) +
    k.mitralImpedance * BoundaryIntegral(Dot(normal, u), Dot(normal, v)).over(mitral) -
    (k.rho / k.dtEff) * Integral(past, v);
  const auto diagonal = k.rho *
      Integral(
        Dot(Mult(tau, Mult(Jacobian(u), advecting)), Mult(Jacobian(v), advecting))) +
    Integral(Dot(Mult(pressureTau, Grad(p)), Grad(q)));
  const auto cross = Integral(Dot(Mult(tau, Grad(p)), Mult(Jacobian(v), advecting))) +
    Integral(Dot(Mult(tau, Mult(Jacobian(u), advecting)), Grad(q)));
  const auto stressResidual =
    Integral(Dot(Mult(tau, force), Mult(Jacobian(v), advecting))) +
    Integral(Dot(Mult(pressureTau, force), Grad(q)));
  const auto stressWeak = Integral(Dot(column0, Mult(Jacobian(v), axis0))) +
    Integral(Dot(column1, Mult(Jacobian(v), axis1))) +
    Integral(Dot(column2, Mult(Jacobian(v), axis2)));
  const auto noSlip = DirichletBC(u, Zero(3)).on(wall);
  if (k.membrane)
  {
    // Moving wall: this assembly only leaves the pattern of the matrix, which
    // the fused one fills. The wall term couples the three components of the
    // velocity between the vertices of a wall face, as the membrane does.
    flow = galerkin + diagonal + cross - Integral(force, v) - stressResidual +
      BoundaryIntegral(Dot(normal, u), Dot(normal, v)).over(wall);
  }
  else if (k.fluid == Fluid::Newtonian)
  {
    if (k.residual)
      flow = galerkin + diagonal + cross + noSlip;
    else
      flow = galerkin + diagonal + noSlip;
  }
  else if (isElastic(k.fluid))
  {
    // E enters as int E : grad v, the adjoint of the vertex gradient.
    if (k.residual)
      flow = galerkin + diagonal + cross + stressWeak - stressResidual + noSlip;
    else
      flow = galerkin + diagonal + stressWeak + noSlip;
  }
  else
  {
    // CY: E enters as int div E . v.
    if (k.residual)
      flow =
        galerkin + diagonal + cross - Integral(force, v) - stressResidual + noSlip;
    else
      flow = galerkin + diagonal - Integral(force, v) + noSlip;
  }

  flow.assemble();
}

/**
 * @brief Assembles the flow problem of a step: the generic way (assembleFlow())
 *        on the first step, which leaves the pattern of the matrix, and with
 *        the fused assembly of rheology/fused.inc on the next ones, unless
 *        fused is empty. A matrix that is not of the sequential Kokkos type,
 *        or an entry out of its pattern, empties fused.
 * @param first Whether this is the first assembly of the run.
 * @param check Whether to compare the fused system with the generic one.
 * @param generic Assembles the generic way.
 * @param fields Fields read by the fused assembly. @param pressure p^n, the guess.
 */
template <class Problem, class Generic>
void assembleStep(Problem& flow, std::optional<FusedFlow>& fused, bool first, bool check,
  Generic&& generic, const FusedFields& fields, const RealView& pressure,
  const FlowCoefficients& k)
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
  if (first || !fused)
  {
    generic();
    if (first && fused && !fusable(system.getOperator()))
    {
      noFallback("the matrix is not of type " MATSEQAIJKOKKOS);
      std::cout << "[assembly] the matrix is not of type " << MATSEQAIJKOKKOS
                << ": generic assembly" << std::endl;
      fused.reset();
    }
    // A moving wall is only in the fused assembly, from the first step on.
    if (!(fused && fused->moving))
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

// The flow problem of AtriumRheology.cpp, shared with AtriumThrombosis.cpp:
// the stress of the weak form, the checkpoint and the variational problem of a
// step. Included verbatim after the anonymous namespace of the drivers (NVCC
// wants StressEntry at namespace scope), after rheology/blood.inc and fused.inc.

#include "solver.inc"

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

    /// @brief Finds an optional block of the file by its tag of four letters.
    /// @return Whether the next block is that one; else the file stays before it.
    static bool findBlock(std::ifstream& f, const std::string& tag)
    {
      const auto position = f.tellg();
      std::string found(tag.size(), ' ');
      if (f.read(found.data(), static_cast<std::streamsize>(found.size())) && found == tag)
        return true;
      f.clear();
      f.seekg(position);
      return false;
    }

    /// @brief Reads a block of values into a view of the device of the same size.
    static bool getView(std::ifstream& f, const RealView& view)
    {
      Rodin::Math::Vector<Real> x(view.extent(0));
      if (!getVector(f, x.data(), view.extent(0)))
        return false;
      toDevice(x.data(), view);
      return true;
    }

    /// @brief Writes the values of a view of the device.
    static void putView(std::ofstream& f, const RealView& view)
    {
      putVector(f, toHost(view).data(), view.extent(0));
    }

    /**
     * @brief Writes the state of a run, in a file that replaces the last one when it is
     *        complete.
     * @param path File. @param renumbered Numbering of the mesh.
     * @param step Step of the state. @param dt Time step.
     * @param velocity u^n. @param d Vertex data, with u^{n-1}, psi and n.
     * @param circulation The ventricle.
     * @param others Writes the blocks that only one program has.
     */
    template <class Others>
    static void write(const std::string& path, bool renumbered, size_t step, Real dt,
      const FlowParameters& P, const RealView& velocity, const FlowData& d,
      Circulation& circulation, const Others& others)
    {
      {
        std::ofstream f(path + ".tmp", std::ios::binary);
        f << Signature::of(kind, renumbered);
        put(f, static_cast<std::uint64_t>(d.nodes));
        put(f, static_cast<std::uint64_t>(step));
        put(f, static_cast<std::int32_t>(P.fluid));
        put(f, dt);
        put(f, circulation.getAtrialPressure());
        for (const RealView& field : {velocity, d.previous, d.psi, d.size})
          putView(f, field);
        const Ventricle& ventricle = circulation.getVentricle();
        const auto& history = ventricle.getHistory();
        put(f, ventricle.getState());
        put(f, history.n);
        put(f, history.nm1);
        put(f, static_cast<std::uint8_t>(history.nm2.has_value()));
        if (history.nm2)
          put(f, *history.nm2);
        const auto& x = ventricle.getUnknowns();
        putVector(f, x.data(), static_cast<std::uint64_t>(x.size()));
        if (P.tracers)
        {
          f << "TRC1";
          putView(f, d.tracer);
        }
        others(f);
      }
      std::rename((path + ".tmp").c_str(), path.c_str());
    }

    /**
     * @brief Continues from the file P.restart: u^n, u^{n-1}, the ventricle, the tracers
     *        and, of the same elastic fluid, psi and n.
     * @param renumbered Numbering of the mesh. @param dt Time step.
     * @param velocity Receives u^n. @param d Receives the rest of the blood.
     * @param circulation Receives the ventricle.
     * @param others Reads the blocks that only one program has, from the file and from
     *        whether the fluid is the same.
     * @return Step of the state and whether psi and n come from the file.
     */
    template <class Others>
    static std::pair<size_t, bool> read(const FlowParameters& P, bool renumbered, Real dt,
      const RealView& velocity, const FlowData& d, Circulation& circulation,
      const Others& others)
    {
      const std::string file = "The checkpoint " + P.restart;
      std::ifstream f(P.restart, std::ios::binary);
      const bool known = Signature::check(f, kind, renumbered);
      std::uint64_t nodes = 0, step = 0;
      std::int32_t fluid = -1;
      Real savedStep = 0, atrialPressure = 0;
      get(f, nodes);
      get(f, step);
      get(f, fluid);
      get(f, savedStep);
      get(f, atrialPressure);
      if (!f || !known)
        throw std::runtime_error("Cannot read the checkpoint " + P.restart + ".");
      if (nodes != static_cast<std::uint64_t>(d.nodes) ||
        std::abs(savedStep - dt) > 1e-12 * dt)
      {
        throw std::runtime_error(file + " is of another mesh or time step (" +
          std::to_string(nodes) + " vertices, dt = " + std::to_string(savedStep) + " s).");
      }
      Rodin::Math::Vector<Real> psi, size(nodes);
      const bool complete = getView(f, velocity) && getView(f, d.previous) &&
        getBlocks(f, psi, nodes, 6 * Rheology::maxModes) &&
        getVector(f, size.data(), nodes);
      Ventricle::State state;
      Ventricle::History history;
      std::uint8_t hasOlder = 0;
      get(f, state);
      get(f, history.n);
      get(f, history.nm1);
      get(f, hasOlder);
      if (hasOlder)
        get(f, history.nm2.emplace());
      std::uint64_t unknowns = 0;
      get(f, unknowns);
      Ventricle::DenseVector x(static_cast<Eigen::Index>(unknowns));
      f.read(reinterpret_cast<char*>(x.data()),
        static_cast<std::streamsize>(unknowns * sizeof(Real)));
      if (!complete || !f)
        throw std::runtime_error(file + " is incomplete.");
      circulation.getVentricle().restore(
        state, history, x, circulation.getVentricle().getReport());
      circulation.setAtrialPressure(atrialPressure);

      const bool sameFluid = fluid == static_cast<std::int32_t>(P.fluid) &&
        static_cast<size_t>(psi.size()) == d.psi.extent(0);
      const bool elastic = isElastic(P.fluid);
      if (elastic && sameFluid)
      {
        toDevice(psi.data(), d.psi);
        toDevice(size.data(), d.size);
      }
      bool tracers = false;
      if (findBlock(f, "TRC1"))
      {
        Rodin::Math::Vector<Real> tracer(3 * nodes);
        if (!getVector(f, tracer.data(), 3 * nodes))
          throw std::runtime_error("The tracers of the checkpoint are incomplete.");
        tracers = P.tracers;
        if (tracers)
          toDevice(tracer.data(), d.tracer);
      }
      others(f, sameFluid);
      if (P.tracers)
      {
        std::cout << "[restart] tracers " << (tracers ? "from the file" : "start at zero")
                  << std::endl;
      }
      std::cout << "[restart] " << P.restart << ": step " << step << ", t = " << step * dt
                << " s"
                << (!elastic      ? ""
                       : sameFluid ? ", psi and n from the file"
                                   : ", psi = 0 and n = n_init (other fluid)")
                << std::endl;
      return {step, elastic && sameFluid};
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
 * @brief Grid functions of the flow problem, on the device. momentumStress() writes those
 *        of the stress in place.
 * @tparam VectorSpace P1 space of the velocity. @tparam ScalarSpace That of the pressure.
 */
template <class VectorSpace, class ScalarSpace>
struct FlowFields
{
  using VectorField =
    decltype(Rodin::Variational::GridFunction(std::declval<const VectorSpace&>()));
  using ScalarField =
    decltype(Rodin::Variational::GridFunction(std::declval<const ScalarSpace&>()));

  VectorField velocity;               ///< u^n.
  VectorField advecting;              ///< u* = 2 u^n - u^{n-1}, or u^n for order 1.
  VectorField past;                   ///< (4 u^n - u^{n-1})/3, or u^n for order 1.
  VectorField extra0, extra1, extra2; ///< Rows of the explicit stress E.
  ScalarField pressure;               ///< p^n.
  ScalarField viscosity;              ///< Implicit viscosity.
  ScalarField increment;              ///< eta_d.

  /**
   * @brief Starts from rest.
   * @param vh Vector space. @param qh Scalar space. @param d Receives the views of the
   *        stress. @param restViscosity Viscosity at rest.
   */
  FlowFields(
    const VectorSpace& vh, const ScalarSpace& qh, FlowData& d, Real restViscosity)
    : velocity(vh),
      advecting(vh),
      past(vh),
      extra0(vh),
      extra1(vh),
      extra2(vh),
      pressure(qh),
      viscosity(qh),
      increment(qh)
  {
    for (VectorField* field : {&velocity, &advecting, &past, &extra0, &extra1, &extra2})
      ::Kokkos::deep_copy(coefficients(*field), Real(0));
    ::Kokkos::deep_copy(coefficients(pressure), Real(0));
    ::Kokkos::deep_copy(coefficients(viscosity), restViscosity);
    ::Kokkos::deep_copy(coefficients(increment), Real(0));
    d.viscosity = coefficients(viscosity);
    d.increment = coefficients(increment);
    d.extra0 = coefficients(extra0);
    d.extra1 = coefficients(extra1);
    d.extra2 = coefficients(extra2);
  }

  /// @return The same data for the fused assembly.
  FusedFields getViews()
  {
    return {coefficients(advecting), coefficients(past), coefficients(velocity),
      coefficients(viscosity), coefficients(increment), coefficients(extra0),
      coefficients(extra1), coefficients(extra2)};
  }
};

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
  if (k.fluid == Fluid::Newtonian)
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

/// @brief The same, with the grid functions together.
template <class Problem, class Trial, class PressureTrial, class Test, class PressureTest,
  class Fields, class Normal>
void assembleFlow(Problem& flow, Trial& u, PressureTrial& p, Test& v, PressureTest& q,
  Fields& f, const Normal& normal, const FlowCoefficients& k)
{
  assembleFlow(flow, u, p, v, q, f.advecting, f.past, f.velocity, f.extra0, f.extra1,
    f.extra2, f.viscosity, f.increment, normal, k);
}

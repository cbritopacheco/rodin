// The flow problem of AtriumRheology.cpp, shared with AtriumThrombosis.cpp:
// the stress of the weak form, the checkpoint and the variational problem of a
// step. Included verbatim after the anonymous namespace of the drivers (NVCC
// wants StressEntry at namespace scope), after rheology/flow.inc.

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
};

/// @brief File of a stored cycle (cycle_out, cycle): the vertex and snapshot
///        counts, the period, whether the wall moved, then the TAWSS, the
///        mean wall shear rate and the snapshots of the velocity.
struct Cycle
{
    static constexpr const char* kind = "ATRCYCL";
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

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the moving wall of AtriumThrombosis.cpp (wall=membrane) with the
// real Kokkos, on the solver's own kernels: the solver is compiled in this
// translation unit with its main renamed, as in test_species_kokkos.cpp.
//
//   1. The fused flow kernel on a moving mesh keeps a uniform flow exactly
//      (discrete geometric conservation law), its convection is
//      skew-symmetric, and the kinetic energy of a step telescopes.
//   2. The velocity stored for the species, v = F^{-1}(u - w), is exact for an
//      affine motion and converges for a curved one.
//   3. The wall terms are the linearisation of the membrane: A u - b against
//      the residual of the step evaluated at x^n + dt u, by finite
//      differences, with the bed across the wall.
//   4. An affine motion of the wall is extended exactly into the cavity, with
//      its volume, its cells, the velocity of the mesh and the normals of the
//      wall; one vertex of the wall out of place breaks it.
//   5. The vertex Jacobi inverts a matrix that is block diagonal by vertex.
//   6. The preconditioner of the wall gathers the vertices of the wall alone and
//      solves the load of each eigenvector of their matrix, and any load to
//      its tolerance.
//   7. The wall shear stress from the balance of momentum is exact for a sheared
//      flow with a pressure gradient over a plate that moves and accelerates; it
//      is not without the velocity of the mesh.
// Target TestAtriumFSI_ale; any Kokkos backend, the host ones included.
#define main solver_main
#include "AtriumThrombosis.cpp"
#undef main

#include <algorithm>
#include <array>
#include <map>
#include <random>
#include <set>

#include <Eigen/Eigenvalues>

#include "Check.h"

using namespace Copos::Check;

namespace A
{
  template <class T>
  std::vector<T> down(const ::Kokkos::View<T*, Memory>& v)
  {
    auto h = ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace(), v);
    return std::vector<T>(h.data(), h.data() + h.extent(0));
  }

  /// Box [0, L]^3 of n^3 cubes cut into six tetrahedra each.
  struct Box
  {
      int n = 0, nodes = 0, cells = 0;
      Real L = 0;
      std::vector<Real> X;
      std::vector<int> cv, offsets, incident;
      std::vector<char> boundary;
  };

  Box box(int n, Real L)
  {
    Box m;
    m.n = n;
    m.L = L;
    const int s = n + 1;
    m.nodes = s * s * s;
    const auto id = [&](int i, int j, int k) { return (k * s + j) * s + i; };
    m.X.resize(3 * m.nodes);
    m.boundary.assign(m.nodes, 0);
    for (int k = 0; k < s; ++k)
      for (int j = 0; j < s; ++j)
        for (int i = 0; i < s; ++i)
        {
          const int v = id(i, j, k);
          m.X[v] = L * i / n;
          m.X[v + m.nodes] = L * j / n;
          m.X[v + 2 * m.nodes] = L * k / n;
          m.boundary[v] = i == 0 || j == 0 || k == 0 || i == n || j == n || k == n;
        }
    static const int kuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7},
      {0, 4, 5, 7}, {0, 4, 6, 7}};
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
          const int c[8] = {id(i, j, k), id(i + 1, j, k), id(i, j + 1, k),
            id(i + 1, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i, j + 1, k + 1),
            id(i + 1, j + 1, k + 1)};
          for (auto& t : kuhn)
            for (int a = 0; a < 4; ++a)
              m.cv.push_back(c[t[a]]);
        }
    m.cells = static_cast<int>(m.cv.size()) / 4;
    m.offsets.assign(m.nodes + 1, 0);
    for (int e : m.cv)
      ++m.offsets[e + 1];
    for (int v = 0; v < m.nodes; ++v)
      m.offsets[v + 1] += m.offsets[v];
    m.incident.resize(m.cv.size());
    std::vector<int> fill(m.offsets.begin(), m.offsets.end() - 1);
    for (int c = 0; c < m.cells; ++c)
      for (int a = 0; a < 4; ++a)
        m.incident[fill[m.cv[4 * c + a]]++] = c;
    return m;
  }

  /// CSR pattern of the P1/P1 system of a mesh: every pair of vertices of a
  /// cell, all four fields with all four.
  struct Pattern
  {
      ::Kokkos::View<PetscInt*, Memory> offsets, columns;
      ::Kokkos::View<PetscScalar*, Memory> values, rhs;
      IntView missing;
      std::vector<PetscInt> hostOffsets, hostColumns;

      CSRTarget target() const
      {
        return CSRTarget{offsets.data(), columns.data(),
          ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(
            values.data(), values.extent(0)),
          ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(
            rhs.data(), rhs.extent(0)),
          missing};
      }

      void clear() const
      {
        ::Kokkos::deep_copy(values, 0);
        ::Kokkos::deep_copy(rhs, 0);
        ::Kokkos::deep_copy(missing, 0);
      }

      /// r = A x - b on the host.
      std::vector<Real> residual(const std::vector<Real>& x) const
      {
        const auto a = down(values), b = down(rhs);
        std::vector<Real> r(b.size());
        for (size_t i = 0; i + 1 < hostOffsets.size(); ++i)
        {
          Real s = -b[i];
          for (PetscInt e = hostOffsets[i]; e < hostOffsets[i + 1]; ++e)
            s += a[e] * x[hostColumns[e]];
          r[i] = s;
        }
        return r;
      }
  };

  Pattern pattern(int nodes, const std::vector<std::vector<int>>& groups)
  {
    const int n = 4 * nodes;
    std::vector<std::set<PetscInt>> rows(n);
    for (const auto& g : groups)
      for (int a : g)
        for (int b : g)
          for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
              rows[a + i * nodes].insert(b + j * nodes);
    Pattern p;
    p.hostOffsets.assign(n + 1, 0);
    for (int r = 0; r < n; ++r)
    {
      p.hostOffsets[r + 1] = p.hostOffsets[r] + static_cast<PetscInt>(rows[r].size());
      p.hostColumns.insert(p.hostColumns.end(), rows[r].begin(), rows[r].end());
    }
    p.offsets = ::upload("offsets", p.hostOffsets.data(), p.hostOffsets.size());
    p.columns = ::upload("columns", p.hostColumns.data(), p.hostColumns.size());
    p.values = ::Kokkos::View<PetscScalar*, Memory>("values", p.hostColumns.size());
    p.rhs = ::Kokkos::View<PetscScalar*, Memory>("rhs", n);
    p.missing = IntView("missing", 1);
    return p;
  }

  Real cellVolume(const std::vector<Real>& x, int N, const int* d)
  {
    Real J[3][3];
    for (int k = 0; k < 3; ++k)
      for (int m = 0; m < 3; ++m)
        J[k][m] = x[d[m + 1] + k * N] - x[d[0] + k * N];
    return std::fabs(J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
             J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
             J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) /
      6;
  }

  /// A smooth motion that vanishes on the boundary of the box, of rank 3 in
  /// its gradient (a motion along one direction keeps the volumes of a step
  /// exactly and would not test the conservation law).
  void map(Real L, Real amplitude, Real phase, const Real X[3], Real x[3])
  {
    const Real pi = std::acos(Real(-1));
    const Real s[3] = {X[0] / L, X[1] / L, X[2] / L};
    const Real b = std::sin(pi * s[0]) * std::sin(pi * s[1]) * std::sin(pi * s[2]);
    const Real c[3] = {std::cos(phase), std::sin(2 * phase + 0.3), 0.5 + std::sin(phase)};
    for (int k = 0; k < 3; ++k)
      x[k] = X[k] + amplitude * L * b * c[k] * (1 + 0.5 * std::sin(2 * pi * s[k] + phase));
  }

  void bump(const Box& m, Real amplitude, Real phase, std::vector<Real>& x)
  {
    x = m.X;
    for (int v = 0; v < m.nodes; ++v)
    {
      const Real X[3] = {m.X[v], m.X[v + m.nodes], m.X[v + 2 * m.nodes]};
      Real y[3];
      map(m.L, amplitude, phase, X, y);
      for (int k = 0; k < 3; ++k)
        x[v + k * m.nodes] = y[k];
    }
  }

  /// Triangles of the boundary of the box, seen from outside, and its outward
  /// normals. These are zero inside and at the edges, where two faces meet.
  struct Surface
  {
    std::vector<int> triangles;
    std::vector<Real> normal;
  };

  Surface surface(const Box& m)
  {
    // A face of a single cell is on the boundary.
    std::map<std::array<int, 3>, int> count;
    for (int c = 0; c < m.cells; ++c)
    {
      for (int a = 0; a < 4; ++a)
      {
        std::array<int, 3> face;
        for (int b = 0; b < 3; ++b)
          face[b] = m.cv[4 * c + (a + b + 1) % 4];
        std::sort(face.begin(), face.end());
        ++count[face];
      }
    }
    Surface s;
    for (const auto& [face, cells] : count)
    {
      if (cells > 1)
        continue;
      auto [a, b, c] = face;
      // Outward is away from the centre of the box.
      Real J[3][3];
      for (int k = 0; k < 3; ++k)
      {
        J[k][0] = m.X[a + k * m.nodes] - m.L / 2;
        J[k][1] = m.X[b + k * m.nodes] - m.L / 2;
        J[k][2] = m.X[c + k * m.nodes] - m.L / 2;
      }
      if (determinant(J) < 0)
        std::swap(b, c);
      s.triangles.insert(s.triangles.end(), {a, b, c});
    }
    s.normal.assign(3 * m.nodes, 0);
    for (int v = 0; v < m.nodes; ++v)
    {
      Real side[3];
      int faces = 0;
      for (int k = 0; k < 3; ++k)
      {
        const Real x = m.X[v + k * m.nodes];
        side[k] = x == 0 ? -1 : (x == m.L ? 1 : 0);
        faces += side[k] != 0;
      }
      for (int k = 0; k < 3 && faces == 1; ++k)
        s.normal[v + k * m.nodes] = side[k];
    }
    return s;
  }

  /// One fused assembly of the volume terms of the flow on a moving mesh.
  struct Flow
  {
      const Box& m;
      Pattern p;
      IntView cv, fixed;
      RealView rule;
      Real rho = 1060, dt = 2e-3, eta = 3.5e-3;

      explicit Flow(const Box& box) : m(box)
      {
        std::vector<std::vector<int>> groups;
        for (int c = 0; c < m.cells; ++c)
          groups.push_back({m.cv[4 * c], m.cv[4 * c + 1], m.cv[4 * c + 2], m.cv[4 * c + 3]});
        p = pattern(m.nodes, groups);
        cv = ::upload("cv", m.cv.data(), m.cv.size());
        fixed = IntView("fixed", m.nodes);
        // The rule of order 2 of the tetrahedron, as tau of the solver uses.
        const Real a = 0.5854101966249685, b = 0.1381966011250105;
        const std::vector<Real> r = {a, b, b, b, Real(1) / 24, b, a, b, b, Real(1) / 24, b, b,
          a, b, Real(1) / 24, b, b, b, a, Real(1) / 24};
        rule = ::upload("rule", r.data(), r.size());
      }

      /// Assembles at x with mesh velocity w, advecting velocity a, history
      /// past and the volumes before; leaves the volumes after in next.
      void assemble(const std::vector<Real>& x, const std::vector<Real>& w,
        const std::vector<Real>& a, const std::vector<Real>& past,
        const std::vector<Real>& before, std::vector<Real>& next, bool moving, int points)
      {
        const int N = m.nodes;
        p.clear();
        FusedFields f;
        f.advecting = ::upload("a", a.data(), a.size());
        f.past = ::upload("past", past.data(), past.size());
        f.velocity = f.past;
        std::vector<Real> etaH(N, eta), zero(3 * N, 0);
        f.viscosity = ::upload("eta", etaH.data(), etaH.size());
        f.increment = RealView("inc", N);
        f.extra0 = f.extra1 = f.extra2 = ::upload("zero", zero.data(), zero.size());
        RealView X = ::upload("x", x.data(), x.size()), W = ::upload("w", w.data(), w.size());
        RealView old = ::upload("old", before.data(), before.size());
        RealView fresh("new", m.cells);
        const EntryTable table =
          makeEntryTable(N, m.cells, cv, fixed, p.offsets.data(), p.columns.data())
            .value();
        ::Kokkos::parallel_for("test::cells", ::Kokkos::RangePolicy<Exec>(0, m.cells),
          CellTerms{N, cv, X, fixed, f, rule, points, rho, rho / dt, 0, false, true,
            false, p.target(), table, moving, W, old, fresh});
        ::Kokkos::fence();
        next = down(fresh);
      }
  };

  Real quadratic(const Box& m, const std::vector<Real>& V, const std::vector<Real>& u)
  {
    // sum over cells of V_K/|K|-scaled mass: sum_ab u_a.u_b (1 + delta_ab) / 20.
    Real s = 0;
    const int N = m.nodes;
    for (int c = 0; c < m.cells; ++c)
    {
      const int* d = &m.cv[4 * c];
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
          for (int k = 0; k < 3; ++k)
            s += V[c] * (a == b ? 2 : 1) / 20 * u[d[a] + k * N] * u[d[b] + k * N];
    }
    return s;
  }
}

int main(int argc, char** argv)
{
  ::Kokkos::ScopeGuard runtime(argc, argv);
  PetscCallAbort(
    PETSC_COMM_SELF, PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR));
  {
    std::printf("Moving wall of AtriumThrombosis (Kokkos %s)\n", typeid(Exec).name());
    std::mt19937 random(7);
    std::uniform_real_distribution<Real> uniform(-1, 1);
    const auto m = A::box(6, 0.02);
    const int N = m.nodes;
    A::Flow flow(m);
    std::vector<Real> x0, x1;
    A::bump(m, 0.08, 0.0, x0);
    A::bump(m, 0.08, 0.15, x1);
    std::vector<Real> w(3 * N), before(m.cells), geometric(m.cells), next;
    for (int e = 0; e < 3 * N; ++e)
      w[e] = (x1[e] - x0[e]) / flow.dt;
    Real defect = 0, total = 0;
    for (int c = 0; c < m.cells; ++c)
    {
      before[c] = A::cellVolume(x0, N, &m.cv[4 * c]);
      geometric[c] = A::cellVolume(x1, N, &m.cv[4 * c]);
    }

    // 1a. Uniform flow on the moving mesh: every row of a vertex inside the
    //     box vanishes. The geometric volumes would leave the defect printed.
    {
      std::vector<Real> c(3 * N);
      for (int v = 0; v < N; ++v)
      {
        c[v] = 0.3;
        c[v + N] = -0.2;
        c[v + 2 * N] = 0.1;
      }
      flow.assemble(x1, w, c, c, before, next, true, 4);
      std::vector<Real> state(4 * N, 0);
      std::copy(c.begin(), c.end(), state.begin());
      const auto r = flow.p.residual(state);
      Real worst = 0, scale = 0;
      for (int v = 0; v < N; ++v)
      {
        if (m.boundary[v])
          continue;
        for (int k = 0; k < 3; ++k)
          worst = larger(worst, std::fabs(r[v + k * N]));
      }
      for (int c2 = 0; c2 < m.cells; ++c2)
      {
        scale = larger(scale, flow.rho / flow.dt * before[c2] * 0.3);
        defect += std::fabs(geometric[c2] - next[c2]);
        total += geometric[c2];
      }
      check(worst < 1e-12 * scale, "uniform flow kept on a moving mesh (row / rho V u / dt)",
        worst / scale, 0);
      std::printf("       volumes of the scheme vs geometric: %.3g of the volume\n",
        defect / total);
      check(defect / total < 1e-3, "the scheme's volumes follow the geometric ones",
        defect / total, 0);
      check(defect / total > 1e-9, "this motion would break it with the geometric volumes",
        defect / total, 0);
    }

    // 1b. The convection by u* - w is skew-symmetric: the difference of two
    //     assemblies that differ only in u* (no tau terms) is antisymmetric.
    {
      std::vector<Real> a(3 * N), zero(3 * N, 0), past(3 * N, 0);
      for (auto& e : a)
        e = uniform(random);
      flow.assemble(x1, zero, a, past, before, next, false, 0);
      const auto with = A::down(flow.p.values);
      flow.assemble(x1, zero, zero, past, before, next, false, 0);
      const auto without = A::down(flow.p.values);
      const auto& off = flow.p.hostOffsets;
      const auto& col = flow.p.hostColumns;
      std::map<std::pair<PetscInt, PetscInt>, Real> C;
      Real largest = 0;
      for (PetscInt r = 0; r < 3 * N; ++r)
        for (PetscInt e = off[r]; e < off[r + 1]; ++e)
          if (col[e] < 3 * N)
          {
            C[{r, col[e]}] = with[e] - without[e];
            largest = larger(largest, std::fabs(with[e] - without[e]));
          }
      Real worst = 0;
      for (const auto& [rc, v] : C)
        worst = larger(worst, std::fabs(v + C[{rc.second, rc.first}]));
      check(worst < 1e-13 * largest, "the convection is skew-symmetric (|C + C^T| / |C|)",
        worst / largest, 0);
    }

    // 1c. Kinetic energy of a step: u.(A u - b) >= rho/(2 dt) (|u|^2_new - |u^n|^2_old),
    //     with the volumes of the scheme, for any u, u^n and u*.
    {
      Real worst = 1e300;
      for (int trial = 0; trial < 5; ++trial)
      {
        std::vector<Real> u(3 * N), un(3 * N), a(3 * N);
        for (int e = 0; e < 3 * N; ++e)
        {
          u[e] = uniform(random);
          un[e] = uniform(random);
          a[e] = uniform(random);
        }
        flow.assemble(x1, w, a, un, before, next, true, 4);
        std::vector<Real> state(4 * N, 0);
        std::copy(u.begin(), u.end(), state.begin());
        const auto r = flow.p.residual(state);
        Real work = 0;
        for (int e = 0; e < 3 * N; ++e)
          work += u[e] * r[e];
        const Real bound = flow.rho / (2 * flow.dt) *
          (A::quadratic(m, next, u) - A::quadratic(m, before, un));
        worst = smaller(worst, (work - bound) / std::fabs(bound));
      }
      check(worst > -1e-12, "kinetic energy of a step telescopes (margin / bound)", worst, 0);
    }

    // 2. Velocity for the species: v = F^{-1}(u - w).
    {
      FlowData d;
      d.nodes = N;
      d.cells = m.cells;
      d.cellVertices = flow.cv;
      d.nodeOffsets = ::upload("off", m.offsets.data(), m.offsets.size());
      d.nodeCells = ::upload("inc", m.incident.data(), m.incident.size());
      MovingMesh g;
      g.reference = ::upload("X", m.X.data(), m.X.size());
      const Real F[3][3] = {{1.1, 0.2, -0.1}, {0.05, 0.9, 0.15}, {-0.1, 0.1, 1.2}};
      std::vector<Real> x(3 * N), u(3 * N), wv(3 * N);
      for (int v = 0; v < N; ++v)
        for (int i = 0; i < 3; ++i)
        {
          x[v + i * N] = 0.003 * i;
          for (int j = 0; j < 3; ++j)
            x[v + i * N] += F[i][j] * m.X[v + j * N];
          u[v + i * N] = uniform(random);
          wv[v + i * N] = uniform(random);
        }
      d.coordinates = ::upload("x", x.data(), x.size());
      g.velocity = ::upload("w", wv.data(), wv.size());
      RealView U = ::upload("u", u.data(), u.size()), out("out", 3 * N);
      referenceVelocity(d, g, U, out);
      const auto v = A::down(out);
      Real worst = 0;
      for (int p = 0; p < N; ++p)
      {
        // F v = u - w.
        for (int i = 0; i < 3; ++i)
        {
          Real s = 0;
          for (int j = 0; j < 3; ++j)
            s += F[i][j] * v[p + j * N];
          worst = larger(worst, std::fabs(s - (u[p + i * N] - wv[p + i * N])));
        }
      }
      check(worst < 1e-12, "F v = u - w for an affine motion", worst, 0);

      // A curved motion: the error at the inner vertices falls with h.
      Real errors[2];
      for (int level = 0; level < 2; ++level)
      {
        const auto b = A::box(level == 0 ? 6 : 12, 0.02);
        const int M = b.nodes;
        FlowData e;
        e.nodes = M;
        e.cells = b.cells;
        e.cellVertices = ::upload("cv", b.cv.data(), b.cv.size());
        e.nodeOffsets = ::upload("off", b.offsets.data(), b.offsets.size());
        e.nodeCells = ::upload("inc", b.incident.data(), b.incident.size());
        MovingMesh h;
        h.reference = ::upload("X", b.X.data(), b.X.size());
        std::vector<Real> xb;
        A::bump(b, 0.08, 0.4, xb);
        std::vector<Real> one(3 * M, 0), zero(3 * M, 0);
        for (int p = 0; p < M; ++p)
          one[p] = 1;
        e.coordinates = ::upload("x", xb.data(), xb.size());
        h.velocity = ::upload("w", zero.data(), zero.size());
        RealView Ub = ::upload("u", one.data(), one.size()), ob("out", 3 * M);
        referenceVelocity(e, h, Ub, ob);
        const auto vb = A::down(ob);
        // F of the motion at a vertex, by central differences.
        Real err = 0;
        for (int p = 0; p < M; ++p)
        {
          if (b.boundary[p])
            continue;
          const Real X0[3] = {b.X[p], b.X[p + M], b.X[p + 2 * M]};
          const Real step = 1e-6 * b.L;
          Real Fx[3][3];
          for (int j = 0; j < 3; ++j)
          {
            Real Xp[3] = {X0[0], X0[1], X0[2]}, Xm[3] = {X0[0], X0[1], X0[2]}, yp[3], ym[3];
            Xp[j] += step;
            Xm[j] -= step;
            A::map(b.L, 0.08, 0.4, Xp, yp);
            A::map(b.L, 0.08, 0.4, Xm, ym);
            for (int i = 0; i < 3; ++i)
              Fx[i][j] = (yp[i] - ym[i]) / (2 * step);
          }
          for (int i = 0; i < 3; ++i)
          {
            Real s2 = 0;
            for (int j = 0; j < 3; ++j)
              s2 += Fx[i][j] * vb[p + j * M];
            err = larger(err, std::fabs(s2 - (i == 0 ? 1 : 0)));
          }
        }
        errors[level] = err;
      }
      std::printf("       curved motion, max |F v - u| at inner vertices: h %.3g, h/2 %.3g\n",
        errors[0], errors[1]);
      check(errors[1] < 0.6 * errors[0], "it falls with h (h/2 over h)", errors[1] / errors[0], 0.5);
    }

    // 3. The wall terms against the residual of the step, by finite differences.
    {
      // A cap of a sphere of radius 25 mm, inflated by 8 %, its rim fixed.
      const int rings = 6, sectors = 16;
      const Real R = 0.025, opening = 0.9;
      std::vector<Real> X;
      std::vector<int> tri, rim;
      X.insert(X.end(), {0, 0, R});
      rim.push_back(0);
      for (int r = 1; r <= rings; ++r)
        for (int s = 0; s < sectors; ++s)
        {
          const Real th = opening * r / rings, ph = 2 * std::acos(Real(-1)) * (s + 0.5 * r) / sectors;
          X.insert(X.end(), {R * std::sin(th) * std::cos(ph), R * std::sin(th) * std::sin(ph),
                              R * std::cos(th)});
          rim.push_back(r == rings);
        }
      const auto vid = [&](int r, int s) { return r == 0 ? 0 : 1 + (r - 1) * sectors + (s % sectors); };
      for (int s = 0; s < sectors; ++s)
        tri.insert(tri.end(), {vid(0, 0), vid(1, s), vid(1, s + 1)});
      for (int r = 1; r < rings; ++r)
        for (int s = 0; s < sectors; ++s)
        {
          tri.insert(tri.end(), {vid(r, s), vid(r + 1, s), vid(r + 1, s + 1)});
          tri.insert(tri.end(), {vid(r, s), vid(r + 1, s + 1), vid(r, s + 1)});
        }
      const int M = static_cast<int>(X.size()) / 3, T = static_cast<int>(tri.size()) / 3;
      // By component blocks, as the flow: k of vertex v at v + k M.
      std::vector<Real> Xb(3 * M);
      for (int v = 0; v < M; ++v)
        for (int k = 0; k < 3; ++k)
          Xb[v + k * M] = X[3 * v + k];
      Membrane law;
      law.geometric = Membrane::Geometric::Full;
      std::vector<Real> gradients(6 * T), fiber(2 * T), volume(T), area(M, 0), normal(3 * M, 0);
      for (int t = 0; t < T; ++t)
      {
        const int* d = &tri[3 * t];
        Real e1[3], e2[3], n[3];
        for (int k = 0; k < 3; ++k)
        {
          e1[k] = X[3 * d[1] + k] - X[3 * d[0] + k];
          e2[k] = X[3 * d[2] + k] - X[3 * d[0] + k];
        }
        n[0] = e1[1] * e2[2] - e1[2] * e2[1];
        n[1] = e1[2] * e2[0] - e1[0] * e2[2];
        n[2] = e1[0] * e2[1] - e1[1] * e2[0];
        const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        // Frame t1 along e1, t2 = n x t1; 2D coordinates of the corners.
        const Real l1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
        Real t1[3], t2[3];
        for (int k = 0; k < 3; ++k)
          t1[k] = e1[k] / l1;
        t2[0] = (n[1] * t1[2] - n[2] * t1[1]) / twice;
        t2[1] = (n[2] * t1[0] - n[0] * t1[2]) / twice;
        t2[2] = (n[0] * t1[1] - n[1] * t1[0]) / twice;
        const Real p[3][2] = {{0, 0}, {l1, 0},
          {e2[0] * t1[0] + e2[1] * t1[1] + e2[2] * t1[2],
            e2[0] * t2[0] + e2[1] * t2[1] + e2[2] * t2[2]}};
        const Real det = (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) -
          (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
        // Gradients of the barycentric coordinates in the frame.
        const Real g[3][2] = {{(p[1][1] - p[2][1]) / det, (p[2][0] - p[1][0]) / det},
          {(p[2][1] - p[0][1]) / det, (p[0][0] - p[2][0]) / det},
          {(p[0][1] - p[1][1]) / det, (p[1][0] - p[0][0]) / det}};
        for (int a = 0; a < 3; ++a)
        {
          gradients[6 * t + 2 * a] = g[a][0];
          gradients[6 * t + 2 * a + 1] = g[a][1];
          area[d[a]] += twice / 6;
          for (int k = 0; k < 3; ++k)
            normal[d[a] + k * M] += n[k];
        }
        fiber[2 * t] = std::cos(0.5);
        fiber[2 * t + 1] = std::sin(0.5);
        volume[t] = twice / 2 * law.thickness;
      }
      for (int v = 0; v < M; ++v)
      {
        Real l = 0;
        for (int k = 0; k < 3; ++k)
          l += normal[v + k * M] * normal[v + k * M];
        for (int k = 0; k < 3; ++k)
          normal[v + k * M] /= std::sqrt(l);
      }
      std::vector<int> fixedH(M), movingH(M);
      for (int v = 0; v < M; ++v)
      {
        fixedH[v] = rim[v];
        movingH[v] = !rim[v];
      }
      std::vector<Real> reaction(3 * M);
      for (auto& e : reaction)
        e = 0.01 * uniform(random);
      Wall wall;
      wall.law = law;
      wall.support = 2e5;
      wall.supportDamping = 5e3;
      wall.nodes = M;
      wall.triangles = T;
      std::vector<int> dofs(tri);
      wall.triangleVertices = ::upload("tv", dofs.data(), dofs.size());
      wall.gradients = ::upload("g", gradients.data(), gradients.size());
      wall.fiber = ::upload("f", fiber.data(), fiber.size());
      wall.volume = ::upload("vol", volume.data(), volume.size());
      wall.reaction = ::upload("r", reaction.data(), reaction.size());
      wall.area = ::upload("area", area.data(), area.size());
      wall.moving = ::upload("moving", movingH.data(), movingH.size());
      // The state of the step: inflated by 8 % with a wobble, u^n random.
      std::vector<Real> xn(3 * M), dn(3 * M), un(3 * M), u(3 * M);
      for (int v = 0; v < M; ++v)
        for (int k = 0; k < 3; ++k)
        {
          const Real wobble = rim[v] ? 0 : 2e-4 * uniform(random);
          xn[v + k * M] = 1.08 * Xb[v + k * M] + wobble;
          if (rim[v])
            xn[v + k * M] = Xb[v + k * M];
          dn[v + k * M] = xn[v + k * M] - Xb[v + k * M];
          un[v + k * M] = rim[v] ? 0 : 0.005 * uniform(random);
          u[v + k * M] = rim[v] ? 0 : 0.005 * uniform(random);
        }
      std::vector<std::vector<int>> groups;
      for (int t = 0; t < T; ++t)
        groups.push_back({tri[3 * t], tri[3 * t + 1], tri[3 * t + 2]});
      auto pat = A::pattern(M, groups);
      const auto residualAt = [&](Real dt) {
        // A u - b from the kernels.
        pat.clear();
        RealView xv = ::upload("x", xn.data(), xn.size()), dv = ::upload("d", dn.data(), dn.size()),
                 uv = ::upload("un", un.data(), un.size()), nv = ::upload("n", normal.data(), normal.size());
        IntView fv = ::upload("fixed", fixedH.data(), fixedH.size());
        assembleWall(wall, xv, dv, uv, fv, nv, dt, pat.target());
        ::Kokkos::fence();
        std::vector<Real> state(4 * M, 0);
        std::copy(u.begin(), u.end(), state.begin());
        auto r = pat.residual(state);
        // The residual of the step, evaluated at x^n + dt u:
        // M (u - u^n)/dt - f(x^n + dt u) + K_v u - reaction + bed.
        std::vector<Real> exact(3 * M, 0);
        for (int t = 0; t < T; ++t)
        {
          const int* d = &tri[3 * t];
          Real xe[3][3], xs[3][3], b[3][2], f[9], k[9][9], fs[9], ks[9][9];
          for (int a = 0; a < 3; ++a)
          {
            for (int c = 0; c < 3; ++c)
            {
              xs[a][c] = xn[d[a] + c * M];
              xe[a][c] = xn[d[a] + c * M] + dt * u[d[a] + c * M];
            }
            b[a][0] = gradients[6 * t + 2 * a];
            b[a][1] = gradients[6 * t + 2 * a + 1];
          }
          const Real g[2] = {fiber[2 * t], fiber[2 * t + 1]};
          law.element(xe, b, g, volume[t], 1, 0, f, k);
          // Viscous force at x^n, linear in u.
          law.element(xs, b, g, volume[t], 0, 1, fs, ks);
          for (int a = 0; a < 3; ++a)
            for (int i = 0; i < 3; ++i)
            {
              Real viscous = 0;
              for (int e = 0; e < 3; ++e)
                for (int j = 0; j < 3; ++j)
                  viscous += ks[3 * a + i][3 * e + j] * u[d[e] + j * M];
              exact[d[a] + i * M] += -f[3 * a + i] + viscous +
                law.density * volume[t] / 3 * (u[d[a] + i * M] - un[d[a] + i * M]) / dt;
            }
        }
        for (int v = 0; v < M; ++v)
        {
          Real across = 0, rate = 0;
          for (int k = 0; k < 3; ++k)
          {
            across += normal[v + k * M] * (dn[v + k * M] + dt * u[v + k * M]);
            rate += normal[v + k * M] * u[v + k * M];
          }
          for (int k = 0; k < 3; ++k)
            exact[v + k * M] += -reaction[v + k * M] +
              area[v] * (wall.support * across + wall.supportDamping * rate) * normal[v + k * M];
        }
        Real diff = 0, size = 0;
        for (int v = 0; v < M; ++v)
          if (movingH[v])
            for (int k = 0; k < 3; ++k)
            {
              // The kernel's rows carry a factor 1: A u - b = R.
              diff = larger(diff, std::fabs(r[v + k * M] - exact[v + k * M]));
              size = larger(size, std::fabs(exact[v + k * M]));
            }
        return std::pair<Real, Real>{diff, size};
      };
      const auto [d1, s1] = residualAt(2e-3);
      const auto [d2, s2] = residualAt(1e-3);
      (void)s2;
      std::printf("       |A u - b - R(x^n + dt u)|: dt %.3g, dt/2 %.3g (residual %.3g)\n", d1, d2, s1);
      check(d1 < 1e-2 * s1, "the wall terms are the linearised step (relative)", d1 / s1, 0);
      check(d2 / d1 > 0.2 && d2 / d1 < 0.3, "the defect is of second order in dt u (dt/2 over dt)",
        d2 / d1, 0.25);
    }

    // 4. One step of the mesh with the wall at the velocity u = A X, so that
    //    x = F X with F = I + dt A.
    {
      const Real dt = 2e-3,
                 F[3][3] = {{1.1, 0.2, -0.1}, {0.05, 0.9, 0.15}, {-0.1, 0.1, 1.2}};
      const Real detF = determinant(F);
      Real cofactor[3][3];
      adjugate(F, cofactor);
      Rodin::Math::Vector<Real> X(3 * N);
      std::copy(m.X.begin(), m.X.end(), X.data());
      auto motion = makeMeshMotion(m.cv, X, m.boundary);
      motion.tolerance = 1e-13;
      const auto faces = A::surface(m);
      Wall wall;
      wall.nodes = N;
      wall.triangles = static_cast<int>(faces.triangles.size()) / 3;
      wall.triangleVertices =
        ::upload("tv", faces.triangles.data(), faces.triangles.size());
      const std::vector<int> moving(m.boundary.begin(), m.boundary.end());
      wall.moving = ::upload("moving", moving.data(), moving.size());
      const IntView cells = ::upload("cv", m.cv.data(), m.cv.size());
      const RealView imaged =
        ::upload("imaged", faces.normal.data(), faces.normal.size());

      struct Outcome
      {
        Real position = 0; ///< |x - F X| / L, largest.
        Real velocity = 0; ///< |w - A X| dt / L, largest.
        Real normal = 0; ///< |n - F^-T N / |F^-T N||, largest off the edges.
        Real cavity = 0; ///< |V / (det F L^3) - 1|.
        Real squeeze = 0; ///< |worst / det F - 1|.
      };
      const auto step = [&](Real shift) {
        std::vector<Real> u(3 * N), affine(3 * N);
        int last = -1;
        for (int v = 0; v < N; ++v)
        {
          if (m.boundary[v] && faces.normal[v] != 0)
            last = v;
          for (int i = 0; i < 3; ++i)
          {
            for (int j = 0; j < 3; ++j)
              affine[v + i * N] += F[i][j] * m.X[v + j * N];
            // Inside, u does not move the mesh.
            u[v + i * N] = m.boundary[v] ? (affine[v + i * N] - m.X[v + i * N]) / dt : 1;
          }
        }
        u[last] += shift / dt;
        MovingMesh g;
        g.reference = ::upload("X", m.X.data(), m.X.size());
        g.displacement = RealView("d", 3 * N);
        g.velocity = RealView("w", 3 * N);
        RealView x("x", 3 * N), n("n", 3 * N);
        moveMesh(
          g, motion, wall, x, ::upload("u", u.data(), u.size()), cells, m.cells, dt);
        wallNormals(wall, x, imaged, n);
        const auto xh = A::down(x), wh = A::down(g.velocity), nh = A::down(n);
        Outcome o;
        for (int v = 0; v < N; ++v)
        {
          Real normal[3] = {0, 0, 0}, length = 0;
          for (int i = 0; i < 3; ++i)
          {
            const Real moved = affine[v + i * N];
            o.position = larger(o.position, std::fabs(xh[v + i * N] - moved) / m.L);
            o.velocity = larger(
              o.velocity, std::fabs(wh[v + i * N] * dt - (moved - m.X[v + i * N])) / m.L);
            for (int j = 0; j < 3; ++j)
              normal[i] += cofactor[j][i] * faces.normal[v + j * N];
            length += normal[i] * normal[i];
          }
          for (int i = 0; i < 3 && length > 0; ++i)
            o.normal =
              larger(o.normal, std::fabs(nh[v + i * N] - normal[i] / std::sqrt(length)));
        }
        o.cavity = std::fabs(g.cavity / (detF * m.L * m.L * m.L) - 1);
        o.squeeze = std::fabs(g.worst / detF - 1);
        return o;
      };
      const auto exact = step(0), moved = step(0.02 * m.L);
      check(exact.position < 1e-11, "an affine motion of the wall is extended exactly",
        exact.position, 0);
      check(exact.velocity < 1e-11, "the velocity of the mesh is that of the step",
        exact.velocity, 0);
      check(exact.normal < 1e-11, "the normals of the moved wall", exact.normal, 0);
      check(exact.cavity < 1e-11, "volume of the cavity", exact.cavity, 0);
      check(exact.squeeze < 1e-11, "volume of the most squeezed cell", exact.squeeze, 0);
      check(smaller(smaller(moved.position, moved.velocity),
              smaller(moved.normal, smaller(moved.cavity, moved.squeeze))) > 1e-5,
        "control: one vertex of the wall out of place breaks the five",
        smaller(moved.position, smaller(moved.normal, moved.cavity)), 0.02);
    }

    // 5. The vertex Jacobi solves a matrix of dense 3x3 blocks by vertex and a
    //    diagonal of the pressures in one application; the Jacobi of PETSc,
    //    the control, does not.
    {
      const int n = 50;
      std::vector<std::vector<int>> groups;
      for (int v = 0; v < n; ++v)
        groups.push_back({v});
      auto pat = A::pattern(n, groups);
      std::vector<PetscScalar> values(pat.hostColumns.size(), 0);
      for (int row = 0; row < 4 * n; ++row)
      {
        for (PetscInt e = pat.hostOffsets[row]; e < pat.hostOffsets[row + 1]; ++e)
        {
          const bool pressure = row >= 3 * n || pat.hostColumns[e] >= 3 * n;
          if (pat.hostColumns[e] == row)
            values[e] = 4 + uniform(random);
          else if (!pressure)
            values[e] = uniform(random);
        }
      }
      ::Mat matrix = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, MatCreate(PETSC_COMM_SELF, &matrix));
      PetscCallAbort(PETSC_COMM_SELF, MatSetSizes(matrix, 4 * n, 4 * n, 4 * n, 4 * n));
      PetscCallAbort(PETSC_COMM_SELF, MatSetType(matrix, MATSEQAIJKOKKOS));
      PetscCallAbort(PETSC_COMM_SELF,
        MatSeqAIJSetPreallocationCSR(
          matrix, pat.hostOffsets.data(), pat.hostColumns.data(), values.data()));
      ::Vec solution = nullptr, load = nullptr, difference = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, MatCreateVecs(matrix, &solution, &load));
      PetscCallAbort(PETSC_COMM_SELF, VecDuplicate(solution, &difference));
      PetscCallAbort(PETSC_COMM_SELF, VecSet(solution, 1));
      PetscCallAbort(PETSC_COMM_SELF, MatMult(matrix, solution, load));
      const auto error = [&](bool byVertex) {
        ::KSP solver = nullptr;
        VertexJacobi context;
        PetscCallAbort(PETSC_COMM_SELF, KSPCreate(PETSC_COMM_SELF, &solver));
        PetscCallAbort(PETSC_COMM_SELF, KSPSetType(solver, KSPPREONLY));
        PetscCallAbort(PETSC_COMM_SELF, KSPSetOperators(solver, matrix, matrix));
        if (byVertex)
          useVertexJacobi(solver, context, n);
        else
        {
          ::PC pc = nullptr;
          PetscCallAbort(PETSC_COMM_SELF, KSPGetPC(solver, &pc));
          PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, PCJACOBI));
        }
        PetscCallAbort(PETSC_COMM_SELF, KSPSolve(solver, load, difference));
        PetscCallAbort(PETSC_COMM_SELF, VecAXPY(difference, -1, solution));
        PetscReal norm = 0;
        PetscCallAbort(PETSC_COMM_SELF, VecNorm(difference, NORM_INFINITY, &norm));
        PetscCallAbort(PETSC_COMM_SELF, KSPDestroy(&solver));
        return norm;
      };
      const Real block = error(true), diagonal = error(false);
      check(
        block < 1e-13, "the vertex Jacobi inverts a matrix of vertex blocks", block, 0);
      check(diagonal > 1e-2, "control: the Jacobi of PETSc does not", diagonal, 0);
      PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&difference));
      PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&solution));
      PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&load));
      PetscCallAbort(PETSC_COMM_SELF, MatDestroy(&matrix));
    }

    // 6. A mesh of springs: inside, each component on its own; between the
    //    vertices of the boundary, stiff springs along their edges, which couple
    //    the components. With D the blocks by vertex, the gradients solve the load
    //    of an eigenvector, A v = lambda D v, in one iteration, and any other one
    //    until (r . D^-1 r)^(1/2) falls to the tolerance.
    {
      std::vector<std::vector<int>> groups;
      for (int c = 0; c < m.cells; ++c)
        groups.push_back(
          {m.cv[4 * c], m.cv[4 * c + 1], m.cv[4 * c + 2], m.cv[4 * c + 3]});
      auto pat = A::pattern(N, groups);
      constexpr Real stiffness = 20;
      Rodin::Math::Matrix<Real> dense(3 * N, 3 * N);
      dense.setZero();
      for (int i = 0; i < N; ++i)
      {
        for (int k = 0; k < 3; ++k)
          dense(i + k * N, i + k * N) += 1;
        for (PetscInt e = pat.hostOffsets[i]; e < pat.hostOffsets[i + 1]; ++e)
        {
          const int j = static_cast<int>(pat.hostColumns[e]);
          if (j >= N || j == i)
            continue;
          const bool spring = m.boundary[i] && m.boundary[j];
          Real edge[3], length = 0;
          for (int k = 0; k < 3; ++k)
          {
            edge[k] = m.X[j + k * N] - m.X[i + k * N];
            length += edge[k] * edge[k];
          }
          for (int r = 0; r < 3; ++r)
          {
            for (int c = 0; c < 3; ++c)
            {
              const Real k =
                spring ? stiffness * edge[r] * edge[c] / length : Real(r == c) / 10;
              dense(i + r * N, i + c * N) += k;
              dense(i + r * N, j + c * N) -= k;
            }
          }
        }
      }
      // The velocity block alone, as the field split gives it.
      std::vector<PetscInt> offsets{0}, columns;
      std::vector<PetscScalar> values;
      for (int row = 0; row < 3 * N; ++row)
      {
        for (PetscInt e = pat.hostOffsets[row]; e < pat.hostOffsets[row + 1]; ++e)
        {
          if (pat.hostColumns[e] >= 3 * N)
            continue;
          columns.push_back(pat.hostColumns[e]);
          values.push_back(dense(row, pat.hostColumns[e]));
        }
        offsets.push_back(static_cast<PetscInt>(columns.size()));
      }
      ::Mat matrix = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, MatCreate(PETSC_COMM_SELF, &matrix));
      PetscCallAbort(PETSC_COMM_SELF, MatSetSizes(matrix, 3 * N, 3 * N, 3 * N, 3 * N));
      PetscCallAbort(PETSC_COMM_SELF, MatSetType(matrix, MATSEQAIJKOKKOS));
      PetscCallAbort(PETSC_COMM_SELF,
        MatSeqAIJSetPreallocationCSR(
          matrix, offsets.data(), columns.data(), values.data()));
      ::Vec in = nullptr, out = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, MatCreateVecs(matrix, &out, &in));
      ::PC pc = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, PCRegister("wall", createWallBlock));
      PetscCallAbort(PETSC_COMM_SELF, PCCreate(PETSC_COMM_SELF, &pc));
      PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, "wall"));
      PetscCallAbort(PETSC_COMM_SELF, PCSetOperators(pc, matrix, matrix));
      PetscCallAbort(PETSC_COMM_SELF, PCSetUp(pc));
      WallBlock* wall = nullptr;
      PetscCallAbort(PETSC_COMM_SELF, PCShellGetContext(pc, &wall));

      std::vector<int> boundary;
      for (int v = 0; v < N; ++v)
      {
        if (m.boundary[v])
          boundary.push_back(v);
      }
      const int n = static_cast<int>(boundary.size());
      check(A::down(wall->vertex) == boundary,
        "the wall is the vertices joined by springs, no other", wall->coupled, n);

      Rodin::Math::Matrix<Real> K(3 * n, 3 * n), D(3 * n, 3 * n);
      D.setZero();
      for (int a = 0; a < 3 * n; ++a)
      {
        for (int b = 0; b < 3 * n; ++b)
        {
          K(a, b) = dense(boundary[a / 3] + a % 3 * N, boundary[b / 3] + b % 3 * N);
          if (a / 3 == b / 3)
            D(a, b) = K(a, b);
        }
      }
      const Eigen::GeneralizedSelfAdjointEigenSolver<Rodin::Math::Matrix<Real>> eigen(
        K, D);
      // The solution of the preconditioner on the wall for a load on it.
      const auto apply = [&](const Rodin::Math::Vector<Real>& load) {
        PetscScalar* data = nullptr;
        PetscCallAbort(PETSC_COMM_SELF, VecSet(in, 0));
        PetscCallAbort(PETSC_COMM_SELF, VecGetArray(in, &data));
        for (int a = 0; a < 3 * n; ++a)
          data[boundary[a / 3] + a % 3 * N] = load(a);
        PetscCallAbort(PETSC_COMM_SELF, VecRestoreArray(in, &data));
        PetscCallAbort(PETSC_COMM_SELF, PCApply(pc, in, out));
        const PetscScalar* result = nullptr;
        PetscCallAbort(PETSC_COMM_SELF, VecGetArrayRead(out, &result));
        Rodin::Math::Vector<Real> x(3 * n);
        for (int a = 0; a < 3 * n; ++a)
          x(a) = result[boundary[a / 3] + a % 3 * N];
        PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayRead(out, &result));
        return x;
      };
      // One iteration solves the load of an eigenvector.
      Real defect = 0;
      Rodin::Math::Vector<Real> mixture = Rodin::Math::Vector<Real>::Zero(3 * n);
      for (int mode = 0; mode < 3 * n; ++mode)
      {
        const Rodin::Math::Vector<Real> v = eigen.eigenvectors().col(mode);
        defect = larger(defect,
          (apply(K * v) - v).lpNorm<Eigen::Infinity>() / v.lpNorm<Eigen::Infinity>());
        mixture += v;
      }
      check(defect < 1e-9, "it is exact on every eigenvector", defect, 0);
      // The load of all of them together is solved to the tolerance.
      const auto size = [&](const Rodin::Math::Vector<Real>& r) {
        return std::sqrt(r.dot(D.ldlt().solve(r)));
      };
      const Rodin::Math::Vector<Real> load = K * mixture;
      const Real left = size(load - K * apply(load)) / size(load);
      const Real blocks = size(load - K * D.ldlt().solve(load)) / size(load);
      check(left <= wallTolerance * (1 + 1e-9), "what it leaves of any load", left,
        wallTolerance);
      check(blocks > wallTolerance, "control: the blocks of the vertices leave more",
        blocks, wallTolerance);

      // The convection next to the wall adds an antisymmetric part. The gradients
      // stop too soon with it, so the preconditioner has to leave it out.
      const Rodin::Math::Vector<Real> still = apply(load);
      Real added = 0;
      for (int row = 0; row < 3 * N; ++row)
      {
        for (PetscInt e = offsets[row]; e < offsets[row + 1]; ++e)
        {
          const int column = static_cast<int>(columns[e]);
          if (column == row || column / N != row / N)
            continue;
          const Real convection =
            Real(0.3) * (column > row ? 1 : -1) * std::cos(row % N + column % N);
          values[e] += convection;
          added = larger(added, std::abs(convection));
        }
      }
      PetscCallAbort(PETSC_COMM_SELF,
        MatSeqAIJSetPreallocationCSR(
          matrix, offsets.data(), columns.data(), values.data()));
      PetscCallAbort(PETSC_COMM_SELF, PCSetUp(pc));
      const Real change =
        (apply(load) - still).lpNorm<Eigen::Infinity>() / still.lpNorm<Eigen::Infinity>();
      check(change < 1e-9 && added > 0.1, "it takes only the symmetric part of the wall",
        change, 0);
      PetscCallAbort(PETSC_COMM_SELF, PCDestroy(&pc));
      PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&in));
      PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&out));
      PetscCallAbort(PETSC_COMM_SELF, MatDestroy(&matrix));
    }

    // 7. A plate at z = h(t) that rises with the speed W and accelerates along x, and
    //    over it u = (V(t) + S zeta - q zeta^2/2, 0, W), zeta = z - h, which solves
    //    the equations with p = -(rho V' + eta q) x and has the shear stress eta S on
    //    the plate. The mesh rises with it. The interpolant gives that value exactly
    //    at the vertices of the plate away from its edges.
    {
      constexpr Real stretch = 1.3; // The area is that of the deformed mesh.
      constexpr Real rho = 1060, dt = 2e-3, eta = 3.5e-3;
      constexpr Real rise = 0.05, speed = 0.1, acceleration = 2, shear = 40;
      const Real curvature = shear / m.L;
      std::vector<Real> x(m.X), u(3 * N, 0), past(3 * N, 0), p(N), up(3 * N, 0),
        normal(3 * N, 0), nothing(3 * N, 0), viscosity(N, eta);
      std::vector<int> neighbours(4 * m.cells, 0);
      for (int v = 0; v < N; ++v)
      {
        const Real height = m.X[v + 2 * N];
        x[v] = stretch * m.X[v];
        x[v + 2 * N] = height + 0.004;
        const Real profile = shear * height - curvature * height * height / 2;
        u[v] = speed + profile;
        past[v] = speed - dt * acceleration + profile;
        u[v + 2 * N] = past[v + 2 * N] = up[v + 2 * N] = rise;
        p[v] = -(rho * acceleration + eta * curvature) * x[v];
        normal[v + 2 * N] = height == 0 ? 1 : 0;
      }
      for (int c = 0; c < m.cells; ++c)
      {
        for (int a = 0; a < 4; ++a)
        {
          bool plate = true;
          for (int b = 1; b < 4; ++b)
            plate = plate && m.X[m.cv[4 * c + (a + b) % 4] + 2 * N] == 0;
          neighbours[4 * c + a] = plate ? -1 : 0;
        }
      }
      FlowData d;
      d.nodes = N;
      d.cells = m.cells;
      d.cellVertices = ::upload("cv", m.cv.data(), m.cv.size());
      d.coordinates = ::upload("x", x.data(), x.size());
      d.nodeOffsets = ::upload("offsets", m.offsets.data(), m.offsets.size());
      d.nodeCells = ::upload("incident", m.incident.data(), m.incident.size());
      d.cellNeighbours = ::upload("neighbours", neighbours.data(), neighbours.size());
      d.wallNormal = ::upload("normal", normal.data(), normal.size());
      d.wallStress = RealView("stress", 3 * N);
      const RealView zero = ::upload("zero", nothing.data(), nothing.size());
      const RealView velocity = ::upload("u", u.data(), u.size());
      const RealView pressure = ::upload("p", p.data(), p.size());
      const FusedFields fields{velocity, ::upload("past", past.data(), past.size()), zero,
        ::upload("eta", viscosity.data(), viscosity.size()), RealView("increment", N),
        zero, zero, zero};
      const RealView meshVelocity = ::upload("w", up.data(), up.size());
      // Largest error at the inner vertices of the plate, over eta S.
      const auto getError = [&] {
        const auto stress = A::down(d.wallStress);
        Real worst = 0;
        for (int v = 0; v < N; ++v)
        {
          const Real a = m.X[v], b = m.X[v + N];
          if (m.X[v + 2 * N] != 0 || a == 0 || b == 0 || a == m.L || b == m.L)
            continue;
          // The outward normal of the blood is -z.
          worst = larger(worst, std::fabs(stress[v] + eta * shear));
          worst = larger(worst, std::fabs(stress[v + N]));
          worst = larger(worst, std::fabs(stress[v + 2 * N]));
        }
        return worst / (eta * shear);
      };
      balanceWallStress(d, fields, velocity, pressure, rho, dt, meshVelocity);
      const Real exact = getError();
      check(exact < 1e-9, "wall stress over a moving plate, from the balance", exact, 0);
      balanceWallStress(d, fields, velocity, pressure, rho, dt);
      const Real fixedMesh = getError();
      check(fixedMesh > 0.05, "control: without the velocity of the mesh", fixedMesh, 0);
    }
  }
  PetscCallAbort(PETSC_COMM_SELF, PetscFinalize());
  return finish();
}

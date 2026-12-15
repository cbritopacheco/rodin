/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Checks of the device code of the fluid-structure interaction, run on the
// host with Kokkos (OpenMP or Serial) and a PETSc without Kokkos: the fused
// assembly on a moving mesh (rheology/fused.inc) and the motion of the fluid
// mesh, the forces on the wall and the velocity of the reference mesh
// (fsi/motion.inc), on a cube of tetrahedra whose face x = 1 is the mitral
// plane, the five others the wall, and whose wall is extruded outward into
// one layer of wedges for the shell. Rodin is replaced by the few names that
// the files use. With a PETSc without Kokkos (on a laptop) the Kokkos views of
// a matrix are its host arrays; with one (CMake target TestAtriumFSIKernels)
// the kernels run on the device as in the solver.
//
//   1. Lifting: the system of a moving wall equals the full system with the
//      columns of the wall times g moved to the right-hand side.
//   2. ALE: a uniform mesh velocity is the same as a convective velocity
//      u* - w; on a dilating mesh the conservative BDF1 with the geometric
//      conservation law has the masses (1 + r)/2 and r of the volume ratio.
//   3. Backflow: beta rho/2 |u*.n| times the mass of the face where the flow
//      enters an opening, nothing where it leaves.
//   4. A translation of the wall moves the whole mesh rigidly: displacement,
//      mesh velocity, areas, normals and volumes; U = F^-1 (u - w). Under a
//      linear displacement d = A X, F = I + A at every vertex: U = F^-1 (u - w)
//      and the normals of the wall cof(F) N / |cof(F) N|, exactly.
//   5. Forces: a uniform pressure gives (p - p_ref) int_wall n, a uniform shear
//      -2 eta D int_wall n; the endocardium receives the same totals.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Kokkos_Core.hpp>
#include <petscksp.h>

#ifndef PETSC_HAVE_KOKKOS
// A PETSc without Kokkos: the matrices of the tests are AIJ on the host.
#undef MATAIJKOKKOS
#define MATAIJKOKKOS MATAIJ
#endif

namespace Rodin
{
  using Real = double;
  using Index = size_t;
  namespace Math
  {
    template <class T>
    using Vector = Eigen::Matrix<T, Eigen::Dynamic, 1>;
  }
  namespace Geometry
  {
    using Attribute = size_t;
    struct Polytope
    {
        enum class Type { Tetrahedron };
    };
  }
  namespace QF
  {
    /// The rule of degree 2 of the tetrahedron, as the one Rodin returns.
    struct QuadratureFormula
    {
        static const QuadratureFormula& get(size_t, Geometry::Polytope::Type)
        {
          static const QuadratureFormula rule;
          return rule;
        }

        size_t getSize() const { return 4; }

        Eigen::Vector3d getPoint(size_t q) const
        {
          const double a = 0.5854101966249685, b = 0.1381966011250105;
          Eigen::Vector3d p(b, b, b);
          if (q > 0)
            p(q - 1) = a;
          return p;
        }

        double getWeight(size_t) const { return 1.0 / 24; }
    };
  }
}

#ifndef PETSC_HAVE_KOKKOS
/// The Kokkos views of the values of a host AIJ matrix.
PetscErrorCode MatSeqAIJGetKokkosViewWrite(Mat A, Kokkos::View<PetscScalar*>* v)
{
  PetscScalar* a = nullptr;
  PetscInt nz = 0;
  PetscCall(MatSeqAIJGetArray(A, &a));
  const PetscInt* i = nullptr;
  PetscCall(MatSeqAIJGetCSRAndMemType(A, &i, nullptr, nullptr, nullptr));
  PetscInt rows = 0;
  PetscCall(MatGetLocalSize(A, &rows, nullptr));
  nz = i[rows];
  *v = Kokkos::View<PetscScalar*>(a, nz);
  return PETSC_SUCCESS;
}

PetscErrorCode MatSeqAIJRestoreKokkosViewWrite(Mat A, Kokkos::View<PetscScalar*>* v)
{
  PetscScalar* a = v->data();
  PetscCall(MatSeqAIJRestoreArray(A, &a));
  return PETSC_SUCCESS;
}

PetscErrorCode MatSeqAIJGetKokkosView(Mat A, Kokkos::View<const PetscScalar*>* v)
{
  Kokkos::View<PetscScalar*> w;
  PetscCall(MatSeqAIJGetKokkosViewWrite(A, &w));
  *v = w;
  return PETSC_SUCCESS;
}

PetscErrorCode MatSeqAIJRestoreKokkosView(Mat A, Kokkos::View<const PetscScalar*>* v)
{
  Kokkos::View<PetscScalar*> w(const_cast<PetscScalar*>(v->data()), v->extent(0));
  return MatSeqAIJRestoreKokkosViewWrite(A, &w);
}
#endif

namespace
{
  using Real = Rodin::Real;
  using Exec = ::Kokkos::DefaultExecutionSpace;
  using Memory = Exec::memory_space;
  using RealView = ::Kokkos::View<Real*, Memory>;
  using IntView = ::Kokkos::View<int*, Memory>;

  // ---- The names of rheology/flow.inc that the two files use.
  enum class Fluid { Newtonian, CarreauYasuda, Viscoelastic, Thixotropic };

  struct FlowCoefficients
  {
      Real rho;
      Real dtEff;
      Real pIn, pOut;
      Real inletImpedance, mitralImpedance;
      Fluid fluid;
      bool residual;
      Real backflow = 0;
  };

  struct FlowData
  {
      int nodes = 0;
      int cells = 0;
      IntView cellVertices;
      RealView coordinates;
      IntView nodeOffsets;
      IntView nodeCells;
      RealView volume;
      RealView wallNormal; ///< Unit normal at the vertices of the wall, zero elsewhere.
  };

  constexpr Rodin::Geometry::Attribute wall = 4;
  constexpr Rodin::Geometry::Attribute mitral = 6;
  constexpr std::array<Rodin::Geometry::Attribute, 4> veins{1, 2, 3, 5};

  template <class T>
  ::Kokkos::View<T*, Memory> upload(const std::string& name, const T* data, size_t n)
  {
    ::Kokkos::View<T*, Memory> device(name, n);
    ::Kokkos::deep_copy(
      device, ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(data, n));
    return device;
  }

  Rodin::Math::Vector<Real> toHost(const RealView& device)
  {
    Rodin::Math::Vector<Real> res(device.extent(0));
    ::Kokkos::deep_copy(
      ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(res.data(), res.size()),
      device);
    return res;
  }

  void copy(::Vec from, const RealView& to)
  {
    const PetscScalar* data = nullptr;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayRead(from, &data));
    ::Kokkos::deep_copy(to,
      ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(data, to.extent(0)));
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayRead(from, &data));
  }

#include "../rheology/fused.inc"
#include "shell.inc"
#include "interface.inc"
#include "motion.inc"

  int failures = 0;

  void check(bool ok, const std::string& what)
  {
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << std::endl;
    failures += !ok;
  }

  /// A cube [0, L]^3 of n^3 cubes of six tetrahedra; face x = L is mitral.
  struct Cube
  {
      int n;
      Real L;
      std::vector<std::array<Real, 3>> X;
      std::vector<std::array<int, 4>> cells;
      std::vector<std::array<int, 3>> faces; ///< Boundary.
      std::vector<int> faceLabel, faceCell;

      Cube(int count, Real side) : n(count), L(side)
      {
        const auto id = [&](int i, int j, int k) { return (i * (n + 1) + j) * (n + 1) + k; };
        for (int i = 0; i <= n; ++i)
          for (int j = 0; j <= n; ++j)
            for (int k = 0; k <= n; ++k)
              X.push_back({L * i / n, L * j / n, L * k / n});
        // Kuhn: the six paths from corner 0 to corner 7.
        const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
              for (const auto& p : perms)
              {
                int c[3] = {i, j, k};
                std::array<int, 4> t;
                t[0] = id(c[0], c[1], c[2]);
                for (int s = 0; s < 3; ++s)
                {
                  ++c[p[s]];
                  t[s + 1] = id(c[0], c[1], c[2]);
                }
                cells.push_back(t);
              }
        std::map<std::array<int, 3>, std::pair<int, int>> seen; // sorted face -> count, cell
        for (size_t c = 0; c < cells.size(); ++c)
          for (int a = 0; a < 4; ++a)
          {
            std::array<int, 3> f;
            for (int b = 0, m = 0; b < 4; ++b)
              if (b != a)
                f[m++] = cells[c][b];
            std::array<int, 3> key = f;
            std::sort(key.begin(), key.end());
            auto& e = seen[key];
            ++e.first;
            e.second = static_cast<int>(c);
          }
        for (const auto& [key, e] : seen)
        {
          if (e.first != 1)
            continue;
          faces.push_back(key);
          faceCell.push_back(e.second);
          Real x = 0;
          for (int v : key)
            x += X[v][0] / 3;
          faceLabel.push_back(std::abs(x - L) < 1e-12 ? 6 : 4);
        }
      }

      // The interface of the host mesh of makeFusedFlow() and makeFluidMotion().
      struct Key
      {
          const int* v;
          int operator()(int a) const { return v[a]; }
      };

      struct Incidence
      {
          int cell;
          const int* begin() const { return &cell; }
      };

      struct Connectivity
      {
          const Cube* cube;
          Key getPolytope(int d, size_t f) const
          {
            return Key{d == 2 ? cube->faces[f].data() : cube->cells[f].data()};
          }
          Incidence getIncidence(std::pair<int, int>, size_t f) const
          {
            return Incidence{cube->faceCell[f]};
          }
      };

      size_t getVertexCount() const { return X.size(); }
      size_t getFaceCount() const { return faces.size(); }
      bool isBoundary(size_t) const { return true; }
      std::optional<Rodin::Geometry::Attribute> getAttribute(int, size_t f) const
      {
        return static_cast<Rodin::Geometry::Attribute>(faceLabel[f]);
      }
      Connectivity getConnectivity() const { return Connectivity{this}; }
      Eigen::Vector3d getVertexCoordinates(int v) const
      {
        return Eigen::Vector3d(X[v][0], X[v][1], X[v][2]);
      }
  };

  /// The scalar space: the dof of a vertex is its index.
  struct Space
  {
      Eigen::Matrix<int, 1, 1> getDOFs(int, int v) const
      {
        Eigen::Matrix<int, 1, 1> d;
        d(0) = v;
        return d;
      }
  };

  FlowData flowData(const Cube& c)
  {
    FlowData d;
    const int N = static_cast<int>(c.X.size());
    d.nodes = N;
    d.cells = static_cast<int>(c.cells.size());
    std::vector<int> cv;
    for (const auto& t : c.cells)
      cv.insert(cv.end(), t.begin(), t.end());
    d.cellVertices = upload("cv", cv.data(), cv.size());
    std::vector<Real> x(3 * N);
    for (int i = 0; i < N; ++i)
      for (int k = 0; k < 3; ++k)
        x[i + k * N] = c.X[i][k];
    d.coordinates = upload("x", x.data(), x.size());
    std::vector<std::vector<int>> incident(N);
    std::vector<Real> volume(N, 0);
    for (size_t e = 0; e < c.cells.size(); ++e)
    {
      Real P[4][3], G[4][3];
      for (int a = 0; a < 4; ++a)
        for (int k = 0; k < 3; ++k)
          P[a][k] = c.X[c.cells[e][a]][k];
      const Real share = std::abs(tetrahedronGradients(P, G)) / 24;
      for (int a = 0; a < 4; ++a)
      {
        incident[c.cells[e][a]].push_back(static_cast<int>(e));
        volume[c.cells[e][a]] += share;
      }
    }
    std::vector<int> offsets{0}, cells;
    for (const auto& v : incident)
    {
      cells.insert(cells.end(), v.begin(), v.end());
      offsets.push_back(static_cast<int>(cells.size()));
    }
    d.nodeOffsets = upload("offsets", offsets.data(), offsets.size());
    d.nodeCells = upload("cells", cells.data(), cells.size());
    d.volume = upload("volume", volume.data(), volume.size());
    // Normals of the wall: the normalized sum of the outward normals of its
    // faces (corners and edges lean).
    std::vector<Real> normal(3 * N, 0);
    for (size_t f = 0; f < c.faces.size(); ++f)
    {
      if (c.faceLabel[f] != wall)
        continue;
      Real centre[3] = {0, 0, 0};
      for (int v : c.faces[f])
        for (int k = 0; k < 3; ++k)
          centre[k] += c.X[v][k] / 3;
      for (int v : c.faces[f])
        for (int k = 0; k < 3; ++k)
          normal[v + k * N] += std::abs(centre[k]) < 1e-12 ? -1 : (std::abs(centre[k] - c.L) < 1e-12 ? 1 : 0);
    }
    for (int i = 0; i < N; ++i)
    {
      const Real norm = std::sqrt(normal[i] * normal[i] + normal[i + N] * normal[i + N] +
        normal[i + 2 * N] * normal[i + 2 * N]);
      for (int k = 0; norm > 0 && k < 3; ++k)
        normal[i + k * N] /= norm;
    }
    d.wallNormal = upload("wallNormal", normal.data(), normal.size());
    return d;
  }

  /// The P1/P1 pattern of the flow: every pair of vertices of a cell, all blocks.
  ::Mat flowMatrix(const Cube& c)
  {
    const int N = static_cast<int>(c.X.size());
    std::vector<std::set<int>> adjacent(N);
    for (const auto& t : c.cells)
      for (int a : t)
        for (int b : t)
          adjacent[a].insert(b);
    std::vector<PetscInt> offsets{0}, columns;
    for (int r = 0; r < 4 * N; ++r)
    {
      for (int block = 0; block < 4; ++block)
        for (int b : adjacent[r % N])
          columns.push_back(block * N + b);
      offsets.push_back(static_cast<PetscInt>(columns.size()));
    }
    static std::vector<std::vector<PetscInt>> keep;
    keep.push_back(offsets);
    keep.push_back(columns);
    static std::vector<std::vector<PetscScalar>> values;
    values.emplace_back(columns.size(), 0.0);
    ::Mat A;
    PetscCallAbort(PETSC_COMM_SELF, MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, 4 * N, 4 * N,
      keep[keep.size() - 2].data(), keep.back().data(), values.back().data(), &A));
#ifdef PETSC_HAVE_KOKKOS
    ::Mat B;
    PetscCallAbort(PETSC_COMM_SELF, MatConvert(A, MATAIJKOKKOS, MAT_INITIAL_MATRIX, &B));
    PetscCallAbort(PETSC_COMM_SELF, MatDestroy(&A));
    A = B;
#endif
    return A;
  }

  /// Values, right-hand side and the CSR of an assembled system, on the host.
  struct System
  {
      std::vector<PetscInt> offsets, columns;
      std::vector<Real> values, rhs;

      Real at(PetscInt r, PetscInt c) const
      {
        for (PetscInt e = offsets[r]; e < offsets[r + 1]; ++e)
          if (columns[e] == c)
            return values[e];
        return 0;
      }
  };

  System assemble(const FusedFlow& s, const FusedFields& f, const RealView& pressure,
    const FlowCoefficients& k, ::Mat A, ::Vec b, ::Vec x)
  {
    if (!assembleFused(s, A, b, x, f, pressure, k))
      std::cout << "  (an entry outside the pattern)" << std::endl;
    // On the host, wherever the matrix lives.
    System out;
    const PetscInt* i = nullptr;
    const PetscInt* j = nullptr;
    const PetscScalar* a = nullptr;
    PetscInt rows = 0;
    PetscBool done = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &rows, &i, &j, &done));
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJGetArrayRead(A, &a));
    out.offsets.assign(i, i + rows + 1);
    out.columns.assign(j, j + i[rows]);
    out.values.assign(a, a + i[rows]);
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJRestoreArrayRead(A, &a));
    PetscInt restored = 0;
    PetscCallAbort(PETSC_COMM_SELF,
      MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &restored, &i, &j, &done));
    const PetscScalar* r = nullptr;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayRead(b, &r));
    out.rhs.assign(r, r + rows);
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayRead(b, &r));
    return out;
  }

  RealView randomView(const std::string& name, size_t n, Real scale, std::mt19937& random)
  {
    std::uniform_real_distribution<Real> uniform(-1, 1);
    std::vector<Real> v(n);
    for (auto& x : v)
      x = scale * uniform(random);
    return upload(name, v.data(), n);
  }
}

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard runtime(argc, argv);
  PetscCallAbort(PETSC_COMM_SELF, PetscInitialize(&argc, &argv, nullptr, nullptr));
  {
    const Real L = 0.01; // m
    const Cube cube(5, L);
    const int N = static_cast<int>(cube.X.size());
    FlowData nodal = flowData(cube);
    const Space qh;
    FusedFlow fused = makeFusedFlow(nodal, cube, qh, 2);
    std::cout << N << " vertices, " << cube.cells.size() << " cells, " << cube.faces.size()
              << " boundary faces, " << fused.faces << " mitral" << std::endl;
    std::mt19937 random(3);
    const RealView advecting = randomView("advecting", 3 * N, 0.3, random);
    const RealView past = randomView("past", 3 * N, 0.3, random);
    const RealView velocity = randomView("velocity", 3 * N, 0.3, random);
    const RealView viscosity("viscosity", N), increment("increment", N);
    ::Kokkos::deep_copy(viscosity, 0.0035);
    const RealView extra("extra", 3 * N);
    const RealView pressure = randomView("pressure", N, 100, random);
    const FlowCoefficients k{1060, 1e-3, 1200, 900, 1000, 50, Fluid::CarreauYasuda, true};
    ::Mat A = flowMatrix(cube);
    ::Vec b, x;
    PetscCallAbort(PETSC_COMM_SELF, MatCreateVecs(A, &x, &b));

    std::cout << "1. Lifting of a moving wall" << std::endl;
    {
      const IntView fixed = fused.fixed;
      FusedFields f{advecting, past, velocity, viscosity, increment, extra, extra, extra};
      // With the backflow, whose rim columns are lifted too.
      FlowCoefficients kb = k;
      kb.backflow = 1;
      fused.fixed = IntView("none", N);
      const System full = assemble(fused, f, pressure, kb, A, b, x);
      fused.fixed = fixed;
      const RealView g = randomView("g", 3 * N, 0.05, random);
      f.wallVelocity = g;
      const System lifted = assemble(fused, f, pressure, kb, A, b, x);
      const auto gh = toHost(g);
      std::vector<int> isWall(N);
      {
        ::Kokkos::View<int*, ::Kokkos::HostSpace> h("h", N);
        ::Kokkos::deep_copy(h, fixed);
        for (int i = 0; i < N; ++i)
          isWall[i] = h(i);
      }
      Real worstRow = 0, worstRhs = 0, worstWall = 0, scale = 0;
      for (PetscInt r = 0; r < 4 * N; ++r)
      {
        const int vertex = r % N;
        const bool wallRow = r < 3 * N && isWall[vertex];
        if (wallRow)
        {
          worstWall = std::max(worstWall, std::abs(lifted.rhs[r] - gh(r)) +
            std::abs(lifted.at(r, r) - 1));
          continue;
        }
        Real expected = full.rhs[r];
        for (PetscInt e = full.offsets[r]; e < full.offsets[r + 1]; ++e)
        {
          const PetscInt c = full.columns[e];
          scale = std::max(scale, std::abs(full.values[e]));
          if (c < 3 * N && isWall[c % N])
            expected -= full.values[e] * gh(c);
          else
            worstRow = std::max(worstRow, std::abs(full.values[e] - lifted.at(r, c)));
        }
        worstRhs = std::max(worstRhs, std::abs(expected - lifted.rhs[r]));
      }
      std::printf("  free rows %.1e, right-hand side %.1e, wall rows %.1e (entries up to %.1e)\n",
        worstRow, worstRhs, worstWall, scale);
      check(worstRow < 1e-12 * scale && worstRhs < 1e-10 * scale && worstWall < 1e-14,
        "the moving wall is the full system with its columns lifted");
    }

    std::cout << "2. ALE terms" << std::endl;
    {
      // Uniform w: the same as the convective velocity u* - w.
      std::vector<Real> w0(3 * N), shifted(3 * N);
      const auto ah = toHost(advecting);
      for (int i = 0; i < N; ++i)
        for (int c = 0; c < 3; ++c)
        {
          w0[i + c * N] = 0.1 * (c + 1);
          shifted[i + c * N] = ah(i + c * N) - w0[i + c * N];
        }
      FusedFields moving{advecting, past, velocity, viscosity, increment, extra, extra, extra};
      moving.meshVelocity = upload("w", w0.data(), w0.size());
      FusedFields fixedMesh{upload("shifted", shifted.data(), shifted.size()), past, velocity,
        viscosity, increment, extra, extra, extra};
      const System a = assemble(fused, moving, pressure, k, A, b, x);
      const System c = assemble(fused, fixedMesh, pressure, k, A, b, x);
      Real d = 0, scale = 0;
      for (size_t e = 0; e < a.values.size(); ++e)
      {
        d = std::max(d, std::abs(a.values[e] - c.values[e]));
        scale = std::max(scale, std::abs(a.values[e]));
      }
      Real dr = 0;
      for (size_t r = 0; r < a.rhs.size(); ++r)
        dr = std::max(dr, std::abs(a.rhs[r] - c.rhs[r]));
      std::printf("  uniform w: matrix %.1e, rhs %.1e\n", d / scale, dr);
      check(d < 1e-13 * scale && dr < 1e-10, "uniform w is u* - w");

      // w = beta x e_x: every cell had the volume ratio r = 1 - beta dt at
      // t^n. Against the convective velocity u* - w on a fixed mesh the
      // matrix changes by rho/dt ((1 + r)/2 - 1) M = -rho beta/2 M and, with
      // the history 1 in x, the right-hand side by rho/dt (r - 1) M 1 =
      // -rho beta |V_i|: the rows sum to multiples of the lumped volume.
      const Real beta = 3;
      std::vector<Real> one(3 * N, 0);
      for (int i = 0; i < N; ++i)
        one[i] = 1;
      moving.past = fixedMesh.past = upload("one", one.data(), one.size());
      std::vector<Real> wl(3 * N, 0), sl(3 * N);
      for (int i = 0; i < N; ++i)
      {
        wl[i] = beta * cube.X[i][0];
        for (int cc = 0; cc < 3; ++cc)
          sl[i + cc * N] = ah(i + cc * N) - wl[i + cc * N];
      }
      moving.meshVelocity = upload("wl", wl.data(), wl.size());
      fixedMesh.advecting = upload("sl", sl.data(), sl.size());
      // Every row whole: no wall.
      const IntView wallOf = fused.fixed;
      fused.fixed = IntView("none", N);
      const System m = assemble(fused, moving, pressure, k, A, b, x);
      const System s = assemble(fused, fixedMesh, pressure, k, A, b, x);
      const auto vh = toHost(nodal.volume);
      Real worst = 0, worstRhs = 0;
      fused.fixed = wallOf;
      for (int i = 0; i < N; ++i)
      {
        const PetscInt r = i; // component x
        Real sum = 0;
        for (PetscInt e = m.offsets[r]; e < m.offsets[r + 1]; ++e)
          if (m.columns[e] < N)
            sum += m.values[e] - s.values[e];
        const Real unit = k.rho * beta * vh(i);
        worst = std::max(worst, std::abs(sum + 0.5 * unit) / unit);
        worstRhs = std::max(worstRhs, std::abs(m.rhs[r] - s.rhs[r] + unit) / unit);
      }
      std::printf("  w = %.0f x e_x: rows of the matrix %.1e, of the right-hand side %.1e\n",
        beta, worst, worstRhs);
      check(worst < 1e-10 && worstRhs < 1e-10,
        "conservative BDF1 with the geometric conservation law");
    }

    std::cout << "3. Backflow on the mitral plane (x = L)" << std::endl;
    {
      // u* = (-c, 0, 0) enters through the face x = L, whose outward normal
      // is e_x: beta rho/2 c times the mass of its faces; (c, 0, 0) leaves.
      const Real c = 0.2;
      std::vector<Real> in(3 * N, 0), out(3 * N, 0);
      for (int i = 0; i < N; ++i)
      {
        in[i] = -c;
        out[i] = c;
      }
      std::vector<int> isWall(N);
      {
        ::Kokkos::View<int*, ::Kokkos::HostSpace> h("h", N);
        ::Kokkos::deep_copy(h, fused.fixed);
        for (int i = 0; i < N; ++i)
          isWall[i] = h(i);
      }
      // The expected mass of the mitral faces, on free rows and columns.
      std::map<std::pair<int, int>, Real> mass;
      for (size_t f = 0; f < cube.faces.size(); ++f)
      {
        if (cube.faceLabel[f] != 6)
          continue;
        const auto& v = cube.faces[f];
        const Real area = 0.5 * (L / cube.n) * (L / cube.n);
        for (int a = 0; a < 3; ++a)
          for (int bb = 0; bb < 3; ++bb)
            mass[{v[bb], v[a]}] += area * (a == bb ? 2 : 1) / 12;
      }
      FlowCoefficients with = k, without = k;
      with.backflow = 1;
      Real worstIn = 0, worstOut = 0, scale = 0;
      for (const bool entering : {true, false})
      {
        FusedFields fields{upload("adv", (entering ? in : out).data(), 3 * N), past, velocity,
          viscosity, increment, extra, extra, extra};
        const System on = assemble(fused, fields, pressure, with, A, b, x);
        const System off = assemble(fused, fields, pressure, without, A, b, x);
        for (PetscInt r = 0; r < 3 * N; ++r)
        {
          if (isWall[r % N])
            continue;
          for (PetscInt e = on.offsets[r]; e < on.offsets[r + 1]; ++e)
          {
            const PetscInt col = on.columns[e];
            if (col >= 3 * N || col / N != r / N || isWall[col % N])
              continue; // the columns of the wall are dropped
            const auto it = mass.find({static_cast<int>(r % N), static_cast<int>(col % N)});
            const Real expected =
              entering && it != mass.end() ? 0.5 * k.rho * c * it->second : 0;
            const Real d = std::abs(on.values[e] - off.values[e] - expected);
            scale = std::max(scale, expected);
            (entering ? worstIn : worstOut) = std::max(entering ? worstIn : worstOut, d);
          }
        }
      }
      std::printf("  entering: %.1e, leaving: %.1e (entries up to %.1e)\n", worstIn, worstOut,
        scale);
      check(worstIn < 1e-12 * scale && worstOut < 1e-12 * scale, "beta rho/2 max(-u*.n, 0) (u, v)");
    }

    // The wall of the cube extruded outward by 1 mm into wedges (mm).
    ShellMesh wallMesh;
    {
      std::map<int, int> outer;
      for (int i = 0; i < N; ++i)
        wallMesh.X.push_back({1e3 * cube.X[i][0], 1e3 * cube.X[i][1], 1e3 * cube.X[i][2]});
      for (size_t f = 0; f < cube.faces.size(); ++f)
      {
        if (cube.faceLabel[f] != 4)
          continue;
        Real n[3] = {0, 0, 0}, c[3] = {0, 0, 0};
        for (int v : cube.faces[f])
          for (int kk = 0; kk < 3; ++kk)
            c[kk] += cube.X[v][kk] / 3;
        for (int kk = 0; kk < 3; ++kk)
        {
          if (std::abs(c[kk]) < 1e-12)
            n[kk] = -1;
          else if (std::abs(c[kk] - L) < 1e-12)
            n[kk] = 1;
        }
        std::array<int, 6> w;
        for (int a = 0; a < 3; ++a)
        {
          const int v = cube.faces[f][a];
          w[a] = v;
          // One outer vertex per (vertex, face direction): the corners split.
          const int key = v * 8 + static_cast<int>((n[0] + 1) * 1 + (n[1] + 1) * 3 / 2 + (n[2] + 1) * 2);
          auto it = outer.find(key);
          if (it == outer.end())
          {
            wallMesh.X.push_back({1e3 * cube.X[v][0] + n[0], 1e3 * cube.X[v][1] + n[1],
              1e3 * cube.X[v][2] + n[2]});
            it = outer.emplace(key, static_cast<int>(wallMesh.X.size()) - 1).first;
          }
          w[a + 3] = it->second;
        }
        wallMesh.cells.push_back(w);
      }
    }
    ShellParameters sp;
    sp.verbose = false;
    Shell shell(wallMesh, sp);
    FluidMotion motion = makeFluidMotion(nodal, cube, qh,
      [&] {
        std::vector<int> cv;
        for (const auto& t : cube.cells)
          cv.insert(cv.end(), t.begin(), t.end());
        return cv;
      }(),
      shell);
    std::printf("  %d vertices of the fluid wall, farthest %.1e mm from the endocardium\n",
      motion.wallNodes, motion.projection);

    std::cout << "4. Rigid translation of the wall" << std::endl;
    {
      const Real dt = 1e-3;
      const Real t[3] = {0.2, -0.1, 0.05}; // mm
      std::vector<Real> endo(3 * shell.endocardium().size());
      for (size_t j = 0; j < shell.endocardium().size(); ++j)
        for (int kk = 0; kk < 3; ++kk)
          endo[3 * j + kk] = t[kk];
      const auto area0 = toHost(fused.faceGeometry);
      const auto volume0 = toHost(nodal.volume);
      moveFluidMesh(motion, nodal, fused, endo, dt);
      const auto d = toHost(motion.displacement);
      const auto w = toHost(motion.meshVelocity);
      Real worstD = 0, worstW = 0;
      for (int i = 0; i < N; ++i)
        for (int kk = 0; kk < 3; ++kk)
        {
          worstD = std::max(worstD, std::abs(d(i + kk * N) - 1e-3 * t[kk]));
          worstW = std::max(worstW, std::abs(w(i + kk * N) - 1e-3 * t[kk] / dt));
        }
      const auto area1 = toHost(fused.faceGeometry);
      const auto volume1 = toHost(nodal.volume);
      Real worstA = 0, worstV = 0;
      for (int e = 0; e < area0.size(); ++e)
        worstA = std::max(worstA, std::abs(area1(e) - area0(e)) / L);
      for (int i = 0; i < N; ++i)
        worstV = std::max(worstV, std::abs(volume1(i) - volume0(i)) / volume0(i));
      std::printf("  displacement %.1e m, mesh velocity %.1e m/s, faces %.1e, volumes %.1e; "
                  "%d iterations of the extension\n",
        worstD, worstW, worstA, worstV, static_cast<int>(motion.iterations));
      // To the tolerance of the extension, 1e-7 of the right-hand side.
      check(worstD < 1e-6 * 2e-4 && worstW < 1e-6 * 0.2, "the mesh translates with the wall");
      check(worstA < 1e-5 && worstV < 1e-6, "areas, normals and volumes follow");
      // U = F^-1 (u - w) = u - w with F = I.
      const RealView U("U", 3 * N);
      std::vector<Real> uh(3 * N);
      const auto ah = toHost(advecting);
      for (int e = 0; e < 3 * N; ++e)
        uh[e] = ah(e);
      const RealView uv = upload("u", uh.data(), uh.size());
      referenceVelocity(motion, nodal, uv, U);
      const auto Uh = toHost(U);
      Real worstU = 0;
      for (int e = 0; e < 3 * N; ++e)
        worstU = std::max(worstU, std::abs(Uh(e) - (uh[e] - w(e))));
      std::printf("  U - (u - w): %.1e\n", worstU);
      check(worstU < 1e-6 * 0.2, "the velocity of the reference mesh");
      acceptFluidMesh(motion);

      // d = A X, a shear and a stretch of the mesh.
      const Real Am[3][3] = {{0.10, 0.05, 0}, {0, -0.04, 0.08}, {0.03, 0, 0.06}};
      Real F[3][3], C[3][3];
      for (int r = 0; r < 3; ++r)
        for (int s = 0; s < 3; ++s)
          F[r][s] = (r == s) + Am[r][s];
      for (int r = 0; r < 3; ++r)
        for (int s = 0; s < 3; ++s)
          C[r][s] = F[(r + 1) % 3][(s + 1) % 3] * F[(r + 2) % 3][(s + 2) % 3] -
            F[(r + 1) % 3][(s + 2) % 3] * F[(r + 2) % 3][(s + 1) % 3];
      const Real det = F[0][0] * C[0][0] + F[0][1] * C[0][1] + F[0][2] * C[0][2];
      const auto X = toHost(motion.reference);
      std::vector<Real> dl(3 * N), wl(3 * N, 0);
      for (int i = 0; i < N; ++i)
        for (int r = 0; r < 3; ++r)
        {
          dl[i + r * N] = 0;
          for (int s = 0; s < 3; ++s)
            dl[i + r * N] += Am[r][s] * X(i + s * N);
          wl[i + r * N] = 0.01 * (r + 1);
        }
      ::Kokkos::deep_copy(motion.displacement, upload("dl", dl.data(), dl.size()));
      ::Kokkos::deep_copy(motion.meshVelocity, upload("wl", wl.data(), wl.size()));
      referenceVelocity(motion, nodal, uv, U);
      updateWallNormals(motion, nodal);
      const auto Ul = toHost(U);
      const auto N0 = toHost(motion.referenceNormal);
      const auto n1 = toHost(nodal.wallNormal);
      Real worstUl = 0, worstN = 0;
      for (int i = 0; i < N; ++i)
      {
        Real b[3], norm = 0;
        for (int r = 0; r < 3; ++r)
        {
          Real expected = 0;
          for (int s = 0; s < 3; ++s)
            expected += C[s][r] * (uh[i + s * N] - wl[i + s * N]) / det;
          worstUl = std::max(worstUl, std::abs(Ul(i + r * N) - expected));
          b[r] = C[r][0] * N0(i) + C[r][1] * N0(i + N) + C[r][2] * N0(i + 2 * N);
          norm += b[r] * b[r];
        }
        if (norm == 0)
          continue;
        for (int r = 0; r < 3; ++r)
          worstN = std::max(worstN, std::abs(n1(i + r * N) - b[r] / std::sqrt(norm)));
      }
      std::printf("  d = A X: U %.1e, normals of the wall %.1e\n", worstUl, worstN);
      check(worstUl < 1e-12 && worstN < 1e-12, "F = I + A: U = F^-1 (u - w), n = cof(F) N");
      // Back to rest.
      ::Kokkos::deep_copy(motion.displacement, Real(0));
      ::Kokkos::deep_copy(motion.meshVelocity, Real(0));
      restoreReferenceMesh(motion, nodal);
    }

    std::cout << "5. Forces of the fluid on the wall" << std::endl;
    {
      // Back to the reference geometry for the exact integrals.
      ::Kokkos::deep_copy(nodal.coordinates, motion.reference);
      const Real p0 = 1500, eta = 0.004, gamma = 200;
      std::vector<Real> zero(3 * N, 0), shear(3 * N, 0), pressureHost(N, p0);
      for (int i = 0; i < N; ++i)
        shear[i] = gamma * cube.X[i][2]; // u = (gamma z, 0, 0)
      const RealView eta0("eta", N);
      ::Kokkos::deep_copy(eta0, eta);
      const auto total = [&](const std::vector<Real>& f) {
        std::array<Real, 3> s{0, 0, 0};
        for (size_t j = 0; j < f.size() / 3; ++j)
          for (int kk = 0; kk < 3; ++kk)
            s[kk] += f[3 * j + kk];
        return s;
      };
      // The wall is loaded with p - reference.
      const Real reference = 400;
      const auto onWall = [&](const RealView& u, const std::vector<Real>& p) {
        return wallForces(motion, nodal, u, upload("p", p.data(), p.size()), eta0, reference,
          shell.endocardium().size());
      };
      const auto fp = total(onWall(upload("u0", zero.data(), zero.size()), pressureHost));
      // n out of the fluid; int_wall n = -int_mitral n = -L^2 e_x; N -> mN.
      const Real expected = -1e3 * (p0 - reference) * L * L;
      std::printf("  uniform p: %.6e %.1e %.1e mN (expected %.6e 0 0)\n", fp[0], fp[1], fp[2],
        expected);
      check(std::abs(fp[0] - expected) < 1e-9 * std::abs(expected) &&
          std::abs(fp[1]) + std::abs(fp[2]) < 1e-9 * std::abs(expected),
        "(p - p_ref) int_wall n");
      std::vector<Real> p00(N, reference);
      const auto fs = total(onWall(upload("us", shear.data(), shear.size()), p00));
      // -2 eta D int_wall n = 2 eta D L^2 e_x = eta gamma L^2 e_z.
      const Real expectedShear = 1e3 * eta * gamma * L * L;
      std::printf("  uniform shear: %.1e %.1e %.6e mN (expected 0 0 %.6e)\n", fs[0], fs[1],
        fs[2], expectedShear);
      check(std::abs(fs[2] - expectedShear) < 1e-9 * expectedShear &&
          std::abs(fs[0]) + std::abs(fs[1]) < 1e-9 * expectedShear,
        "-2 eta D int_wall n");
    }
    PetscCallAbort(PETSC_COMM_SELF, MatDestroy(&A));
    PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&x));
    PetscCallAbort(PETSC_COMM_SELF, VecDestroy(&b));
  }
  PetscCallAbort(PETSC_COMM_SELF, PetscFinalize());
  std::cout << (failures ? "FAILED" : "all checks passed") << std::endl;
  return failures ? 1 : 0;
}

  // Preconditioner of the velocity block of the flow with a moving wall, for
  // solver=schur (-fieldsplit_u_pc_type wall). Away from the wall the block is
  // close to its diagonal, and the inverse of the 3x3 block of each vertex does.
  // The stiffness of the wall, dt K_T, couples its vertices with each other
  // much more than with the fluid: the vertices whose velocity components are
  // coupled with those of another vertex (the wall, and the mitral plane when
  // the impedance of the valve acts on it) are gathered in one matrix, and a
  // Chebyshev polynomial of that matrix replaces the inverse by vertex on them.
  // The polynomial is a fixed linear operator with no inner product, so any
  // Krylov method takes it and it runs whole on the device.
  // Included inside the anonymous namespace of AtriumThrombosis.cpp, after
  // fsi/blockjacobi.inc.

  /// Steps of the Chebyshev polynomial, one product with the matrix each.
  constexpr int wallSteps = 16;
  /// Products of the power iteration that estimates the largest eigenvalue.
  constexpr int wallPowerSteps = 20;
  /// The interval of the polynomial, as fractions of that estimate: the ones of
  /// the smoothers of PETSc. The power iteration estimates from below.
  constexpr Real wallLowerFraction = 0.1, wallUpperFraction = 1.1;

  /// @brief The preconditioner of the velocity block (file header).
  struct WallBlock
  {
      int nodes = 0;    ///< Vertices of the mesh.
      int coupled = 0;  ///< Vertices gathered in the matrix of the wall.
      RealView inverse; ///< Nine per vertex of the mesh, by rows.
      IntView local;    ///< Position in the wall of a vertex of the mesh, or -1.
      IntView vertex;   ///< Vertex of the mesh at a position in the wall.
      IntView offsets;  ///< Of the blocks of a row of the wall matrix.
      IntView columns;  ///< Positions in the wall.
      RealView blocks;  ///< Nine per block, by rows.
      RealView residual, direction, solution;
      Real upper = 0;   ///< Estimate of the largest eigenvalue of D^-1 A.

      /// @brief out = scale in + sign A d on the wall; out may be in.
      void combine(const RealView& in, const RealView& d, const RealView& out, Real scale,
        Real sign) const
      {
        const auto rows = offsets, neighbours = columns;
        const auto matrix = blocks;
        ::Kokkos::parallel_for(
          "WallBlock::combine", ::Kokkos::RangePolicy<Exec>(0, coupled),
          KOKKOS_LAMBDA(const int w) {
            Real y[3] = {0, 0, 0};
            for (int e = rows(w); e < rows(w + 1); ++e)
            {
              const int j = neighbours(e);
              for (int r = 0; r < 3; ++r)
              {
                for (int c = 0; c < 3; ++c)
                  y[r] += matrix(9 * e + 3 * r + c) * d(3 * j + c);
              }
            }
            for (int r = 0; r < 3; ++r)
              out(3 * w + r) = scale * in(3 * w + r) + sign * y[r];
          });
      }

      /// @brief d = a d + b D^-1 r and, in the same pass, z = z + d.
      void advance(Real a, Real b) const
      {
        const auto D = inverse, r = residual, d = direction, z = solution;
        const auto vertices = vertex;
        ::Kokkos::parallel_for(
          "WallBlock::advance", ::Kokkos::RangePolicy<Exec>(0, coupled),
          KOKKOS_LAMBDA(const int w) {
            const int i = vertices(w);
            for (int k = 0; k < 3; ++k)
            {
              const Real y = D(9 * i + 3 * k) * r(3 * w) + D(9 * i + 3 * k + 1) * r(3 * w + 1) +
                D(9 * i + 3 * k + 2) * r(3 * w + 2);
              d(3 * w + k) = a * d(3 * w + k) + b * y;
              z(3 * w + k) += d(3 * w + k);
            }
          });
      }

      /// @brief Largest entry of a field of the wall.
      Real largest(const RealView& field) const
      {
        Real value = 0;
        ::Kokkos::parallel_reduce(
          "WallBlock::largest", ::Kokkos::RangePolicy<Exec>(0, 3 * coupled),
          KOKKOS_LAMBDA(const int k, Real& m) {
            m = ::Kokkos::max(m, ::Kokkos::abs(field(k)));
          },
          ::Kokkos::Max<Real>(value));
        return value;
      }

      /// @brief Power iteration on D^-1 A for the interval of the polynomial.
      void estimate()
      {
        // A start with no symmetry: a smooth one hides the largest eigenvalue.
        const auto d = direction;
        ::Kokkos::parallel_for(
          "WallBlock::start", ::Kokkos::RangePolicy<Exec>(0, 3 * coupled),
          KOKKOS_LAMBDA(const int k) {
            d(k) = ((k * 7919L) % 1009) / Real(504.5) - 1;
          });
        upper = 1;
        for (int step = 0; step < wallPowerSteps; ++step)
        {
          combine(residual, direction, residual, 0, 1);
          advance(0, 1);
          upper = largest(direction);
          const Real scale = 1 / upper;
          ::Kokkos::parallel_for(
            "WallBlock::scale", ::Kokkos::RangePolicy<Exec>(0, 3 * coupled),
            KOKKOS_LAMBDA(const int k) { d(k) *= scale; });
        }
      }

      /// @brief Leaves in solution the polynomial applied to residual.
      void solve() const
      {
        const Real a = wallLowerFraction * upper, b = wallUpperFraction * upper;
        const Real centre = (b + a) / 2, half = (b - a) / 2;
        const Real sigma = centre / half;
        Real rho = 1 / sigma;
        ::Kokkos::deep_copy(solution, 0);
        advance(0, 1 / centre);
        for (int step = 1; step < wallSteps; ++step)
        {
          combine(residual, direction, residual, 1, -1);
          const Real next = 1 / (2 * sigma - rho);
          advance(next * rho, 2 * next / half);
          rho = next;
        }
      }
  };

  /// @brief Whether a vertex is coupled across components with another one.
  template <class Values>
  KOKKOS_INLINE_FUNCTION bool couplesComponents(const PetscInt* offsets,
    const PetscInt* columns, const Values& values, int nodes, int i)
  {
    for (int r = 0; r < 3; ++r)
    {
      for (PetscInt e = offsets[i + r * nodes]; e < offsets[i + r * nodes + 1]; ++e)
      {
        if (values(e) != 0 && columns[e] / nodes != r && columns[e] % nodes != i)
          return true;
      }
    }
    return false;
  }

  /// @brief Gathers the vertices of the wall and the graph of their matrix.
  template <class Values>
  void gatherWall(WallBlock& wall, const PetscInt* offsets, const PetscInt* columns,
    const Values& values)
  {
    const int N = wall.nodes;
    const IntView local("WallBlock::local", N);
    ::Kokkos::parallel_scan(
      "WallBlock::number", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i, int& count, const bool last) {
        const bool in = couplesComponents(offsets, columns, values, N, i);
        if (last)
          local(i) = in ? count : -1;
        count += in;
      },
      wall.coupled);
    const int n = wall.coupled;
    const IntView vertex("WallBlock::vertex", n), rows("WallBlock::offsets", n + 1);
    ::Kokkos::parallel_for(
      "WallBlock::vertices", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        if (local(i) >= 0)
          vertex(local(i)) = i;
      });
    // The neighbours of a vertex are the columns of its first component.
    int size = 0;
    ::Kokkos::parallel_scan(
      "WallBlock::count", ::Kokkos::RangePolicy<Exec>(0, n + 1),
      KOKKOS_LAMBDA(const int w, int& count, const bool last) {
        if (last)
          rows(w) = count;
        if (w == n)
          return;
        const int i = vertex(w);
        for (PetscInt e = offsets[i]; e < offsets[i + 1]; ++e)
          count += columns[e] < N && local(columns[e]) >= 0;
      },
      size);
    const IntView neighbours("WallBlock::columns", size);
    ::Kokkos::parallel_for(
      "WallBlock::neighbours", ::Kokkos::RangePolicy<Exec>(0, n), KOKKOS_LAMBDA(const int w) {
        const int i = vertex(w);
        int next = rows(w);
        for (PetscInt e = offsets[i]; e < offsets[i + 1]; ++e)
        {
          if (columns[e] < N && local(columns[e]) >= 0)
            neighbours(next++) = local(columns[e]);
        }
      });
    wall.local = local;
    wall.vertex = vertex;
    wall.offsets = rows;
    wall.columns = neighbours;
    wall.blocks = RealView("WallBlock::blocks", 9 * static_cast<size_t>(size));
    wall.residual = RealView("WallBlock::residual", 3 * static_cast<size_t>(n));
    wall.direction = RealView("WallBlock::direction", 3 * static_cast<size_t>(n));
    wall.solution = RealView("WallBlock::solution", 3 * static_cast<size_t>(n));
  }

  /// @brief Copies the values of the wall and the inverses of the vertices.
  template <class Values>
  void fillWall(WallBlock& wall, const PetscInt* offsets, const PetscInt* columns,
    const Values& values)
  {
    const int N = wall.nodes;
    const auto inverse = wall.inverse, blocks = wall.blocks;
    ::Kokkos::parallel_for(
      "WallBlock::invert", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        Real B[3][3];
        invertVertexBlock(offsets, columns, values, N, i, B);
        for (int r = 0; r < 3; ++r)
        {
          for (int c = 0; c < 3; ++c)
            inverse(9 * i + 3 * r + c) = B[r][c];
        }
      });
    const auto vertex = wall.vertex, rows = wall.offsets, neighbours = wall.columns;
    ::Kokkos::parallel_for(
      "WallBlock::copy", ::Kokkos::RangePolicy<Exec>(0, wall.coupled),
      KOKKOS_LAMBDA(const int w) {
        const int i = vertex(w);
        for (int e = rows(w); e < rows(w + 1); ++e)
        {
          const int j = vertex(neighbours(e));
          for (int r = 0; r < 3; ++r)
          {
            for (int c = 0; c < 3; ++c)
            {
              const PetscInt k = locate(offsets, columns, i + r * N, j + c * N);
              blocks(9 * e + 3 * r + c) = k < 0 ? Real(0) : values(k);
            }
          }
        }
      });
  }

  /// @brief PCShell set-up, from the velocity block of the matrix of the step.
  PetscErrorCode setUpWallBlock(::PC pc)
  {
    PetscFunctionBeginUser;
    WallBlock* wall = nullptr;
    PetscCall(PCShellGetContext(pc, &wall));
    ::Mat A = nullptr, P = nullptr;
    PetscCall(PCGetOperators(pc, &A, &P));
    PetscInt unknowns = 0;
    PetscCall(MatGetLocalSize(P, &unknowns, nullptr));
    const PetscInt* offsets = nullptr;
    const PetscInt* columns = nullptr;
    PetscMemType type;
    PetscCall(MatSeqAIJGetCSRAndMemType(P, &offsets, &columns, nullptr, &type));
    ::Kokkos::View<const PetscScalar*> values;
    PetscCall(MatSeqAIJGetKokkosView(P, &values));
    const int N = static_cast<int>(unknowns / 3);
    // The set of the wall is kept while no vertex outside it is coupled.
    int strangers = 0;
    if (wall->nodes == N)
    {
      const auto local = wall->local;
      ::Kokkos::parallel_reduce(
        "WallBlock::strangers", ::Kokkos::RangePolicy<Exec>(0, N),
        KOKKOS_LAMBDA(const int i, int& count) {
          count += local(i) < 0 && couplesComponents(offsets, columns, values, N, i);
        },
        strangers);
    }
    if (wall->nodes != N || strangers > 0)
    {
      wall->nodes = N;
      wall->inverse = RealView("WallBlock::inverse", 9 * static_cast<size_t>(N));
      gatherWall(*wall, offsets, columns, values);
    }
    fillWall(*wall, offsets, columns, values);
    if (wall->coupled > 0)
      wall->estimate();
    PetscCall(MatSeqAIJRestoreKokkosView(P, &values));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  /// @brief PCShell apply: y = M^-1 x.
  PetscErrorCode applyWallBlock(::PC pc, ::Vec x, ::Vec y)
  {
    PetscFunctionBeginUser;
    WallBlock* wall = nullptr;
    PetscCall(PCShellGetContext(pc, &wall));
    const PetscScalar* in = nullptr;
    PetscScalar* out = nullptr;
    PetscMemType type;
    PetscCall(VecGetArrayReadAndMemType(x, &in, &type));
    PetscCall(VecGetArrayWriteAndMemType(y, &out, &type));
    const int N = wall->nodes;
    const ::Kokkos::View<const PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> a(in, 3 * N);
    const ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> b(out, 3 * N);
    const auto vertex = wall->vertex;
    if (wall->coupled > 0)
    {
      const auto residual = wall->residual;
      ::Kokkos::parallel_for(
        "WallBlock::restrict", ::Kokkos::RangePolicy<Exec>(0, wall->coupled),
        KOKKOS_LAMBDA(const int w) {
          for (int k = 0; k < 3; ++k)
            residual(3 * w + k) = a(vertex(w) + k * N);
        });
      wall->solve();
    }
    const auto inverse = wall->inverse, solution = wall->solution;
    const auto local = wall->local;
    ::Kokkos::parallel_for(
      "WallBlock::apply", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        const int w = local(i);
        const Real v[3] = {a(i), a(i + N), a(i + 2 * N)};
        for (int k = 0; k < 3; ++k)
        {
          b(i + k * N) = w >= 0
            ? solution(3 * w + k)
            : inverse(9 * i + 3 * k) * v[0] + inverse(9 * i + 3 * k + 1) * v[1] +
              inverse(9 * i + 3 * k + 2) * v[2];
        }
      });
    PetscCall(VecRestoreArrayReadAndMemType(x, &in));
    PetscCall(VecRestoreArrayWriteAndMemType(y, &out));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  /// @brief PCShell destroy.
  PetscErrorCode destroyWallBlock(::PC pc)
  {
    PetscFunctionBeginUser;
    WallBlock* wall = nullptr;
    PetscCall(PCShellGetContext(pc, &wall));
    delete wall;
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  /// @brief Constructor of the preconditioner type "wall": a PCShell that owns
  ///        its WallBlock.
  PetscErrorCode createWallBlock(::PC pc)
  {
    PetscFunctionBeginUser;
    PetscCall(PCSetType(pc, PCSHELL));
    PetscCall(PCShellSetContext(pc, new WallBlock));
    PetscCall(PCShellSetSetUp(pc, setUpWallBlock));
    PetscCall(PCShellSetApply(pc, applyWallBlock));
    PetscCall(PCShellSetDestroy(pc, destroyWallBlock));
    PetscCall(PCShellSetName(pc, "wall"));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

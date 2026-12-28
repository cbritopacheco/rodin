  // Preconditioner of the velocity block of the flow for solver=schur
  // (-fieldsplit_u_pc_type wall). Over most of the mesh the block is close to
  // its diagonal, and the inverse of the 3x3 block of each vertex does. Two
  // terms couple the vertices of a surface with each other much more than with
  // the rest of the fluid: the impedance of the closed mitral valve and, when
  // the wall moves, its stiffness dt K_T. Those vertices, the ones whose
  // velocity components are coupled with those of another vertex, are gathered
  // in one matrix, called of the wall below, and conjugate gradients solve it
  // to a coarse tolerance.
  // The matrix of a real wall has a condition number of 4e4: it is stiff in its
  // plane and soft across it, and its triangles are uneven. The iterations of
  // the flow follow the error on it: 647 with a polynomial of 16 products, 49
  // with these gradients, 43 with the exact inverse. The preconditioner is not a
  // fixed operator, so the method must be a flexible one, as FGMRES is.
  // The gradients need a symmetric matrix. The convection of the blood next to
  // the wall is antisymmetric: small in the norm, but up to 5 % of the diagonal
  // in the soft direction. With it they stopped too soon once the mitral valve
  // opened (39 of 40 times) and FGMRES stalled. The wall takes the symmetric part.
  // Included inside the anonymous namespace of the programs, after
  // rheology/fused.inc.

  /// Reduction of the residual of the wall, in the norm of its preconditioner.
  constexpr Real wallTolerance = 0.03;
  /// Most products with the matrix of the wall in one application.
  constexpr int wallProducts = 1000;

  /// @brief Inverse of the 3x3 block of the velocity of a vertex, or of its symmetric part.
  /// @tparam Symmetric Whether to take the symmetric part, as conjugate gradients need.
  /// @param offsets, columns, values The CSR matrix, by components: entry
  ///        (i + r nodes, j + c nodes) couples vertices i and j.
  /// @param nodes Vertices. @param i Vertex. @param out The inverse.
  template <bool Symmetric = false, class Values>
  KOKKOS_INLINE_FUNCTION void invertVertexBlock(const PetscInt* offsets,
    const PetscInt* columns, const Values& values, int nodes, int i, Real (&out)[3][3])
  {
    Real B[3][3];
    for (int r = 0; r < 3; ++r)
    {
      for (int c = 0; c < 3; ++c)
      {
        const PetscInt e = locate(offsets, columns, i + r * nodes, i + c * nodes);
        B[r][c] = e < 0 ? Real(0) : values(e);
      }
    }
    if constexpr (Symmetric)
    {
      for (int r = 0; r < 3; ++r)
      {
        for (int c = 0; c < r; ++c)
          B[r][c] = B[c][r] = Real(0.5) * (B[r][c] + B[c][r]);
      }
    }
    const Real det = determinant(B);
    adjugate(B, out);
    for (int r = 0; r < 3; ++r)
    {
      for (int c = 0; c < 3; ++c)
        out[r][c] /= det;
    }
  }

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
      RealView residual, solution;
      RealView descent;   ///< z = D^-1 r, with D the blocks of the vertices.
      RealView product;   ///< A z.
      RealView direction; ///< p.
      RealView image;     ///< A p.

      /// @brief The scalar products of an iteration.
      struct Products
      {
          Real residual = 0;  ///< r . z
          Real curvature = 0; ///< z . A z
      };

      /// @brief Computes A z and, in the same pass, the scalar products.
      Products multiply() const
      {
        const auto rows = offsets, neighbours = columns;
        const auto matrix = blocks, r = residual, z = descent, out = product;
        Products products;
        ::Kokkos::parallel_reduce(
          "WallBlock::multiply", ::Kokkos::RangePolicy<Exec>(0, coupled),
          KOKKOS_LAMBDA(const int w, Real& rz, Real& zAz) {
            Real y[3] = {0, 0, 0};
            for (int e = rows(w); e < rows(w + 1); ++e)
            {
              const int j = neighbours(e);
              for (int k = 0; k < 3; ++k)
              {
                for (int c = 0; c < 3; ++c)
                  y[k] += matrix(9 * e + 3 * k + c) * z(3 * j + c);
              }
            }
            for (int k = 0; k < 3; ++k)
            {
              out(3 * w + k) = y[k];
              rz += r(3 * w + k) * z(3 * w + k);
              zAz += z(3 * w + k) * y[k];
            }
          },
          products.residual, products.curvature);
        return products;
      }

      /// @brief p = z + b p, then x = x + a p, r = r - a A p and z = D^-1 r. It
      ///        starts the iteration if first: from zero, with p = 0.
      void advance(Real a, Real b, bool first = false) const
      {
        const auto D = inverse, r = residual, x = solution;
        const auto z = descent, Az = product, p = direction, Ap = image;
        const auto vertices = vertex;
        ::Kokkos::parallel_for(
          "WallBlock::advance", ::Kokkos::RangePolicy<Exec>(0, coupled),
          KOKKOS_LAMBDA(const int w) {
            for (int k = 3 * w; k < 3 * w + 3; ++k)
            {
              p(k) = first ? Real(0) : z(k) + b * p(k);
              Ap(k) = first ? Real(0) : Az(k) + b * Ap(k);
              x(k) = first ? Real(0) : x(k) + a * p(k);
              r(k) -= a * Ap(k);
            }
            const int i = vertices(w);
            for (int k = 0; k < 3; ++k)
            {
              z(3 * w + k) = D(9 * i + 3 * k) * r(3 * w) +
                D(9 * i + 3 * k + 1) * r(3 * w + 1) + D(9 * i + 3 * k + 2) * r(3 * w + 2);
            }
          });
      }

      /**
       * @brief Leaves in solution that of the wall for the load in residual.
       *
       * Conjugate gradients with one reduction per iteration (Chronopoulos and
       * Gear 1989): each one waits for the device.
       * @return Products with the matrix.
       */
      int solve() const
      {
        advance(0, 0, true);
        Real target = 0, previous = 0, step = 0;
        for (int k = 0; k < wallProducts; ++k)
        {
          const auto [rz, zAz] = multiply();
          if (k == 0)
            target = wallTolerance * wallTolerance * rz;
          const Real b = k == 0 ? 0 : rz / previous;
          const Real curvature = k == 0 ? zAz : zAz - b * rz / step;
          // Written so that a NaN stops too.
          if (!(rz > target && curvature > 0))
            return k + 1;
          step = rz / curvature;
          previous = rz;
          advance(step, b);
        }
        return wallProducts;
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
    for (RealView* field : {&wall.solution, &wall.descent, &wall.product,
           &wall.direction, &wall.image})
      *field = RealView("WallBlock::field", 3 * static_cast<size_t>(n));
  }

  /// @brief Copies the symmetric part of the wall and the inverses of the vertices.
  template <class Values>
  void fillWall(WallBlock& wall, const PetscInt* offsets, const PetscInt* columns,
    const Values& values)
  {
    const int N = wall.nodes;
    const auto inverse = wall.inverse, blocks = wall.blocks;
    ::Kokkos::parallel_for(
      "WallBlock::invert", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        Real B[3][3];
        invertVertexBlock<true>(offsets, columns, values, N, i, B);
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
              const PetscInt t = locate(offsets, columns, j + c * N, i + r * N);
              blocks(9 * e + 3 * r + c) = Real(0.5) *
                ((k < 0 ? Real(0) : values(k)) + (t < 0 ? Real(0) : values(t)));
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

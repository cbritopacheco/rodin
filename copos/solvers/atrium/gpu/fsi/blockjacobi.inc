  // Preconditioner of the flow with a moving wall: Jacobi by vertex, that is
  // the inverse of the 3x3 block of the velocity of each vertex and of the
  // diagonal entry of its pressure. A wall resists a stretch in its plane and
  // hardly a motion across it; the diagonal alone, in the axes of the mesh,
  // does not see that anisotropy, the block does. Away from the wall the block
  // is diagonal and this is the Jacobi preconditioner. Runs on the device.
  // Included inside the anonymous namespace of AtriumThrombosis.cpp, after
  // rheology/fused.inc.

  /// @brief Inverse of the 3x3 block of the velocity of a vertex.
  /// @param offsets, columns, values The CSR matrix, by components: entry
  ///        (i + r nodes, j + c nodes) couples vertices i and j.
  /// @param nodes Vertices. @param i Vertex. @param out The inverse.
  template <class Values>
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
    const Real det = determinant(B);
    adjugate(B, out);
    for (int r = 0; r < 3; ++r)
    {
      for (int c = 0; c < 3; ++c)
        out[r][c] /= det;
    }
  }

  /// @brief Inverses of the vertex blocks, set up from the matrix of a step.
  struct VertexJacobi
  {
      int nodes = 0;
      RealView inverse; ///< Nine per vertex, by rows, then one per pressure.
  };

  /// @brief PCShell set-up: inverts the blocks of the matrix of the step.
  PetscErrorCode setUpVertexJacobi(::PC pc)
  {
    PetscFunctionBeginUser;
    VertexJacobi* context = nullptr;
    PetscCall(PCShellGetContext(pc, &context));
    ::Mat A = nullptr, P = nullptr;
    PetscCall(PCGetOperators(pc, &A, &P));
    const PetscInt* offsets = nullptr;
    const PetscInt* columns = nullptr;
    PetscMemType type;
    PetscCall(MatSeqAIJGetCSRAndMemType(P, &offsets, &columns, nullptr, &type));
    ::Kokkos::View<const PetscScalar*> values;
    PetscCall(MatSeqAIJGetKokkosView(P, &values));
    const int N = context->nodes;
    const auto inverse = context->inverse;
    ::Kokkos::parallel_for(
      "VertexJacobi::setUp", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        Real B[3][3];
        invertVertexBlock(offsets, columns, values, N, i, B);
        for (int r = 0; r < 3; ++r)
        {
          for (int c = 0; c < 3; ++c)
            inverse(9 * i + 3 * r + c) = B[r][c];
        }
        const PetscInt e = locate(offsets, columns, 3 * N + i, 3 * N + i);
        inverse(9 * N + i) = 1 / values(e);
      });
    PetscCall(MatSeqAIJRestoreKokkosView(P, &values));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  /// @brief PCShell apply: y = M^-1 x.
  PetscErrorCode applyVertexJacobi(::PC pc, ::Vec x, ::Vec y)
  {
    PetscFunctionBeginUser;
    VertexJacobi* context = nullptr;
    PetscCall(PCShellGetContext(pc, &context));
    const PetscScalar* in = nullptr;
    PetscScalar* out = nullptr;
    PetscMemType type;
    PetscCall(VecGetArrayReadAndMemType(x, &in, &type));
    PetscCall(VecGetArrayWriteAndMemType(y, &out, &type));
    const int N = context->nodes;
    const auto inverse = context->inverse;
    const ::Kokkos::View<const PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> a(in, 4 * N);
    const ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> b(out, 4 * N);
    ::Kokkos::parallel_for(
      "VertexJacobi::apply", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        const Real v[3] = {a(i), a(i + N), a(i + 2 * N)};
        for (int r = 0; r < 3; ++r)
        {
          b(i + r * N) = inverse(9 * i + 3 * r) * v[0] + inverse(9 * i + 3 * r + 1) * v[1] +
            inverse(9 * i + 3 * r + 2) * v[2];
        }
        b(3 * N + i) = inverse(9 * N + i) * a(3 * N + i);
      });
    PetscCall(VecRestoreArrayReadAndMemType(x, &in));
    PetscCall(VecRestoreArrayWriteAndMemType(y, &out));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  /// @brief Makes the vertex Jacobi the preconditioner of a solver, unless the
  ///        PETSc options name one. @return Whether it was installed.
  bool useVertexJacobi(::KSP ksp, VertexJacobi& context, int nodes)
  {
    PetscBool given = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, "-pc_type", &given));
    if (given)
      return false;
    context.nodes = nodes;
    context.inverse = RealView("VertexJacobi::inverse", 10 * static_cast<size_t>(nodes));
    ::PC pc;
    PetscCallAbort(PETSC_COMM_SELF, KSPGetPC(ksp, &pc));
    PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, PCSHELL));
    PetscCallAbort(PETSC_COMM_SELF, PCShellSetContext(pc, &context));
    PetscCallAbort(PETSC_COMM_SELF, PCShellSetSetUp(pc, setUpVertexJacobi));
    PetscCallAbort(PETSC_COMM_SELF, PCShellSetApply(pc, applyVertexJacobi));
    PetscCallAbort(PETSC_COMM_SELF, PCShellSetName(pc, "vertex Jacobi"));
    return true;
  }

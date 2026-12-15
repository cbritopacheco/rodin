  // The fluid side of the fluid-structure interaction of AtriumThrombosis.cpp
  // (fsi=<wall mesh>): the motion of the fluid mesh (ALE), the transfer of
  // displacements and forces across the endocardium, and the velocity of a
  // moving-mesh cycle in the frame of the reference mesh for the species.
  // Included verbatim inside the anonymous namespace of the driver, after
  // rheology/fused.inc, fsi/shell.inc and fsi/interface.inc.
  //
  // Interface. The wall of the fluid (label 4) and the endocardium of the
  // wedges need not be conforming: each vertex of the wall is projected once
  // on the closest endocardial triangle of the reference geometry. Its
  // displacement is the barycentric interpolation of the wall, and its force
  // returns to the three vertices of that triangle with the same weights,
  // which conserves the total force and the work.
  //
  // Mesh. The displacement of the fluid mesh is the harmonic extension of
  // that of its boundary, -div(k grad d) = 0 on the reference mesh with
  // k = |K|_mean/|K| (small cells, near the wall, move almost rigidly): the
  // wall takes the displacement of the endocardium, the caps of the veins stay
  // fixed (as do the rims of the veins in the wall) and the mitral plane
  // slides. Conjugate gradients on the device solve it (options -ale_ksp_*,
  // -ale_pc_*), from the last displacement. The mesh velocity is
  // w = (d^{n+1} - d^n)/dt, the velocity of the wall in the fluid.
  //
  // Forces. The fluid acts on the wall with -sigma n = p n - 2 eta D(u) n, n
  // the normal out of the fluid, integrated over every face of the wall with
  // the gradient of its cell: consistent in p, lumped in the viscous term.

  /**
   * @brief Moving fluid mesh: reference geometry, displacement, mesh velocity
   *        and the geometry of the openings that follows it.
   */
  struct FluidMotion
  {
      int nodes = 0, cells = 0;
      RealView reference;       ///< X, 3 N by component (m).
      RealView referenceNormal; ///< Unit normals of the vertices of the wall on X.
      RealView displacement;    ///< d^{n+1} (trial of the iteration).
      RealView previous;        ///< d^n.
      RealView meshVelocity;    ///< w = (d^{n+1} - d^n)/dt.
      IntView kind;             ///< 0 free, 1 wall, 2 fixed (veins).
      RealView stiffness;       ///< k of the harmonic extension, by cell.
      // Faces of the wall: their vertices and the cell they bound.
      int wallFaces = 0;
      IntView wallFaceVertices;
      IntView wallFaceCell;
      RealView force;           ///< On the wall (N), 3 N by component.
      // Interface: by vertex of the wall, the endocardial vertices of its
      // triangle (indices of Shell::endocardium()) and their weights.
      int wallNodes = 0;
      IntView wallNode;         ///< Vertex of the fluid.
      IntView wallTriangle;     ///< 3 per vertex of the wall.
      RealView wallWeight;      ///< 3 per vertex of the wall.
      std::vector<int> hostWallTriangle;
      std::vector<Real> hostWallWeight;
      Real projection = 0;      ///< Largest distance of a vertex to the endocardium (mm).
      // Mitral functionals on the current geometry: int phi n and int phi.
      RealView mitralFlux, mitralMean;
      // Harmonic extension.
      ::Mat A = nullptr;
      ::KSP ksp = nullptr;
      ::Vec x = nullptr, b = nullptr;
      PetscInt iterations = 0;  ///< Of the last extension, three components.
  };

  /// @brief Gradients of the barycentric coordinates of a tetrahedron, rows
  ///        of J^-1. @return det J.
  KOKKOS_INLINE_FUNCTION Real tetrahedronGradients(const Real X[4][3], Real G[4][3])
  {
    Real J[3][3];
    for (int k = 0; k < 3; ++k)
    {
      for (int m = 0; m < 3; ++m)
        J[k][m] = X[m + 1][k] - X[0][k];
    }
    const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
      J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
      J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    G[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
    G[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
    G[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
    G[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
    G[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
    G[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
    G[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
    G[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
    G[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
    for (int k = 0; k < 3; ++k)
      G[0][k] = -(G[1][k] + G[2][k] + G[3][k]);
    return det;
  }

  /**
   * @brief Deformation gradient of the mesh at a vertex, F = I + grad_X d
   *        with grad_X d the mean of its cells weighted by their reference
   *        volume; and the cofactor matrix C = det(F) F^-T.
   */
  struct VertexDeformation
  {
      int nodes;
      RealView reference, displacement;
      IntView cellVertices, nodeOffsets, nodeCells;

      KOKKOS_INLINE_FUNCTION void operator()(int i, Real F[3][3], Real C[3][3]) const
      {
        Real H[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, weight = 0;
        for (int e = nodeOffsets(i); e < nodeOffsets(i + 1); ++e)
        {
          const int c = nodeCells(e);
          int v[4];
          Real P[4][3], G[4][3];
          for (int a = 0; a < 4; ++a)
          {
            v[a] = cellVertices(4 * c + a);
            for (int k = 0; k < 3; ++k)
              P[a][k] = reference(v[a] + k * nodes);
          }
          const Real volume = ::Kokkos::abs(tetrahedronGradients(P, G));
          for (int r = 0; r < 3; ++r)
          {
            for (int s = 0; s < 3; ++s)
            {
              for (int a = 0; a < 4; ++a)
                H[r][s] += volume * displacement(v[a] + r * nodes) * G[a][s];
            }
          }
          weight += volume;
        }
        for (int r = 0; r < 3; ++r)
        {
          for (int s = 0; s < 3; ++s)
            F[r][s] = (r == s ? 1 : 0) + H[r][s] / weight;
        }
        for (int r = 0; r < 3; ++r)
        {
          for (int s = 0; s < 3; ++s)
          {
            const int r1 = (r + 1) % 3, r2 = (r + 2) % 3, s1 = (s + 1) % 3, s2 = (s + 2) % 3;
            C[r][s] = F[r1][s1] * F[r2][s2] - F[r1][s2] * F[r2][s1];
          }
        }
      }
  };

  /**
   * @brief Sets up the motion of the fluid mesh and its interface with the
   *        wall.
   * @param nodal Geometry of the flow; its coordinates become the moving ones.
   * @param host Mesh of the fluid on the host, with its incidences.
   * @param qh Scalar P1 space, which numbers the vertices.
   * @param cv Vertices of the cells on the host (FlowMesh::cellVertices).
   * @param shell The wall, on its reference geometry.
   */
  template <class Mesh, class ScalarSpace>
  FluidMotion makeFluidMotion(const FlowData& nodal, const Mesh& host, const ScalarSpace& qh,
    const std::vector<int>& cv, const Shell& shell)
  {
    using Rodin::Index;
    FluidMotion m;
    const int N = nodal.nodes;
    m.nodes = N;
    m.cells = nodal.cells;
    m.reference = RealView("FSI::reference", 3 * N);
    ::Kokkos::deep_copy(m.reference, nodal.coordinates);
    m.referenceNormal = RealView("FSI::referenceNormal", 3 * N);
    ::Kokkos::deep_copy(m.referenceNormal, nodal.wallNormal);
    m.displacement = RealView("FSI::displacement", 3 * N);
    m.previous = RealView("FSI::previous", 3 * N);
    m.meshVelocity = RealView("FSI::meshVelocity", 3 * N);
    m.force = RealView("FSI::force", 3 * N);
    m.mitralFlux = RealView("FSI::mitralFlux", 3 * N);
    m.mitralMean = RealView("FSI::mitralMean", N);
    const auto dof = [&](Index v) { return static_cast<int>(qh.getDOFs(0, v)(0)); };

    // Kinds of the vertices and the faces of the wall.
    std::vector<int> kind(N, 0), faceVertices, faceCell;
    for (Index f = 0; f < host.getFaceCount(); ++f)
    {
      if (!host.isBoundary(f))
        continue;
      const auto attribute = host.getAttribute(2, f);
      if (!attribute)
        continue;
      const auto& key = host.getConnectivity().getPolytope(2, f);
      if (*attribute == wall)
      {
        for (std::uint8_t a = 0; a < 3; ++a)
        {
          const int i = dof(key(a));
          kind[i] = std::max(kind[i], 1);
          faceVertices.push_back(i);
        }
        faceCell.push_back(
          static_cast<int>(*host.getConnectivity().getIncidence({2, 3}, f).begin()));
      }
      else if (std::find(veins.begin(), veins.end(), *attribute) != veins.end())
      {
        for (std::uint8_t a = 0; a < 3; ++a)
          kind[dof(key(a))] = 2;
      }
    }
    m.wallFaces = static_cast<int>(faceCell.size());
    m.kind = upload("FSI::kind", kind.data(), kind.size());
    m.wallFaceVertices = upload("FSI::wallFaceVertices", faceVertices.data(), faceVertices.size());
    m.wallFaceCell = upload("FSI::wallFaceCell", faceCell.data(), faceCell.size());

    // Interface: the vertices of the wall that move with it.
    const auto X = toHost(nodal.coordinates);
    std::vector<int> wallNode;
    std::vector<Real> points;
    for (int i = 0; i < N; ++i)
    {
      if (kind[i] != 1)
        continue;
      wallNode.push_back(i);
      for (int k = 0; k < 3; ++k)
        points.push_back(1e3 * X(i + k * N)); // m -> mm
    }
    m.wallNodes = static_cast<int>(wallNode.size());
    m.projection = projectOnEndocardium(shell, points, m.hostWallTriangle, m.hostWallWeight);
    m.wallNode = upload("FSI::wallNode", wallNode.data(), wallNode.size());
    m.wallTriangle =
      upload("FSI::wallTriangle", m.hostWallTriangle.data(), m.hostWallTriangle.size());
    m.wallWeight = upload("FSI::wallWeight", m.hostWallWeight.data(), m.hostWallWeight.size());

    // Harmonic extension: the matrix of the free vertices, unit rows on the
    // others (their columns go to the right-hand side, liftExtension()).
    std::vector<Real> volume(m.cells), stiffness(m.cells);
    Real total = 0;
    for (int c = 0; c < m.cells; ++c)
    {
      Real P[4][3], G[4][3];
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = X(cv[4 * c + a] + k * N);
      }
      volume[c] = std::abs(tetrahedronGradients(P, G)) / 6;
      total += volume[c];
    }
    for (int c = 0; c < m.cells; ++c)
      stiffness[c] = total / m.cells / volume[c];
    m.stiffness = upload("FSI::stiffness", stiffness.data(), stiffness.size());
    std::vector<std::vector<std::pair<PetscInt, Real>>> rows(N);
    for (int c = 0; c < m.cells; ++c)
    {
      Real P[4][3], G[4][3];
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = X(cv[4 * c + a] + k * N);
      }
      tetrahedronGradients(P, G);
      for (int a = 0; a < 4; ++a)
      {
        const int r = cv[4 * c + a];
        if (kind[r])
          continue;
        for (int b = 0; b < 4; ++b)
        {
          const int s = cv[4 * c + b];
          if (kind[s])
            continue;
          rows[r].push_back({s, stiffness[c] * volume[c] *
            (G[a][0] * G[b][0] + G[a][1] * G[b][1] + G[a][2] * G[b][2])});
        }
      }
    }
    std::vector<PetscInt> offsets(N + 1, 0), columns;
    std::vector<PetscScalar> values;
    for (int r = 0; r < N; ++r)
    {
      auto& row = rows[r];
      if (kind[r])
        row.push_back({r, 1});
      std::sort(row.begin(), row.end(),
        [](const auto& a, const auto& b) { return a.first < b.first; });
      for (size_t e = 0; e < row.size(); ++e)
      {
        if (e > 0 && row[e].first == columns.back())
          values.back() += row[e].second;
        else
        {
          columns.push_back(row[e].first);
          values.push_back(row[e].second);
        }
      }
      offsets[r + 1] = static_cast<PetscInt>(columns.size());
      std::vector<std::pair<PetscInt, Real>>().swap(row);
    }
    ::Mat onHost;
    PetscCallAbort(PETSC_COMM_SELF, MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, N, N,
      offsets.data(), columns.data(), values.data(), &onHost));
    PetscCallAbort(PETSC_COMM_SELF, MatConvert(onHost, MATAIJKOKKOS, MAT_INITIAL_MATRIX, &m.A));
    PetscCallAbort(PETSC_COMM_SELF, MatDestroy(&onHost));
    PetscCallAbort(PETSC_COMM_SELF, MatCreateVecs(m.A, &m.x, &m.b));
    PetscCallAbort(PETSC_COMM_SELF, KSPCreate(PETSC_COMM_SELF, &m.ksp));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetOptionsPrefix(m.ksp, "ale_"));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetOperators(m.ksp, m.A, m.A));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetType(m.ksp, KSPCG));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetInitialGuessNonzero(m.ksp, PETSC_TRUE));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetTolerances(m.ksp, 1e-7, 1e-14, PETSC_DEFAULT, 2000));
    ::PC pc;
    PetscCallAbort(PETSC_COMM_SELF, KSPGetPC(m.ksp, &pc));
    PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, PCJACOBI));
    PetscCallAbort(PETSC_COMM_SELF, KSPSetFromOptions(m.ksp));
    return m;
  }

  /// @brief Unmanaged device view of the array of a PETSc vector.
  struct VecView
  {
      ::Vec v;
      PetscScalar* data = nullptr;
      PetscInt size = 0;

      explicit VecView(::Vec vector) : v(vector)
      {
        PetscMemType type;
        PetscCallAbort(PETSC_COMM_SELF, VecGetArrayAndMemType(v, &data, &type));
        PetscCallAbort(PETSC_COMM_SELF, VecGetLocalSize(v, &size));
      }

      ~VecView()
      {
        PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayAndMemType(v, &data));
      }

      ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> view() const
      {
        return ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(
          data, static_cast<size_t>(size));
      }
  };

  /**
   * @brief Normals of the vertices of the wall on the current mesh,
   *        n = cof(F) N / |cof(F) N| (Nanson): the shear of the moving wall
   *        and its TAWSS.
   */
  void updateWallNormals(const FluidMotion& m, FlowData& nodal)
  {
    const int N = m.nodes;
    const VertexDeformation deformation{
      N, m.reference, m.displacement, nodal.cellVertices, nodal.nodeOffsets, nodal.nodeCells};
    const auto N0 = m.referenceNormal;
    const auto n = nodal.wallNormal;
    ::Kokkos::parallel_for("FSI::wallNormals", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        const Real a[3] = {N0(i), N0(i + N), N0(i + 2 * N)};
        if (a[0] == 0 && a[1] == 0 && a[2] == 0)
          return;
        Real F[3][3], C[3][3], b[3], norm = 0;
        deformation(i, F, C);
        for (int r = 0; r < 3; ++r)
        {
          b[r] = C[r][0] * a[0] + C[r][1] * a[1] + C[r][2] * a[2];
          norm += b[r] * b[r];
        }
        norm = ::Kokkos::sqrt(norm);
        for (int r = 0; r < 3; ++r)
          n(i + r * N) = b[r] / norm;
      });
  }

  /**
   * @brief Moves the fluid mesh to the wall displacement @p endocardium (3
   *        per vertex of Shell::endocardium(), mm): the harmonic extension,
   *        the coordinates, the mesh velocity and the geometry of the faces
   *        of the openings and of the lumped volumes.
   */
  void moveFluidMesh(FluidMotion& m, FlowData& nodal, FusedFlow& fused,
    const std::vector<Real>& endocardium, Real dt)
  {
    const int N = m.nodes;
    // 1. Displacement of the wall, interpolated (mm -> m).
    {
      const RealView interface = upload("FSI::interface", endocardium.data(), endocardium.size());
      const auto node = m.wallNode;
      const auto tri = m.wallTriangle;
      const auto weight = m.wallWeight;
      const auto d = m.displacement;
      ::Kokkos::parallel_for("FSI::wallDisplacement", ::Kokkos::RangePolicy<Exec>(0, m.wallNodes),
        KOKKOS_LAMBDA(const int j) {
          const int i = node(j);
          for (int k = 0; k < 3; ++k)
          {
            Real s = 0;
            for (int a = 0; a < 3; ++a)
              s += weight(3 * j + a) * interface(3 * tri(3 * j + a) + k);
            d(i + k * N) = 1e-3 * s;
          }
        });
    }
    // 2. Harmonic extension, by component.
    m.iterations = 0;
    for (int k = 0; k < 3; ++k)
    {
      {
        const VecView bv(m.b), xv(m.x);
        const auto rhs = bv.view();
        const auto x = xv.view();
        const auto d = m.displacement;
        const auto kind = m.kind;
        ::Kokkos::parallel_for("FSI::extensionGuess", ::Kokkos::RangePolicy<Exec>(0, N),
          KOKKOS_LAMBDA(const int i) {
            const Real value = kind(i) == 2 ? Real(0) : d(i + k * N);
            x(i) = value;
            rhs(i) = kind(i) ? value : Real(0);
          });
        // -A_{free, fixed} d_fixed, cell by cell on the reference geometry.
        const auto cv = nodal.cellVertices;
        const auto X = m.reference;
        const auto stiffness = m.stiffness;
        ::Kokkos::parallel_for("FSI::extensionLift", ::Kokkos::RangePolicy<Exec>(0, m.cells),
          KOKKOS_LAMBDA(const int c) {
            int v[4];
            bool any = false, all = true;
            for (int a = 0; a < 4; ++a)
            {
              v[a] = cv(4 * c + a);
              any = any || kind(v[a]) != 0;
              all = all && kind(v[a]) != 0;
            }
            if (!any || all)
              return;
            Real P[4][3], G[4][3];
            for (int a = 0; a < 4; ++a)
            {
              for (int j = 0; j < 3; ++j)
                P[a][j] = X(v[a] + j * N);
            }
            const Real volume = ::Kokkos::abs(tetrahedronGradients(P, G)) / 6;
            for (int a = 0; a < 4; ++a)
            {
              if (kind(v[a]))
                continue;
              Real s = 0;
              for (int b = 0; b < 4; ++b)
              {
                if (!kind(v[b]))
                  continue;
                const Real value = kind(v[b]) == 2 ? Real(0) : d(v[b] + k * N);
                s += (G[a][0] * G[b][0] + G[a][1] * G[b][1] + G[a][2] * G[b][2]) * value;
              }
              ::Kokkos::atomic_add(&rhs(v[a]), -stiffness(c) * volume * s);
            }
          });
        ::Kokkos::fence("FSI::extension");
      }
      PetscCallAbort(PETSC_COMM_SELF, KSPSolve(m.ksp, m.b, m.x));
      PetscInt its = 0;
      PetscCallAbort(PETSC_COMM_SELF, KSPGetIterationNumber(m.ksp, &its));
      m.iterations += its;
      const VecView xv(m.x);
      const auto x = xv.view();
      const auto d = m.displacement;
      ::Kokkos::parallel_for("FSI::extensionCopy", ::Kokkos::RangePolicy<Exec>(0, N),
        KOKKOS_LAMBDA(const int i) { d(i + k * N) = x(i); });
    }
    // 3. Coordinates and mesh velocity.
    {
      const auto X = m.reference;
      const auto d = m.displacement;
      const auto d0 = m.previous;
      const auto w = m.meshVelocity;
      const auto x = nodal.coordinates;
      ::Kokkos::parallel_for("FSI::moveMesh", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
        KOKKOS_LAMBDA(const int e) {
          x(e) = X(e) + d(e);
          w(e) = (d(e) - d0(e)) / dt;
        });
    }
    // 4. Faces of the openings, keeping their outward orientation, and the
    //    mitral functionals.
    {
      const auto x = nodal.coordinates;
      const auto fv = fused.faceVertices;
      const auto geometry = fused.faceGeometry;
      const auto mitral = fused.faceMitral;
      const auto flux = m.mitralFlux;
      const auto mean = m.mitralMean;
      ::Kokkos::deep_copy(flux, Real(0));
      ::Kokkos::deep_copy(mean, Real(0));
      ::Kokkos::parallel_for("FSI::faces", ::Kokkos::RangePolicy<Exec>(0, fused.faces),
        KOKKOS_LAMBDA(const int f) {
          int v[3];
          Real P[3][3];
          for (int a = 0; a < 3; ++a)
          {
            v[a] = fv(3 * f + a);
            for (int k = 0; k < 3; ++k)
              P[a][k] = x(v[a] + k * N);
          }
          const Real e1[3] = {P[1][0] - P[0][0], P[1][1] - P[0][1], P[1][2] - P[0][2]};
          const Real e2[3] = {P[2][0] - P[0][0], P[2][1] - P[0][1], P[2][2] - P[0][2]};
          Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0]};
          const Real twice = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
          const Real side = n[0] * geometry(4 * f + 1) + n[1] * geometry(4 * f + 2) +
            n[2] * geometry(4 * f + 3);
          const Real sign = side < 0 ? -1 : 1;
          geometry(4 * f) = twice / 2;
          for (int k = 0; k < 3; ++k)
          {
            n[k] *= sign / twice;
            geometry(4 * f + 1 + k) = n[k];
          }
          if (!mitral(f))
            return;
          for (int a = 0; a < 3; ++a)
          {
            ::Kokkos::atomic_add(&mean(v[a]), twice / 6);
            for (int k = 0; k < 3; ++k)
              ::Kokkos::atomic_add(&flux(v[a] + k * N), twice / 6 * n[k]);
          }
        });
    }
    // 5. Lumped volumes of the vertices.
    {
      const auto x = nodal.coordinates;
      const auto cv = nodal.cellVertices;
      const auto volume = nodal.volume;
      ::Kokkos::deep_copy(volume, Real(0));
      ::Kokkos::parallel_for("FSI::volumes", ::Kokkos::RangePolicy<Exec>(0, m.cells),
        KOKKOS_LAMBDA(const int c) {
          Real P[4][3], G[4][3];
          int v[4];
          for (int a = 0; a < 4; ++a)
          {
            v[a] = cv(4 * c + a);
            for (int k = 0; k < 3; ++k)
              P[a][k] = x(v[a] + k * N);
          }
          const Real share = ::Kokkos::abs(tetrahedronGradients(P, G)) / 24;
          for (int a = 0; a < 4; ++a)
            ::Kokkos::atomic_add(&volume(v[a]), share);
        });
    }
    // 6. Normals of the wall.
    updateWallNormals(m, nodal);
    ::Kokkos::fence("FSI::move");
  }

  /**
   * @brief Back to the reference geometry, on which the species of a
   *        moving-mesh cycle are transported: coordinates, normals of the
   *        wall and lumped volumes.
   */
  void restoreReferenceMesh(const FluidMotion& m, FlowData& nodal)
  {
    ::Kokkos::deep_copy(nodal.coordinates, m.reference);
    ::Kokkos::deep_copy(nodal.wallNormal, m.referenceNormal);
    const int N = m.nodes;
    const auto x = nodal.coordinates;
    const auto cv = nodal.cellVertices;
    const auto volume = nodal.volume;
    ::Kokkos::deep_copy(volume, Real(0));
    ::Kokkos::parallel_for("FSI::referenceVolumes", ::Kokkos::RangePolicy<Exec>(0, m.cells),
      KOKKOS_LAMBDA(const int c) {
        Real P[4][3], G[4][3];
        int v[4];
        for (int a = 0; a < 4; ++a)
        {
          v[a] = cv(4 * c + a);
          for (int k = 0; k < 3; ++k)
            P[a][k] = x(v[a] + k * N);
        }
        const Real share = ::Kokkos::abs(tetrahedronGradients(P, G)) / 24;
        for (int a = 0; a < 4; ++a)
          ::Kokkos::atomic_add(&volume(v[a]), share);
      });
    ::Kokkos::fence("FSI::restore");
  }

  /// @brief The step is accepted: d^n <- d^{n+1}.
  void acceptFluidMesh(FluidMotion& m)
  {
    ::Kokkos::deep_copy(m.previous, m.displacement);
  }

  /**
   * @brief Force of the fluid on the wall, on the endocardial vertices (mN,
   *        3 per vertex of Shell::endocardium()).
   * @param velocity u^{n+1}. @param pressure p^{n+1}. @param viscosity eta at
   *        the vertices. @param reference The pressure at which the mesh
   *        geometry is the stress-free one of the wall (shell.inc): the wall
   *        is loaded with p - reference.
   */
  std::vector<Real> wallForces(const FluidMotion& m, const FlowData& nodal,
    const RealView& velocity, const RealView& pressure, const RealView& viscosity,
    Real reference, size_t endocardialVertices)
  {
    const int N = m.nodes;
    const auto x = nodal.coordinates;
    const auto cv = nodal.cellVertices;
    const auto fv = m.wallFaceVertices;
    const auto fc = m.wallFaceCell;
    const auto force = m.force;
    ::Kokkos::deep_copy(force, Real(0));
    ::Kokkos::parallel_for("FSI::traction", ::Kokkos::RangePolicy<Exec>(0, m.wallFaces),
      KOKKOS_LAMBDA(const int f) {
        const int c = fc(f);
        int v[4];
        Real P[4][3], G[4][3];
        for (int a = 0; a < 4; ++a)
        {
          v[a] = cv(4 * c + a);
          for (int k = 0; k < 3; ++k)
            P[a][k] = x(v[a] + k * N);
        }
        tetrahedronGradients(P, G);
        Real L[3][3], eta = 0;
        for (int i = 0; i < 3; ++i)
        {
          for (int j = 0; j < 3; ++j)
          {
            L[i][j] = 0;
            for (int a = 0; a < 4; ++a)
              L[i][j] += velocity(v[a] + i * N) * G[a][j];
          }
        }
        for (int a = 0; a < 4; ++a)
          eta += viscosity(v[a]) / 4;
        int w[3];
        Real Q[3][3], p[3];
        for (int a = 0; a < 3; ++a)
        {
          w[a] = fv(3 * f + a);
          p[a] = pressure(w[a]) - reference;
          for (int k = 0; k < 3; ++k)
            Q[a][k] = x(w[a] + k * N);
        }
        const Real e1[3] = {Q[1][0] - Q[0][0], Q[1][1] - Q[0][1], Q[1][2] - Q[0][2]};
        const Real e2[3] = {Q[2][0] - Q[0][0], Q[2][1] - Q[0][1], Q[2][2] - Q[0][2]};
        Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
          e1[0] * e2[1] - e1[1] * e2[0]};
        const Real twice = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        // Out of the fluid: away from the vertex of the cell off the face.
        Real centre[3] = {0, 0, 0}, side = 0;
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
            centre[k] += P[a][k] / 4;
        }
        for (int k = 0; k < 3; ++k)
          side += n[k] * (Q[0][k] - centre[k]);
        for (int k = 0; k < 3; ++k)
          n[k] *= (side < 0 ? -1 : 1) / twice;
        const Real area = twice / 2;
        Real viscous[3];
        for (int i = 0; i < 3; ++i)
        {
          viscous[i] = 0;
          for (int j = 0; j < 3; ++j)
            viscous[i] += eta * (L[i][j] + L[j][i]) * n[j];
        }
        const Real pSum = p[0] + p[1] + p[2];
        for (int a = 0; a < 3; ++a)
        {
          const Real pa = (pSum + p[a]) / 4; // int p phi_a = |f| (sum + p_a)/12
          for (int k = 0; k < 3; ++k)
            ::Kokkos::atomic_add(&force(w[a] + k * N), area / 3 * (pa * n[k] - viscous[k]));
        }
      });
    // To the endocardium, with the weights of the interpolation (N -> mN).
    const RealView gathered("FSI::gathered", 3 * m.wallNodes);
    const auto node = m.wallNode;
    ::Kokkos::parallel_for("FSI::gather", ::Kokkos::RangePolicy<Exec>(0, m.wallNodes),
      KOKKOS_LAMBDA(const int j) {
        for (int k = 0; k < 3; ++k)
          gathered(3 * j + k) = force(node(j) + k * N);
      });
    const auto g = toHost(gathered);
    std::vector<Real> out(3 * endocardialVertices, 0);
    for (int j = 0; j < m.wallNodes; ++j)
    {
      for (int a = 0; a < 3; ++a)
      {
        const int e = m.hostWallTriangle[3 * j + a];
        const Real l = m.hostWallWeight[3 * j + a];
        for (int k = 0; k < 3; ++k)
          out[3 * e + k] += 1e3 * l * g(3 * j + k);
      }
    }
    return out;
  }

  /**
   * @brief Velocity of the flow in the frame of the reference mesh,
   *        U = F^-1 (u - w), F = I + grad_X d: the field that carries a
   *        material point over the fixed reference mesh, for the species.
   * @param velocity u. @param out Receives U, 3 N by component.
   */
  void referenceVelocity(const FluidMotion& m, const FlowData& nodal, const RealView& velocity,
    const RealView& out)
  {
    const int N = m.nodes;
    const VertexDeformation deformation{
      N, m.reference, m.displacement, nodal.cellVertices, nodal.nodeOffsets, nodal.nodeCells};
    const auto w = m.meshVelocity;
    ::Kokkos::parallel_for("FSI::referenceVelocity", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        Real F[3][3], C[3][3];
        deformation(i, F, C);
        const Real det = F[0][0] * C[0][0] + F[0][1] * C[0][1] + F[0][2] * C[0][2];
        const Real c[3] = {velocity(i) - w(i), velocity(i + N) - w(i + N),
          velocity(i + 2 * N) - w(i + 2 * N)};
        // F^-1 = cof(F)^T / det F.
        for (int r = 0; r < 3; ++r)
          out(i + r * N) = (C[0][r] * c[0] + C[1][r] * c[1] + C[2][r] * c[2]) / det;
      });
  }

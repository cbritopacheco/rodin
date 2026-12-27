  // Fused assembly of the flow problem of step 4 (rheology/problem.inc) on
  // P1/P1 tetrahedra, shared by the programs of the atrium that solve with PETSc.
  // Included verbatim inside the anonymous namespace of the drivers, after
  // rheology/base.inc.
  //
  // The generic assembly of assembleFlow() runs about twenty integrators, each
  // over every cell, and lists their entries in coordinate form: 256 per
  // cell, 175 million on Coarse.mesh. Here the pattern of the matrix comes from
  // the edges of the mesh (setFusedPattern()), and one kernel per cell computes
  // the local matrix and vector of all the volume terms and adds them in place
  // into the CSR storage of the PETSc matrix, whose positions a table gives
  // (EntryTable); a second kernel adds the terms of the openings. The integrals
  // are those of assembleFlow(), with
  // the rules the generic assembly picks: exact for the polynomial terms; the
  // convective terms of tau (SUPG and the two couplings) at the points of the
  // rule of order 2 of the tetrahedron, the pressure tau and the residual of
  // the stress at the centroid. The wall is eliminated as by the generic
  // assembly: its rows and columns are dropped and its rows carry a unit
  // diagonal and a zero right-hand side. check_assembly=<step> compares the
  // two assemblies of a step. With a moving wall (wall=membrane, fsi/wall.inc)
  // the mesh moves, only the rims of the openings are fixed and the terms of
  // the wall are added to the rows of its vertices.

  /// @brief Copies a sequential PETSc vector, where PETSc keeps it, to a view.
void copy(::Vec from, const RealView& to)
{
  const PetscScalar* data = nullptr;
  PetscMemType type;
  PetscCallAbort(PETSC_COMM_SELF, VecGetArrayReadAndMemType(from, &data, &type));
  if (PetscMemTypeHost(type))
  {
    ::Kokkos::deep_copy(to,
      ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
        data, to.extent(0)));
  }
  else
  {
    ::Kokkos::deep_copy(to,
      ::Kokkos::View<const Real*, Memory, ::Kokkos::MemoryUnmanaged>(data, to.extent(0)));
  }
  PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayReadAndMemType(from, &data));
}

  /// @brief Copies a view into a sequential PETSc vector, where PETSc keeps it.
void copy(const RealView& from, ::Vec to)
{
  PetscScalar* data = nullptr;
  PetscMemType type;
  PetscCallAbort(PETSC_COMM_SELF, VecGetArrayWriteAndMemType(to, &data, &type));
  if (PetscMemTypeHost(type))
  {
    ::Kokkos::deep_copy(
      ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
        data, from.extent(0)),
      from);
  }
  else
  {
    ::Kokkos::deep_copy(
      ::Kokkos::View<Real*, Memory, ::Kokkos::MemoryUnmanaged>(data, from.extent(0)),
      from);
  }
  PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayWriteAndMemType(to, &data));
}

  /// @brief Position of column c in row r of a CSR pattern with sorted
  ///        columns. @return The position, or -1.
  KOKKOS_INLINE_FUNCTION PetscInt locate(
    const PetscInt* offsets, const PetscInt* columns, PetscInt r, PetscInt c)
  {
    PetscInt lo = offsets[r], hi = offsets[r + 1] - 1;
    while (lo <= hi)
    {
      const PetscInt mid = lo + (hi - lo) / 2;
      const PetscInt m = columns[mid];
      if (m == c)
        return mid;
      if (m < c)
        lo = mid + 1;
      else
        hi = mid - 1;
    }
    return -1;
  }

  /// @brief Writes into a CSR matrix and a vector; counts the entries missing
  ///        from the pattern.
  struct CSRTarget
  {
      const PetscInt* offsets;
      const PetscInt* columns;
      ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> values;
      ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> rhs;
      IntView missing;

      KOKKOS_INLINE_FUNCTION void add(PetscInt r, PetscInt c, Real v) const
      {
        const PetscInt e = locate(offsets, columns, r, c);
        if (e < 0)
          ::Kokkos::atomic_add(&missing(0), 1);
        else
          add(e, v);
      }

      /// @brief Adds to the entry at a position.
      KOKKOS_INLINE_FUNCTION void add(PetscInt e, Real v) const
      {
        ::Kokkos::atomic_add(&values(e), v);
      }
  };

  /**
   * @brief Where the entries of a cell are in the CSR storage.
   *
   * The columns of a row are sorted, so those of each field are together and in
   * the order of the vertices: the entry of the vertex a in the row of the vertex
   * b is at the start of the field plus the rank of a among the neighbours of b.
   * The rank is the same in the ten blocks that a cell fills, and a cell reads
   * 32 short integers in place of 160 searches in the columns.
   */
  struct EntryTable
  {
      /// Fields of a row: the three components of u, then p.
      static constexpr int pressure = 3;

      /// Position of the first entry of a field in a row: first(row, field).
      ::Kokkos::View<PetscInt**, Memory> first;
      /// Rank of the vertex a among the neighbours of b in a cell: the ones that
      /// are not fixed at rank(cell, 4 b + a), all of them at 16 + 4 b + a.
      ::Kokkos::View<std::uint16_t**, Memory> rank;

      /// @brief Position of the entry of a velocity unknown. @param r Row.
      KOKKOS_INLINE_FUNCTION PetscInt velocity(int c, int b, int a, PetscInt r, int i) const
      {
        return first(r, i) + rank(c, 4 * b + a);
      }

      /// @brief Position of the entry of a pressure unknown. @param r Row.
      KOKKOS_INLINE_FUNCTION PetscInt scalar(int c, int b, int a, PetscInt r) const
      {
        return first(r, pressure) + rank(c, 16 + 4 * b + a);
      }
  };

  /// @brief Fields of a step read by the fused assembly.
  struct FusedFields
  {
      RealView advecting; ///< u*.
      RealView past;      ///< History of the time derivative.
      RealView velocity;  ///< u^n.
      RealView viscosity, increment, extra0, extra1, extra2;
  };

  /// @brief The volume terms of assembleFlow() on one cell (file header).
  struct CellTerms
  {
      int nodes;
      IntView cellVertices;
      RealView x;
      IntView fixed;
      FusedFields f;
      RealView rule; ///< Barycentric coordinates and weight of the points of tau.
      int points;
      Real rho, mass; ///< rho, rho/dtEff.
      Real tauInertia; ///< As FlowCoefficients.
      bool residual, newtonian, weak;
      CSRTarget target;
      EntryTable table;
      // Moving mesh (FusedFlow::moving): its velocity, the volumes of the
      // cells at the step before and, written here, those of this step.
      bool moving;
      RealView meshVelocity, volumeOld, volumeNew;

      KOKKOS_INLINE_FUNCTION void operator()(const int c) const
      {
        const int N = nodes;
        int d[4];
        Real X[4][3];
        for (int a = 0; a < 4; ++a)
        {
          d[a] = cellVertices(4 * c + a);
          for (int k = 0; k < 3; ++k)
            X[a][k] = x(d[a] + k * N);
        }
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int m = 0; m < 3; ++m)
            J[k][m] = X[m + 1][k] - X[0][k];
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        // Rows of J^{-1}: the gradients of the barycentric coordinates 1-3.
        Real G[4][3];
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
        const Real distortion = ::Kokkos::abs(det);
        const Real volume = distortion / 6;
        // On a moving mesh the mass matrix is that of the mean of the volumes
        // of the cell before and after the step, and the history that of the
        // volume before: with the skew-symmetric convection by u* - w, the
        // kinetic energy then telescopes whatever the motion of the mesh.
        // These volumes advance by the divergence of w that the convection
        // sees, V_new = V_old + dt |K| div w, so that the scheme also keeps a
        // uniform flow exactly (discrete geometric conservation law). They
        // differ from the geometric volumes by terms of second order in the
        // motion of a step.
        Real massVolume = volume, pastVolume = volume;
        if (moving)
        {
          Real divergence = 0;
          for (int a = 0; a < 4; ++a)
          {
            for (int k = 0; k < 3; ++k)
              divergence += G[a][k] * meshVelocity(d[a] + k * N);
          }
          pastVolume = volumeOld(c);
          const Real next = pastVolume + rho / mass * volume * divergence;
          massVolume = Real(0.5) * (next + pastVolume);
          volumeNew(c) = next;
        }

        Real W[4][3], Wsum[3] = {0, 0, 0}, P[4][3], Psum[3] = {0, 0, 0};
        Real eta = 0, etaD = 0, Eta[4];
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
          {
            W[a][k] = f.advecting(d[a] + k * N);
            if (moving)
              W[a][k] -= meshVelocity(d[a] + k * N);
            Wsum[k] += W[a][k];
            P[a][k] = f.past(d[a] + k * N);
            Psum[k] += P[a][k];
          }
          Eta[a] = f.viscosity(d[a]);
          eta += Eta[a] / 4;
          etaD += f.increment(d[a]) / 4;
        }
        // int w phi_b = |K| (sum_c w_c + w_b) / 20.
        Real Wb[4][3];
        for (int b = 0; b < 4; ++b)
        {
          for (int k = 0; k < 3; ++k)
            Wb[b][k] = volume * (Wsum[k] + W[b][k]) / 20;
        }

        // tau of a point: from u* and the viscosity there, h = |K|^(1/3).
        const Real hk = ::Kokkos::cbrt(distortion / 6);
        const auto tauAt = [&](const Real* w, Real etaPoint) {
          const Real speed2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
          const Real b2 = 4 * speed2 / (hk * hk);
          const Real cc = 4 * etaPoint / (rho * hk * hk);
          return 1 / ::Kokkos::sqrt(tauInertia + b2 + cc * cc);
        };
        const Real wc[3] = {Wsum[0] / 4, Wsum[1] / 4, Wsum[2] / 4};
        const Real tauC = tauAt(wc, eta);

        // Velocity block (diagonal in the components), the two coupling
        // blocks and the pressure block; row b (test), column a (trial).
        Real uu[4][4], up[4][4][3], pu[4][4][3], pp[4][4];
        for (int b = 0; b < 4; ++b)
        {
          for (int a = 0; a < 4; ++a)
          {
            const Real gg = G[a][0] * G[b][0] + G[a][1] * G[b][1] + G[a][2] * G[b][2];
            const Real convA = G[a][0] * Wb[b][0] + G[a][1] * Wb[b][1] + G[a][2] * Wb[b][2];
            const Real convB = G[b][0] * Wb[a][0] + G[b][1] * Wb[a][1] + G[b][2] * Wb[a][2];
            uu[b][a] = mass * massVolume * (a == b ? 2 : 1) / 20 +
              Real(0.5) * rho * (convA - convB) + eta * volume * gg;
            pp[b][a] = tauC / rho * volume * gg;
            for (int i = 0; i < 3; ++i)
            {
              up[b][a][i] = -volume / 4 * G[b][i];
              pu[b][a][i] = volume / 4 * G[a][i];
            }
          }
        }
        // The convective terms of tau, at the points of the rule.
        for (int q = 0; q < points; ++q)
        {
          const Real* l = &rule(5 * q);
          Real wq[3] = {0, 0, 0}, etaQ = 0;
          for (int a = 0; a < 4; ++a)
          {
            for (int k = 0; k < 3; ++k)
              wq[k] += l[a] * W[a][k];
            etaQ += l[a] * Eta[a];
          }
          const Real t = tauAt(wq, etaQ) * l[4] * distortion;
          Real gw[4];
          for (int a = 0; a < 4; ++a)
            gw[a] = G[a][0] * wq[0] + G[a][1] * wq[1] + G[a][2] * wq[2];
          for (int b = 0; b < 4; ++b)
          {
            for (int a = 0; a < 4; ++a)
            {
              uu[b][a] += rho * t * gw[a] * gw[b];
              if (residual)
              {
                for (int i = 0; i < 3; ++i)
                {
                  up[b][a][i] += t * G[a][i] * gw[b];
                  pu[b][a][i] += t * gw[a] * G[b][i];
                }
              }
            }
          }
        }

        // Right-hand side: history, explicit stress, its residual.
        Real ru[4][3], rp[4] = {0, 0, 0, 0};
        for (int b = 0; b < 4; ++b)
        {
          for (int i = 0; i < 3; ++i)
            ru[b][i] = mass * pastVolume * (Psum[i] + P[b][i]) / 20;
        }
        if (!newtonian)
        {
          Real E[3][4][3];
          for (int a = 0; a < 4; ++a)
          {
            for (int k = 0; k < 3; ++k)
            {
              E[0][a][k] = f.extra0(d[a] + k * N);
              E[1][a][k] = f.extra1(d[a] + k * N);
              E[2][a][k] = f.extra2(d[a] + k * N);
            }
          }
          Real force[3];
          for (int i = 0; i < 3; ++i)
          {
            force[i] = 0;
            for (int a = 0; a < 4; ++a)
            {
              for (int k = 0; k < 3; ++k)
                force[i] += E[i][a][k] * G[a][k];
            }
          }
          if (weak)
          {
            // -int (E - eta_d grad u^n) : grad v, the integrand linear.
            Real S[3][3];
            for (int i = 0; i < 3; ++i)
            {
              for (int k = 0; k < 3; ++k)
              {
                Real mean = 0, gradient = 0;
                for (int a = 0; a < 4; ++a)
                {
                  mean += E[i][a][k] / 4;
                  gradient += f.velocity(d[a] + i * N) * G[a][k];
                }
                S[i][k] = mean - etaD * gradient;
              }
            }
            for (int b = 0; b < 4; ++b)
            {
              for (int i = 0; i < 3; ++i)
              {
                ru[b][i] -=
                  volume * (S[i][0] * G[b][0] + S[i][1] * G[b][1] + S[i][2] * G[b][2]);
              }
            }
          }
          else
          {
            for (int b = 0; b < 4; ++b)
            {
              for (int i = 0; i < 3; ++i)
                ru[b][i] += volume / 4 * force[i];
            }
          }
          if (residual)
          {
            for (int b = 0; b < 4; ++b)
            {
              const Real gw = G[b][0] * wc[0] + G[b][1] * wc[1] + G[b][2] * wc[2];
              const Real gf = G[b][0] * force[0] + G[b][1] * force[1] + G[b][2] * force[2];
              for (int i = 0; i < 3; ++i)
                ru[b][i] += tauC * volume * force[i] * gw;
              rp[b] += tauC / rho * volume * gf;
            }
          }
        }

        // Scatter, without the rows and columns of the wall.
        const PetscInt pressure = 3 * N;
        for (int b = 0; b < 4; ++b)
        {
          if (!fixed(d[b]))
          {
            for (int i = 0; i < 3; ++i)
            {
              const PetscInt row = d[b] + i * N;
              for (int a = 0; a < 4; ++a)
              {
                if (!fixed(d[a]))
                  target.add(table.velocity(c, b, a, row, i), uu[b][a]);
                target.add(table.scalar(c, b, a, row), up[b][a][i]);
              }
              ::Kokkos::atomic_add(&target.rhs(row), ru[b][i]);
            }
          }
          const PetscInt row = pressure + d[b];
          for (int a = 0; a < 4; ++a)
          {
            if (!fixed(d[a]))
            {
              for (int j = 0; j < 3; ++j)
                target.add(table.velocity(c, b, a, row, j), pu[b][a][j]);
            }
            target.add(table.scalar(c, b, a, row), pp[b][a]);
          }
          ::Kokkos::atomic_add(&target.rhs(row), rp[b]);
        }
      }
  };

  /// @brief The terms of the openings on one boundary face.
  struct FaceTerms
  {
      int nodes;
      IntView faceVertices;
      RealView faceGeometry;
      IntView faceMitral;
      IntView fixed;
      Real pIn, pOut, inletImpedance, mitralImpedance;
      CSRTarget target;

      KOKKOS_INLINE_FUNCTION void operator()(const int f) const
      {
        const int N = nodes;
        const Real area = faceGeometry(4 * f);
        const Real n[3] = {
          faceGeometry(4 * f + 1), faceGeometry(4 * f + 2), faceGeometry(4 * f + 3)};
        const bool mitral = faceMitral(f);
        const Real pressure = mitral ? pOut : pIn;
        int d[3];
        for (int a = 0; a < 3; ++a)
          d[a] = faceVertices(3 * f + a);
        for (int b = 0; b < 3; ++b)
        {
          if (fixed(d[b]))
            continue;
          for (int i = 0; i < 3; ++i)
          {
            const PetscInt row = d[b] + i * N;
            ::Kokkos::atomic_add(&target.rhs(row), -pressure * n[i] * area / 3);
            for (int a = 0; a < 3; ++a)
            {
              if (fixed(d[a]))
                continue;
              const Real m = area * (a == b ? 2 : 1) / 12;
              if (!mitral)
                target.add(row, d[a] + i * N, inletImpedance * m);
              else if (mitralImpedance != 0)
              {
                for (int j = 0; j < 3; ++j)
                  target.add(row, d[a] + j * N, mitralImpedance * n[i] * n[j] * m);
              }
            }
          }
        }
      }
  };

  /**
   * @brief Fused assembly of the flow problem into the PETSc matrix of the
   *        Kokkos type, on one process.
   */
  struct FusedFlow
  {
      int nodes = 0;
      int cells = 0;
      int faces = 0;
      IntView cellVertices;
      RealView coordinates;
      IntView fixed;        ///< 1 at the vertices of the wall, by scalar dof.
      IntView faceVertices; ///< Three per face of an opening.
      RealView faceGeometry; ///< |f| and the outward unit normal, per face.
      IntView faceMitral;   ///< 1 on the mitral plane, 0 on the veins.
      RealView rule;        ///< Points of the convective terms of tau.
      int points = 0;
      IntView missing;
      /// Vertices of the faces whose terms couple the components of the
      /// velocity: three per face of the mitral plane and of a moving wall.
      std::vector<int> coupled;
      std::optional<EntryTable> table;
      /// Pattern of the table: its columns and the nonzero state of the matrix.
      const PetscInt* columns = nullptr;
      PetscObjectState state = 0;
      /// Moving mesh: coordinates holds the current positions (CellTerms).
      bool moving = false;
      RealView meshVelocity, volumeOld, volumeNew;
      /// Adds the terms of a moving wall to the system (fsi/wall.inc).
      std::function<void(const CSRTarget&, const FusedFields&)> wallTerms;
  };

  /**
   * @brief Prepares the fused assembly: the wall, the faces of the openings
   *        and the rule of the convective terms of tau.
   * @param nodal The mesh (setupMesh()).
   * @param host Mesh on the host, with its incidences computed.
   * @param qh Scalar P1 space, which numbers the vertices.
   * @param tauOrder Order of the rule of the convective terms of tau.
   * @param membrane Whether the wall moves: then only its vertices on the
   *        rim of an opening are fixed.
   */
  template <class Mesh, class ScalarSpace>
  FusedFlow makeFusedFlow(const P1Mesh& nodal, const Mesh& host, const ScalarSpace& qh,
    size_t tauOrder, bool membrane = false)
  {
    using Rodin::Index;
    FusedFlow res;
    res.nodes = nodal.nodes;
    res.cells = nodal.cells;
    res.cellVertices = nodal.cellVertices;
    res.coordinates = nodal.coordinates;
    const size_t nodes = host.getVertexCount();
    std::vector<int> fixed(nodes, 0), other(nodes, 0), vertices;
    std::vector<Real> geometry;
    std::vector<int> mitralFace;
    const auto dof = [&](Index v) { return static_cast<int>(qh.getDOFs(0, v)(0)); };
    for (Index f = 0; f < host.getFaceCount(); ++f)
    {
      if (!host.isBoundary(f))
        continue;
      const auto attribute = host.getAttribute(2, f);
      const auto& key = host.getConnectivity().getPolytope(2, f);
      if (!attribute || *attribute != wall)
      {
        for (std::uint8_t a = 0; a < 3; ++a)
          other[dof(key(a))] = 1;
      }
      if (!attribute)
        continue;
      if (*attribute == mitral || (membrane && *attribute == wall))
      {
        for (std::uint8_t a = 0; a < 3; ++a)
          res.coupled.push_back(dof(key(a)));
      }
      if (*attribute == wall)
      {
        for (std::uint8_t a = 0; a < 3; ++a)
          fixed[dof(key(a))] = 1;
        continue;
      }
      const bool vein = std::find(veins.begin(), veins.end(), *attribute) != veins.end();
      if (!vein && *attribute != mitral)
        continue;
      // Outward: away from the centroid of the cell of the face.
      const auto X0 = host.getVertexCoordinates(key(0));
      const auto X1 = host.getVertexCoordinates(key(1));
      const auto X2 = host.getVertexCoordinates(key(2));
      Real e1[3], e2[3], n[3], centre[3] = {0, 0, 0};
      for (int k = 0; k < 3; ++k)
      {
        e1[k] = X1(k) - X0(k);
        e2[k] = X2(k) - X0(k);
      }
      n[0] = e1[1] * e2[2] - e1[2] * e2[1];
      n[1] = e1[2] * e2[0] - e1[0] * e2[2];
      n[2] = e1[0] * e2[1] - e1[1] * e2[0];
      const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      const Index cell = *host.getConnectivity().getIncidence({2, 3}, f).begin();
      const auto& cellKey = host.getConnectivity().getPolytope(3, cell);
      for (std::uint8_t a = 0; a < 4; ++a)
      {
        const auto Y = host.getVertexCoordinates(cellKey(a));
        for (int k = 0; k < 3; ++k)
          centre[k] += Y(k) / 4;
      }
      Real side = 0;
      for (int k = 0; k < 3; ++k)
        side += n[k] * (X0(k) - centre[k]);
      const Real sign = side < 0 ? -1 : 1;
      geometry.push_back(twice / 2);
      for (int k = 0; k < 3; ++k)
        geometry.push_back(sign * n[k] / twice);
      for (std::uint8_t a = 0; a < 3; ++a)
        vertices.push_back(dof(key(a)));
      mitralFace.push_back(vein ? 0 : 1);
    }
    if (membrane)
    {
      for (size_t i = 0; i < nodes; ++i)
        fixed[i] = fixed[i] && other[i];
    }
    res.faces = static_cast<int>(mitralFace.size());
    res.fixed = upload("Fused::fixed", fixed.data(), fixed.size());
    res.faceVertices = upload("Fused::faceVertices", vertices.data(), vertices.size());
    res.faceGeometry = upload("Fused::faceGeometry", geometry.data(), geometry.size());
    res.faceMitral = upload("Fused::faceMitral", mitralFace.data(), mitralFace.size());
    // The reference tetrahedron has its vertices 1, 2, 3 on the axes.
    const auto& qf = Rodin::QF::QuadratureFormula::get(
      tauOrder, Rodin::Geometry::Polytope::Type::Tetrahedron);
    std::vector<Real> rule;
    for (size_t q = 0; q < qf.getSize(); ++q)
    {
      const auto& r = qf.getPoint(q);
      rule.push_back(1 - r(0) - r(1) - r(2));
      rule.push_back(r(0));
      rule.push_back(r(1));
      rule.push_back(r(2));
      rule.push_back(qf.getWeight(q));
    }
    res.points = static_cast<int>(qf.getSize());
    res.rule = upload("Fused::rule", rule.data(), rule.size());
    res.missing = IntView("Fused::missing", 1);
    return res;
  }

  /// @return Whether the matrix of the problem takes the fused assembly.
  bool fusable(::Mat A)
  {
    PetscBool match = PETSC_FALSE;
    PetscCallAbort(PETSC_COMM_SELF,
      PetscObjectTypeCompare(reinterpret_cast<PetscObject>(A), MATSEQAIJKOKKOS, &match));
    return match == PETSC_TRUE;
  }

  /**
   * @brief Gives A the pattern of the fused assembly, with zeros.
   *
   * The unknowns of two vertices are coupled if a cell holds both; two different
   * components of the velocity, only through the faces of FusedFlow::coupled.
   * The rows of the fixed vertices keep their diagonal, and their columns go.
   */
  void setFusedPattern(const FusedFlow& s, ::Mat A)
  {
    const auto cells = ::Kokkos::create_mirror_view_and_copy(
      ::Kokkos::HostSpace(), s.cellVertices);
    const auto fixed =
      ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace(), s.fixed);
    const PetscInt N = s.nodes;
    // Neighbours of each vertex, itself among them, through elements of n
    // vertices.
    const auto connect = [N](const int* vertices, size_t count, int n) {
      std::vector<std::vector<int>> near(N);
      for (size_t e = 0; e < count; ++e)
      {
        const int* d = vertices + n * e;
        for (int b = 0; b < n; ++b)
          near[d[b]].insert(near[d[b]].end(), d, d + n);
      }
      for (auto& list : near)
      {
        std::sort(list.begin(), list.end());
        list.erase(std::unique(list.begin(), list.end()), list.end());
        list.shrink_to_fit();
      }
      return near;
    };
    const auto near = connect(cells.data(), s.cells, 4);
    const auto across = connect(s.coupled.data(), s.coupled.size() / 3, 3);

    std::vector<PetscInt> offsets{0}, columns;
    offsets.reserve(4 * N + 1);
    const auto add = [&](const std::vector<int>& list, int field, bool all) {
      for (const int j : list)
      {
        if (all || !fixed(j))
          columns.push_back(field * N + j);
      }
    };
    for (int field = 0; field < 4; ++field)
    {
      const bool scalar = field == EntryTable::pressure;
      for (int i = 0; i < N; ++i)
      {
        if (!scalar && fixed(i))
          columns.push_back(field * N + i);
        else
        {
          for (int k = 0; k < 3; ++k)
            add(scalar || k == field ? near[i] : across[i], k, false);
          add(near[i], EntryTable::pressure, true);
        }
        offsets.push_back(static_cast<PetscInt>(columns.size()));
      }
    }
    ::Mat pattern = nullptr;
    PetscCallAbort(PETSC_COMM_SELF, MatCreate(PETSC_COMM_SELF, &pattern));
    PetscCallAbort(PETSC_COMM_SELF, MatSetSizes(pattern, 4 * N, 4 * N, 4 * N, 4 * N));
    PetscCallAbort(PETSC_COMM_SELF, MatSetType(pattern, MATSEQAIJKOKKOS));
    PetscCallAbort(PETSC_COMM_SELF,
      MatSeqAIJSetPreallocationCSR(pattern, offsets.data(), columns.data(), nullptr));
    PetscCallAbort(PETSC_COMM_SELF, MatHeaderReplace(A, &pattern));
  }

  /**
   * @brief Finds the entries of the cells in a CSR pattern with sorted columns.
   * @param N Number of vertices. @param cells Number of cells.
   * @param fixed 1 at the vertices whose velocity is not an unknown.
   * @return The table, or nothing if an entry of a cell is not in the pattern.
   */
  std::optional<EntryTable> makeEntryTable(int N, int cells, const IntView& cellVertices,
    const IntView& fixed, const PetscInt* offsets, const PetscInt* columns)
  {
    EntryTable t;
    t.first = ::Kokkos::View<PetscInt**, Memory>("Fused::first", 4 * N, 4);
    t.rank = ::Kokkos::View<std::uint16_t**, Memory>("Fused::rank", cells, 32);
    ::Kokkos::parallel_for(
      "Fused::first", ::Kokkos::RangePolicy<Exec>(0, 4 * N), KOKKOS_LAMBDA(const int r) {
        PetscInt e = offsets[r];
        for (int field = 0; field < 4; ++field)
        {
          while (e < offsets[r + 1] && columns[e] < field * N)
            ++e;
          t.first(r, field) = e;
        }
      });
    ::Kokkos::parallel_for(
      "Fused::rank", ::Kokkos::RangePolicy<Exec>(0, cells), KOKKOS_LAMBDA(const int c) {
        for (int b = 0; b < 4; ++b)
        {
          // The row of the pressure couples every field to every neighbour.
          const PetscInt row = 3 * N + cellVertices(4 * c + b);
          for (int a = 0; a < 4; ++a)
          {
            const int d = cellVertices(4 * c + a);
            const PetscInt u = fixed(d) ? -1 : locate(offsets, columns, row, d);
            const PetscInt p = locate(offsets, columns, row, 3 * N + d);
            t.rank(c, 4 * b + a) =
              static_cast<std::uint16_t>(u < 0 ? 0 : u - t.first(row, 0));
            t.rank(c, 16 + 4 * b + a) =
              static_cast<std::uint16_t>(p < 0 ? 0 : p - t.first(row, 3));
          }
        }
      });
    // Every position must hold the column that it stands for.
    long wrong = 0;
    ::Kokkos::parallel_reduce(
      "Fused::table", ::Kokkos::RangePolicy<Exec>(0, cells),
      KOKKOS_LAMBDA(const int c, long& sum) {
        const auto check = [&](PetscInt row, PetscInt column, PetscInt e) {
          sum += e >= offsets[row + 1] || columns[e] != column;
        };
        for (int b = 0; b < 4; ++b)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int db = cellVertices(4 * c + b), da = cellVertices(4 * c + a);
            for (int i = 0; i < 4; ++i)
            {
              const PetscInt row = db + i * N;
              if (i < 3 && fixed(db))
                continue;
              check(row, 3 * N + da, t.scalar(c, b, a, row));
              if (fixed(da))
                continue;
              for (int k = 0; k < 3; ++k)
              {
                if (i == 3 || k == i)
                  check(row, da + k * N, t.velocity(c, b, a, row, k));
              }
            }
          }
        }
      },
      wrong);
    if (wrong > 0)
      return std::nullopt;
    return t;
  }

  /**
   * @brief Assembles the flow problem of a step into A and b, on the
   *        pattern of A, and writes the guess (u*, p^n) into x.
   * @return Whether every entry was in the pattern of A.
   */
  bool assembleFused(FusedFlow& s, ::Mat A, ::Vec b, ::Vec x, const FusedFields& f,
    const RealView& pressureGuess, const FlowCoefficients& k)
  {
    const PetscInt* offsets = nullptr;
    const PetscInt* columns = nullptr;
    PetscMemType type;
    PetscCallAbort(PETSC_COMM_SELF,
      MatSeqAIJGetCSRAndMemType(A, &offsets, &columns, nullptr, &type));
    PetscObjectState state = 0;
    PetscCallAbort(PETSC_COMM_SELF, MatGetNonzeroState(A, &state));
    if (!s.table || s.columns != columns || s.state != state)
    {
      s.table = makeEntryTable(s.nodes, s.cells, s.cellVertices, s.fixed, offsets, columns);
      s.columns = columns;
      s.state = state;
    }
    if (!s.table)
      return false;
    ::Kokkos::View<PetscScalar*> values;
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJGetKokkosViewWrite(A, &values));
    PetscScalar* rhs = nullptr;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayWriteAndMemType(b, &rhs, &type));
    PetscInt size = 0;
    PetscCallAbort(PETSC_COMM_SELF, VecGetLocalSize(b, &size));

    CSRTarget target{offsets, columns,
      ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(
        values.data(), values.extent(0)),
      ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(rhs, size),
      s.missing};
    ::Kokkos::deep_copy(target.values, 0);
    ::Kokkos::deep_copy(target.rhs, 0);
    ::Kokkos::deep_copy(s.missing, 0);
    const bool newtonian = k.fluid == Fluid::Newtonian;
    const bool weak = isElastic(k.fluid);
    ::Kokkos::parallel_for("Fused::cells", ::Kokkos::RangePolicy<Exec>(0, s.cells),
      CellTerms{s.nodes, s.cellVertices, s.coordinates, s.fixed, f, s.rule, s.points,
        k.rho, k.rho / k.dtEff, k.tauInertia, k.residual, newtonian, weak, target,
        *s.table, s.moving, s.meshVelocity, s.volumeOld, s.volumeNew});
    ::Kokkos::parallel_for("Fused::faces", ::Kokkos::RangePolicy<Exec>(0, s.faces),
      FaceTerms{s.nodes, s.faceVertices, s.faceGeometry, s.faceMitral, s.fixed, k.pIn,
        k.pOut, k.inletImpedance, k.mitralImpedance, target});
    if (s.wallTerms)
      s.wallTerms(target, f);
    const int N = s.nodes;
    const auto fixed = s.fixed;
    ::Kokkos::parallel_for(
      "Fused::wall", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        if (!fixed(i))
          return;
        for (int r = 0; r < 3; ++r)
        {
          const PetscInt row = i + r * N;
          const PetscInt e = locate(target.offsets, target.columns, row, row);
          if (e < 0)
            ::Kokkos::atomic_add(&target.missing(0), 1);
          else
            target.values(e) = 1;
        }
      });
    // The guess: u* and p^n.
    PetscScalar* guess = nullptr;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayWriteAndMemType(x, &guess, &type));
    const ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> g(guess, size);
    ::Kokkos::deep_copy(
      ::Kokkos::subview(g, std::make_pair(0, 3 * N)), f.advecting);
    ::Kokkos::deep_copy(
      ::Kokkos::subview(g, std::make_pair(3 * N, 4 * N)), pressureGuess);
    int missing = 0;
    ::Kokkos::deep_copy(missing, ::Kokkos::subview(s.missing, 0));
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayWriteAndMemType(x, &guess));
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayWriteAndMemType(b, &rhs));
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJRestoreKokkosViewWrite(A, &values));
    // As after MatSetValuesCOO in the generic assembly: the preconditioners
    // that extract blocks (fieldsplit) expect an assembled operator.
    PetscCallAbort(PETSC_COMM_SELF, MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCallAbort(PETSC_COMM_SELF, MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
    return missing == 0;
  }

  /// @return The largest |x - y| and the largest |y|.
  template <class X, class Y>
  std::pair<Real, Real> largestDifference(const X& x, const Y& y)
  {
    Real scale = 0, diff = 0;
    ::Kokkos::parallel_reduce(
      "Fused::compare", ::Kokkos::RangePolicy<Exec>(0, x.extent(0)),
      KOKKOS_LAMBDA(const int e, Real& s) { s = ::Kokkos::max(s, ::Kokkos::abs(y(e))); },
      ::Kokkos::Max<Real>(scale));
    ::Kokkos::parallel_reduce(
      "Fused::compare", ::Kokkos::RangePolicy<Exec>(0, x.extent(0)),
      KOKKOS_LAMBDA(const int e, Real& s) {
        s = ::Kokkos::max(s, ::Kokkos::abs(x(e) - y(e)));
      },
      ::Kokkos::Max<Real>(diff));
    return {diff, scale};
  }

  /**
   * @brief Compares the system in A and b with a copy of a reference.
   * Prints the largest differences relative to the largest entries.
   */
  void compareSystems(::Mat A, ::Vec b, const RealView& referenceValues,
    const RealView& referenceRhs, int nodes)
  {
    ::Kokkos::View<const PetscScalar*> values;
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJGetKokkosView(A, &values));
    const PetscScalar* rhs = nullptr;
    PetscMemType type;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayReadAndMemType(b, &rhs, &type));
    const ::Kokkos::View<const PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> r(
      rhs, referenceRhs.extent(0));
    const auto [dA, sA] = largestDifference(values, referenceValues);
    const auto [db, sb] = largestDifference(r, referenceRhs);
    std::cout << "[assembly] fused vs generic: matrix " << dA << " / " << sA
              << " (relative " << dA / sA << "), rhs " << db << " / " << sb
              << " (relative " << db / sb << ")" << std::endl;
    // Where the matrix differs most, by block.
    PetscInt rows = 0;
    PetscCallAbort(PETSC_COMM_SELF, MatGetLocalSize(A, &rows, nullptr));
    const PetscInt* offsets = nullptr;
    const PetscInt* columns = nullptr;
    PetscCallAbort(PETSC_COMM_SELF,
      MatSeqAIJGetCSRAndMemType(A, &offsets, &columns, nullptr, &type));
    using HostReals = ::Kokkos::View<Real*, ::Kokkos::HostSpace>;
    using HostIndices = ::Kokkos::View<PetscInt*, ::Kokkos::HostSpace>;
    const HostReals hostValues("Fused::values", values.extent(0));
    const HostReals hostReference("Fused::reference", values.extent(0));
    const HostIndices ho("Fused::offsets", rows + 1);
    const HostIndices hc("Fused::columns", values.extent(0));
    ::Kokkos::deep_copy(hostValues, values);
    ::Kokkos::deep_copy(hostReference, referenceValues);
    ::Kokkos::deep_copy(ho,
      ::Kokkos::View<const PetscInt*, Memory, ::Kokkos::MemoryUnmanaged>(offsets, rows + 1));
    ::Kokkos::deep_copy(hc,
      ::Kokkos::View<const PetscInt*, Memory, ::Kokkos::MemoryUnmanaged>(
        columns, values.extent(0)));
    Real worst[4] = {0, 0, 0, 0};
    PetscInt at[4][2] = {};
    for (PetscInt row = 0; row < rows; ++row)
    {
      for (PetscInt e = ho(row); e < ho(row + 1); ++e)
      {
        const int block = 2 * (row >= 3 * nodes) + (hc(e) >= 3 * nodes);
        const Real dv = std::abs(hostValues(e) - hostReference(e));
        if (dv > worst[block])
        {
          worst[block] = dv;
          at[block][0] = row;
          at[block][1] = hc(e);
        }
      }
    }
    const char* names[4] = {"uu", "up", "pu", "pp"};
    for (int k = 0; k < 4; ++k)
    {
      std::cout << "[assembly]   " << names[k] << ": " << worst[k] << " at (" << at[k][0]
                << ", " << at[k][1] << ")" << std::endl;
    }
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayReadAndMemType(b, &rhs));
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJRestoreKokkosView(A, &values));
  }

  /// @brief Copies the values of A and b. @return The copies.
  std::pair<RealView, RealView> copySystem(::Mat A, ::Vec b)
  {
    ::Kokkos::View<const PetscScalar*> values;
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJGetKokkosView(A, &values));
    RealView a("Fused::referenceValues", values.extent(0));
    ::Kokkos::deep_copy(a, values);
    PetscCallAbort(PETSC_COMM_SELF, MatSeqAIJRestoreKokkosView(A, &values));
    PetscInt size = 0;
    PetscCallAbort(PETSC_COMM_SELF, VecGetLocalSize(b, &size));
    RealView r("Fused::referenceRhs", size);
    copy(b, r);
    return {a, r};
  }

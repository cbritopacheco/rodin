  // The wall of the atrial FSI on the device: the membrane of fsi/membrane.inc
  // on the wall faces of the fluid mesh, added to the matrix of the flow. The
  // velocity of the wall is that of the fluid at its vertices, so the two are
  // coupled implicitly in one linear system:
  //
  //   (M_s / dt + dt K_T(d^n) + K_v(d^n)) u^{n+1} + [fluid]
  //       = M_s u^n / dt + f(d^n) + reaction,     d^{n+1} = d^n + dt u^{n+1},
  //
  // with M_s the lumped mass, f the elastic force, K_T its tangent, K_v the
  // Kelvin-Voigt matrix and reaction the constant force of the prestress.
  // The vertices of the wall on a vein or on the mitral ring do not move.
  // Included inside the anonymous namespace of AtriumThrombosis.cpp, after
  // rheology/fused.inc, fsi/membrane.inc and fsi/prestress.inc.

  /// @brief The wall on the device. Vertex fields are indexed as FlowData.
  struct Wall
  {
      Membrane law;
      /// Elastic bed across the wall, the tissue around the atrium: force per
      /// area and normal displacement (Pa/m), and its damping (Pa s/m).
      Real support = 0;
      Real supportDamping = 0;
      int nodes = 0;
      int triangles = 0;
      IntView triangleVertices; ///< Three dofs per triangle.
      RealView gradients;       ///< WallState::gradients.
      RealView fiber;           ///< WallState::fiber.
      RealView volume;          ///< WallState::volume.
      RealView reaction;        ///< WallState::reaction, by dof.
      RealView area;            ///< Lumped area of the wall at a vertex.
      IntView moving;           ///< 1 at the vertices of the wall that move.
  };

  /// @brief The terms of the wall on one triangle (file header).
  struct WallTerms
  {
      int nodes;
      IntView triangleVertices;
      RealView gradients, fiber, volume;
      RealView x;        ///< Current coordinates.
      RealView velocity; ///< u^n.
      IntView fixed;
      Membrane law;
      Real dt;
      CSRTarget target;

      KOKKOS_INLINE_FUNCTION void operator()(const int t) const
      {
        const int N = nodes;
        int d[3];
        Real X[3][3], b[3][2];
        for (int a = 0; a < 3; ++a)
        {
          d[a] = triangleVertices(3 * t + a);
          for (int k = 0; k < 3; ++k)
            X[a][k] = x(d[a] + k * N);
          b[a][0] = gradients(6 * t + 2 * a);
          b[a][1] = gradients(6 * t + 2 * a + 1);
        }
        const Real g[2] = {fiber(2 * t), fiber(2 * t + 1)};
        Real f[9], k[9][9];
        law.element(X, b, g, volume(t), dt, 1, f, k);
        const Real mass = law.density * volume(t) / (3 * dt);
        for (int a = 0; a < 3; ++a)
        {
          if (fixed(d[a]))
            continue;
          for (int i = 0; i < 3; ++i)
          {
            const PetscInt row = d[a] + i * N;
            for (int e = 0; e < 3; ++e)
            {
              if (fixed(d[e]))
                continue;
              for (int j = 0; j < 3; ++j)
                target.add(row, d[e] + j * N, k[3 * a + i][3 * e + j]);
            }
            target.add(row, row, mass);
            ::Kokkos::atomic_add(&target.rhs(row), f[3 * a + i] + mass * velocity(row));
          }
        }
      }
  };

  /**
   * @brief Adds the wall to the system of the flow of a step.
   * @param w Wall. @param x Current coordinates. @param displacement d^n.
   * @param velocity u^n. @param fixed 1 at the vertices that do not move.
   * @param normal Unit normal of the imaged wall at its vertices.
   */
  void assembleWall(const Wall& w, const RealView& x, const RealView& displacement,
    const RealView& velocity, const IntView& fixed, const RealView& normal, Real dt,
    const CSRTarget& target)
  {
    ::Kokkos::parallel_for("Wall::triangles", ::Kokkos::RangePolicy<Exec>(0, w.triangles),
      WallTerms{w.nodes, w.triangleVertices, w.gradients, w.fiber, w.volume, x, velocity,
        fixed, w.law, dt, target});
    const int N = w.nodes;
    const auto moving = w.moving;
    const auto reaction = w.reaction;
    const auto area = w.area;
    const Real bed = w.support, damping = w.supportDamping;
    ::Kokkos::parallel_for(
      "Wall::vertices", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        if (!moving(i))
          return;
        // The bed acts across the wall: -(k d.n + c u.n) n per unit area, with
        // d^{n+1} = d^n + dt u^{n+1}.
        const Real n[3] = {normal(i), normal(i + N), normal(i + 2 * N)};
        const Real across = n[0] * displacement(i) + n[1] * displacement(i + N) +
          n[2] * displacement(i + 2 * N);
        for (int k = 0; k < 3; ++k)
        {
          const PetscInt row = i + k * N;
          target.rhs(row) += reaction(row) - area(i) * bed * across * n[k];
          if (bed > 0 || damping > 0)
          {
            for (int l = 0; l < 3; ++l)
            {
              const PetscInt e = locate(target.offsets, target.columns, row, i + l * N);
              if (e < 0)
                ::Kokkos::atomic_add(&target.missing(0), 1);
              else
                target.values(e) += area(i) * (damping + dt * bed) * n[k] * n[l];
            }
          }
        }
      });
  }

  /// @brief What the mesh motion needs of the boundary, by dof.
  struct WallBoundary
  {
      std::vector<char> boundary; ///< 1 at every vertex of the boundary.
      std::vector<int> fixed;     ///< 1 at those that do not move.
  };

  /**
   * @brief Builds the wall: its triangles, the vertices that do not move, the
   *        fibres and the prestress at the given pressure.
   * @param host Mesh on the host, in metres, with its incidences computed.
   * @param qh Scalar P1 space, which numbers the vertices.
   * @param apex Centre and radius of the patch the fibres turn towards, from
   *        the mitral ring (metres); the vertex of the wall farthest from the
   *        ring if the patch is empty.
   * @param boundaryOut Receives the boundary for the mesh motion.
   */
  template <class Mesh, class ScalarSpace>
  Wall makeWall(const Mesh& host, const ScalarSpace& qh, const Membrane& law, Real pressure,
    const std::array<Real, 4>& apex, int prestressIterations, WallBoundary& boundaryOut)
  {
    using Rodin::Index;
    const size_t nodes = host.getVertexCount();
    const auto dof = [&](Index v) { return static_cast<int>(qh.getDOFs(0, v)(0)); };
    std::vector<char> onWall(nodes, 0), onOpening(nodes, 0), onMitral(nodes, 0);
    std::vector<Real> position(3 * nodes, 0);
    std::vector<int> faces; // dofs of the wall triangles, normal away from the blood
    boundaryOut.boundary.assign(nodes, 0);
    for (Index f = 0; f < host.getFaceCount(); ++f)
    {
      if (!host.isBoundary(f))
        continue;
      const auto& key = host.getConnectivity().getPolytope(2, f);
      const auto attribute = host.getAttribute(2, f);
      int d[3];
      for (std::uint8_t a = 0; a < 3; ++a)
      {
        d[a] = dof(key(a));
        boundaryOut.boundary[d[a]] = 1;
        const auto X = host.getVertexCoordinates(key(a));
        for (int k = 0; k < 3; ++k)
          position[3 * d[a] + k] = X(k);
      }
      if (!attribute || *attribute != wall)
      {
        for (int a = 0; a < 3; ++a)
        {
          onOpening[d[a]] = 1;
          if (attribute && *attribute == mitral)
            onMitral[d[a]] = 1;
        }
        continue;
      }
      // Outward: away from the centroid of the cell of the face.
      const Index cell = *host.getConnectivity().getIncidence({2, 3}, f).begin();
      const auto& cellKey = host.getConnectivity().getPolytope(3, cell);
      Real centre[3] = {0, 0, 0};
      for (std::uint8_t a = 0; a < 4; ++a)
      {
        const auto Y = host.getVertexCoordinates(cellKey(a));
        for (int k = 0; k < 3; ++k)
          centre[k] += Y(k) / 4;
      }
      const Real* X0 = &position[3 * d[0]];
      const Real* X1 = &position[3 * d[1]];
      const Real* X2 = &position[3 * d[2]];
      Real e1[3], e2[3];
      for (int k = 0; k < 3; ++k)
      {
        e1[k] = X1[k] - X0[k];
        e2[k] = X2[k] - X0[k];
      }
      const Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0]};
      Real side = 0;
      for (int k = 0; k < 3; ++k)
        side += n[k] * (X0[k] - centre[k]);
      if (side < 0)
        std::swap(d[1], d[2]);
      faces.insert(faces.end(), {d[0], d[1], d[2]});
      for (int a = 0; a < 3; ++a)
        onWall[d[a]] = 1;
    }
    // The wall as a surface of its own.
    WallMesh m;
    std::vector<int> local(nodes, -1), global;
    for (size_t i = 0; i < nodes; ++i)
    {
      if (!onWall[i])
        continue;
      local[i] = static_cast<int>(global.size());
      global.push_back(static_cast<int>(i));
      m.x.insert(m.x.end(), {position[3 * i], position[3 * i + 1], position[3 * i + 2]});
      m.clamped.push_back(onOpening[i]);
    }
    for (const int d : faces)
      m.triangles.push_back(local[d]);
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    std::vector<char> ring(nv, 0), tip(nv, 0);
    Real centre[3] = {0, 0, 0};
    size_t ringCount = 0, tipCount = 0, clamped = 0;
    for (size_t v = 0; v < nv; ++v)
    {
      clamped += m.clamped[v] ? 1 : 0;
      ring[v] = onMitral[global[v]];
      Real r2 = 0;
      for (int k = 0; k < 3; ++k)
        r2 += (m.x[3 * v + k] - apex[k]) * (m.x[3 * v + k] - apex[k]);
      tip[v] = !ring[v] && apex[3] > 0 && r2 < apex[3] * apex[3];
      tipCount += tip[v] ? 1 : 0;
      if (ring[v])
      {
        ++ringCount;
        for (int k = 0; k < 3; ++k)
          centre[k] += m.x[3 * v + k];
      }
    }
    if (nt == 0 || ringCount == 0)
      throw std::runtime_error("The wall needs faces of label 4 that reach the mitral ring.");
    if (tipCount == 0)
    {
      size_t farthest = 0;
      Real most = -1;
      for (size_t v = 0; v < nv; ++v)
      {
        Real r2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real dx = m.x[3 * v + k] - centre[k] / ringCount;
          r2 += dx * dx;
        }
        if (!m.clamped[v] && r2 > most)
        {
          most = r2;
          farthest = v;
        }
      }
      tip[farthest] = 1;
      std::cout << "[wall] no vertex in the patch of wall_apex: the fibres turn towards "
                << "the vertex farthest from the mitral ring" << std::endl;
    }
    circumferentialFibers(m, ring, tip);
    const WallState s = prestress(m, law, pressure, prestressIterations);
    Real load = 0, left = 0;
    std::vector<Real> reaction(3 * nodes, 0), area(nodes, 0);
    std::vector<int> moving(nodes, 0);
    boundaryOut.fixed.assign(nodes, 0);
    for (size_t i = 0; i < nodes; ++i)
      boundaryOut.fixed[i] = boundaryOut.boundary[i] && (!onWall[i] || onOpening[i]);
    for (size_t v = 0; v < nv; ++v)
    {
      moving[global[v]] = m.clamped[v] ? 0 : 1;
      for (int k = 0; k < 3; ++k)
      {
        reaction[global[v] + k * nodes] = s.reaction[3 * v + k];
        left = std::max(left, std::abs(s.reaction[3 * v + k]));
      }
    }
    for (size_t t = 0; t < nt; ++t)
    {
      const Real a = s.volume[t] / law.thickness;
      load = std::max(load, pressure * a);
      for (int c = 0; c < 3; ++c)
        area[faces[3 * t + c]] += a / 3;
    }
    std::cout << "[wall] membrane on " << nt << " faces, " << nv << " vertices (" << clamped
              << " on the rims, fixed); a = " << law.matrixScale << " Pa, b = "
              << law.matrixExponent << ", a_f = " << law.fiberScale << " Pa, b_f = "
              << law.fiberExponent << ", nu = " << law.viscosity << " Pa s, h = "
              << 1e3 * law.thickness << " mm\n"
              << "[wall] prestress at " << pressure << " Pa: uniform stretch "
              << s.stretchMean << " (vertex residual " << s.residualUniform
              << " of the pressure load), then " << s.iterations << " iterations: stretch "
              << s.stretchMin << " to " << s.stretchMax << ", residual " << s.residual
              << ", kept as the reaction; largest " << (load > 0 ? left / load : Real(0))
              << " of the load of a face" << std::endl;
    Wall res;
    res.law = law;
    res.nodes = static_cast<int>(nodes);
    res.triangles = static_cast<int>(nt);
    res.triangleVertices = upload("Wall::triangleVertices", faces.data(), faces.size());
    res.gradients = upload("Wall::gradients", s.gradients.data(), s.gradients.size());
    res.fiber = upload("Wall::fiber", s.fiber.data(), s.fiber.size());
    res.volume = upload("Wall::volume", s.volume.data(), s.volume.size());
    res.reaction = upload("Wall::reaction", reaction.data(), reaction.size());
    res.area = upload("Wall::area", area.data(), area.size());
    res.moving = upload("Wall::moving", moving.data(), moving.size());
    return res;
  }

  /// @brief Geometry of the moving mesh: the reference, the displacement of
  ///        the vertices and their velocity over the last step.
  struct MovingMesh
  {
      RealView reference;    ///< X.
      RealView displacement; ///< x - X; at the wall, its displacement d.
      RealView velocity;     ///< w = (x^n - x^{n-1}) / dt.
      RealView volumeOld;    ///< Cell volumes of the mesh of the step before.
      RealView volumeNew;    ///< Those of the mesh of the step, left by its assembly.
      Real cavity = 0;       ///< Volume of the cavity (m^3).
      Real worst = 1;        ///< Smallest ratio of a cell volume to its reference.
      Real largest = 0;      ///< Largest component of the displacement (m).
      int iterations = 0;    ///< Of the last extension.
  };

  /// @brief Volumes of the cells at the current coordinates.
  void cellVolumes(const FlowData& d, const RealView& out)
  {
    const int N = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    ::Kokkos::parallel_for(
      "MovingMesh::volumes", ::Kokkos::RangePolicy<Exec>(0, d.cells),
      KOKKOS_LAMBDA(const int c) {
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int a = 0; a < 3; ++a)
            J[k][a] = x(cv(4 * c + a + 1) + k * N) - x(cv(4 * c) + k * N);
        }
        out(c) = ::Kokkos::abs(J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) / 6;
      });
  }

  /**
   * @brief Moves the wall with the velocity of the step, d += dt u, extends
   *        the displacement into the cavity and updates the coordinates and
   *        the velocity of the mesh.
   * @param x Coordinates of FlowData, written. @param u u^{n+1}.
   */
  void moveMesh(MovingMesh& g, const MeshMotion& motion, const Wall& w, const RealView& x,
    const RealView& u, const IntView& cellVertices, int cells, Real dt)
  {
    const int N = w.nodes;
    const auto moving = w.moving;
    const auto d = g.displacement;
    const auto velocity = g.velocity;
    const auto reference = g.reference;
    // The old displacement is kept in the velocity of the mesh until the end.
    ::Kokkos::deep_copy(velocity, d);
    ::Kokkos::parallel_for(
      "MovingMesh::wall", ::Kokkos::RangePolicy<Exec>(0, 3 * N), KOKKOS_LAMBDA(const int e) {
        if (moving(e % N))
          d(e) += dt * u(e);
      });
    g.iterations = extend(motion, d);
    Real largest = 0;
    ::Kokkos::parallel_reduce(
      "MovingMesh::move", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
      KOKKOS_LAMBDA(const int e, Real& most) {
        velocity(e) = (d(e) - velocity(e)) / dt;
        x(e) = reference(e) + d(e);
        most = ::Kokkos::max(most, ::Kokkos::abs(d(e)));
      },
      ::Kokkos::Max<Real>(largest));
    g.largest = largest;
    // Volume of the cavity and the most squeezed cell.
    Real volume = 0, worst = 0;
    ::Kokkos::parallel_reduce(
      "MovingMesh::quality", ::Kokkos::RangePolicy<Exec>(0, cells),
      KOKKOS_LAMBDA(const int c, Real& sum, Real& low) {
        Real det[2];
        for (int s = 0; s < 2; ++s)
        {
          Real J[3][3];
          for (int k = 0; k < 3; ++k)
          {
            for (int a = 0; a < 3; ++a)
            {
              const int i = cellVertices(4 * c + a + 1) + k * N;
              const int o = cellVertices(4 * c) + k * N;
              J[k][a] = s == 0 ? reference(i) - reference(o) : x(i) - x(o);
            }
          }
          det[s] = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
            J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
            J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        }
        sum += ::Kokkos::abs(det[1]) / 6;
        low = ::Kokkos::min(low, det[1] / det[0]);
      },
      volume, ::Kokkos::Min<Real>(worst));
    g.cavity = volume;
    g.worst = worst;
  }

  /**
   * @brief Unit normals of the moved wall at its vertices, the area-weighted
   *        mean of those of its triangles, with the sign of the imaged ones.
   *        The wall shear (recoverGradient()) and with it the TAWSS of the
   *        cycle are taken along them.
   * @param x Current coordinates. @param imaged Normals of the imaged wall.
   * @param out Receives them at the vertices of the wall; left elsewhere.
   */
  void wallNormals(const Wall& w, const RealView& x, const RealView& imaged, const RealView& out)
  {
    const int N = w.nodes;
    const auto tv = w.triangleVertices;
    RealView sum("Wall::normalSum", 3 * static_cast<size_t>(N));
    ::Kokkos::parallel_for(
      "Wall::normals", ::Kokkos::RangePolicy<Exec>(0, w.triangles), KOKKOS_LAMBDA(const int t) {
        int d[3];
        Real e[2][3];
        for (int a = 0; a < 3; ++a)
          d[a] = tv(3 * t + a);
        for (int k = 0; k < 3; ++k)
        {
          e[0][k] = x(d[1] + k * N) - x(d[0] + k * N);
          e[1][k] = x(d[2] + k * N) - x(d[0] + k * N);
        }
        const Real n[3] = {e[0][1] * e[1][2] - e[0][2] * e[1][1],
          e[0][2] * e[1][0] - e[0][0] * e[1][2], e[0][0] * e[1][1] - e[0][1] * e[1][0]};
        for (int a = 0; a < 3; ++a)
          for (int k = 0; k < 3; ++k)
            ::Kokkos::atomic_add(&sum(d[a] + k * N), n[k]);
      });
    ::Kokkos::parallel_for(
      "Wall::normalize", ::Kokkos::RangePolicy<Exec>(0, N), KOKKOS_LAMBDA(const int i) {
        const Real n[3] = {sum(i), sum(i + N), sum(i + 2 * N)};
        const Real length = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        if (length == 0)
          return;
        const Real side =
          n[0] * imaged(i) + n[1] * imaged(i + N) + n[2] * imaged(i + 2 * N) < 0 ? -1 : 1;
        for (int k = 0; k < 3; ++k)
          out(i + k * N) = side * n[k] / length;
      });
  }

  /**
   * @brief Velocity of the blood seen from the reference mesh,
   *        F^-1 (u - w), F being the gradient of the motion of the mesh at
   *        a vertex (the volume-weighted mean of those of its cells). The
   *        species are carried by it on the reference mesh: with it the
   *        advection there is the advection in the moving cavity, and it is
   *        zero on the wall, which the blood does not cross.
   * @param d Geometry of the flow, with the current coordinates.
   * @param out Receives it, as a velocity field.
   */
  void referenceVelocity(const FlowData& d, const MovingMesh& g, const RealView& u,
    const RealView& out)
  {
    const int N = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto reference = g.reference;
    const auto x = d.coordinates;
    const auto w = g.velocity;
    ::Kokkos::parallel_for(
      "MovingMesh::referenceVelocity", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        Real F[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        Real weight = 0;
        for (int e = offsets(i); e < offsets(i + 1); ++e)
        {
          const int c = incident(e);
          // Edges of the cell before and after: F J = j, weighted by |det J|,
          // so that the sum is j adj(J) up to the sign of det J.
          Real J[3][3], j[3][3];
          for (int k = 0; k < 3; ++k)
          {
            for (int a = 0; a < 3; ++a)
            {
              const int v = cv(4 * c + a + 1) + k * N;
              const int o = cv(4 * c) + k * N;
              J[k][a] = reference(v) - reference(o);
              j[k][a] = x(v) - x(o);
            }
          }
          Real A[3][3]; // adjugate of J
          A[0][0] = J[1][1] * J[2][2] - J[1][2] * J[2][1];
          A[0][1] = J[0][2] * J[2][1] - J[0][1] * J[2][2];
          A[0][2] = J[0][1] * J[1][2] - J[0][2] * J[1][1];
          A[1][0] = J[1][2] * J[2][0] - J[1][0] * J[2][2];
          A[1][1] = J[0][0] * J[2][2] - J[0][2] * J[2][0];
          A[1][2] = J[0][2] * J[1][0] - J[0][0] * J[1][2];
          A[2][0] = J[1][0] * J[2][1] - J[1][1] * J[2][0];
          A[2][1] = J[0][1] * J[2][0] - J[0][0] * J[2][1];
          A[2][2] = J[0][0] * J[1][1] - J[0][1] * J[1][0];
          const Real det = J[0][0] * A[0][0] + J[0][1] * A[1][0] + J[0][2] * A[2][0];
          const Real sign = det < 0 ? -1 : 1;
          weight += sign * det;
          for (int r = 0; r < 3; ++r)
          {
            for (int s = 0; s < 3; ++s)
              F[r][s] += sign * (j[r][0] * A[0][s] + j[r][1] * A[1][s] + j[r][2] * A[2][s]);
          }
        }
        // F is known up to the sum of the weights, which its inverse undoes:
        // out = adj(F) (u - w) * weight / det F, weight = sum |det J|.
        Real B[3][3];
        B[0][0] = F[1][1] * F[2][2] - F[1][2] * F[2][1];
        B[0][1] = F[0][2] * F[2][1] - F[0][1] * F[2][2];
        B[0][2] = F[0][1] * F[1][2] - F[0][2] * F[1][1];
        B[1][0] = F[1][2] * F[2][0] - F[1][0] * F[2][2];
        B[1][1] = F[0][0] * F[2][2] - F[0][2] * F[2][0];
        B[1][2] = F[0][2] * F[1][0] - F[0][0] * F[1][2];
        B[2][0] = F[1][0] * F[2][1] - F[1][1] * F[2][0];
        B[2][1] = F[0][1] * F[2][0] - F[0][0] * F[2][1];
        B[2][2] = F[0][0] * F[1][1] - F[0][1] * F[1][0];
        const Real det = F[0][0] * B[0][0] + F[0][1] * B[1][0] + F[0][2] * B[2][0];
        const Real v[3] = {u(i) - w(i), u(i + N) - w(i + N), u(i + 2 * N) - w(i + 2 * N)};
        for (int r = 0; r < 3; ++r)
          out(i + r * N) = weight * (B[r][0] * v[0] + B[r][1] * v[1] + B[r][2] * v[2]) / det;
      });
  }

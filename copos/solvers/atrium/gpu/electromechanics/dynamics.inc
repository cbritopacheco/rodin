  // The implicit step of the electromechanical wall on the device. The unknowns are the
  // positions x of the vertices of the wall; Newton's method solves
  //
  //   m (x - x*)/s - f(x, v, P) - reaction + ring + bed = 0,   v = v* + c (x - x*),
  //
  // with x*, v*, s and c those of the scheme, f the force of wallElement() and P the
  // pressure of the cavity, which follows the volume V(x). The matrix is the sparse one
  // at fixed pressure plus a term of rank one,
  //
  //   J = A - (dP/dV) g c^T,   g = the force of a unit pressure,  c = dV/dx,
  //
  // which is applied and not assembled. BiCGStab with the inverses of the 3x3 blocks of
  // the vertices solves it. Included verbatim by AtriumElectromechanics.cpp and by
  // test_electromechanics.cpp, after electromechanics/element.inc and bending.inc.

  /// @brief The wall on the device. Fields of vertices have three values each, together.
  struct ElectricWall
  {
      int vertices = 0;
      int triangles = 0;
      int edges = 0;           ///< Of the openings.
      int hinges = 0;          ///< Pairs of triangles that bend.
      IntView corners;         ///< Three per triangle.
      RealView gradients, fiber, volume; ///< WallState, by triangle.
      IntView fixed;           ///< 1 at the vertices that do not move.
      RealView mass;           ///< Lumped, by vertex.
      RealView area;           ///< Lumped, by vertex.
      RealView normal;         ///< Unit normal of the mesh.
      RealView rimLength;      ///< Of the mitral ring, lumped.
      IntView rim;             ///< CavityWall::rim
      RealView apex;           ///< CavityWall::apex
      RealView reference;      ///< Positions in the mesh.
      RealView reaction;       ///< Constant force that keeps the start in equilibrium.
      IntView offsets, columns; ///< Pattern of the blocks, by vertex.
      IntView position;        ///< Nine blocks per triangle.
      IntView diagonal;        ///< Block of a vertex with itself.
      IntView hingeVertices;   ///< Hinges::vertices
      RealView hingeWeights;   ///< Hinges::weights
      IntView hingePosition;   ///< Sixteen blocks per hinge.
      RealView unbent;         ///< Positions without bending.
      Real bending = 0;        ///< D (N m)
      Real bendingDamping = 0; ///< Dv (N m s)

      // Supports: force per length of ring and per area of wall.
      Real ringStiffness = 0;  ///< Pa, per metre of ring and of displacement.
      Real ringDamping = 0;    ///< Pa s
      Real bedStiffness = 0;   ///< Pa/m, across the wall.
      Real bedDamping = 0;     ///< Pa s/m

      // History of the triangles at the start of the step, and at its end.
      RealView strain, extension, gamma, beta;
      RealView nextStrain, nextExtension, nextGamma, nextBeta;
      RealView activeStress;   ///< At the end.
      RealView drive;          ///< Electrical drive at the end (1/s).
  };

  /**
   * @brief Builds the wall on the device, with no reaction and no drive.
   * @param bending Factor on its stiffness in bending; 0 leaves a membrane.
   */
  inline ElectricWall makeElectricWall(
    const CavityWall& cavity, const WallState& state, const Membrane& law, Real bending = 1)
  {
    const WallMesh& m = cavity.surface;
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    std::vector<Real> mass(nv, 0), area(nv, 0), normal(3 * nv, 0);
    std::vector<std::vector<int>> rows(nv);
    for (size_t t = 0; t < nt; ++t)
    {
      Real x[3][3], n[3];
      for (int a = 0; a < 3; ++a)
      {
        for (int k = 0; k < 3; ++k)
          x[a][k] = m.x[3 * m.triangles[3 * t + a] + k];
      }
      areaVector(x, n);
      for (int a = 0; a < 3; ++a)
      {
        const int v = m.triangles[3 * t + a];
        mass[v] += law.density * state.volume[t] / 3;
        area[v] += std::sqrt(dotProduct(n, n)) / 3;
        for (int k = 0; k < 3; ++k)
          normal[3 * v + k] += n[k];
        for (int b = 0; b < 3; ++b)
          rows[v].push_back(m.triangles[3 * t + b]);
      }
    }
    const Hinges hinges = bending > 0 ? makeHinges(m) : Hinges();
    const size_t nh = hinges.count();
    for (size_t e = 0; e < 16 * nh; ++e)
      rows[hinges.vertices[4 * (e / 16) + e % 16 / 4]].push_back(
        hinges.vertices[4 * (e / 16) + e % 4]);
    std::vector<int> offsets(nv + 1, 0), columns, diagonal(nv), position(9 * nt);
    std::vector<int> hingePosition(16 * nh);
    for (size_t v = 0; v < nv; ++v)
    {
      Real* n = &normal[3 * v];
      const Real size = std::sqrt(dotProduct(n, n));
      for (int k = 0; k < 3; ++k)
        n[k] /= size;
      auto& row = rows[v];
      std::sort(row.begin(), row.end());
      row.erase(std::unique(row.begin(), row.end()), row.end());
      columns.insert(columns.end(), row.begin(), row.end());
      offsets[v + 1] = static_cast<int>(columns.size());
    }
    const auto find = [&](int v, int w) {
      const auto& row = rows[v];
      return offsets[v] +
        static_cast<int>(std::lower_bound(row.begin(), row.end(), w) - row.begin());
    };
    for (size_t v = 0; v < nv; ++v)
      diagonal[v] = find(static_cast<int>(v), static_cast<int>(v));
    for (size_t t = 0; t < nt; ++t)
    {
      for (int a = 0; a < 3; ++a)
      {
        for (int b = 0; b < 3; ++b)
          position[9 * t + 3 * a + b] = find(m.triangles[3 * t + a], m.triangles[3 * t + b]);
      }
    }
    for (size_t e = 0; e < 16 * nh; ++e)
    {
      const int* v = &hinges.vertices[4 * (e / 16)];
      hingePosition[e] = find(v[e % 16 / 4], v[e % 4]);
    }
    const std::vector<int> fixed(m.clamped.begin(), m.clamped.end());
    ElectricWall w;
    w.vertices = static_cast<int>(nv);
    w.triangles = static_cast<int>(nt);
    w.edges = static_cast<int>(cavity.rim.size() / 2);
    w.hinges = static_cast<int>(nh);
    const Real inertia = law.thickness * law.thickness * law.thickness / 12;
    w.bending = 4 * bending * law.matrixScale * inertia;
    w.bendingDamping = 2 * bending * law.viscosity * inertia;
    w.hingeVertices = upload("Wall::hingeVertices", hinges.vertices.data(), 4 * nh);
    w.hingeWeights = upload("Wall::hingeWeights", hinges.weights.data(), 4 * nh);
    w.hingePosition = upload("Wall::hingePosition", hingePosition.data(), 16 * nh);
    w.unbent = upload("Wall::unbent", m.x.data(), 3 * nv);
    w.corners = upload("Wall::corners", m.triangles.data(), 3 * nt);
    w.gradients = upload("Wall::gradients", state.gradients.data(), 6 * nt);
    w.fiber = upload("Wall::fiber", state.fiber.data(), 2 * nt);
    w.volume = upload("Wall::volume", state.volume.data(), nt);
    w.fixed = upload("Wall::fixed", fixed.data(), nv);
    w.mass = upload("Wall::mass", mass.data(), nv);
    w.area = upload("Wall::area", area.data(), nv);
    w.normal = upload("Wall::normal", normal.data(), 3 * nv);
    w.rimLength = upload("Wall::rimLength", cavity.rimLength.data(), nv);
    w.rim = upload("Wall::rim", cavity.rim.data(), cavity.rim.size());
    w.apex = upload("Wall::apex", cavity.apex.data(), cavity.apex.size());
    w.reference = upload("Wall::reference", m.x.data(), 3 * nv);
    w.reaction = RealView("Wall::reaction", 3 * nv);
    w.offsets = upload("Wall::offsets", offsets.data(), nv + 1);
    w.columns = upload("Wall::columns", columns.data(), columns.size());
    w.position = upload("Wall::position", position.data(), 9 * nt);
    w.diagonal = upload("Wall::diagonal", diagonal.data(), nv);
    w.strain = RealView("Wall::strain", nt);
    w.extension = RealView("Wall::extension", nt);
    w.gamma = RealView("Wall::gamma", nt);
    w.beta = RealView("Wall::beta", nt);
    w.nextStrain = RealView("Wall::nextStrain", nt);
    w.nextExtension = RealView("Wall::nextExtension", nt);
    w.nextGamma = RealView("Wall::nextGamma", nt);
    w.nextBeta = RealView("Wall::nextBeta", nt);
    w.activeStress = RealView("Wall::activeStress", nt);
    w.drive = RealView("Wall::drive", nt);
    return w;
  }

  /// @brief Volume of the cavity, its gradient and the force of a unit pressure.
  struct Cavity
  {
      RealView gradient; ///< c, three per vertex, zero where the wall is fixed.
      RealView load;     ///< g
  };

  /// @brief Computes the volume of the cavity, and c and g. @return The volume (m^3).
  inline Real evaluateCavity(const ElectricWall& w, const RealView& x, const Cavity& cavity)
  {
    const auto corners = w.corners, fixed = w.fixed, rim = w.rim;
    const auto apex = w.apex;
    const auto c = cavity.gradient, g = cavity.load;
    ::Kokkos::parallel_for(
      "Cavity::clear", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(const int i) { c(i) = g(i) = 0; });
    Real facets = 0, cones = 0;
    ::Kokkos::parallel_reduce(
      "Cavity::facets", ::Kokkos::RangePolicy<Exec>(0, w.triangles),
      KOKKOS_LAMBDA(const int t, Real& sum) {
        Real X[3][3], n[3];
        for (int a = 0; a < 3; ++a)
        {
          for (int k = 0; k < 3; ++k)
            X[a][k] = x(3 * corners(3 * t + a) + k);
        }
        areaVector(X, n);
        for (int a = 0; a < 3; ++a)
        {
          const int v = corners(3 * t + a);
          if (fixed(v))
            continue;
          Real d[3];
          crossProduct(X[(a + 1) % 3], X[(a + 2) % 3], d);
          for (int k = 0; k < 3; ++k)
          {
            ::Kokkos::atomic_add(&c(3 * v + k), d[k] / 6);
            ::Kokkos::atomic_add(&g(3 * v + k), n[k] / 3);
          }
        }
        sum += dotProduct(X[0], n) / 3;
      },
      facets);
    ::Kokkos::parallel_reduce(
      "Cavity::cones", ::Kokkos::RangePolicy<Exec>(0, w.edges),
      KOKKOS_LAMBDA(const int e, Real& sum) {
        // The facet (b, a, o) closes the edge (a, b) of a triangle.
        const int i = rim(2 * e), j = rim(2 * e + 1);
        Real a[3], b[3], o[3], da[3], db[3];
        for (int k = 0; k < 3; ++k)
        {
          a[k] = x(3 * i + k);
          b[k] = x(3 * j + k);
          o[k] = apex(3 * e + k);
        }
        crossProduct(o, b, da);
        crossProduct(a, o, db);
        for (int k = 0; k < 3; ++k)
        {
          if (!fixed(i))
            ::Kokkos::atomic_add(&c(3 * i + k), da[k] / 6);
          if (!fixed(j))
            ::Kokkos::atomic_add(&c(3 * j + k), db[k] / 6);
        }
        sum += dotProduct(a, da) / 6;
      },
      cones);
    return facets + cones;
  }

  /// @brief Quantities of the wall summed over it.
  struct WallSums
  {
      Real energy = 0;    ///< Of the passive law (J).
      Real failures = 0;  ///< Triangles whose internal variables were not found.
  };

  /// @brief System of an iteration.
  struct WallSystem
  {
      RealView blocks;   ///< Nine per block, by rows.
      RealView inverse;  ///< Of the blocks of the diagonal.
      RealView residual; ///< Minus the left side of the equation.
      RealView passive;  ///< Forces of the passive law, of the viscosity,
      RealView viscous;  ///< and of the elasticity of the supports, to follow the energy.
      RealView support; ///< The bending is in both.
      Real rankOne = 0;  ///< -dP/dV of J, not negative.
      Cavity cavity;

      WallSystem() = default;

      explicit WallSystem(const ElectricWall& w)
        : blocks("Wall::blocks", 9 * w.columns.extent(0)),
          inverse("Wall::inverse", 9 * static_cast<size_t>(w.vertices)),
          residual("Wall::residual", 3 * static_cast<size_t>(w.vertices)),
          passive("Wall::passive", 3 * static_cast<size_t>(w.vertices)),
          viscous("Wall::viscous", 3 * static_cast<size_t>(w.vertices)),
          support("Wall::support", 3 * static_cast<size_t>(w.vertices)),
          cavity{RealView("Wall::gradientOfVolume", 3 * static_cast<size_t>(w.vertices)),
            RealView("Wall::load", 3 * static_cast<size_t>(w.vertices))}
      {}
  };

  /// @brief The scheme of a step: a = (x - x*)/s and v = v* + c (x - x*).
  struct WallScheme
  {
      RealView position;     ///< x*
      RealView velocity;     ///< v*
      Real inertia = 0;      ///< 1/s
      Real velocitySlope = 0; ///< c
  };

  /// @brief Adds the triangles to the system. @return Sums over the wall.
  inline WallSums assembleTriangles(const ElectricWall& w, const WallMaterial& material,
    const WallScheme& scheme, const RealView& x, const WallSystem& system)
  {
    const auto wall = w;
    const auto law = material;
    const auto xs = scheme.position, vs = scheme.velocity;
    const Real slope = scheme.velocitySlope;
    const auto blocks = system.blocks, residual = system.residual;
    const auto passive = system.passive, viscous = system.viscous;
    WallSums sums;
    ::Kokkos::parallel_reduce(
      "Wall::triangles", ::Kokkos::RangePolicy<Exec>(0, w.triangles),
      KOKKOS_LAMBDA(const int t, Real& energy, Real& failures) {
        WallTriangle q;
        int v[3];
        for (int a = 0; a < 3; ++a)
        {
          v[a] = wall.corners(3 * t + a);
          for (int k = 0; k < 3; ++k)
          {
            const int e = 3 * v[a] + k;
            q.x[a][k] = x(e);
            q.v[a][k] = vs(e) + slope * (x(e) - xs(e));
          }
          q.b[a][0] = wall.gradients(6 * t + 2 * a);
          q.b[a][1] = wall.gradients(6 * t + 2 * a + 1);
        }
        q.g[0] = wall.fiber(2 * t);
        q.g[1] = wall.fiber(2 * t + 1);
        q.volume = wall.volume(t);
        q.strainOld = wall.strain(t);
        q.drive = wall.drive(t);
        q.old = {wall.extension(t), wall.gamma(t), wall.beta(t)};
        Real f[9], k[9][9];
        const WallResponse out = wallElement(law, q, f, k);
        wall.nextStrain(t) = out.strain;
        wall.nextExtension(t) = out.next.extension;
        wall.nextGamma(t) = out.next.gamma;
        wall.nextBeta(t) = out.next.beta;
        wall.activeStress(t) = out.activeStress;
        energy += out.energy;
        failures += out.converged ? 0 : 1;
        for (int a = 0; a < 3; ++a)
        {
          if (wall.fixed(v[a]))
            continue;
          for (int i = 0; i < 3; ++i)
          {
            const int e = 3 * v[a] + i;
            ::Kokkos::atomic_add(&residual(e), f[3 * a + i]);
            ::Kokkos::atomic_add(&passive(e), out.passiveForce[3 * a + i]);
            ::Kokkos::atomic_add(&viscous(e), out.viscousForce[3 * a + i]);
          }
          for (int b = 0; b < 3; ++b)
          {
            if (wall.fixed(v[b]))
              continue;
            const int block = 9 * wall.position(9 * t + 3 * a + b);
            for (int i = 0; i < 3; ++i)
            {
              for (int j = 0; j < 3; ++j)
                ::Kokkos::atomic_add(&blocks(block + 3 * i + j), k[3 * a + i][3 * b + j]);
            }
          }
        }
      },
      sums.energy, sums.failures);
    return sums;
  }

  /// @brief Adds the bending to the system.
  inline void assembleBending(const ElectricWall& w, const WallScheme& scheme,
    const RealView& x, const WallSystem& system)
  {
    const auto wall = w;
    const auto xs = scheme.position, vs = scheme.velocity;
    const Real slope = scheme.velocitySlope;
    // At rest the scheme has no velocities, and the wall no viscosity.
    const Real damping = slope > 0 ? w.bendingDamping : Real(0);
    const Real stiffness = w.bending + slope * damping;
    const auto blocks = system.blocks, residual = system.residual;
    const auto support = system.support, viscous = system.viscous;
    ::Kokkos::parallel_for(
      "Wall::hinges", ::Kokkos::RangePolicy<Exec>(0, w.hinges), KOKKOS_LAMBDA(const int h) {
        Real bent[3] = {0, 0, 0}, rate[3] = {0, 0, 0};
        for (int a = 0; a < 4; ++a)
        {
          const Real weight = wall.hingeWeights(4 * h + a);
          for (int k = 0; k < 3; ++k)
          {
            const int e = 3 * wall.hingeVertices(4 * h + a) + k;
            bent[k] += weight * (x(e) - wall.unbent(e));
            rate[k] += weight * (vs(e) + slope * (x(e) - xs(e)));
          }
        }
        for (int a = 0; a < 4; ++a)
        {
          const int v = wall.hingeVertices(4 * h + a);
          if (wall.fixed(v))
            continue;
          const Real weight = wall.hingeWeights(4 * h + a);
          for (int k = 0; k < 3; ++k)
          {
            const Real elastic = -wall.bending * weight * bent[k];
            const Real dissipative = -damping * weight * rate[k];
            ::Kokkos::atomic_add(&support(3 * v + k), elastic);
            ::Kokkos::atomic_add(&viscous(3 * v + k), dissipative);
            ::Kokkos::atomic_add(&residual(3 * v + k), dissipative);
          }
          for (int b = 0; b < 4; ++b)
          {
            if (wall.fixed(wall.hingeVertices(4 * h + b)))
              continue;
            const int block = 9 * wall.hingePosition(16 * h + 4 * a + b);
            const Real value = stiffness * weight * wall.hingeWeights(4 * h + b);
            for (int k = 0; k < 3; ++k)
              ::Kokkos::atomic_add(&blocks(block + 4 * k), value);
          }
        }
      });
  }

  /**
   * @brief Assembles the system at some positions, but for the term of rank one.
   * @param[out] norm Euclidean norm of the residual (N).
   */
  inline WallSums assembleWall(const ElectricWall& w, const WallMaterial& material,
    const WallScheme& scheme, const RealView& x, const WallSystem& system, Real& norm)
  {
    const auto wall = w;
    const auto blocks = system.blocks, residual = system.residual, inverse = system.inverse;
    const auto passive = system.passive, viscous = system.viscous, support = system.support;
    ::Kokkos::parallel_for(
      "Wall::clearBlocks", ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(blocks.extent(0))),
      KOKKOS_LAMBDA(const int e) { blocks(e) = 0; });
    ::Kokkos::parallel_for(
      "Wall::clearForces", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(const int i) { residual(i) = passive(i) = viscous(i) = support(i) = 0; });
    const WallSums sums = assembleTriangles(w, material, scheme, x, system);
    if (w.hinges > 0)
      assembleBending(w, scheme, x, system);
    const auto xs = scheme.position, vs = scheme.velocity;
    const Real slope = scheme.velocitySlope, inertia = scheme.inertia;
    Real squares = 0;
    ::Kokkos::parallel_reduce(
      "Wall::vertices", ::Kokkos::RangePolicy<Exec>(0, w.vertices),
      KOKKOS_LAMBDA(const int v, Real& sum) {
        const int own = 9 * wall.diagonal(v);
        if (wall.fixed(v))
        {
          for (int i = 0; i < 3; ++i)
          {
            blocks(own + 4 * i) = inverse(9 * v + 4 * i) = 1;
          }
          return;
        }
        Real d[3], rate[3];
        Real across = 0, rateAcross = 0;
        for (int k = 0; k < 3; ++k)
        {
          const int e = 3 * v + k;
          d[k] = x(e) - wall.reference(e);
          rate[k] = vs(e) + slope * (x(e) - xs(e));
          across += d[k] * wall.normal(e);
          rateAcross += rate[k] * wall.normal(e);
        }
        const Real ring = wall.rimLength(v), bed = wall.area(v);
        const Real push = bed * (wall.bedStiffness * across + wall.bedDamping * rateAcross);
        for (int i = 0; i < 3; ++i)
        {
          const int e = 3 * v + i;
          support(e) += -ring * (wall.ringStiffness * d[i] + wall.ringDamping * rate[i])
            - push * wall.normal(e);
          residual(e) +=
            wall.reaction(e) + support(e) - wall.mass(v) * inertia * (x(e) - xs(e));
          sum += residual(e) * residual(e);
          blocks(own + 4 * i) += wall.mass(v) * inertia
            + ring * (wall.ringStiffness + slope * wall.ringDamping);
          for (int j = 0; j < 3; ++j)
          {
            blocks(own + 3 * i + j) += bed * (wall.bedStiffness + slope * wall.bedDamping)
              * wall.normal(e) * wall.normal(3 * v + j);
          }
        }
        // Inverse of the block: its columns are cross products of its rows.
        const Real rows[3][3] = {{blocks(own), blocks(own + 1), blocks(own + 2)},
          {blocks(own + 3), blocks(own + 4), blocks(own + 5)},
          {blocks(own + 6), blocks(own + 7), blocks(own + 8)}};
        for (int j = 0; j < 3; ++j)
        {
          Real column[3];
          crossProduct(rows[(j + 1) % 3], rows[(j + 2) % 3], column);
          const Real det = dotProduct(rows[j], column);
          for (int i = 0; i < 3; ++i)
            inverse(9 * v + 3 * i + j) = column[i] / det;
        }
      },
      squares);
    norm = std::sqrt(squares);
    return sums;
  }

  /// @brief x . y
  inline Real dotFields(const RealView& x, const RealView& y)
  {
    Real sum = 0;
    ::Kokkos::parallel_reduce(
      "Wall::dot", ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(x.extent(0))),
      KOKKOS_LAMBDA(const int i, Real& s) { s += x(i) * y(i); }, sum);
    return sum;
  }

  /// @brief Copies a field. @param out Receives it.
  inline void copyField(const RealView& in, const RealView& out)
  {
    ::Kokkos::parallel_for(
      "Wall::copy", ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(in.extent(0))),
      KOKKOS_LAMBDA(const int i) { out(i) = in(i); });
  }

  /// @brief x += a y. It stands apart because a kernel cannot be written in a template
  ///        whose arguments are the functions of a program.
  inline void addField(const RealView& x, Real a, const RealView& y)
  {
    ::Kokkos::parallel_for(
      "Wall::add", ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(x.extent(0))),
      KOKKOS_LAMBDA(const int i) { x(i) += a * y(i); });
  }

  /// @brief BiCGStab with the inverses of the blocks of the vertices, on the right.
  struct WallSolver
  {
      RealView solution;
      RealView residual, shadow, direction, preconditioned, image, half, halfImage;

      WallSolver() = default;

      explicit WallSolver(int vertices)
      {
        for (RealView* field : {&solution, &residual, &shadow, &direction, &preconditioned,
               &image, &half, &halfImage})
          *field = RealView("WallSolver::field", 3 * static_cast<size_t>(vertices));
      }

      /// @brief y = J D^-1 p and z = D^-1 p.
      static void apply(const ElectricWall& w, const WallSystem& system, const RealView& p,
        const RealView& z, const RealView& y)
      {
        const auto inverse = system.inverse, blocks = system.blocks;
        const auto c = system.cavity.gradient, g = system.cavity.load;
        const auto offsets = w.offsets, columns = w.columns;
        Real swept = 0;
        ::Kokkos::parallel_reduce(
          "WallSolver::precondition", ::Kokkos::RangePolicy<Exec>(0, w.vertices),
          KOKKOS_LAMBDA(const int v, Real& sum) {
            for (int i = 0; i < 3; ++i)
            {
              z(3 * v + i) = inverse(9 * v + 3 * i) * p(3 * v)
                + inverse(9 * v + 3 * i + 1) * p(3 * v + 1)
                + inverse(9 * v + 3 * i + 2) * p(3 * v + 2);
              sum += c(3 * v + i) * z(3 * v + i);
            }
          },
          swept);
        const Real pressure = system.rankOne * swept;
        ::Kokkos::parallel_for(
          "WallSolver::multiply", ::Kokkos::RangePolicy<Exec>(0, w.vertices),
          KOKKOS_LAMBDA(const int v) {
            Real sum[3];
            for (int i = 0; i < 3; ++i)
              sum[i] = pressure * g(3 * v + i);
            for (int e = offsets(v); e < offsets(v + 1); ++e)
            {
              const int j = 3 * columns(e);
              for (int i = 0; i < 3; ++i)
              {
                sum[i] += blocks(9 * e + 3 * i) * z(j) + blocks(9 * e + 3 * i + 1) * z(j + 1)
                  + blocks(9 * e + 3 * i + 2) * z(j + 2);
              }
            }
            for (int i = 0; i < 3; ++i)
              y(3 * v + i) = sum[i];
          });
      }

      /**
       * @brief Solves J d = residual of the system. The solution is in solution.
       * @param target Largest norm of the residual that ends the iterations (N).
       * @param maxIterations Of the method.
       * @return Iterations, negative if it did not converge: the solution is then the last one.
       */
      int solve(const ElectricWall& w, const WallSystem& system, Real target,
        int maxIterations) const
      {
        const auto x = solution, r = residual, r0 = shadow, p = direction;
        const auto z = preconditioned, Ap = image, y = half, As = halfImage;
        const auto b = system.residual;
        const int n = 3 * w.vertices;
        ::Kokkos::parallel_for(
          "WallSolver::start", ::Kokkos::RangePolicy<Exec>(0, n), KOKKOS_LAMBDA(const int i) {
            x(i) = 0;
            r(i) = r0(i) = p(i) = b(i);
          });
        Real rho = dotFields(r, r0);
        if (rho == 0)
          return 0;
        for (int iteration = 1; iteration <= maxIterations; ++iteration)
        {
          apply(w, system, p, z, Ap);
          const Real alpha = rho / dotFields(r0, Ap);
          Real squares = 0;
          ::Kokkos::parallel_reduce(
            "WallSolver::half", ::Kokkos::RangePolicy<Exec>(0, n),
            KOKKOS_LAMBDA(const int i, Real& sum) {
              x(i) += alpha * z(i);
              r(i) -= alpha * Ap(i);
              sum += r(i) * r(i);
            },
            squares);
          if (std::sqrt(squares) <= target)
            return iteration;
          apply(w, system, r, y, As);
          Real top = 0, bottom = 0;
          ::Kokkos::parallel_reduce(
            "WallSolver::minimise", ::Kokkos::RangePolicy<Exec>(0, n),
            KOKKOS_LAMBDA(const int i, Real& s, Real& t) {
              s += As(i) * r(i);
              t += As(i) * As(i);
            },
            top, bottom);
          const Real omega = top / bottom;
          Real next = 0;
          squares = 0;
          ::Kokkos::parallel_reduce(
            "WallSolver::whole", ::Kokkos::RangePolicy<Exec>(0, n),
            KOKKOS_LAMBDA(const int i, Real& s, Real& t) {
              x(i) += omega * y(i);
              r(i) -= omega * As(i);
              s += r(i) * r(i);
              t += r(i) * r0(i);
            },
            squares, next);
          if (std::sqrt(squares) <= target)
            return iteration;
          if (!std::isfinite(squares) || next == 0)
            return -iteration;
          const Real scale = next / rho * alpha / omega;
          rho = next;
          ::Kokkos::parallel_for(
            "WallSolver::direction", ::Kokkos::RangePolicy<Exec>(0, n),
            KOKKOS_LAMBDA(const int i) { p(i) = r(i) + scale * (p(i) - omega * Ap(i)); });
        }
        return -maxIterations;
      }
  };

  /// @brief Limits of the iterations of a step.
  struct WallTolerances
  {
      Real newton = 1e-6;    ///< On the residual, relative to the force of the pressure.
      int newtonIterations = 40;
      Real linear = 1e-2;    ///< On the residual of each linear system, relative to its start.
      int linearIterations = 2000;
  };

  /// @brief What the iterations of a step left.
  struct WallStep
  {
      bool converged = false;
      int newton = 0;
      int linear = 0;
      Real residual = 0;  ///< Relative.
      Real pressure = 0;  ///< Of the cavity (Pa).
      Real volume = 0;    ///< Of the cavity (m^3).
      Real energy = 0;    ///< Stored by the wall (J).
  };

  /// @brief Pressure of the cavity and its slope with the volume (Pa/m^3).
  struct CavityPressure
  {
      Real pressure = 0;
      Real slope = 0;
  };

  /**
   * @brief Solves a step: the positions, and with them the pressure and the internal
   *        variables of the triangles.
   *
   * Newton's method, shortened by halves while the residual grows. The matrix is the
   * exact one with Membrane::Geometric::Full.
   * @param balance Gives the pressure of the cavity for a volume.
   * @param[in,out] x Guess, and the solution. At the return the system is the one there.
   */
  template <class Balance>
  WallStep solveWall(const ElectricWall& w, WallMaterial material, const WallScheme& scheme,
    const Balance& balance, const WallTolerances& limits, const WallSolver& solver,
    WallSystem& system, const RealView& x)
  {
    WallStep out;
    Real norm = 0, scale = 0;
    const auto evaluate = [&]() {
      out.volume = evaluateCavity(w, x, system.cavity);
      const CavityPressure cavity = balance(out.volume);
      out.pressure = cavity.pressure;
      system.rankOne = -cavity.slope;
      material.pressure = cavity.pressure;
      const WallSums sums = assembleWall(w, material, scheme, x, system, norm);
      out.energy = sums.energy;
      if (sums.failures > 0)
        norm = std::numeric_limits<Real>::quiet_NaN();
    };
    evaluate();
    scale = std::abs(out.pressure) * std::sqrt(dotFields(system.cavity.load, system.cavity.load));
    if (!(scale > 0))
      scale = 1;
    while (std::isfinite(norm) && norm > limits.newton * scale &&
      out.newton < limits.newtonIterations)
    {
      const int iterations =
        solver.solve(w, system, std::max(limits.linear * norm, limits.newton * scale / 10),
          limits.linearIterations);
      const bool solved = iterations >= 0;
      out.linear += solved ? iterations : -iterations;
      ++out.newton;
      const Real before = norm;
      Real length = 1;
      addField(x, 1, solver.solution);
      evaluate();
      // The shortest step is taken even if the residual grows a little: a wall that
      // starts to wrinkle needs it.
      for (int half = 0; half < 6 && !(norm < before); ++half)
      {
        length /= 2;
        addField(x, -length, solver.solution);
        evaluate();
      }
      // What a linear solve left halfway may still be a good step, and is judged by the
      // residual of the wall.
      if (!solved && !(norm < before))
      {
        addField(x, -length, solver.solution);
        evaluate();
        break;
      }
    }
    out.residual = norm / scale;
    out.converged = norm <= limits.newton * scale;
    return out;
  }

  /// @brief Takes the internal variables of the end of a step as those of the next start.
  inline void acceptWall(const ElectricWall& w)
  {
    const auto wall = w;
    ::Kokkos::parallel_for(
      "Wall::accept", ::Kokkos::RangePolicy<Exec>(0, w.triangles), KOKKOS_LAMBDA(const int t) {
        wall.strain(t) = wall.nextStrain(t);
        wall.extension(t) = wall.nextExtension(t);
        wall.gamma(t) = wall.nextGamma(t);
        wall.beta(t) = wall.nextBeta(t);
      });
  }

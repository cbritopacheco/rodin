  // Set-up of the wall of the atrial FSI on the host: fibres and the prestretch
  // that leaves the imaged wall in equilibrium with the mean pressure of the
  // cavity. Needs <Eigen/Sparse>, <cmath>, <vector> and fsi/membrane.inc;
  // included by AtriumThrombosis.cpp and by test_wall.cpp.

  /// @brief The wall as a triangulated surface, with its own vertex numbers.
  struct WallMesh
  {
      std::vector<Real> x;        ///< Imaged positions, three per vertex.
      std::vector<int> triangles; ///< Three vertices each, normal away from the blood.
      std::vector<char> clamped;  ///< 1 at the vertices that do not move (rims).
      std::vector<Real> fiber;    ///< Unit fibre of each triangle, in space.

      size_t vertexCount() const { return x.size() / 3; }
      size_t triangleCount() const { return triangles.size() / 3; }
  };

  /// @brief What the device kernels read of each triangle, and the outcome of
  ///        the prestress.
  struct WallState
  {
      std::vector<Real> gradients; ///< b_a of Membrane::element(), six per triangle.
      std::vector<Real> fiber;     ///< g, two per triangle.
      std::vector<Real> volume;    ///< Area times thickness.
      std::vector<Real> reaction;  ///< Constant force by vertex (see prestress()).
      Real residual = 0;           ///< |elastic + pressure| / |pressure| reached.
      Real stretchMin = 1, stretchMax = 1; ///< Principal prestretches.
      Real stretchMean = 1;        ///< Uniform stretch that balances the pressure in the mean.
      Real residualUniform = 0;    ///< The residual of that uniform stretch.
      int iterations = 0;
  };

  /// @brief Tangent frame of an imaged triangle and the gradients of its shape
  ///        functions in it.
  struct TriangleFrame
  {
      Real e1[3], e2[3], n[3];
      Real B[3][2];
      Real area;

      TriangleFrame(const WallMesh& m, size_t t)
      {
        const Real* X0 = &m.x[3 * m.triangles[3 * t]];
        const Real* X1 = &m.x[3 * m.triangles[3 * t + 1]];
        const Real* X2 = &m.x[3 * m.triangles[3 * t + 2]];
        Real a[3], b[3];
        for (int k = 0; k < 3; ++k)
        {
          a[k] = X1[k] - X0[k];
          b[k] = X2[k] - X0[k];
        }
        const Real la = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        n[0] = a[1] * b[2] - a[2] * b[1];
        n[1] = a[2] * b[0] - a[0] * b[2];
        n[2] = a[0] * b[1] - a[1] * b[0];
        const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int k = 0; k < 3; ++k)
        {
          e1[k] = a[k] / la;
          n[k] /= twice;
        }
        e2[0] = n[1] * e1[2] - n[2] * e1[1];
        e2[1] = n[2] * e1[0] - n[0] * e1[2];
        e2[2] = n[0] * e1[1] - n[1] * e1[0];
        area = twice / 2;
        // Vertices at (0, 0), (la, 0) and (bx, by) of the frame.
        const Real bx = b[0] * e1[0] + b[1] * e1[1] + b[2] * e1[2];
        const Real by = b[0] * e2[0] + b[1] * e2[1] + b[2] * e2[2];
        B[1][0] = 1 / la;
        B[1][1] = -bx / (la * by);
        B[2][0] = 0;
        B[2][1] = 1 / by;
        B[0][0] = -B[1][0];
        B[0][1] = -B[1][1] - B[2][1];
      }
  };

  /**
   * @brief Fibres around the axis from one set of vertices to another: with
   *        phi harmonic on the surface, 0 on the first set and 1 on the
   *        second, the fibre of a triangle is n x grad phi, normalised. For
   *        the atrium, from the mitral ring to the tip of the appendage.
   * @param m Wall; its fibres are written.
   * @param from,to 1 at the vertices of each set.
   */
  inline void circumferentialFibers(
    WallMesh& m, const std::vector<char>& from, const std::vector<char>& to)
  {
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    std::vector<int> unknown(nv, -1);
    int free = 0;
    for (size_t i = 0; i < nv; ++i)
    {
      if (!from[i] && !to[i])
        unknown[i] = free++;
    }
    std::vector<Eigen::Triplet<double>> entries;
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(free);
    for (size_t t = 0; t < nt; ++t)
    {
      const TriangleFrame frame(m, t);
      for (int a = 0; a < 3; ++a)
      {
        const int row = unknown[m.triangles[3 * t + a]];
        if (row < 0)
          continue;
        for (int b = 0; b < 3; ++b)
        {
          const int v = m.triangles[3 * t + b];
          const Real k = frame.area
            * (frame.B[a][0] * frame.B[b][0] + frame.B[a][1] * frame.B[b][1]);
          if (unknown[v] >= 0)
            entries.emplace_back(row, unknown[v], k);
          else if (to[v])
            rhs(row) -= k;
        }
      }
    }
    Eigen::SparseMatrix<double> K(free, free);
    K.setFromTriplets(entries.begin(), entries.end());
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(K);
    const Eigen::VectorXd phi = solver.solve(rhs);
    m.fiber.assign(3 * nt, 0);
    for (size_t t = 0; t < nt; ++t)
    {
      const TriangleFrame frame(m, t);
      Real g[2] = {0, 0};
      for (int a = 0; a < 3; ++a)
      {
        const int v = m.triangles[3 * t + a];
        const Real value = unknown[v] >= 0 ? phi(unknown[v]) : (to[v] ? 1 : 0);
        g[0] += value * frame.B[a][0];
        g[1] += value * frame.B[a][1];
      }
      const Real size = std::sqrt(g[0] * g[0] + g[1] * g[1]);
      // n x (g0 e1 + g1 e2) = g0 e2 - g1 e1; e1 where phi is flat.
      for (int k = 0; k < 3; ++k)
      {
        m.fiber[3 * t + k] =
          size > 0 ? (g[0] * frame.e2[k] - g[1] * frame.e1[k]) / size : frame.e1[k];
      }
    }
  }

  /**
   * @brief Prestretch of the imaged wall (Gee et al., modified updated
   *        Lagrangian formulation): the positions stay those of the image
   *        while the deformation gradient M of each triangle, from its
   *        unloaded state, is updated until the elastic forces balance the
   *        pressure.
   *
   * This is a Newton iteration on M with backtracking: each step solves
   * K delta = R for the residual R of the free vertices, K being the material
   * stiffness, and replaces M by (I + eps) M, with eps the strain of delta in
   * the plane of the triangle. delta only spans the compatible strains: it is
   * not a displacement, and nothing is quadratic in it. The steps stop when
   * they stall: a membrane cannot balance a pressure on flat or inward
   * patches. What is left of R is kept as the constant force
   * WallState::reaction, the support of the bending and of the tissue around,
   * so that the image is an exact equilibrium.
   *
   * @param m Wall. @param law Constants. @param pressure Mean pressure (Pa).
   * @param tolerance On |R| / |pressure force|.
   * @param stall The steps stop when three in a row each leave more than this
   *        share of |R|.
   */
  inline WallState prestress(const WallMesh& m, const Membrane& law, Real pressure,
    int maxIterations = 30, Real tolerance = 1e-3, Real stall = 0.9)
  {
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    WallState s;
    s.gradients.resize(6 * nt);
    s.fiber.resize(2 * nt);
    s.volume.resize(nt);
    s.reaction.assign(3 * nv, 0);
    std::vector<TriangleFrame> frames;
    frames.reserve(nt);
    // M by rows, the imaged fibre in the frame of the triangle, the pressure force.
    std::vector<Real> M(4 * nt), imaged(2 * nt), load(3 * nv, 0);
    for (size_t t = 0; t < nt; ++t)
    {
      frames.emplace_back(m, t);
      const TriangleFrame& f = frames.back();
      Real g[2] = {0, 0};
      for (int k = 0; k < 3; ++k)
      {
        g[0] += m.fiber[3 * t + k] * f.e1[k];
        g[1] += m.fiber[3 * t + k] * f.e2[k];
      }
      const Real size = std::sqrt(g[0] * g[0] + g[1] * g[1]);
      imaged[2 * t] = size > 0 ? g[0] / size : 1;
      imaged[2 * t + 1] = size > 0 ? g[1] / size : 0;
      s.volume[t] = f.area * law.thickness;
      M[4 * t] = M[4 * t + 3] = 1;
      M[4 * t + 1] = M[4 * t + 2] = 0;
      for (int a = 0; a < 3; ++a)
      {
        for (int k = 0; k < 3; ++k)
          load[3 * m.triangles[3 * t + a] + k] += pressure * f.area * f.n[k] / 3;
      }
    }
    const auto setGradients = [&](size_t t) {
      // The unloaded fibre is the imaged one pulled back, M^-1 g, so that the
      // fibre of the image stays the one given; then b_a = M^T B_a.
      const Real* q = &M[4 * t];
      const Real g0 = q[3] * imaged[2 * t] - q[1] * imaged[2 * t + 1];
      const Real g1 = -q[2] * imaged[2 * t] + q[0] * imaged[2 * t + 1];
      const Real length = std::sqrt(g0 * g0 + g1 * g1);
      s.fiber[2 * t] = g0 / length;
      s.fiber[2 * t + 1] = g1 / length;
      for (int a = 0; a < 3; ++a)
      {
        for (int al = 0; al < 2; ++al)
        {
          s.gradients[6 * t + 2 * a + al] =
            M[4 * t + al] * frames[t].B[a][0] + M[4 * t + 2 + al] * frames[t].B[a][1];
        }
      }
    };
    for (size_t t = 0; t < nt; ++t)
      setGradients(t);
    std::vector<int> unknown(nv, -1);
    int free = 0;
    Real loadNorm = 0;
    for (size_t i = 0; i < nv; ++i)
    {
      if (m.clamped[i])
        continue;
      unknown[i] = free++;
      for (int k = 0; k < 3; ++k)
        loadNorm += load[3 * i + k] * load[3 * i + k];
    }
    loadNorm = std::sqrt(loadNorm);

    // The positions do not move: a step changes the forces through the
    // strain alone, so the matrix of the iteration is the material stiffness.
    Membrane tangent = law;
    tangent.geometric = Membrane::Geometric::None;
    Eigen::VectorXd R(3 * free);
    std::vector<Eigen::Triplet<double>> entries;
    // Residual of the free vertices, and the matrix if asked for.
    const auto assemble = [&](bool matrix) {
      R.setZero();
      entries.clear();
      for (size_t t = 0; t < nt; ++t)
      {
        Real x[3][3], b[3][2], f[9], k[9][9];
        for (int a = 0; a < 3; ++a)
        {
          for (int i = 0; i < 3; ++i)
            x[a][i] = m.x[3 * m.triangles[3 * t + a] + i];
          b[a][0] = s.gradients[6 * t + 2 * a];
          b[a][1] = s.gradients[6 * t + 2 * a + 1];
        }
        tangent.element(x, b, &s.fiber[2 * t], s.volume[t], 1, 0, f, k);
        for (int a = 0; a < 3; ++a)
        {
          const int row = unknown[m.triangles[3 * t + a]];
          if (row < 0)
            continue;
          for (int i = 0; i < 3; ++i)
          {
            R(3 * row + i) += f[3 * a + i];
            if (!matrix)
              continue;
            for (int e = 0; e < 3; ++e)
            {
              const int column = unknown[m.triangles[3 * t + e]];
              if (column < 0)
                continue;
              for (int j = 0; j < 3; ++j)
                entries.emplace_back(3 * row + i, 3 * column + j, k[3 * a + i][3 * e + j]);
            }
          }
        }
      }
      for (size_t i = 0; i < nv; ++i)
      {
        if (unknown[i] < 0)
          continue;
        for (int k = 0; k < 3; ++k)
          R(3 * unknown[i] + k) += load[3 * i + k];
      }
      return R.norm();
    };

    // Start: the uniform stretch whose tension balances the pressure in the
    // mean, by the virtual work of a dilation about the centroid c of the
    // wall, sum_t A_t tr N_t = p sum_t A_t n_t . (x_t - c).
    Real centroid[3] = {0, 0, 0}, work = 0, wallArea = 0;
    for (size_t i = 0; i < nv; ++i)
      for (int k = 0; k < 3; ++k)
        centroid[k] += m.x[3 * i + k] / nv;
    for (size_t t = 0; t < nt; ++t)
    {
      Real arm = 0;
      for (int a = 0; a < 3; ++a)
        for (int k = 0; k < 3; ++k)
          arm += frames[t].n[k] * (m.x[3 * m.triangles[3 * t + a] + k] - centroid[k]) / 3;
      work += pressure * frames[t].area * arm;
      wallArea += frames[t].area;
    }
    const auto traction = [&](Real lambda) {
      // sum_t A_t tr N_t for M = lambda I: N = h lambda^2 S.
      Real sum = 0;
      const Real c[3] = {lambda * lambda, lambda * lambda, 0};
      for (size_t t = 0; t < nt; ++t)
      {
        Real S[3], d[3][3];
        law.law(c, &imaged[2 * t], S, d);
        sum += frames[t].area * law.thickness * lambda * lambda * (S[0] + S[1]);
      }
      return sum;
    };
    Real low = 1, high = 1.5;
    for (int k = 0; k < 50; ++k)
    {
      const Real middle = (low + high) / 2;
      (traction(middle) < work ? low : high) = middle;
    }
    s.stretchMean = (low + high) / 2;
    // Bounds of the principal prestretches: the wall stays in tension, which
    // is what stiffens a flat patch against the pressure, and far from the
    // steep end of the exponential law.
    const Real least = 1 + (s.stretchMean - 1) / 4, most = 1 + 2 * (s.stretchMean - 1);
    for (size_t t = 0; t < nt; ++t)
    {
      M[4 * t] = M[4 * t + 3] = s.stretchMean;
      setGradients(t);
    }
    const auto bound = [&](size_t t) {
      // Singular values of M into [least, most]: M <- M V diag(s'/s) V^T,
      // V the eigenvectors of C = M^T M.
      Real* q = &M[4 * t];
      const Real c0 = q[0] * q[0] + q[2] * q[2], c1 = q[1] * q[1] + q[3] * q[3];
      const Real c2 = q[0] * q[1] + q[2] * q[3];
      const Real mean = (c0 + c1) / 2, half = (c0 - c1) / 2;
      const Real radius = std::sqrt(half * half + c2 * c2);
      const Real s1 = std::sqrt(mean + radius), s2 = std::sqrt(std::max(mean - radius, Real(1e-12)));
      const Real r1 = std::min(std::max(s1, least), most) / s1;
      const Real r2 = std::min(std::max(s2, least), most) / s2;
      if (r1 == 1 && r2 == 1)
        return;
      // Projector on the first eigenvector: (I + D / radius) / 2, D the deviator.
      Real P[2][2] = {{1, 0}, {0, 0}};
      if (radius > 0)
      {
        P[0][0] = (1 + half / radius) / 2;
        P[1][1] = (1 - half / radius) / 2;
        P[0][1] = P[1][0] = c2 / (2 * radius);
      }
      const Real R[2][2] = {{r2 + (r1 - r2) * P[0][0], (r1 - r2) * P[0][1]},
                            {(r1 - r2) * P[1][0], r2 + (r1 - r2) * P[1][1]}};
      const Real old[4] = {q[0], q[1], q[2], q[3]};
      q[0] = old[0] * R[0][0] + old[1] * R[1][0];
      q[1] = old[0] * R[0][1] + old[1] * R[1][1];
      q[2] = old[2] * R[0][0] + old[3] * R[1][0];
      q[3] = old[2] * R[0][1] + old[3] * R[1][1];
    };

    Real alpha = 1e-2;
    Real norm = assemble(true);
    s.residualUniform = loadNorm > 0 ? norm / loadNorm : 0;
    std::vector<Real> kept;
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
    bool analysed = false;
    int stalled = 0;
    while (s.iterations < maxIterations && norm > tolerance * loadNorm && alpha < 1e4)
    {
      Eigen::SparseMatrix<double> K(3 * free, 3 * free);
      K.setFromTriplets(entries.begin(), entries.end());
      // Damping of a vertex, as in Levenberg-Marquardt: alpha times the mean
      // of its three diagonal entries. The material stiffness alone hardly
      // resists the motions normal to a flat or saddle-shaped patch.
      for (int i = 0; i < free; ++i)
      {
        const Real mean = (K.coeff(3 * i, 3 * i) + K.coeff(3 * i + 1, 3 * i + 1)
                           + K.coeff(3 * i + 2, 3 * i + 2)) / 3;
        for (int k = 0; k < 3; ++k)
          K.coeffRef(3 * i + k, 3 * i + k) += alpha * mean;
      }
      if (!analysed)
        solver.analyzePattern(K);
      analysed = true;
      solver.factorize(K);
      if (solver.info() != Eigen::Success)
      {
        alpha *= 10;
        continue;
      }
      const Eigen::VectorXd delta = solver.solve(R);
      kept = M;
      // Backtracking on the length of the step.
      Real length = 1, trial = norm;
      for (int attempt = 0; attempt < 12; ++attempt, length /= 2)
      {
        bool valid = true;
        for (size_t t = 0; t < nt && valid; ++t)
        {
          // Strain of the step in the plane of the triangle, linear in delta:
          // eps = sym(E^T sum delta_a (x) B_a), and M <- (I + eps) M.
          Real G[2][2] = {{0, 0}, {0, 0}};
          for (int a = 0; a < 3; ++a)
          {
            const int v = unknown[m.triangles[3 * t + a]];
            if (v < 0)
              continue;
            Real d1 = 0, d2 = 0;
            for (int i = 0; i < 3; ++i)
            {
              d1 += frames[t].e1[i] * delta(3 * v + i);
              d2 += frames[t].e2[i] * delta(3 * v + i);
            }
            G[0][0] += d1 * frames[t].B[a][0];
            G[0][1] += d1 * frames[t].B[a][1];
            G[1][0] += d2 * frames[t].B[a][0];
            G[1][1] += d2 * frames[t].B[a][1];
          }
          const Real shear = length * (G[0][1] + G[1][0]) / 2;
          const Real U[2][2] = {{1 + length * G[0][0], shear}, {shear, 1 + length * G[1][1]}};
          // A step may not shrink a triangle by more than half.
          valid = U[0][0] > 0.5 && U[1][1] > 0.5
            && U[0][0] * U[1][1] - shear * shear > 0.25;
          const Real* old = &kept[4 * t];
          M[4 * t] = U[0][0] * old[0] + U[0][1] * old[2];
          M[4 * t + 1] = U[0][0] * old[1] + U[0][1] * old[3];
          M[4 * t + 2] = U[1][0] * old[0] + U[1][1] * old[2];
          M[4 * t + 3] = U[1][0] * old[1] + U[1][1] * old[3];
          bound(t);
          setGradients(t);
        }
        trial = valid ? assemble(true) : norm;
        if (std::isfinite(trial) && trial < norm)
          break;
        trial = norm;
      }
      if (!(trial < norm))
      {
        // No shorter step helps: back to the state before it, more damping.
        M = kept;
        for (size_t t = 0; t < nt; ++t)
          setGradients(t);
        assemble(true);
        alpha *= 10;
        continue;
      }
      // Less damping after a whole step, more after a shortened one.
      alpha = length == 1 ? std::max(alpha / 4, Real(1e-8)) : alpha * 4;
      // What is left when the steps stall is what the membrane cannot hold.
      stalled = trial > stall * norm ? stalled + 1 : 0;
      norm = trial;
      ++s.iterations;
      if (stalled == 3)
        break;
    }
    s.residual = loadNorm > 0 ? norm / loadNorm : 0;
    for (size_t i = 0; i < nv; ++i)
    {
      if (unknown[i] < 0)
        continue;
      for (int k = 0; k < 3; ++k)
        s.reaction[3 * i + k] = -R(3 * unknown[i] + k);
    }
    s.stretchMin = std::numeric_limits<Real>::max();
    s.stretchMax = 0;
    for (size_t t = 0; t < nt; ++t)
    {
      // Singular values of M.
      const Real* q = &M[4 * t];
      const Real c0 = q[0] * q[0] + q[2] * q[2], c1 = q[1] * q[1] + q[3] * q[3];
      const Real c2 = q[0] * q[1] + q[2] * q[3];
      const Real mean = (c0 + c1) / 2;
      const Real radius = std::sqrt((c0 - c1) * (c0 - c1) / 4 + c2 * c2);
      s.stretchMin = std::min(s.stretchMin, std::sqrt(std::max(mean - radius, Real(0))));
      s.stretchMax = std::max(s.stretchMax, std::sqrt(mean + radius));
    }
    return s;
  }

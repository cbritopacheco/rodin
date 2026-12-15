  // The passive wall of the left atrium, for the fluid-structure interaction
  // of AtriumThrombosis.cpp (fsi=<wall mesh>). It is the u-p formulation of
  // examples/Heart/atriumShell (branch atriumShell: README, Terms.h, Wall.cpp)
  // without the active stress, which is the wall in atrial fibrillation, on
  // its mesh of one layer of 1 mm wedges. Units mm, kPa and s.
  //
  // Plain C++ and Eigen on the host: the wall has about 11 000 vertices, and
  // its cost is small next to the flow on the device. Included verbatim inside
  // the anonymous namespace of the driver, and by test_shell.cpp, after
  // <Eigen/Dense>, <Eigen/Sparse>, <Eigen/SparseCholesky>,
  // <Eigen/IterativeLinearSolvers>, <thread>, <fstream>, <sstream>,
  // <functional>, <limits>, <map>, <set>, <array>, <vector>, <algorithm> and
  // <cmath>.
  //
  // Equations. With F = I + grad u on the configuration of the mesh,
  // J = det F and C = F^T F, the residuals are
  //   (rho0 a, w) + (P, grad w) - <t, w>_endo + <k u + c v, w>_ring = 0,
  //   -(J - 1, q) + sum_K tau1 (cof F grad p, cof F grad q)_K = 0,
  // with P = F S + p cof F, S = S_iso(C) + nu sym(F^T grad v), S_iso the
  // isochoric Demiray + Holzapfel-Gasser-Ogden law of atriumShell,
  //   W = a/(2b) [exp(b (I1 - 3)) - 1] + af/(2bf) [exp(bf (I4 - 1)^2) - 1],
  //   I1 = J^-2/3 tr C, I4 = J^-2/3 a0.C a0,
  // a0 the fiber of the cell, tau1 = c1 h^2/a with h the shortest edge of the
  // wedge, and cof F = J F^-T: atriumShell's u-p with theta = 1, tau_2 = 0
  // and the active stress removed; p is the multiplier of J = 1, positive in
  // tension as there.
  //
  // Loads: the follower pressure of the cavity on the endocardium (the check
  // against atriumShell), or the nodal forces of the fluid on the endocardial
  // vertices (FSI). Pulmonary-vein rims (1, 2, 3, 5) clamped; mitral ring (6)
  // clamped in the statics and on springs and dashpots, lumped on its
  // vertices, in the dynamics. Newmark average acceleration in time.
  //
  // Reference pressure. The mesh is the geometry of the image, loaded by the
  // blood, but it is taken as the stress-free reference and the fluid loads it
  // with p - p_ref, p_ref the pressure of the blood at rest (wallForces() in
  // motion.inc): the image is the geometry at p_ref, and the wall responds to
  // the departures from it with the stiffness of its unstrained material,
  // the softest. A true prestress has no solution on this wall: under uniform
  // pressure a membrane of 1 mm without bending stiffness balances only the
  // curvatures that tension can hold, and the saddles between the veins and
  // the appendage of the image need compression; MULF drifts there and
  // inverse elastostatics stalls (both tried).
  //
  // The tangent of a wedge is the exact derivative of its residual, by
  // forward automatic differentiation on its 24 unknowns (Dual below); the
  // residual alone is evaluated in double. Newton factorises the symmetric
  // part of the tangent, with the rows of p negated (LDL^T, below), and keeps
  // it while the residual contracts fast enough.

  /// @brief Number with N directional derivatives, for the tangent of a wedge.
  template <int N>
  struct Dual
  {
      Real v = 0;
      Real d[N] = {};

      Dual() = default;

      Dual(Real a) : v(a) {}
  };

  template <int N>
  inline Dual<N> operator+(const Dual<N>& a, const Dual<N>& b)
  {
    Dual<N> r(a.v + b.v);
    for (int i = 0; i < N; ++i)
      r.d[i] = a.d[i] + b.d[i];
    return r;
  }

  template <int N>
  inline Dual<N> operator-(const Dual<N>& a, const Dual<N>& b)
  {
    Dual<N> r(a.v - b.v);
    for (int i = 0; i < N; ++i)
      r.d[i] = a.d[i] - b.d[i];
    return r;
  }

  template <int N>
  inline Dual<N> operator-(const Dual<N>& a)
  {
    Dual<N> r(-a.v);
    for (int i = 0; i < N; ++i)
      r.d[i] = -a.d[i];
    return r;
  }

  template <int N>
  inline Dual<N> operator*(const Dual<N>& a, const Dual<N>& b)
  {
    Dual<N> r(a.v * b.v);
    for (int i = 0; i < N; ++i)
      r.d[i] = a.d[i] * b.v + a.v * b.d[i];
    return r;
  }

  template <int N>
  inline Dual<N> operator*(const Dual<N>& a, Real b)
  {
    Dual<N> r(a.v * b);
    for (int i = 0; i < N; ++i)
      r.d[i] = a.d[i] * b;
    return r;
  }

  template <int N>
  inline Dual<N> operator*(Real b, const Dual<N>& a)
  {
    return a * b;
  }

  template <int N>
  inline Dual<N> operator/(const Dual<N>& a, const Dual<N>& b)
  {
    const Real inv = 1 / b.v;
    Dual<N> r(a.v * inv);
    for (int i = 0; i < N; ++i)
      r.d[i] = (a.d[i] - r.v * b.d[i]) * inv;
    return r;
  }

  template <int N>
  inline Dual<N> operator/(const Dual<N>& a, Real b)
  {
    return a * (1 / b);
  }

  template <int N>
  inline Dual<N> operator+(const Dual<N>& a, Real b)
  {
    Dual<N> r = a;
    r.v += b;
    return r;
  }

  template <int N>
  inline Dual<N> operator+(Real b, const Dual<N>& a)
  {
    return a + b;
  }

  template <int N>
  inline Dual<N> operator-(const Dual<N>& a, Real b)
  {
    Dual<N> r = a;
    r.v -= b;
    return r;
  }

  template <int N>
  inline Dual<N> operator-(Real b, const Dual<N>& a)
  {
    return -a + b;
  }

  template <int N>
  inline Dual<N>& operator+=(Dual<N>& a, const Dual<N>& b)
  {
    a.v += b.v;
    for (int i = 0; i < N; ++i)
      a.d[i] += b.d[i];
    return a;
  }

  template <int N>
  inline Dual<N>& operator-=(Dual<N>& a, const Dual<N>& b)
  {
    a.v -= b.v;
    for (int i = 0; i < N; ++i)
      a.d[i] -= b.d[i];
    return a;
  }

  template <int N>
  inline Dual<N> exp(const Dual<N>& a)
  {
    const Real e = std::exp(a.v);
    Dual<N> r(e);
    for (int i = 0; i < N; ++i)
      r.d[i] = e * a.d[i];
    return r;
  }

  template <int N>
  inline Dual<N> pow(const Dual<N>& a, Real k)
  {
    const Real p = std::pow(a.v, k);
    const Real dp = k * std::pow(a.v, k - 1);
    Dual<N> r(p);
    for (int i = 0; i < N; ++i)
      r.d[i] = dp * a.d[i];
    return r;
  }

  inline Real valueOf(Real a)
  {
    return a;
  }

  template <int N>
  inline Real valueOf(const Dual<N>& a)
  {
    return a.v;
  }

  /// @brief Material and numerical constants of the wall (atriumShell defaults).
  struct ShellParameters
  {
      Real a = 6, b = 5.5;            ///< Matrix: kPa, -. Table 3 of Ruz et al.
      Real af = 12, bf = 11.75;       ///< Fibers: kPa, -.
      Real viscosity = 1;             ///< Kelvin-Voigt nu (kPa s).
      Real density = 1060;            ///< rho0 (kg/m^3).
      Real c1 = 0.1;                  ///< tau1 = c1 h^2 / a.
      Real ringStiffness = 2;         ///< k of the mitral ring (kPa/mm).
      Real ringDamping = 0.05;        ///< c of the mitral ring (kPa s/mm).
      std::array<Real, 3> apex{46.39638367, 187.44307667, -205.03317767}; ///< mm
      Real apexRadius = 3;            ///< Of the appendage patch of the fibers (mm).
      int baseLabel = 6;              ///< phi = 0 there, 1 on the apex patch.
      Real atol = 1e-8, rtol = 1e-9;  ///< Newton, on the residual (mN).
      int maxIterations = 30;
      int threads = 0;                ///< 0: all the hardware threads.
      bool verbose = false;           ///< Newton iterations on std::cout.
  };

  /// @brief MEDIT mesh of the wall: wedges, boundary triangles and quadrilaterals.
  struct ShellMesh
  {
      std::vector<std::array<Real, 3>> X; ///< mm
      std::vector<std::array<int, 6>> cells;
      std::vector<std::array<int, 3>> triangles;
      std::vector<int> triangleLabels;
      std::vector<std::array<int, 4>> quads;
      std::vector<int> quadLabels;

      /// @return An empty string, or what is wrong with the file.
      std::string load(const std::string& path)
      {
        std::ifstream in(path);
        if (!in)
          return "cannot open " + path;
        static const std::map<std::string, int> widths{{"Vertices", 4}, {"Edges", 3},
          {"Triangles", 4}, {"Quadrilaterals", 5}, {"Tetrahedra", 5}, {"Prisms", 7}, {"Wedges", 7},
          {"Hexahedra", 9}, {"Corners", 1}, {"Ridges", 1}, {"RequiredVertices", 1},
          {"RequiredEdges", 1}, {"RequiredTriangles", 1}, {"Normals", 3},
          {"NormalAtVertices", 2}, {"Tangents", 3}, {"TangentAtVertices", 2}};
        std::string word;
        while (in >> word)
        {
          if (word == "End")
            break;
          if (word == "MeshVersionFormatted" || word == "Dimension")
          {
            in >> word;
            continue;
          }
          const auto found = widths.find(word);
          if (found == widths.end())
            return "unknown MEDIT section " + word;
          size_t count = 0;
          in >> count;
          std::vector<Real> row(found->second);
          for (size_t e = 0; e < count; ++e)
          {
            for (auto& value : row)
              in >> value;
            if (!in)
              return "truncated section " + word;
            if (word == "Vertices")
              X.push_back({row[0], row[1], row[2]});
            else if (word == "Prisms" || word == "Wedges")
            {
              std::array<int, 6> c;
              for (int k = 0; k < 6; ++k)
                c[k] = static_cast<int>(row[k]) - 1;
              cells.push_back(c);
            }
            else if (word == "Triangles")
            {
              triangles.push_back({static_cast<int>(row[0]) - 1,
                static_cast<int>(row[1]) - 1, static_cast<int>(row[2]) - 1});
              triangleLabels.push_back(static_cast<int>(row[3]));
            }
            else if (word == "Quadrilaterals")
            {
              quads.push_back({static_cast<int>(row[0]) - 1, static_cast<int>(row[1]) - 1,
                static_cast<int>(row[2]) - 1, static_cast<int>(row[3]) - 1});
              quadLabels.push_back(static_cast<int>(row[4]));
            }
          }
        }
        if (X.empty() || cells.empty())
          return path + " has no vertices or no prisms";
        return "";
      }
  };

  /// @brief Result of a Newton solve of the wall.
  struct ShellSolve
  {
      bool converged = false;
      int iterations = 0;
      int factorizations = 0;
      Real residual = 0;
  };

  /**
   * @brief The wall: geometry of its quadrature points, state,
   *        Newton solver and the Newmark step.
   */
  class Shell
  {
    public:
      static constexpr int Q = 6;  ///< Points of a wedge: 3 of the triangle x 2 across.
      static constexpr int E = 24; ///< Unknowns of a wedge: (u, p) at 6 vertices.
      static constexpr Real Beta = 0.25, Gamma = 0.5;

      /// @brief Load of a solve: follower pressure and/or nodal forces.
      struct Load
      {
          Real pressure = 0;            ///< Of the cavity on the endocardium (kPa).
          const std::vector<Real>* nodal = nullptr; ///< 3 per vertex (mN), or none.
      };

      Shell(const ShellMesh& mesh, const ShellParameters& parameters)
        : m_mesh(mesh), m_par(parameters)
      {
        const size_t n = mesh.X.size(), cells = mesh.cells.size();
        m_threads = m_par.threads > 0
          ? m_par.threads
          : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        // Quadrature: the rule of degree 2 of the triangle times Gauss across.
        const Real t[3][2] = {{1.0 / 6, 1.0 / 6}, {2.0 / 3, 1.0 / 6}, {1.0 / 6, 2.0 / 3}};
        const Real z[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};
        auto& dN = m_dN;
        for (int i = 0, q = 0; i < 3; ++i)
        {
          for (int j = 0; j < 2; ++j, ++q)
          {
            const Real xi = t[i][0], eta = t[i][1], zeta = z[j];
            const Real l[3] = {1 - xi - eta, xi, eta};
            const Real dl[3][2] = {{-1, -1}, {1, 0}, {0, 1}};
            for (int a = 0; a < 3; ++a)
            {
              m_N[q][a] = l[a] * (1 - zeta);
              m_N[q][a + 3] = l[a] * zeta;
              for (int k = 0; k < 2; ++k)
              {
                dN[q][a][k] = dl[a][k] * (1 - zeta);
                dN[q][a + 3][k] = dl[a][k] * zeta;
              }
              dN[q][a][2] = -l[a];
              dN[q][a + 3][2] = l[a];
            }
            m_weight[q] = 0.5 / 6; // 1/6 of the triangle, 1/2 across.
          }
        }
        geometry();

        // The endocardium is the inner triangle of every wedge.
        std::set<int> endo;
        for (const auto& v : mesh.cells)
          endo.insert({v[0], v[1], v[2]});
        m_endocardium.assign(endo.begin(), endo.end());
        m_endoIndex.assign(n, -1);
        for (size_t k = 0; k < m_endocardium.size(); ++k)
          m_endoIndex[m_endocardium[k]] = static_cast<int>(k);
        // Clamped rims and the ring, with the lumped area of the ring.
        m_veinNode.assign(n, 0);
        m_ringNode.assign(n, 0);
        m_ringArea.assign(n, 0);
        for (size_t f = 0; f < mesh.quads.size(); ++f)
        {
          const auto& v = mesh.quads[f];
          const int label = mesh.quadLabels[f];
          if (label == 1 || label == 2 || label == 3 || label == 5)
          {
            for (int a : v)
              m_veinNode[a] = 1;
          }
          else if (label == 6)
          {
            Real d1[3], d2[3], c[3];
            for (int k = 0; k < 3; ++k)
            {
              d1[k] = mesh.X[v[2]][k] - mesh.X[v[0]][k];
              d2[k] = mesh.X[v[3]][k] - mesh.X[v[1]][k];
            }
            cross(d1, d2, c);
            const Real area = 0.5 * std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
            for (int a : v)
            {
              m_ringNode[a] = 1;
              m_ringArea[a] += area / 4;
            }
          }
        }
        for (size_t i = 0; i < n; ++i)
        {
          if (m_veinNode[i])
            m_ringNode[i] = 0;
        }
        fibers();
        m_u.assign(3 * n, 0);
        m_p.assign(n, 0);
        m_v.assign(3 * n, 0);
        m_acc.assign(3 * n, 0);
        m_uStar.assign(3 * n, 0);
        m_vStar.assign(3 * n, 0);
        m_start.assign(4 * n, 0);
        m_elementR.assign(cells * E, 0);
        m_elementK.assign(cells * E * E, 0);
      }

      /// @brief Tolerances of Newton: absolute (mN) and relative to the first residual.
      void setTolerances(Real atol, Real rtol)
      {
        m_par.atol = atol;
        m_par.rtol = rtol;
      }

      /// @brief A line of the log, also on std::cout when verbose.
      void note(const std::string& line)
      {
        m_log << line << std::endl;
        if (m_par.verbose)
          std::cout << line << std::endl;
      }

      /// @return Log of the set-up and of failures.
      std::string log() const
      {
        return m_log.str();
      }

      const ShellMesh& mesh() const
      {
        return m_mesh;
      }

      /// @return The endocardial vertices, the interface with the fluid.
      const std::vector<int>& endocardium() const
      {
        return m_endocardium;
      }

      /// @return Index of a vertex in endocardium(), or -1.
      int endocardialIndex(int vertex) const
      {
        return m_endoIndex[vertex];
      }

      const std::vector<Real>& displacement() const
      {
        return m_u;
      }

      const std::vector<Real>& velocity() const
      {
        return m_v;
      }

      const std::vector<Real>& acceleration() const
      {
        return m_acc;
      }

      const std::vector<Real>& pressure() const
      {
        return m_p;
      }

      const std::vector<Real>& fiber() const
      {
        return m_fiber;
      }

      /// @return The smallest det F over the quadrature points.
      Real minimumJacobian() const
      {
        Real m = std::numeric_limits<Real>::infinity();
        for (size_t c = 0; c < m_mesh.cells.size(); ++c)
        {
          for (int q = 0; q < Q; ++q)
          {
            Real F[3][3];
            gradient(c, q, m_u.data(), F);
            m = std::min(m, determinant(F));
          }
        }
        return m;
      }

      /**
       * @brief Volume enclosed by the endocardium, closed at each opening by
       *        a fan from the centroid of its rim, on the deformed geometry.
       * @return The volume (mL).
       */
      Real cavityVolume() const
      {
        const auto& X = m_mesh.X;
        const auto y = [&](int i, int k) { return X[i][k] + m_u[3 * i + k]; };
        // Endocardial triangles, oriented into the wall, i.e. out of the cavity.
        std::vector<std::array<int, 3>> faces;
        for (size_t c = 0; c < m_mesh.cells.size(); ++c)
        {
          const auto& v = m_mesh.cells[c];
          if (m_orientation[c] > 0)
            faces.push_back({v[0], v[1], v[2]});
          else
            faces.push_back({v[0], v[2], v[1]});
        }
        // Rims: edges with one triangle, kept in the direction of that triangle.
        std::map<std::pair<int, int>, int> uses;
        for (const auto& f : faces)
        {
          for (int a = 0; a < 3; ++a)
            ++uses[{std::min(f[a], f[(a + 1) % 3]), std::max(f[a], f[(a + 1) % 3])}];
        }
        std::vector<std::pair<int, int>> rim;
        for (const auto& f : faces)
        {
          for (int a = 0; a < 3; ++a)
          {
            const int i = f[a], j = f[(a + 1) % 3];
            if (uses[{std::min(i, j), std::max(i, j)}] == 1)
              rim.push_back({i, j});
          }
        }
        // Loops of the rims by connected vertices.
        std::map<int, int> parent;
        const std::function<int(int)> find = [&](int i) {
          while (parent[i] != i)
            i = parent[i] = parent[parent[i]];
          return i;
        };
        for (const auto& e : rim)
        {
          parent.emplace(e.first, e.first);
          parent.emplace(e.second, e.second);
        }
        for (const auto& e : rim)
          parent[find(e.first)] = find(e.second);
        std::map<int, std::array<Real, 4>> centre;
        for (const auto& entry : parent)
        {
          auto& c = centre[find(entry.first)];
          for (int k = 0; k < 3; ++k)
            c[k] += y(entry.first, k);
          c[3] += 1;
        }
        Real volume = 0;
        const auto add = [&](const Real* a, const Real* b, const Real* c) {
          volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) +
                      a[2] * (b[0] * c[1] - b[1] * c[0])) / 6;
        };
        for (const auto& f : faces)
        {
          Real a[3], b[3], c[3];
          for (int k = 0; k < 3; ++k)
          {
            a[k] = y(f[0], k);
            b[k] = y(f[1], k);
            c[k] = y(f[2], k);
          }
          add(a, b, c);
        }
        for (const auto& e : rim)
        {
          const auto& s = centre[find(e.first)];
          Real a[3], b[3], c[3];
          for (int k = 0; k < 3; ++k)
          {
            a[k] = s[k] / s[3];
            b[k] = y(e.second, k);
            c[k] = y(e.first, k);
          }
          add(a, b, c);
        }
        return std::abs(volume) / 1e3;
      }

      /**
       * @brief Inflates the wall from the mesh geometry to a cavity pressure,
       *        rims and ring clamped: the static problem
       *        of atriumShell, for the check against it.
       * @return Whether every increment converged.
       */
      bool inflate(Real pressure, int increments)
      {
        setConstraints(true);
        Real reached = 0, step = 1.0 / increments;
        std::vector<Real> u = m_u, p = m_p;
        while (reached < 1 - 1e-12)
        {
          const Real target = std::min<Real>(1, reached + step);
          const ShellSolve s = solve(Load{target * pressure, nullptr}, 0, 0, 0);
          if (s.converged)
          {
            reached = target;
            u = m_u;
            p = m_p;
            note("[wall] inflated to " + std::to_string(reached * pressure) + " kPa in " +
              std::to_string(s.iterations) + " iterations");
          }
          else
          {
            m_u = u;
            m_p = p;
            step /= 2;
            if (step < 1e-4)
              return false;
          }
        }
        return true;
      }

      /**
       * @brief Starts a Newmark step from the current state: predictors, and
       *        the constraints of the dynamics (rims clamped, ring on springs).
       */
      void beginStep(Real dt)
      {
        setConstraints(false);
        m_dt = dt;
        for (size_t i = 0; i < m_u.size(); ++i)
        {
          m_uStar[i] = m_u[i] + dt * m_v[i] + dt * dt * (0.5 - Beta) * m_acc[i];
          m_vStar[i] = m_v[i] + dt * (1 - Gamma) * m_acc[i];
        }
        for (size_t i = 0; i < m_mesh.X.size(); ++i)
        {
          for (int k = 0; k < 3; ++k)
            m_start[4 * i + k] = m_u[3 * i + k];
          m_start[4 * i + 3] = m_p[i];
        }
      }

      /// @return The displacement predicted for the end of the step (u*).
      const std::vector<Real>& predicted() const
      {
        return m_uStar;
      }

      /**
       * @brief Solves the step begun by beginStep() under nodal forces, from
       *        the last trial: the map of the interface iterations.
       * @param forces 3 per vertex (mN).
       */
      ShellSolve trialStep(const std::vector<Real>& forces)
      {
        const Real mass = 1 / (Beta * m_dt * m_dt);
        const Real velocity = Gamma / (Beta * m_dt);
        return solve(Load{0, &forces}, mass, velocity, m_par.viscosity);
      }

      /// @brief Restores the state at the start of the step.
      void restartStep()
      {
        for (size_t i = 0; i < m_mesh.X.size(); ++i)
        {
          for (int k = 0; k < 3; ++k)
            m_u[3 * i + k] = m_start[4 * i + k];
          m_p[i] = m_start[4 * i + 3];
        }
      }

      /// @brief Ends the step: Newmark update of the velocity and acceleration.
      void acceptStep()
      {
        for (size_t i = 0; i < m_u.size(); ++i)
        {
          m_acc[i] = (m_u[i] - m_uStar[i]) / (Beta * m_dt * m_dt);
          m_v[i] = m_vStar[i] + Gamma * m_dt * m_acc[i];
        }
      }

      /**
       * @brief Residual of the whole wall, every row (also the constrained
       *        ones), at the current state.
       * @param R 4 per vertex: u then p.
       */
      void residual(const Load& load, Real mass, Real velocity, Real viscosity,
        std::vector<Real>& R)
      {
        std::fill(R.begin(), R.end(), 0);
        evaluate(load, mass, velocity, viscosity, false);
        for (size_t c = 0; c < m_mesh.cells.size(); ++c)
        {
          const auto& v = m_mesh.cells[c];
          for (int a = 0; a < 6; ++a)
          {
            for (int k = 0; k < 4; ++k)
              R[4 * v[a] + k] += m_elementR[c * E + 4 * a + k];
          }
        }
        if (mass > 0)
        {
          // Ring springs and dashpots.
          for (size_t i = 0; i < m_mesh.X.size(); ++i)
          {
            if (!m_ringNode[i])
              continue;
            for (int k = 0; k < 3; ++k)
            {
              const Real u = m_u[3 * i + k];
              const Real v = m_vStar[3 * i + k] + velocity * (u - m_uStar[3 * i + k]);
              R[4 * i + k] += m_ringArea[i] * (m_par.ringStiffness * u +
                m_par.ringDamping * v);
            }
          }
        }
        if (load.nodal)
        {
          for (size_t i = 0; i < m_mesh.X.size(); ++i)
          {
            for (int k = 0; k < 3; ++k)
              R[4 * i + k] -= (*load.nodal)[3 * i + k];
          }
        }
      }

      /**
       * @brief Writes the wall in the legacy VTK format: the mesh geometry,
       *        the displacement and wall pressure at the vertices and the
       *        fibers of the cells.
       */
      void writeVTK(const std::string& path) const
      {
        std::ofstream out(path);
        const size_t n = m_mesh.X.size(), cells = m_mesh.cells.size();
        out << "# vtk DataFile Version 3.0\natrial wall\nASCII\nDATASET UNSTRUCTURED_GRID\n";
        out << "POINTS " << n << " double\n";
        for (const auto& x : m_mesh.X)
          out << x[0] << ' ' << x[1] << ' ' << x[2] << '\n';
        out << "CELLS " << cells << ' ' << 7 * cells << '\n';
        for (const auto& v : m_mesh.cells)
        {
          out << 6;
          for (int a : v)
            out << ' ' << a;
          out << '\n';
        }
        out << "CELL_TYPES " << cells << '\n';
        for (size_t c = 0; c < cells; ++c)
          out << "13\n";
        out << "POINT_DATA " << n << "\nVECTORS displacement double\n";
        for (size_t i = 0; i < n; ++i)
          out << m_u[3 * i] << ' ' << m_u[3 * i + 1] << ' ' << m_u[3 * i + 2] << '\n';
        out << "SCALARS wall_pressure double 1\nLOOKUP_TABLE default\n";
        for (size_t i = 0; i < n; ++i)
          out << m_p[i] << '\n';
        out << "CELL_DATA " << cells << "\nVECTORS fiber double\n";
        for (size_t c = 0; c < cells; ++c)
        {
          out << m_fiber[3 * c] << ' ' << m_fiber[3 * c + 1] << ' ' << m_fiber[3 * c + 2]
              << '\n';
        }
      }

      /**
       * @brief Residual and tangent of one wedge at the current state, for
       *        the Taylor test. @param K E x E, row-major.
       */
      void element(size_t c, const Load& load, Real mass, Real velocity, Real viscosity,
        Real* R, Real* K)
      {
        Step s{load.pressure, mass, velocity, viscosity};
        elementTangent(c, s, R, K);
      }

      /// @brief Sets the state at the vertices of one wedge (for the tests).
      void setState(const std::vector<Real>& u, const std::vector<Real>& p)
      {
        m_u = u;
        m_p = p;
      }

      /// @brief Sets the Newmark predictors directly (for the tests).
      void setPredictors(const std::vector<Real>& uStar, const std::vector<Real>& vStar)
      {
        m_uStar = uStar;
        m_vStar = vStar;
      }

    private:
      struct Step
      {
          Real pressure, mass, velocity, viscosity;
      };

      /// @brief Gradients, volumes, tau1 and orientation of the wedges.
      void geometry()
      {
        const size_t cells = m_mesh.cells.size();
        m_grad.assign(cells * Q * 6 * 3, 0);
        m_volume.assign(cells * Q, 0);
        m_tau1.assign(cells, 0);
        m_orientation.assign(cells, 1);
        int inverted = 0;
        for (size_t c = 0; c < cells; ++c)
        {
          const auto& v = m_mesh.cells[c];
          for (int q = 0; q < Q; ++q)
          {
            Real J[3][3] = {};
            for (int a = 0; a < 6; ++a)
            {
              for (int i = 0; i < 3; ++i)
              {
                for (int k = 0; k < 3; ++k)
                  J[i][k] += m_mesh.X[v[a]][i] * m_dN[q][a][k];
              }
            }
            Real inv[3][3];
            const Real det = invert(J, inv);
            if (!(det > 0))
              ++inverted;
            m_volume[c * Q + q] = std::abs(det) * m_weight[q];
            for (int a = 0; a < 6; ++a)
            {
              for (int k = 0; k < 3; ++k)
              {
                Real g = 0;
                for (int m = 0; m < 3; ++m)
                  g += m_dN[q][a][m] * inv[m][k];
                m_grad[((c * Q + q) * 6 + a) * 3 + k] = g;
              }
            }
          }
          static constexpr int edges[9][2] = {
            {0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}};
          Real h = std::numeric_limits<Real>::infinity();
          for (const auto& e : edges)
            h = std::min(h, distance(m_mesh.X[v[e[0]]], m_mesh.X[v[e[1]]]));
          m_tau1[c] = m_par.c1 * h * h / m_par.a;
          // Endocardial triangle 0 1 2: its normal points into the wall.
          Real n[3], out[3] = {0, 0, 0};
          triangleNormal(m_mesh.X[v[0]], m_mesh.X[v[1]], m_mesh.X[v[2]], n);
          for (int a = 0; a < 3; ++a)
          {
            for (int k = 0; k < 3; ++k)
              out[k] += m_mesh.X[v[a + 3]][k] - m_mesh.X[v[a]][k];
          }
          m_orientation[c] = n[0] * out[0] + n[1] * out[1] + n[2] * out[2] >= 0 ? 1 : -1;
        }
        if (inverted)
          m_log << "[wall] " << inverted << " points of negative volume" << std::endl;

      }

      static Real distance(const std::array<Real, 3>& a, const std::array<Real, 3>& b)
      {
        return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
          (a[2] - b[2]) * (a[2] - b[2]));
      }

      static void cross(const Real* a, const Real* b, Real* c)
      {
        c[0] = a[1] * b[2] - a[2] * b[1];
        c[1] = a[2] * b[0] - a[0] * b[2];
        c[2] = a[0] * b[1] - a[1] * b[0];
      }

      static void triangleNormal(const std::array<Real, 3>& a, const std::array<Real, 3>& b,
        const std::array<Real, 3>& c, Real* n)
      {
        const Real e1[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
        const Real e2[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        cross(e1, e2, n);
      }

      template <class T>
      static T determinant(const T F[3][3])
      {
        return F[0][0] * (F[1][1] * F[2][2] - F[1][2] * F[2][1]) -
          F[0][1] * (F[1][0] * F[2][2] - F[1][2] * F[2][0]) +
          F[0][2] * (F[1][0] * F[2][1] - F[1][1] * F[2][0]);
      }

      /// @brief cof F = det(F) F^-T.
      template <class T>
      static void cofactor(const T F[3][3], T C[3][3])
      {
        C[0][0] = F[1][1] * F[2][2] - F[1][2] * F[2][1];
        C[0][1] = F[1][2] * F[2][0] - F[1][0] * F[2][2];
        C[0][2] = F[1][0] * F[2][1] - F[1][1] * F[2][0];
        C[1][0] = F[0][2] * F[2][1] - F[0][1] * F[2][2];
        C[1][1] = F[0][0] * F[2][2] - F[0][2] * F[2][0];
        C[1][2] = F[0][1] * F[2][0] - F[0][0] * F[2][1];
        C[2][0] = F[0][1] * F[1][2] - F[0][2] * F[1][1];
        C[2][1] = F[0][2] * F[1][0] - F[0][0] * F[1][2];
        C[2][2] = F[0][0] * F[1][1] - F[0][1] * F[1][0];
      }

      /// @return det J, with inv = J^-1.
      static Real invert(const Real J[3][3], Real inv[3][3])
      {
        Real C[3][3];
        cofactor(J, C);
        const Real det = determinant(J);
        for (int i = 0; i < 3; ++i)
        {
          for (int k = 0; k < 3; ++k)
            inv[i][k] = C[k][i] / det;
        }
        return det;
      }

      /// @brief F = I + grad u at a point, from a displacement of 3 per vertex.
      void gradient(size_t c, int q, const Real* u, Real F[3][3]) const
      {
        const auto& v = m_mesh.cells[c];
        const Real* g = &m_grad[(c * Q + q) * 18];
        for (int i = 0; i < 3; ++i)
        {
          for (int k = 0; k < 3; ++k)
          {
            Real s = i == k ? 1 : 0;
            for (int a = 0; a < 6; ++a)
              s += u[3 * v[a] + i] * g[3 * a + k];
            F[i][k] = s;
          }
        }
      }

      /**
       * @brief Residual of one wedge (file header) in the scalar type T, from
       *        its 24 unknowns x = (u, p) by vertex.
       */
      template <class T>
      void wedge(size_t c, const T* x, const Step& s, T* r) const
      {
        using std::exp; // Real, beside the overloads of Dual.
        using std::pow;
        const auto& v = m_mesh.cells[c];
        for (int i = 0; i < E; ++i)
          r[i] = T(0);
        const Real a = m_par.a, b = m_par.b, af = m_par.af, bf = m_par.bf;
        const Real rho = 1e-9 * m_par.density; // kPa s^2/mm^2
        for (int q = 0; q < Q; ++q)
        {
          const size_t e = c * Q + q;
          const Real* g = &m_grad[e * 18];
          const Real dv = m_volume[e];
          const Real* a0 = &m_fiber[3 * c];
          T F[3][3], gp[3] = {T(0), T(0), T(0)};
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
              F[i][k] = T(i == k ? 1 : 0);
          }
          for (int A = 0; A < 6; ++A)
          {
            for (int k = 0; k < 3; ++k)
            {
              const Real gk = g[3 * A + k];
              for (int i = 0; i < 3; ++i)
                F[i][k] += x[4 * A + i] * gk;
              gp[k] += x[4 * A + 3] * gk;
            }
          }
          T C[3][3];
          for (int i = 0; i < 3; ++i)
          {
            for (int k = i; k < 3; ++k)
            {
              C[i][k] = F[0][i] * F[0][k] + F[1][i] * F[1][k] + F[2][i] * F[2][k];
              C[k][i] = C[i][k];
            }
          }
          const T Jh = determinant(F);
          if (!(valueOf(Jh) > 0))
          {
            for (int i = 0; i < E; ++i)
              r[i] = T(std::numeric_limits<Real>::quiet_NaN());
            return;
          }
          // C^-1 = cof(C)/det C, det C = J^2.
          T Ci[3][3];
          cofactor(C, Ci);
          const T J2 = Jh * Jh;
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
              Ci[i][k] = Ci[i][k] / J2;
          }
          const T trC = C[0][0] + C[1][1] + C[2][2];
          T I4 = T(0);
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
              I4 += a0[i] * C[i][k] * a0[k];
          }
          const T scale = pow(Jh, -2.0 / 3);
          const T stretch = scale * I4 - 1;
          const T psi1 = (0.5 * a) * exp(b * (scale * trC - 3));
          const T psi4 = af * stretch * exp(bf * stretch * stretch);
          // S_iso = 2 (psi1 N1 + psi4 N4), N1 = scale (I - trC/3 C^-1),
          // N4 = scale (a0 a0 - I4/3 C^-1).
          T S[3][3];
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
            {
              const T N1 = scale * (T(i == k ? 1 : 0) - trC * Ci[i][k] / 3);
              const T N4 = scale * (a0[i] * a0[k] - I4 * Ci[i][k] / 3);
              S[i][k] = 2 * (psi1 * N1 + psi4 * N4);
            }
          }
          // Kelvin-Voigt: nu sym(F^T grad v), grad v = grad v* + c_v (grad u - grad u*).
          if (s.viscosity > 0 && s.velocity > 0)
          {
            Real Gs[3][3] = {}, Us[3][3] = {};
            for (int A = 0; A < 6; ++A)
            {
              for (int i = 0; i < 3; ++i)
              {
                for (int k = 0; k < 3; ++k)
                {
                  Gs[i][k] += m_vStar[3 * v[A] + i] * g[3 * A + k];
                  Us[i][k] += m_uStar[3 * v[A] + i] * g[3 * A + k];
                }
              }
            }
            T L[3][3];
            for (int i = 0; i < 3; ++i)
            {
              for (int k = 0; k < 3; ++k)
                L[i][k] = Gs[i][k] + s.velocity * (F[i][k] - T(i == k ? 1 : 0) - Us[i][k]);
            }
            for (int i = 0; i < 3; ++i)
            {
              for (int k = i; k < 3; ++k)
              {
                T ik = T(0), ki = T(0);
                for (int m = 0; m < 3; ++m)
                {
                  ik += F[m][i] * L[m][k];
                  ki += F[m][k] * L[m][i];
                }
                const T sym = (0.5 * s.viscosity) * (ik + ki);
                S[i][k] += sym;
                if (k != i)
                  S[k][i] += sym;
              }
            }
          }
          // P = J_p^-1 F^ S F_p^T + p cof F.
          T FS[3][3], P[3][3], cof[3][3];
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
              FS[i][k] = F[i][0] * S[0][k] + F[i][1] * S[1][k] + F[i][2] * S[2][k];
          }
          cofactor(F, cof);
          T pq = T(0);
          for (int A = 0; A < 6; ++A)
            pq += x[4 * A + 3] * m_N[q][A];
          for (int i = 0; i < 3; ++i)
          {
            for (int k = 0; k < 3; ++k)
            {
              P[i][k] = FS[i][k] + pq * cof[i][k];
            }
          }
          // Inertia, (u - u*) at the point.
          T du[3] = {T(0), T(0), T(0)};
          if (s.mass > 0)
          {
            for (int A = 0; A < 6; ++A)
            {
              for (int i = 0; i < 3; ++i)
                du[i] += (x[4 * A + i] - m_uStar[3 * v[A] + i]) * m_N[q][A];
            }
          }
          // tau1 J_p^2 (cof grad p) . (cof grad q).
          T cgp[3];
          for (int i = 0; i < 3; ++i)
            cgp[i] = cof[i][0] * gp[0] + cof[i][1] * gp[1] + cof[i][2] * gp[2];
          const Real t1 = m_tau1[c];
          for (int A = 0; A < 6; ++A)
          {
            const Real* gA = &g[3 * A];
            for (int i = 0; i < 3; ++i)
            {
              T value = P[i][0] * gA[0] + P[i][1] * gA[1] + P[i][2] * gA[2];
              if (s.mass > 0)
                value += (s.mass * rho * m_N[q][A]) * du[i];
              r[4 * A + i] += dv * value;
            }
            T stab = T(0);
            for (int i = 0; i < 3; ++i)
              stab += cgp[i] * (cof[i][0] * gA[0] + cof[i][1] * gA[1] + cof[i][2] * gA[2]);
            r[4 * A + 3] += dv * (-(Jh - 1) * m_N[q][A] + t1 * stab);
          }
        }
        // Follower pressure on the endocardial triangle, into the wall.
        if (s.pressure != 0)
        {
          T y[3][3];
          for (int A = 0; A < 3; ++A)
          {
            for (int k = 0; k < 3; ++k)
              y[A][k] = m_mesh.X[v[A]][k] + x[4 * A + k];
          }
          T e1[3], e2[3];
          for (int k = 0; k < 3; ++k)
          {
            e1[k] = y[1][k] - y[0][k];
            e2[k] = y[2][k] - y[0][k];
          }
          const T n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0]};
          const Real f = s.pressure * m_orientation[c] / 6; // P |t| n / 3, |t| n = n/2
          for (int A = 0; A < 3; ++A)
          {
            for (int k = 0; k < 3; ++k)
              r[4 * A + k] -= f * n[k];
          }
        }
      }

      void elementResidual(size_t c, const Step& s, Real* R) const
      {
        const auto& v = m_mesh.cells[c];
        Real x[E];
        for (int A = 0; A < 6; ++A)
        {
          for (int k = 0; k < 3; ++k)
            x[4 * A + k] = m_u[3 * v[A] + k];
          x[4 * A + 3] = m_p[v[A]];
        }
        wedge(c, x, s, R);
      }

      void elementTangent(size_t c, const Step& s, Real* R, Real* K) const
      {
        using D = Dual<E>;
        const auto& v = m_mesh.cells[c];
        D x[E], r[E];
        for (int A = 0; A < 6; ++A)
        {
          for (int k = 0; k < 3; ++k)
            x[4 * A + k] = D(m_u[3 * v[A] + k]);
          x[4 * A + 3] = D(m_p[v[A]]);
        }
        for (int i = 0; i < E; ++i)
          x[i].d[i] = 1;
        wedge(c, x, s, r);
        for (int i = 0; i < E; ++i)
        {
          R[i] = r[i].v;
          for (int j = 0; j < E; ++j)
            K[i * E + j] = r[i].d[j];
        }
      }

      /// @brief Element residuals (and tangents) of every wedge, in threads.
      void evaluate(const Load& load, Real mass, Real velocity, Real viscosity, bool tangent)
      {
        const Step s{load.pressure, mass, velocity, viscosity};
        const size_t cells = m_mesh.cells.size();
        std::vector<std::thread> pool;
        const size_t chunk = (cells + m_threads - 1) / m_threads;
        for (int t = 0; t < m_threads; ++t)
        {
          const size_t from = t * chunk, to = std::min(cells, from + chunk);
          if (from >= to)
            break;
          pool.emplace_back([this, from, to, &s, tangent] {
            for (size_t c = from; c < to; ++c)
            {
              if (tangent)
                elementTangent(c, s, &m_elementR[c * E], &m_elementK[c * E * E]);
              else
                elementResidual(c, s, &m_elementR[c * E]);
            }
          });
        }
        for (auto& t : pool)
          t.join();
      }

      /**
       * @brief Selects the clamped unknowns, numbers the free ones and builds
       *        the sparse pattern and the slots of the wedge entries in it.
       * @param ringClamped Statics (true) or dynamics (false).
       */
      void setConstraints(bool ringClamped)
      {
        if (m_ready && m_ringClamped == ringClamped)
          return;
        m_ready = true;
        m_ringClamped = ringClamped;
        m_factorized = false;
        const size_t n = m_mesh.X.size();
        m_free.assign(4 * n, -1);
        int count = 0;
        for (size_t i = 0; i < n; ++i)
        {
          const bool clamped = m_veinNode[i] || (ringClamped && m_ringNode[i]);
          for (int k = 0; k < 4; ++k)
          {
            if (k == 3 || !clamped)
              m_free[4 * i + k] = count++;
          }
        }
        m_size = count;
        std::vector<Eigen::Triplet<Real>> entries;
        entries.reserve(m_mesh.cells.size() * E * E);
        for (const auto& v : m_mesh.cells)
        {
          for (int A = 0; A < 6; ++A)
          {
            for (int k = 0; k < 4; ++k)
            {
              const int r = m_free[4 * v[A] + k];
              if (r < 0)
                continue;
              for (int B = 0; B < 6; ++B)
              {
                for (int m = 0; m < 4; ++m)
                {
                  const int col = m_free[4 * v[B] + m];
                  if (col >= 0)
                    entries.emplace_back(r, col, 0.0);
                }
              }
            }
          }
        }
        m_K.resize(m_size, m_size);
        m_K.setFromTriplets(entries.begin(), entries.end());
        m_K.makeCompressed();
        const auto slot = [&](int r, int col) -> int {
          const int* inner = m_K.innerIndexPtr();
          const int* outer = m_K.outerIndexPtr();
          const int* at = std::lower_bound(inner + outer[col], inner + outer[col + 1], r);
          return static_cast<int>(at - inner);
        };
        m_slot.assign(m_mesh.cells.size() * E * E, -1);
        for (size_t c = 0; c < m_mesh.cells.size(); ++c)
        {
          const auto& v = m_mesh.cells[c];
          for (int i = 0; i < E; ++i)
          {
            const int r = m_free[4 * v[i / 4] + i % 4];
            if (r < 0)
              continue;
            for (int j = 0; j < E; ++j)
            {
              const int col = m_free[4 * v[j / 4] + j % 4];
              if (col >= 0)
                m_slot[(c * E + i) * E + j] = slot(r, col);
            }
          }
        }
        m_diagonal.assign(4 * n, -1);
        for (size_t i = 0; i < 4 * n; ++i)
        {
          if (m_free[i] >= 0)
            m_diagonal[i] = slot(m_free[i], m_free[i]);
        }
        // The rows of p change sign: the symmetric part of the tangent is
        // then quasi-definite, [[K, B^T], [B, -tau L]], and LDL^T factorises
        // it under any ordering.
        m_sign.assign(m_size, 1);
        for (size_t i = 0; i < n; ++i)
          m_sign[m_free[4 * i + 3]] = -1;
        m_ldlt.analyzePattern(m_K);
      }

      /// @brief Assembles the tangent of the free unknowns and factorises it.
      bool factorize(Real mass, Real velocity)
      {
        Real* values = m_K.valuePtr();
        std::fill(values, values + m_K.nonZeros(), 0);
        const size_t cells = m_mesh.cells.size();
        for (size_t c = 0; c < cells; ++c)
        {
          const Real* K = &m_elementK[c * E * E];
          const int* slot = &m_slot[c * E * E];
          for (int e = 0; e < E * E; ++e)
          {
            if (slot[e] >= 0)
              values[slot[e]] += K[e];
          }
        }
        if (mass > 0)
        {
          const Real k = m_par.ringStiffness + m_par.ringDamping * velocity;
          for (size_t i = 0; i < m_mesh.X.size(); ++i)
          {
            if (!m_ringNode[i])
              continue;
            for (int d = 0; d < 3; ++d)
            {
              if (m_diagonal[4 * i + d] >= 0)
                values[m_diagonal[4 * i + d]] += m_ringArea[i] * k;
            }
          }
        }
        for (int col = 0; col < m_size; ++col)
        {
          for (Eigen::SparseMatrix<Real>::InnerIterator it(m_K, col); it; ++it)
            it.valueRef() *= m_sign[it.row()];
        }
        const Eigen::SparseMatrix<Real> transposed = m_K.transpose();
        m_symmetric = 0.5 * (m_K + transposed);
        m_ldlt.factorize(m_symmetric);
        m_factorized = m_ldlt.info() == Eigen::Success;
        if (!m_factorized)
          m_log << "[wall] the LDL^T factorisation failed" << std::endl;
        return m_factorized;
      }

      /// @return The Euclidean norm of the free rows of R, NaN if any is not finite.
      Real freeNorm(const std::vector<Real>& R) const
      {
        Real s = 0;
        for (size_t i = 0; i < R.size(); ++i)
        {
          if (m_free[i] >= 0)
            s += R[i] * R[i];
        }
        return std::sqrt(s);
      }

      /**
       * @brief Newton on the free unknowns from the current state, with the
       *        factorisation kept while the residual contracts.
       */
      ShellSolve solve(const Load& load, Real mass, Real velocity, Real viscosity)
      {
        ShellSolve result;
        const size_t n = m_mesh.X.size();
        std::vector<Real> R(4 * n), Rtry(4 * n);
        residual(load, mass, velocity, viscosity, R);
        Real norm = freeNorm(R);
        const Real first = norm;
        bool fresh = false;
        Eigen::VectorXd rhs(m_size), dx(m_size);
        std::vector<Real> u0, p0;
        for (; result.iterations < m_par.maxIterations; ++result.iterations)
        {
          if (!(norm == norm))
            break;
          if (norm <= m_par.atol + m_par.rtol * first)
          {
            result.converged = true;
            break;
          }
          if (!m_factorized || m_stale)
          {
            evaluate(load, mass, velocity, viscosity, true);
            if (!factorize(mass, velocity))
              break;
            ++result.factorizations;
            m_stale = false;
            fresh = true;
          }
          for (size_t i = 0; i < 4 * n; ++i)
          {
            if (m_free[i] >= 0)
              rhs(m_free[i]) = -m_sign[m_free[i]] * R[i];
          }
          dx = m_ldlt.solve(rhs);
          u0 = m_u;
          p0 = m_p;
          Real alpha = 1, tried = norm;
          bool accepted = false;
          for (int search = 0; search < 8; ++search, alpha /= 2)
          {
            for (size_t i = 0; i < n; ++i)
            {
              for (int k = 0; k < 3; ++k)
              {
                const int f = m_free[4 * i + k];
                m_u[3 * i + k] = u0[3 * i + k] + (f >= 0 ? alpha * dx(f) : 0);
              }
              m_p[i] = p0[i] + alpha * dx(m_free[4 * i + 3]);
            }
            residual(load, mass, velocity, viscosity, Rtry);
            tried = freeNorm(Rtry);
            if (tried == tried && tried < (1 - 1e-4 * alpha) * norm)
            {
              accepted = true;
              break;
            }
          }
          if (!accepted)
          {
            m_u = u0;
            m_p = p0;
            if (fresh)
              break; // A fresh tangent and no descent: give up.
            m_stale = true;
            continue;
          }
          if (m_par.verbose)
          {
            std::cout << "    [wall] it " << result.iterations << " |R| " << norm << " -> "
                      << tried << " alpha " << alpha << (fresh ? " (new tangent)" : "")
                      << std::endl;
          }
          // A slow contraction with an old tangent asks for a new one.
          m_stale = !fresh && tried > 0.25 * norm;
          fresh = false;
          R.swap(Rtry);
          norm = tried;
        }
        result.residual = norm;
        if (!result.converged)
          m_stale = true;
        return result;
      }

      /**
       * @brief Fibers of atriumShell (Atrium/Solid/ProblemData.cpp): phi
       *        harmonic, 0 on the base (mitral ring) and 1 on the patch of
       *        the appendage apex; by cell, the fiber is l x n, with l the
       *        tangential part of grad phi and n the wall normal (here the
       *        direction across the wedge, the transmural gradient of a
       *        single layer).
       */
      void fibers()
      {
        const auto& mesh = m_mesh;
        const size_t n = mesh.X.size(), cells = mesh.cells.size();
        std::vector<int> fixed(n, -1); // value 0 or 1
        for (size_t f = 0; f < mesh.quads.size(); ++f)
        {
          if (mesh.quadLabels[f] == m_par.baseLabel)
          {
            for (int a : mesh.quads[f])
              fixed[a] = 0;
          }
        }
        size_t patch = 0;
        for (const auto& v : mesh.cells)
        {
          Real centre[3] = {0, 0, 0};
          for (int a = 0; a < 3; ++a)
          {
            for (int k = 0; k < 3; ++k)
              centre[k] += mesh.X[v[a]][k] / 3;
          }
          Real r2 = 0;
          for (int k = 0; k < 3; ++k)
            r2 += (centre[k] - m_par.apex[k]) * (centre[k] - m_par.apex[k]);
          if (r2 <= m_par.apexRadius * m_par.apexRadius)
          {
            ++patch;
            for (int a : v)
              fixed[a] = 1;
          }
        }
        if (patch == 0)
          m_log << "[wall] no wedge in the apex patch: fibers from the apex direction" << std::endl;
        // Laplace on the wedges, the unknowns off the Dirichlet vertices.
        std::vector<int> index(n, -1);
        int count = 0;
        for (size_t i = 0; i < n; ++i)
        {
          if (fixed[i] < 0)
            index[i] = count++;
        }
        std::vector<Eigen::Triplet<Real>> entries;
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(count);
        for (size_t c = 0; c < cells; ++c)
        {
          const auto& v = mesh.cells[c];
          for (int q = 0; q < Q; ++q)
          {
            const Real* g = &m_grad[(c * Q + q) * 18];
            const Real dv = m_volume[c * Q + q];
            for (int A = 0; A < 6; ++A)
            {
              const int r = index[v[A]];
              if (r < 0)
                continue;
              for (int B = 0; B < 6; ++B)
              {
                const Real k = dv * (g[3 * A] * g[3 * B] + g[3 * A + 1] * g[3 * B + 1] +
                  g[3 * A + 2] * g[3 * B + 2]);
                if (index[v[B]] >= 0)
                  entries.emplace_back(r, index[v[B]], k);
                else
                  rhs(r) -= k * fixed[v[B]];
              }
            }
          }
        }
        std::vector<Real> phi(n, 0);
        if (patch > 0 && count > 0)
        {
          Eigen::SparseMatrix<Real> L(count, count);
          L.setFromTriplets(entries.begin(), entries.end());
          Eigen::ConjugateGradient<Eigen::SparseMatrix<Real>, Eigen::Lower | Eigen::Upper> cg;
          cg.setTolerance(1e-12);
          cg.setMaxIterations(20000);
          cg.compute(L);
          const Eigen::VectorXd x = cg.solve(rhs);
          for (size_t i = 0; i < n; ++i)
            phi[i] = index[i] >= 0 ? x(index[i]) : fixed[i];
        }
        m_fiber.assign(3 * cells, 0);
        size_t fallback = 0;
        for (size_t c = 0; c < cells; ++c)
        {
          const auto& v = mesh.cells[c];
          Real nrm[3] = {0, 0, 0}, l[3] = {0, 0, 0}, centre[3] = {0, 0, 0};
          for (int a = 0; a < 3; ++a)
          {
            for (int k = 0; k < 3; ++k)
              nrm[k] += mesh.X[v[a + 3]][k] - mesh.X[v[a]][k];
          }
          normalize(nrm);
          // grad phi at the centroid: the mean over the points.
          for (int q = 0; q < Q; ++q)
          {
            const Real* g = &m_grad[(c * Q + q) * 18];
            for (int A = 0; A < 6; ++A)
            {
              for (int k = 0; k < 3; ++k)
                l[k] += phi[v[A]] * g[3 * A + k] / Q;
            }
          }
          for (int a = 0; a < 6; ++a)
          {
            for (int k = 0; k < 3; ++k)
              centre[k] += mesh.X[v[a]][k] / 6;
          }
          Real ln = l[0] * nrm[0] + l[1] * nrm[1] + l[2] * nrm[2];
          for (int k = 0; k < 3; ++k)
            l[k] -= ln * nrm[k];
          if (!(std::sqrt(l[0] * l[0] + l[1] * l[1] + l[2] * l[2]) > 1e-10))
          {
            ++fallback;
            for (int k = 0; k < 3; ++k)
              l[k] = m_par.apex[k] - centre[k];
            ln = l[0] * nrm[0] + l[1] * nrm[1] + l[2] * nrm[2];
            for (int k = 0; k < 3; ++k)
              l[k] -= ln * nrm[k];
          }
          normalize(l);
          Real f[3];
          cross(l, nrm, f);
          normalize(f);
          for (int k = 0; k < 3; ++k)
            m_fiber[3 * c + k] = f[k];
        }
        m_log << "[wall] fibers: " << patch << " wedges in the apex patch, " << fallback
              << " cells from the apex direction" << std::endl;
      }

      static void normalize(Real* a)
      {
        const Real s = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        if (s > 0)
        {
          for (int k = 0; k < 3; ++k)
            a[k] /= s;
        }
      }

      const ShellMesh& m_mesh;
      Real m_dN[Q][6][3];                   ///< Shape gradients at the points.
      ShellParameters m_par;
      int m_threads = 1;
      std::ostringstream m_log;
      Real m_N[Q][6];
      Real m_weight[Q];
      std::vector<Real> m_grad, m_volume, m_tau1;
      std::vector<int> m_orientation;
      std::vector<int> m_endocardium, m_endoIndex;
      std::vector<char> m_veinNode, m_ringNode;
      std::vector<Real> m_ringArea;
      std::vector<Real> m_fiber;
      std::vector<Real> m_u, m_p, m_v, m_acc, m_uStar, m_vStar, m_start;
      Real m_dt = 0;
      std::vector<Real> m_elementR, m_elementK;
      // Linear system of the free unknowns.
      bool m_ready = false, m_ringClamped = false, m_factorized = false, m_stale = true;
      std::vector<int> m_free, m_slot, m_diagonal;
      int m_size = 0;
      Eigen::SparseMatrix<Real> m_K;
      std::vector<Real> m_sign;
      Eigen::SparseMatrix<Real> m_symmetric;
      Eigen::SimplicialLDLT<Eigen::SparseMatrix<Real>, Eigen::Lower, Eigen::AMDOrdering<int>>
        m_ldlt;
  };

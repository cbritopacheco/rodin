  /// @brief The most levels a wall column may have, so that one step of it
  ///        runs on the stack of a thread.
  constexpr int maxLevels = 32;

  /**
   * @brief Quadrature of one wall column of the column_g6 closure.
   *
   * The first @c regulated points carry the v2.4 regulation (chi, phi) and
   * live in [0, delta]; the buffer points continue to delta + b, where the
   * column meets its trace in the volume. Positions are measured from the
   * wall along the inward normal; masses are per unit of wall area, so that
   * their sum is the length delta + b of the column.
   */
  struct ColumnRule
  {
      int regulated = 0;    ///< r: levels in [0, delta] with the regulation.
      std::vector<Real> s;  ///< Positions from the wall (m), increasing.
      std::vector<Real> m;  ///< Masses per unit area (m); sum = delta + b.
  };

  /**
   * @brief Gauss-Legendre rule with @p n points on [a, b], by Newton on the
   *        Legendre polynomial from the Chebyshev initial guess.
   * @param[out] q The nodes, in increasing order.
   * @param[out] w The weights; they sum to b - a.
   */
  inline void gaussLegendre(int n, Real a, Real b, Real* q, Real* w)
  {
    for (int i = 0; i < n; ++i)
    {
      const Real pi = std::acos(Real(-1));
      Real x = std::cos(pi * (i + 0.75) / (n + 0.5));
      Real dp = 1;
      for (int it = 0; it < 64; ++it)
      {
        Real p0 = 1, p1 = x;
        for (int k = 2; k <= n; ++k)
        {
          const Real p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
          p0 = p1;
          p1 = p2;
        }
        dp = n * (x * p1 - p0) / (x * x - 1);
        const Real dx = p1 / dp;
        x -= dx;
        if (std::fabs(dx) < 1e-15)
          break;
      }
      q[n - 1 - i] = a + (b - a) * (1 + x) / 2;
      w[n - 1 - i] = (b - a) / ((1 - x * x) * dp * dp);
    }
  }

  /**
   * @brief Builds the quadrature of one column: @p r regulated points in
   *        [0, delta], then @p k + @p k buffer points with the cut at
   *        2 delta (section 3.6 of the specification), or 2 k points on
   *        [delta, delta + b] without a cut when b <= delta.
   */
  inline ColumnRule buildColumnRule(Real delta, Real b, int r = 6, int k = 4)
  {
    ColumnRule rule;
    rule.regulated = r;
    rule.s.resize(r + 2 * k);
    rule.m.resize(r + 2 * k);
    gaussLegendre(r, 0, delta, rule.s.data(), rule.m.data());
    if (b > delta)
    {
      gaussLegendre(k, delta, 2 * delta, rule.s.data() + r, rule.m.data() + r);
      gaussLegendre(k, 2 * delta, delta + b, rule.s.data() + r + k, rule.m.data() + r + k);
    }
    else
      gaussLegendre(2 * k, delta, delta + b, rule.s.data() + r, rule.m.data() + r);
    return rule;
  }

  /**
   * @brief The quadrature of a wall column of total length @p length whose
   *        regulated part is [0, min(delta, length)]: buildColumnRule() where
   *        the buffer fits, and a single rule of r + 2k points, all of them
   *        regulated, where the mesh is fine enough that delta covers the
   *        whole column. The second case is what keeps the wall law on a
   *        refined patch, where a film would not be built at all.
   * @param delta Thickness of the regulated layer (m).
   * @param length Total length of the column (m), delta + b.
   */
  inline ColumnRule buildWallColumn(Real delta, Real length, int r = 6, int k = 4)
  {
    if (delta >= length)
    {
      ColumnRule rule;
      rule.regulated = r + 2 * k;
      rule.s.resize(r + 2 * k);
      rule.m.resize(r + 2 * k);
      gaussLegendre(r + 2 * k, 0, length, rule.s.data(), rule.m.data());
      return rule;
    }
    return buildColumnRule(delta, length - delta, r, k);
  }

  /**
   * @brief Thomas (LDL^T) factors of the level block B = M_f + dt K_ff of
   *        one column, one diffusivity class and one step, with the response
   *        vector and the condensed coefficients of section 5.
   *
   * B is tridiagonal over the n levels: the conductance between neighbouring
   * levels is g_i = D/(s_{i+1} - s_i) per unit area (plane geometry), the
   * wall is impermeable, and the last diagonal carries the contact
   * l = dt g_e to the trace at sTrace, with g_e = D/(sTrace - s_{n-1}).
   * Condensation adds eta to the diagonal of the trace row and l e^T B^-1 r_f
   * to its load, both with respect to the system without the contact;
   * eta = l 1^T M_f B^-1 e is the cancellation-free form of
   * l (1 - l e^T B^-1 e), exact because B 1 = M_f 1 + l e. After the trace
   * value cb is known, the levels are c_f = B^-1 r_f + l cb v.
   */
  struct ColumnFactors
  {
      Real ell = 0;           ///< l = dt g_e, the last contact.
      Real eta = 0;           ///< Diagonal increment of the trace row.
      std::vector<Real> low;  ///< n - 1 subdiagonal factors.
      std::vector<Real> invp; ///< n inverse pivots.
      std::vector<Real> v;    ///< B^-1 e, the response to the trace.
  };

  /// @brief In-place Thomas solve rhs := B^-1 rhs on raw factors.
  KOKKOS_INLINE_FUNCTION void columnSolve(int n, const Real* low, const Real* invp, Real* rhs)
  {
    for (int i = 1; i < n; ++i)
      rhs[i] -= low[i - 1] * rhs[i - 1];
    for (int i = 0; i < n; ++i)
      rhs[i] *= invp[i];
    for (int i = n - 2; i >= 0; --i)
      rhs[i] -= low[i] * rhs[i + 1];
  }

  /// @brief Factors one column for a diffusivity @p D and a step @p dt.
  inline ColumnFactors factorColumn(const ColumnRule& rule, Real D, Real dt, Real sTrace)
  {
    const int n = static_cast<int>(rule.s.size());
    assert(n > 0 && sTrace > rule.s[n - 1]);
    ColumnFactors f;
    f.ell = dt * D / (sTrace - rule.s[n - 1]);
    std::vector<Real> diag(n);
    f.low.assign(n - 1, 0);
    f.invp.assign(n, 0);
    for (int i = 0; i < n; ++i)
      diag[i] = rule.m[i];
    for (int i = 0; i + 1 < n; ++i)
    {
      const Real g = dt * D / (rule.s[i + 1] - rule.s[i]);
      diag[i] += g;
      diag[i + 1] += g;
      f.low[i] = -g;
    }
    diag[n - 1] += f.ell;
    // LDL^T: low holds off/p, invp the inverse pivots.
    Real p = diag[0];
    f.invp[0] = 1 / p;
    for (int i = 0; i + 1 < n; ++i)
    {
      const Real off = f.low[i];
      f.low[i] = off * f.invp[i];
      p = diag[i + 1] - f.low[i] * off;
      f.invp[i + 1] = 1 / p;
    }
    f.v.assign(n, 0);
    f.v[n - 1] = 1;
    columnSolve(n, f.low.data(), f.invp.data(), f.v.data());
    f.eta = 0;
    for (int i = 0; i < n; ++i)
      f.eta += rule.m[i] * f.v[i];
    f.eta *= f.ell;
    assert(f.eta > 0);
    return f;
  }

  /**
   * @brief v2.4 reaction on the levels of one column: chi and phi of the wall
   *        regulation on the regulated levels only, chi = 0 and phi = 1
   *        beyond, exactly as the volume; source = 0 and xaDone = false, so
   *        the internal Xa route and its decay act exactly once (the dose
   *        entered the diffusion solve as a boundary functional).
   * @param levels NF values per level: the NS mobile species, then F and C.
   */
  KOKKOS_INLINE_FUNCTION void reactColumn(const Chemistry& chem, int n, int regulated,
    Real* levels, Real E, Real dt)
  {
    for (int j = 0; j < n; ++j)
    {
      Real* c = levels + NF * j;
      const Real chi = j < regulated ? chem.sequestered(E, c[1]) : Real(0);
      const Real phi =
        j < regulated ? chem.proteinCBrake(chi, chem.activeThrombin(c[1])) : Real(1);
      chem.react(c, c[NS], c[NS + 1], dt, 0, chi, phi, false);
    }
  }

  /// @return The diffusivity class of a mobile species: 0 for P and T, 1 for
  ///         G and M, 2 for X, the three diffusivities of the formulation.
  KOKKOS_INLINE_FUNCTION int columnClass(int k)
  {
    return k == 3 ? 2 : (k == 2 || k == 4) ? 1 : 0;
  }

  /**
   * @brief One step of a wall column: implicit normal diffusion with the dose
   *        at s = 0 as a boundary functional and the contact to the lagged
   *        trace at the far end, then the reaction of every level.
   *
   * Summing the rows of B c = M c^n + l c_int e + j e_0 against 1, and using
   * that the conductance block has zero row sums, gives
   * m^T (c - c^n) = l (c_int - c_last) + j, so what the column hands to the
   * fluid, @p out = l (c_last - c_int), closes the balance to the last digit.
   * With one level at delta/2 and the trace at delta this is exactly the
   * lumped film: l = 2 D dt/delta and c = (c^n + r c_int)/(1 + r) with
   * r = 2 D dt/delta^2.
   *
   * @param levels NF values per level, updated: the NS mobile species, then
   *        F and C.
   * @param mass The quadrature masses m_j (m), @p n of them.
   * @param low, invp Thomas factors of factorColumn() for the three classes,
   *        one after the other: class c starts at low + c (n - 1) and
   *        invp + c n. @param ell Their contacts l, three of them.
   * @param cInt The trace, the lagged value of the fluid (mol/m^3).
   * @param dose j_X E p_X(t) dt (mol/m^2) entering at the wall.
   * @param E Activation of the vertex. @param dt Step (s).
   * @param[out] out Moles per unit area handed to the fluid, by species.
   */
  KOKKOS_INLINE_FUNCTION void columnStep(const Chemistry& chem, int n, int regulated,
    Real* levels, const Real* mass, const Real* low, const Real* invp, const Real* ell,
    const Real* cInt, Real dt, Real dose, Real E, Real* out)
  {
    for (int k = 0; k < NS; ++k)
    {
      const int cls = columnClass(k);
      Real rhs[maxLevels];
      for (int j = 0; j < n; ++j)
        rhs[j] = mass[j] * levels[NF * j + k];
      rhs[n - 1] += ell[cls] * cInt[k];
      if (k == 3)
        rhs[0] += dose;
      columnSolve(n, low + cls * (n - 1), invp + cls * n, rhs);
      for (int j = 0; j < n; ++j)
        levels[NF * j + k] = rhs[j];
      out[k] = ell[cls] * (rhs[n - 1] - cInt[k]);
    }
    reactColumn(chem, n, regulated, levels, E, dt);
  }

  // Owens' blood (JNNFM 140, 2006), Carreau-Yasuda and the multimode
  // Phan-Thien-Tanner fluid: the material functions, the sets of constants and
  // the exact local updates of the conformation and the aggregate size.
  // Included verbatim by AtriumRheology.cpp, AtriumThrombosis.cpp and the CPU
  // test test_owens.cpp, which defines Real, KOKKOS_INLINE_FUNCTION and the
  // Kokkos math functions before including it.

  /**
   * @brief Factor f = 1 + epsilon (tr c - 3) of the linear Phan-Thien-Tanner
   *        model in steady simple shear: the root f >= 1 of
   *        f^3 - f^2 = 2 epsilon Wi^2, by Newton's method from above.
   *
   * The conformation is that of Hookean dumbbells of relaxation time lambda/f.
   *
   * @param wi Weissenberg number, lambda times the shear rate.
   * @param epsilon Linear PTT factor; 0 for Hookean dumbbells.
   * @return The factor f.
   */
  KOKKOS_INLINE_FUNCTION Real steadyPTTFactor(Real wi, Real epsilon)
  {
    const Real a = 2 * epsilon * wi * wi;
    if (!(a > 0))
      return 1;
    Real f = 1 + ::Kokkos::pow(a, Real(1) / 3);
    for (int k = 0; k < 40; ++k)
    {
      const Real step = (f * f * (f - 1) - a) / (f * (3 * f - 2));
      f -= step;
      if (step < 1e-14 * f)
        break;
    }
    return f < 1 ? Real(1) : f;
  }

  /**
   * @brief Constants and material functions of the fluids, usable in device
   *        kernels. Carreau-Yasuda of Atrium/Fluid; Owens as in
   *        examples/Heart/Atrium/Viscoelastic (Config::Owens). With modes > 0,
   *        the multimode fluid: tau_p = sum_k G_k (c_k - I), G_k = eta_k/lambda_k,
   *        every c_k a linear Phan-Thien-Tanner mode of factor epsilon_k.
   */
  struct Rheology
  {
      Real etaZero = 0.0720;
      Real etaInf = 0.0049;
      Real cyLambda = 6.1529;
      Real cyN = 0.2081;
      Real cyA = 1.4173;
      Real lambdaH = 0.005;
      Real etaPlasma = 1.2e-3;
      Real a0 = 1.0;
      Real aCrit = 2.0;
      Real gdCrit = 5.78;
      Real gdMax = 900.0;
      Real bPeak = 0;      ///< Floor of b above gdPeak, where b(gd) peaks.
      Real gdPeak = 1e300;
      Real etaPolymer = 0; ///< eta_inf - eta_plasma
      Real modulus = 0;    ///< G = etaPolymer/lambdaH
      static constexpr int maxModes = 4;
      int modes = 0; ///< Modes of the multimode fluid; 0: Owens.
      Real modeEta[maxModes] = {0, 0, 0, 0};
      Real modeLambda[maxModes] = {1, 1, 1, 1};
      Real modeEpsilon[maxModes] = {0, 0, 0, 0};
      bool modeViscosity = false; ///< viscosity() is the steady one of the modes.

    /// @return Number of conformation tensors of a vertex.
      KOKKOS_INLINE_FUNCTION int tensors() const
      {
        return modes > 0 ? modes : 1;
      }

    /// @param m Mode. @return Its elastic modulus; that of Owens without modes.
      KOKKOS_INLINE_FUNCTION Real elasticity(int m) const
      {
        return modes > 0 ? modeEta[m] / modeLambda[m] : modulus;
      }

    /// @param m Mode. @param stretch tr c_m - 3. @return Its relaxation time.
      KOKKOS_INLINE_FUNCTION Real modeRelaxation(int m, Real stretch) const
      {
        return modeLambda[m] / (1 + modeEpsilon[m] * (stretch > 0 ? stretch : Real(0)));
      }

    /// @param gd Shear rate. @return Steady shear viscosity: Carreau-Yasuda,
    /// or that of the solvent and the modes with modeViscosity.
      KOKKOS_INLINE_FUNCTION Real viscosity(Real gd) const
      {
        if (modeViscosity)
        {
          Real eta = etaPlasma;
          for (int m = 0; m < modes; ++m)
            eta += modeEta[m] / steadyPTTFactor(modeLambda[m] * gd, modeEpsilon[m]);
          return eta;
        }
        return etaInf +
          (etaZero - etaInf) *
          ::Kokkos::pow(1 + ::Kokkos::pow(cyLambda * gd, cyA), (cyN - 1) / cyA);
      }

    /// @param gd Shear rate. @return Aggregation rate a N0 (1/s).
      KOKKOS_INLINE_FUNCTION Real aggregation(Real gd) const
      {
        if (gd <= gdCrit)
        {
          const Real s = gd / gdCrit;
          return a0 + (aCrit - a0) * s * s * (3 - 2 * s);
        }
        if (gd <= gdMax)
        {
          const Real s = (gd - gdCrit) / (gdMax - gdCrit);
          return aCrit * (1 - s * s * (3 - 2 * s));
        }
        return 0;
      }

    /// @param gd Shear rate. @return Steady aggregate size n_st.
      KOKKOS_INLINE_FUNCTION Real steadySize(Real gd) const
      {
        Real r = (viscosity(gd) - etaPlasma) / etaPolymer;
        if (r < 1)
          r = 1;
        return r * (1 + 1.5 * aggregation(gd) * lambdaH);
      }

    /// @param gd Shear rate. @return Fragmentation rate b, without its floor.
      KOKKOS_INLINE_FUNCTION Real fragmentationRaw(Real gd) const
      {
        const Real a = aggregation(gd);
        const Real n = steadySize(gd);
        return (a > 0 && n > 1) ? a / (n * (n - 1)) : Real(0);
      }

    /// @param gd Shear rate. @return Fragmentation rate b (1/s).
      KOKKOS_INLINE_FUNCTION Real fragmentation(Real gd) const
      {
        const Real b = fragmentationRaw(gd);
        return (gd >= gdPeak && b < bPeak) ? bPeak : b;
      }

    /// @param n Aggregate size. @param gd Shear rate. @return Relaxation time.
      KOKKOS_INLINE_FUNCTION Real relaxation(Real n, Real gd) const
      {
        if (n < 1)
          n = 1;
        const Real gn = 0.5 * fragmentation(gd) * n * (n - 1) + aggregation(gd);
        return n * lambdaH / (1 + gn * lambdaH);
      }

    /// @param gd Shear rate. @return Relaxation time at n = n_st(gd).
      KOKKOS_INLINE_FUNCTION Real steadyRelaxation(Real gd) const
      {
        Real e = viscosity(gd) - etaPlasma;
        if (e < 1e-12 * etaPolymer)
          e = 1e-12 * etaPolymer;
        return e / modulus;
      }
  };

  /// @brief Three by three matrix of a device kernel.
  struct Tensor
  {
      Real a[3][3];
  };

  /// @return Identity.
  KOKKOS_INLINE_FUNCTION Tensor identity()
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = i == j ? Real(1) : Real(0);
    }
    return r;
  }

  /// @param x Left factor. @param y Right factor. @return x y.
  KOKKOS_INLINE_FUNCTION Tensor multiply(const Tensor& x, const Tensor& y)
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = x.a[i][0] * y.a[0][j] + x.a[i][1] * y.a[1][j] + x.a[i][2] * y.a[2][j];
    }
    return r;
  }

  /// @param x Left factor. @param y Right factor. @return x y^T.
  KOKKOS_INLINE_FUNCTION Tensor multiplyTranspose(const Tensor& x, const Tensor& y)
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = x.a[i][0] * y.a[j][0] + x.a[i][1] * y.a[j][1] + x.a[i][2] * y.a[j][2];
    }
    return r;
  }

  /// @param m Matrix of norm below one. @return exp(m), Taylor series of order 10.
  KOKKOS_INLINE_FUNCTION Tensor exponential(const Tensor& m)
  {
    Tensor p = identity();
    for (int k = 10; k >= 1; --k)
    {
      const Tensor mp = multiply(m, p);
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
          p.a[i][j] = (i == j ? Real(1) : Real(0)) + mp.a[i][j] / k;
      }
    }
    return p;
  }

  /**
   * @brief Eigenvalues and eigenvectors of a symmetric matrix, cyclic Jacobi.
   * @param[in] s Symmetric matrix.
   * @param[out] w Eigenvalues.
   * @param[out] r Eigenvectors by column: s = r diag(w) r^T.
   */
  KOKKOS_INLINE_FUNCTION void eigen(const Tensor& s, Real w[3], Tensor& r)
  {
    Tensor a = s;
    r = identity();
    for (int sweep = 0; sweep < 16; ++sweep)
    {
      const Real off =
        a.a[0][1] * a.a[0][1] + a.a[0][2] * a.a[0][2] + a.a[1][2] * a.a[1][2];
      const Real diag =
        a.a[0][0] * a.a[0][0] + a.a[1][1] * a.a[1][1] + a.a[2][2] * a.a[2][2];
      if (off <= 1e-30 * diag || off < 1e-290)
        break;
      for (int p = 0; p < 2; ++p)
      {
        for (int q = p + 1; q < 3; ++q)
        {
          const Real apq = a.a[p][q];
          if (::Kokkos::fabs(apq) < 1e-300)
            continue;
          const Real theta = (a.a[q][q] - a.a[p][p]) / (2 * apq);
          const Real t = (theta >= 0 ? Real(1) : Real(-1)) /
            (::Kokkos::fabs(theta) + ::Kokkos::sqrt(theta * theta + 1));
          const Real c = 1 / ::Kokkos::sqrt(t * t + 1);
          const Real sn = t * c;
          for (int k = 0; k < 3; ++k)
          {
            const Real akp = a.a[k][p], akq = a.a[k][q];
            a.a[k][p] = c * akp - sn * akq;
            a.a[k][q] = sn * akp + c * akq;
          }
          for (int k = 0; k < 3; ++k)
          {
            const Real apk = a.a[p][k], aqk = a.a[q][k];
            a.a[p][k] = c * apk - sn * aqk;
            a.a[q][k] = sn * apk + c * aqk;
          }
          for (int k = 0; k < 3; ++k)
          {
            const Real rkp = r.a[k][p], rkq = r.a[k][q];
            r.a[k][p] = c * rkp - sn * rkq;
            r.a[k][q] = sn * rkp + c * rkq;
          }
        }
      }
    }
    for (int k = 0; k < 3; ++k)
      w[k] = a.a[k][k];
  }

  /// @param w Eigenvalues. @param r Eigenvectors by column. @return r diag(w) r^T.
  KOKKOS_INLINE_FUNCTION Tensor spectral(const Real w[3], const Tensor& r)
  {
    Tensor s;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        s.a[i][j] = r.a[i][0] * w[0] * r.a[j][0] + r.a[i][1] * w[1] * r.a[j][1] +
          r.a[i][2] * w[2] * r.a[j][2];
      }
    }
    return s;
  }

  /// @param psi Components xx, yy, zz, xy, xz, yz. @param largest Largest
  /// eigenvalue of exp(psi). @return exp(psi).
  KOKKOS_INLINE_FUNCTION Tensor conformation(const Real psi[6], Real& largest)
  {
    Tensor s;
    s.a[0][0] = psi[0];
    s.a[1][1] = psi[1];
    s.a[2][2] = psi[2];
    s.a[0][1] = s.a[1][0] = psi[3];
    s.a[0][2] = s.a[2][0] = psi[4];
    s.a[1][2] = s.a[2][1] = psi[5];
    Real w[3];
    Tensor r;
    eigen(s, w, r);
    for (int k = 0; k < 3; ++k)
      w[k] = ::Kokkos::exp(w[k]);
    largest = w[0] > w[1] ? (w[0] > w[2] ? w[0] : w[2]) : (w[1] > w[2] ? w[1] : w[2]);
    return spectral(w, r);
  }

  /// @param psi Components xx, yy, zz, xy, xz, yz. @return exp(psi).
  KOKKOS_INLINE_FUNCTION Tensor conformation(const Real psi[6])
  {
    Real largest;
    return conformation(psi, largest);
  }

  /// @param[in] c Symmetric positive definite matrix. @param[out] psi log(c),
  /// components xx, yy, zz, xy, xz, yz.
  KOKKOS_INLINE_FUNCTION void logarithm(const Tensor& c, Real psi[6])
  {
    Real w[3];
    Tensor r;
    eigen(c, w, r);
    for (int k = 0; k < 3; ++k)
      w[k] = ::Kokkos::log(w[k] > 1e-300 ? w[k] : Real(1e-300));
    const Tensor l = spectral(w, r);
    psi[0] = l.a[0][0];
    psi[1] = l.a[1][1];
    psi[2] = l.a[2][2];
    psi[3] = l.a[0][1];
    psi[4] = l.a[0][2];
    psi[5] = l.a[1][2];
  }

  /**
   * @brief psi = log c of a steady simple shear, S = n g^T with n.g = 0:
   *        c = I + lambda (S + S^T) + 2 lambda^2 S S^T.
   * @param[in] n Unit vector along the velocity.
   * @param[in] g Gradient of the speed across the flow.
   * @param[in] lambda Relaxation time, divided by the PTT factor.
   * @param[out] psi Components xx, yy, zz, xy, xz, yz.
   */
  KOKKOS_INLINE_FUNCTION void steadyShear(
    const Real n[3], const Real g[3], Real lambda, Real psi[6])
  {
    const Real gd2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
    Tensor c;
    for (int a = 0; a < 3; ++a)
    {
      for (int b = 0; b < 3; ++b)
      {
        c.a[a][b] = (a == b ? Real(1) : Real(0)) + lambda * (n[a] * g[b] + g[a] * n[b]) +
          2 * lambda * lambda * gd2 * n[a] * n[b];
      }
    }
    logarithm(c, psi);
  }

  /**
   * @brief Advances psi = log c over dt by the exact solution of
   *        dc/dt = L c + c L^T - (c - I)/lambda with L and lambda frozen.
   *
   * With P = exp(L h/2), E = P P and d = exp(-h/(2 lambda)), a substep h is
   *   c <- d^2 E c E^T + h/(6 lambda) (I + 4 d P P^T + d^2 E E^T),
   * Simpson's rule for the source. dt is cut so that |L| h and h/lambda stay
   * below 1/2.
   *
   * @param[in,out] psi Components xx, yy, zz, xy, xz, yz.
   * @param[in] L Velocity gradient, L_ij = d u_i/d x_j.
   * @param[in] lambda Relaxation time.
   * @param[in] dt Time step.
   * @param[in] epsilon Linear PTT factor: lambda/(1 + epsilon (tr c - 3)) with
   *            the trace at the start of each substep; 0 for Hookean dumbbells.
   */
  KOKKOS_INLINE_FUNCTION void advance(
    Real psi[6], const Tensor& L, Real lambda, Real dt, Real epsilon)
  {
    Tensor c = conformation(psi);
    const Real unstretched = lambda;
    const Real stretch = c.a[0][0] + c.a[1][1] + c.a[2][2] - 3;
    if (epsilon > 0 && stretch > 0)
      lambda /= 1 + epsilon * stretch;
    Real norm = 0;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        norm += L.a[i][j] * L.a[i][j];
    }
    norm = ::Kokkos::sqrt(norm);
    const Real load = 2 * dt * (norm > 1 / lambda ? norm : 1 / lambda);
    const int substeps = load < 1 ? 1 : (load > 64 ? 64 : static_cast<int>(load) + 1);
    const Real h = dt / substeps;
    Tensor half;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        half.a[i][j] = 0.5 * h * L.a[i][j];
    }
    const Tensor P = exponential(half);
    const Tensor E = multiply(P, P);
    const Tensor PPt = multiplyTranspose(P, P);
    const Tensor EEt = multiplyTranspose(E, E);
    Real d1 = ::Kokkos::exp(-h / (2 * lambda));
    Real d2 = d1 * d1;
    Real weight = h / (6 * lambda);
    for (int s = 0; s < substeps; ++s)
    {
      if (epsilon > 0 && s > 0)
      {
        const Real now = c.a[0][0] + c.a[1][1] + c.a[2][2] - 3;
        lambda = unstretched / (1 + epsilon * (now > 0 ? now : Real(0)));
        d1 = ::Kokkos::exp(-h / (2 * lambda));
        d2 = d1 * d1;
        weight = h / (6 * lambda);
      }
      const Tensor EcEt = multiplyTranspose(multiply(E, c), E);
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
        {
          c.a[i][j] = d2 * EcEt.a[i][j] +
            weight *
              ((i == j ? Real(1) : Real(0)) + 4 * d1 * PPt.a[i][j] + d2 * EEt.a[i][j]);
        }
      }
    }
    Tensor sym;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        sym.a[i][j] = 0.5 * (c.a[i][j] + c.a[j][i]);
    }
    logarithm(sym, psi);
  }

  /**
   * @brief Exact solution of dn/dt = -(b/2)(n - n_st)(n + n_st - 1) with b and
   *        n_st frozen: (n - n_st)/(n + n_st - 1) decays as
   *        exp(-(b/2)(2 n_st - 1) t).
   * @param n Aggregate size at the start, >= 1. @param nst Steady size, >= 1.
   * @param b Fragmentation rate. @param t Time. @return Aggregate size at t.
   */
  KOKKOS_INLINE_FUNCTION Real aggregateSize(Real n, Real nst, Real b, Real t)
  {
    const Real q =
      (n - nst) / (n + nst - 1) * ::Kokkos::exp(-0.5 * b * (2 * nst - 1) * t);
    return (nst + q * (nst - 1)) / (1 - q);
  }

  /**
   * @param lambdaH Relaxation time of a single cell (s).
   * @param etaPlasma Plasma (solvent) viscosity (Pa s).
   * @param model The Carreau-Yasuda constants; those of Atrium/Fluid if left out.
   * @return The fluid constants, with G = (eta_inf - eta_plasma)/lambda_H and
   *         b floored at its maximum above the shear rate where it peaks: b
   *         falls to zero with a(gd) near gd_max, which would freeze n in the
   *         jets.
   */
  inline Rheology makeRheology(Real lambdaH, Real etaPlasma, Rheology model = Rheology())
  {
    model.lambdaH = lambdaH;
    model.etaPlasma = etaPlasma;
    model.etaPolymer = model.etaInf - model.etaPlasma;
    model.modulus = model.etaPolymer / model.lambdaH;
    Real peak = 0, at = 1e300;
    for (Real gd = 1e-2; gd <= model.gdMax; gd *= 1.02)
    {
      const Real b = model.fragmentationRaw(gd);
      if (b > peak)
      {
        peak = b;
        at = gd;
      }
    }
    model.bPeak = peak;
    model.gdPeak = at;
    return model;
  }

  /**
   * @return Carreau-Yasuda constants of whole blood at 37 C, the set of Boyd,
   *         Buick & Green, Phys. Fluids 19, 093103 (2007) (blood=ref); the
   *         constants of Owens are those of Rheology.
   */
  inline Rheology referenceBlood()
  {
    Rheology model;
    model.etaZero = 0.16;
    model.etaInf = 0.0035;
    model.cyLambda = 8.2;
    model.cyN = 0.2128;
    model.cyA = 0.64;
    return model;
  }

  /**
   * @brief Whole blood (Hct 44 %, 37 C) as four linear PTT modes:
   *        Campo-Deano, Dullens, Aarts, Pinho & Oliveira, Biomicrofluidics 7,
   *        034102 (2013), table I, with the plasma as solvent.
   * @param model Receives the modes.
   */
  inline void setBloodModes(Rheology& model)
  {
    constexpr Real eta[] = {0.05, 0.001, 0.001, 0.0016};
    constexpr Real lambda[] = {7.0, 0.4, 0.04, 0.006};
    constexpr Real epsilon[] = {0.2, 0.5, 0.5, 0.5};
    model.modes = 4;
    for (int m = 0; m < 4; ++m)
    {
      model.modeEta[m] = eta[m];
      model.modeLambda[m] = lambda[m];
      model.modeEpsilon[m] = epsilon[m];
    }
  }

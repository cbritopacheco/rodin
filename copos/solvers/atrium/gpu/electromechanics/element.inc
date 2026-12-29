  // One triangle of the electromechanical wall: the membrane of fsi/membrane.inc with
  // the active stress of electromechanics/fiber.inc and the finite Kelvin-Voigt stress,
  // under the pressure of the cavity. Included verbatim by AtriumElectromechanics.cpp
  // and by test_electromechanics.cpp, after those two files.

  /// @brief The law of the wall and the constants of a step that its triangles read.
  struct WallMaterial
  {
      Membrane passive;
      ActiveFiber active;
      Real dt = 1e-3;
      Real velocitySlope = 0; ///< dv/dx of the scheme; 0 for a wall at rest.
      Real pressure = 0;      ///< Of the cavity (Pa).
      bool contracts = true;  ///< Otherwise the active branch carries no stress.
  };

  /// @brief What a triangle reads: its vertices and its history.
  struct WallTriangle
  {
      Real x[3][3];   ///< Positions at the end of the step.
      Real v[3][3];   ///< Velocities there.
      Real b[3][2];   ///< Gradients of its shape functions, unloaded (WallState).
      Real g[2];      ///< Unit fibre, unloaded.
      Real volume;    ///< Area times thickness.
      Real strainOld; ///< Fibre strain at the start of the step.
      Real drive;     ///< Electrical drive at its end (1/s).
      ActiveFiber::State old;
  };

  /// @brief What a triangle leaves besides its force and its matrix.
  struct WallResponse
  {
      Real energy = 0;       ///< Stored by the passive law (J).
      Real strain = 0;       ///< Of the fibre.
      Real activeStress = 0; ///< Along the unloaded fibre (Pa).
      Real passiveForce[9];  ///< Force of the passive law alone.
      Real viscousForce[9];  ///< Of the viscosity alone.
      ActiveFiber::State next;
      bool converged = true;
  };

  /**
   * @brief Viscous stress of the incompressible wall in plane stress.
   *
   * It is that of nu dE/dt in three dimensions, as in AtriumShell. The wall gets thinner
   * where it spreads, and the pressure that holds its volume gives the stress across it
   * back to the plane: with q = C^-1 : dE/dt,
   *   S = nu (dE/dt + C33^2 q C^-1),   C33 = 1 / det C.
   * @param c C11, C22, C12. @param e The same of dE/dt. @param[out] s The same of S.
   * @param[out] byRate,byStrain Derivatives of S with dE/dt and with E, both by the
   *            components (11, 22, 2 12).
   */
  KOKKOS_INLINE_FUNCTION void viscousStress(Real nu, const Real c[3], const Real e[3],
    Real s[3], Real byRate[3][3], Real byStrain[3][3])
  {
    const Real c33 = 1 / (c[0] * c[1] - c[2] * c[2]);
    const Real inverse[3] = {c[1] * c33, c[0] * c33, -c[2] * c33};
    // Of the derivative of C^-1, which is -2 H dE.
    const Real H[3][3] = {
      {inverse[0] * inverse[0], inverse[2] * inverse[2], inverse[0] * inverse[2]},
      {inverse[2] * inverse[2], inverse[1] * inverse[1], inverse[1] * inverse[2]},
      {inverse[0] * inverse[2], inverse[1] * inverse[2],
        (inverse[0] * inverse[1] + inverse[2] * inverse[2]) / 2}};
    const Real scale = nu * c33 * c33;
    const Real q = inverse[0] * e[0] + inverse[1] * e[1] + 2 * inverse[2] * e[2];
    for (int r = 0; r < 3; ++r)
    {
      s[r] = nu * e[r] + scale * q * inverse[r];
      for (int t = 0; t < 3; ++t)
      {
        const Real turned = H[t][0] * e[0] + H[t][1] * e[1] + 2 * H[t][2] * e[2];
        byRate[r][t] = scale * inverse[r] * inverse[t];
        byStrain[r][t] =
          -scale * (2 * inverse[r] * turned + 2 * q * H[r][t] + 4 * q * inverse[r] * inverse[t]);
      }
    }
    byRate[0][0] += nu;
    byRate[1][1] += nu;
    byRate[2][2] += nu / 2;
  }

  /**
   * @brief Force and matrix of a triangle.
   * @param m Law. @param q Triangle.
   * @param[out] f Force of the wall and of the pressure on it, on the dof 3 a + i.
   * @param[out] k Minus the derivative of f with x, at fixed pressure. It is exact
   *            with Geometric::Full.
   */
  KOKKOS_INLINE_FUNCTION WallResponse wallElement(
    const WallMaterial& m, const WallTriangle& q, Real f[9], Real k[9][9])
  {
    WallResponse out;
    Real F[3][2], rate[3][2];
    for (int i = 0; i < 3; ++i)
    {
      for (int al = 0; al < 2; ++al)
      {
        F[i][al] = q.x[0][i] * q.b[0][al] + q.x[1][i] * q.b[1][al] + q.x[2][i] * q.b[2][al];
        rate[i][al] =
          q.v[0][i] * q.b[0][al] + q.v[1][i] * q.b[1][al] + q.v[2][i] * q.b[2][al];
      }
    }
    Real c[3] = {0, 0, 0}, strainRate[3] = {0, 0, 0};
    for (int i = 0; i < 3; ++i)
    {
      c[0] += F[i][0] * F[i][0];
      c[1] += F[i][1] * F[i][1];
      c[2] += F[i][0] * F[i][1];
      strainRate[0] += F[i][0] * rate[i][0];
      strainRate[1] += F[i][1] * rate[i][1];
      strainRate[2] += (F[i][0] * rate[i][1] + F[i][1] * rate[i][0]) / 2;
    }
    // Second Piola stress, by parts, and its derivative with (E11, E22, 2 E12).
    Real passive[3], d[3][3];
    out.energy = q.volume * m.passive.law(c, q.g, passive, d);
    const Real fiber[3] = {q.g[0] * q.g[0], q.g[1] * q.g[1], q.g[0] * q.g[1]};
    out.strain = (fiber[0] * c[0] + fiber[1] * c[1] + 2 * fiber[2] * c[2] - 1) / 2;
    out.next = q.old;
    if (m.contracts)
    {
      // The strain of the law is the mean of the step, whose slope is one half.
      const ActiveFiber::Response active = m.active.respond(
        m.dt, q.old, (out.strain + q.strainOld) / 2, q.drive, out.next);
      out.activeStress = active.stress;
      out.converged = active.converged;
      for (int r = 0; r < 3; ++r)
      {
        for (int s = 0; s < 3; ++s)
          d[r][s] += active.tangent / 2 * fiber[r] * fiber[s];
      }
    }
    // At rest the scheme has no velocities, and the wall no viscosity.
    const Real nu = m.velocitySlope > 0 ? m.passive.viscosity : Real(0);
    Real viscous[3], total[3], byRate[3][3], byStrain[3][3];
    viscousStress(nu, c, strainRate, viscous, byRate, byStrain);
    for (int r = 0; r < 3; ++r)
    {
      total[r] = passive[r] + viscous[r] + out.activeStress * fiber[r];
    }
    // Strain operators, dE = B dx and d(dE/dt) = (velocitySlope B + G) dx.
    Real B[3][9], G[3][9];
    for (int a = 0; a < 3; ++a)
    {
      for (int i = 0; i < 3; ++i)
      {
        B[0][3 * a + i] = F[i][0] * q.b[a][0];
        B[1][3 * a + i] = F[i][1] * q.b[a][1];
        B[2][3 * a + i] = F[i][0] * q.b[a][1] + F[i][1] * q.b[a][0];
        G[0][3 * a + i] = rate[i][0] * q.b[a][0];
        G[1][3 * a + i] = rate[i][1] * q.b[a][1];
        G[2][3 * a + i] = rate[i][0] * q.b[a][1] + rate[i][1] * q.b[a][0];
      }
    }
    for (int p = 0; p < 9; ++p)
    {
      Real work[2] = {0, 0}, sum = 0;
      for (int r = 0; r < 3; ++r)
      {
        work[0] += B[r][p] * passive[r];
        work[1] += B[r][p] * viscous[r];
        sum += B[r][p] * total[r];
      }
      out.passiveForce[p] = -q.volume * work[0];
      out.viscousForce[p] = -q.volume * work[1];
      f[p] = -q.volume * sum;
    }
    for (int s = 0; s < 9; ++s)
    {
      Real dS[3];
      for (int r = 0; r < 3; ++r)
      {
        dS[r] = 0;
        for (int t = 0; t < 3; ++t)
        {
          dS[r] += (d[r][t] + byStrain[r][t]) * B[t][s] +
            byRate[r][t] * (m.velocitySlope * B[t][s] + G[t][s]);
        }
      }
      for (int p = 0; p < 9; ++p)
        k[p][s] = q.volume * (B[0][p] * dS[0] + B[1][p] * dS[1] + B[2][p] * dS[2]);
    }
    Real t[3] = {total[0], total[1], total[2]};
    if (m.passive.geometric == Membrane::Geometric::Tensile)
      Membrane::tensilePart(t);
    else if (m.passive.geometric == Membrane::Geometric::None)
      t[0] = t[1] = t[2] = 0;
    for (int a = 0; a < 3; ++a)
    {
      for (int e = 0; e < 3; ++e)
      {
        const Real geometric = q.volume
          * (q.b[a][0] * (t[0] * q.b[e][0] + t[2] * q.b[e][1])
             + q.b[a][1] * (t[2] * q.b[e][0] + t[1] * q.b[e][1]));
        for (int i = 0; i < 3; ++i)
          k[3 * a + i][3 * e + i] += geometric;
      }
    }
    // Pressure: a third of p times the area vector on each vertex. The area vector is
    // n/2 with dn = (x_{e+2} - x_{e+1}) x dx_e.
    Real n[3];
    areaVector(q.x, n);
    for (int a = 0; a < 3; ++a)
    {
      for (int i = 0; i < 3; ++i)
        f[3 * a + i] += m.pressure * n[i] / 3;
    }
    for (int e = 0; e < 3; ++e)
    {
      Real w[3];
      for (int i = 0; i < 3; ++i)
        w[i] = m.pressure * (q.x[(e + 2) % 3][i] - q.x[(e + 1) % 3][i]) / 6;
      const Real cross[3][3] = {{0, -w[2], w[1]}, {w[2], 0, -w[0]}, {-w[1], w[0], 0}};
      for (int a = 0; a < 3; ++a)
      {
        for (int i = 0; i < 3; ++i)
        {
          for (int j = 0; j < 3; ++j)
            k[3 * a + i][3 * e + j] -= cross[i][j];
        }
      }
    }
    return out;
  }

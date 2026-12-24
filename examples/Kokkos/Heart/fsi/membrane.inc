  // Passive atrial wall as a membrane on the wall triangles of the fluid mesh:
  // the passive law of the u-p shell (examples/Heart/atriumShell: Demiray
  // matrix + one HGO fibre family, incompressible, Kelvin-Voigt), reduced by
  // plane stress, which eliminates the pressure of the wall in closed form.
  // Included verbatim by AtriumThrombosis.cpp and by the CPU tests, which
  // define Real, KOKKOS_INLINE_FUNCTION and Kokkos::exp before including it.

  /**
   * @brief Constants of the wall and the terms of one triangle. SI units.
   *
   * With C the 2x2 right Cauchy-Green tensor of the mid-surface and g the unit
   * fibre in the unloaded tangent plane,
   *   W = a/(2b) [exp(b (I1 - 3)) - 1] + a_f/(2b_f) [exp(b_f (I4 - 1)^2) - 1],
   *   I1 = tr C + 1/det C,   I4 = g . C g,
   * since incompressibility sets C33 = 1/det C. The viscous stress is nu dE/dt
   * in the plane. Symmetric 2x2 tensors are stored as (11, 22, 12).
   */
  struct Membrane
  {
      Real matrixScale = 6e3;      ///< a (Pa), Table 3 of Ruz et al.
      Real matrixExponent = 5.5;   ///< b
      Real fiberScale = 12e3;      ///< a_f (Pa)
      Real fiberExponent = 11.75;  ///< b_f
      Real viscosity = 1e3;        ///< nu (Pa s)
      Real density = 1060;         ///< rho_s (kg/m^3)
      Real thickness = 1e-3;       ///< h (m), that of the imaged wall.

      /// Geometric stiffness of the matrix: that of the stress, that of its
      /// tensile part, which keeps the matrix of a compressed (wrinkling)
      /// triangle positive, or none, which leaves the material stiffness.
      enum class Geometric { Full, Tensile, None };
      Geometric geometric = Geometric::Tensile;

      /**
       * @brief Second Piola stress s = 2 dW/dC and tangent d = 2 ds/dC, the
       *        latter in Voigt form for the strains (E11, E22, 2 E12).
       * @returns W.
       */
      KOKKOS_INLINE_FUNCTION
      Real law(const Real c[3], const Real g[2], Real s[3], Real d[3][3]) const
      {
        const Real det = c[0] * c[1] - c[2] * c[2];
        const Real c33 = 1 / det;
        const Real inverse[3] = {c[1] * c33, c[0] * c33, -c[2] * c33};
        const Real exp1 = Kokkos::exp(matrixExponent * (c[0] + c[1] + c33 - 3));
        const Real W1 = Real(0.5) * matrixScale * exp1;
        const Real W11 = matrixExponent * W1;
        const Real fiber[3] = {g[0] * g[0], g[1] * g[1], g[0] * g[1]};
        const Real q = fiber[0] * c[0] + fiber[1] * c[1] + 2 * fiber[2] * c[2] - 1;
        const Real exp4 = Kokkos::exp(fiberExponent * q * q);
        const Real W4 = fiberScale * q * exp4;
        const Real W44 = fiberScale * exp4 * (1 + 2 * fiberExponent * q * q);
        // dI1/dC = I - C33 C^-1.
        const Real A[3] = {1 - c33 * inverse[0], 1 - c33 * inverse[1], -c33 * inverse[2]};
        // (C^-1 (.) C^-1)_ijkl = (C^-1_ik C^-1_jl + C^-1_il C^-1_jk) / 2.
        const Real H[3][3] = {
          {inverse[0] * inverse[0], inverse[2] * inverse[2], inverse[0] * inverse[2]},
          {inverse[2] * inverse[2], inverse[1] * inverse[1], inverse[1] * inverse[2]},
          {inverse[0] * inverse[2], inverse[1] * inverse[2],
           Real(0.5) * (inverse[0] * inverse[1] + inverse[2] * inverse[2])}};
        for (int m = 0; m < 3; ++m)
        {
          s[m] = 2 * W1 * A[m] + 2 * W4 * fiber[m];
          for (int n = 0; n < 3; ++n)
            d[m][n] = 4 * W11 * A[m] * A[n]
                    + 4 * W1 * c33 * (inverse[m] * inverse[n] + H[m][n])
                    + 4 * W44 * fiber[m] * fiber[n];
        }
        return Real(0.5) * matrixScale / matrixExponent * (exp1 - 1)
             + Real(0.5) * fiberScale / fiberExponent * (exp4 - 1);
      }

      /**
       * @brief Elastic force and matrix of a triangle.
       * @param x Positions of its vertices.
       * @param b Gradients of its shape functions in the unloaded tangent
       *          plane: the prestretch is in them (see fsi/wall.inc).
       * @param g Unit fibre in that plane.
       * @param volume Area times thickness: the wall is incompressible.
       * @param elastic,viscous Weights of the tangent stiffness and of the
       *          viscous matrix in k; dt and 1 for a linearly implicit step.
       * @param f Elastic force on the dof 3 a + i.
       * @param k elastic K_T + viscous K_v, with K_T = -df/dx.
       * @returns Stored energy of the triangle.
       */
      KOKKOS_INLINE_FUNCTION
      Real element(const Real x[3][3], const Real b[3][2], const Real g[2], Real volume,
                   Real elastic, Real viscous, Real f[9], Real k[9][9]) const
      {
        Real F[3][2];
        for (int i = 0; i < 3; ++i)
          for (int al = 0; al < 2; ++al)
            F[i][al] = x[0][i] * b[0][al] + x[1][i] * b[1][al] + x[2][i] * b[2][al];
        Real c[3] = {0, 0, 0};
        for (int i = 0; i < 3; ++i)
        {
          c[0] += F[i][0] * F[i][0];
          c[1] += F[i][1] * F[i][1];
          c[2] += F[i][0] * F[i][1];
        }
        Real s[3], d[3][3];
        const Real energy = volume * law(c, g, s, d);
        // Strain operator: dE = B dx.
        Real B[3][9];
        for (int a = 0; a < 3; ++a)
          for (int i = 0; i < 3; ++i)
          {
            B[0][3 * a + i] = F[i][0] * b[a][0];
            B[1][3 * a + i] = F[i][1] * b[a][1];
            B[2][3 * a + i] = F[i][0] * b[a][1] + F[i][1] * b[a][0];
          }
        for (int p = 0; p < 9; ++p)
          f[p] = -volume * (B[0][p] * s[0] + B[1][p] * s[1] + B[2][p] * s[2]);
        Real t[3] = {s[0], s[1], s[2]};
        if (geometric == Geometric::Tensile)
          tensilePart(t);
        else if (geometric == Geometric::None)
          t[0] = t[1] = t[2] = 0;
        const Real damping[3] = {viscous * viscosity, viscous * viscosity,
                                 Real(0.5) * viscous * viscosity};
        for (int p = 0; p < 9; ++p)
          for (int r = 0; r < 9; ++r)
          {
            Real value = 0;
            for (int m = 0; m < 3; ++m)
            {
              Real dB = 0;
              for (int n = 0; n < 3; ++n)
                dB += d[m][n] * B[n][r];
              value += B[m][p] * (elastic * dB + damping[m] * B[m][r]);
            }
            k[p][r] = volume * value;
          }
        for (int a = 0; a < 3; ++a)
          for (int e = 0; e < 3; ++e)
          {
            const Real geometric = volume * elastic
              * (b[a][0] * (t[0] * b[e][0] + t[2] * b[e][1])
               + b[a][1] * (t[2] * b[e][0] + t[1] * b[e][1]));
            for (int i = 0; i < 3; ++i)
              k[3 * a + i][3 * e + i] += geometric;
          }
        return energy;
      }

      /// Replaces a symmetric 2x2 tensor by its positive semidefinite part.
      KOKKOS_INLINE_FUNCTION
      static void tensilePart(Real t[3])
      {
        const Real mean = Real(0.5) * (t[0] + t[1]);
        const Real half = Real(0.5) * (t[0] - t[1]);
        const Real radius = Kokkos::sqrt(half * half + t[2] * t[2]);
        if (mean - radius >= 0)
          return;
        if (mean + radius <= 0)
        {
          t[0] = t[1] = t[2] = 0;
          return;
        }
        // One tensile direction: lambda n (x) n, with n its eigenvector.
        const Real lambda = mean + radius;
        const Real scale = lambda / (2 * radius);
        t[0] = scale * (radius + half);
        t[1] = scale * (radius - half);
        t[2] = scale * t[2];
      }
  };

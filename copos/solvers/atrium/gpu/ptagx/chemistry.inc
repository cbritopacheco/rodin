  // PTAGX-c, version 2.4 of the formulation (PTAGX_final.md says what of the
  // v2.4 proposal was kept): the constants, the reaction step of a vertex, the
  // step of the wall film and the laws that set up the wall.
  // Included verbatim by AtriumThrombosis.cpp and by the CPU tests, which
  // define Real, KOKKOS_INLINE_FUNCTION and Kokkos::sqrt before including it.

  /// Species carried by the blood, by vertex: P, T, G, X and the soluble
  /// precursor M. The deposit F and the conversion C do not move.
  constexpr int NS = 5;

  /// Values of a film: the NS species, then F and C.
  constexpr int NF = NS + 2;

  /**
   * @brief Constants of PTAGX-c and its reaction step, usable in device
   *        kernels. Equation numbers are those of the formulation, v2.4.
   */
  struct Chemistry
  {
      /// Normal untreated plasma prothrombin (mol/m^3), the default of the
      /// supply below and what the tests of the formulation read.
      static constexpr Real prothrombinRef = 1.4e-3;

      /// P_s of eq. (8): the untreated prothrombin supply of the patient,
      /// which normalises B, and from which the plasma P_0 = (1 - w) P_s
      /// follows. It is not that plasma value: with P_s = P_0 the factor
      /// P/P_s would not see a lower P_0 and warfarin would cancel itself at
      /// t = 0.
      Real prothrombin0 = prothrombinRef;
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0 (2.5 g/L; 4 g/L = 11.76e-3)
      Real amplification = 0.035;   ///< k_a (1/s); see setGain().
      Real amplificationHalf = 1e-5;///< K_T (mol/m^3) of psi and theta.
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real deposition = 1e3;        ///< k_p (m^3 mol^-1 s^-1) = 1e-3 nM^-1 s^-1.
      bool precursor = true;        ///< false: M deposits at once (F = C, v2.3).
      Real xaRate = 10.0;           ///< kappa (1/s), assembled prothrombinase.
      Real xaFloor = 0.1;           ///< eps of theta.
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s) before warfarin; see setGain().
      Real diffusivity = 4.6e-11;   ///< D = D_P = D_T = D_A (m^2/s).
      Real diffusivityXa = 4.6e-11; ///< D_X (m^2/s)
      Real diffusivityFibrinogen = 4.6e-11; ///< D_G = D_M (m^2/s)
      Real thrombomodulinHalf = 1e-5; ///< K_TM (mol/m^3): governs chi and phi.
      Real thrombomodulinFloor = 0.7; ///< beta of b = 1 - beta E.
      bool proteinC = true;           ///< phi; false freezes phi = 1.
      Real iiaTotal = 0.0;            ///< I_T (mol/m^3), accessible anti-IIa.
      Real iiaKd = 1e-5;              ///< K_d,T (mol/m^3) of its binding.
      Real xaOccupancy = 0.0;         ///< C_X/K_app,X: q_X = 1/(1 + C_X/K_app,X).
      Real heparinIIa = 0.0;          ///< alpha_II, multiplies k_on.
      Real heparinXa = 0.0;           ///< alpha_X, multiplies k_dX.
      Real warfarin = 0.0;            ///< w in [0, 1).
      Real burst = 1e-4;              ///< 100 nM: "it has ignited".

      /**
       * @brief k_a and k_XI of eq. (7): k_a = (1 - f) gain and
       *        k_XI = f gain k_dX/((1 - eps) kappa), the share f of the
       *        amplification on the delayed Xa route. f = 0 is pure k_a.
       */
      void setGain(Real gain, Real f)
      {
        amplification = (1 - f) * gain;
        xiRate = f * gain * xaDecay / ((1 - xaFloor) * xaRate);
      }

      /// @return P_0 = (1 - w) P_ref of the patient: the plasma that fills the
      ///         atrium and enters by the veins.
      KOKKOS_INLINE_FUNCTION Real plasmaProthrombin() const
      {
        return (1 - warfarin) * prothrombin0;
      }

      /// @return b = 1 - beta E, the thrombomodulin left on the wall.
      KOKKOS_INLINE_FUNCTION Real available(Real E) const
      {
        const Real f = 1 - thrombomodulinFloor * E;
        return f > 0 ? f : Real(0);
      }

      /// @return chi = b K_TM/(K_TM + T_w), the fraction of the wall thrombin
      ///         that thrombomodulin holds. A partition, not a sink.
      KOKKOS_INLINE_FUNCTION Real sequestered(Real E, Real Tw) const
      {
        const Real T = Tw > 0 ? Tw : Real(0);
        return available(E) * thrombomodulinHalf / (thrombomodulinHalf + T);
      }

      /// @return phi = (1 + r_C chi d_w/K_TM)^-1, r_C = 1 - w, in [1/2, 1]:
      ///         the protein C brake on the procoagulant rates of the film.
      KOKKOS_INLINE_FUNCTION Real proteinCBrake(Real chi, Real dw) const
      {
        if (!proteinC)
          return 1;
        const Real d = dw > 0 ? dw : Real(0);
        return 1 / (1 + (1 - warfarin) * chi * d / thrombomodulinHalf);
      }

      /**
       * @return d = e - B, the thrombin not bound to the anti-IIa, from the
       *         fast one-to-one binding K B = (e - B)(I - B) with B <= min(e, I)
       *         (section 06), in the form that stays accurate when the
       *         inhibitor saturates: a = e - I - K, h = (a^2 + 4 K e)^(1/2).
       * @param e Total thrombin (mol/m^3).
       */
      KOKKOS_INLINE_FUNCTION Real activeThrombin(Real e) const
      {
        if (!(e > 0))
          return 0;
        if (!(iiaTotal > 0))
          return e;
        const Real a = e - iiaTotal - iiaKd;
        const Real h = ::Kokkos::sqrt(a * a + 4 * iiaKd * e);
        return a <= 0 ? 2 * iiaKd * e / (h - a) : (a + h) / 2;
      }

      /// @return q_T = d/e; at e = 0 its limit K/(I + K).
      KOKKOS_INLINE_FUNCTION Real activeFraction(Real e) const
      {
        if (!(iiaTotal > 0))
          return 1;
        return e > 0 ? activeThrombin(e) / e : iiaKd / (iiaTotal + iiaKd);
      }

      /// @return Threshold T_* = lambda K_T/(a - lambda) of the frozen reactor
      ///         with k_a alone (mol/m^3), or a negative number when a <= lambda.
      Real ignitionThreshold() const
      {
        const Real lambda = inhibition * antithrombin0;
        if (amplification <= lambda)
          return -1;
        return lambda * amplificationHalf / (amplification - lambda);
      }

      /**
       * @brief One reaction step of eqs. (6)-(11) at a vertex: backward Euler
       *        with the coefficients frozen at the start of the step (section
       *        15), so that it is positive for any dt and exact for
       *        G + M + F; the inhibition takes T and A one for one, which
       *        keeps the closure A = A_0 - P_0 + P + T, and is solved exactly.
       * @param c P, T, G, X, M on input, updated on output.
       * @param F Deposit, updated. @param C Conversion int R_F dt, updated.
       * @param dt Time step (s). @param source s_X (mol m^-3 s^-1).
       * @param chi Thrombin held by thrombomodulin; 0 off the wall.
       * @param phi Protein C brake; 1 off the wall.
       * @param xaDone c[3] is already the Xa of the end of the step (the film
       *        solves it with its exchange).
       */
      KOKKOS_INLINE_FUNCTION void react(Real c[NS], Real& F, Real& C, Real dt, Real source,
        Real chi = 0, Real phi = 1, bool xaDone = false) const
      {
        const Real P = c[0] > 0 ? c[0] : Real(0);
        const Real T = c[1] > 0 ? c[1] : Real(0);
        const Real G = c[2] > 0 ? c[2] : Real(0);
        const Real X = c[3] > 0 ? c[3] : Real(0);
        const Real M = c[4] > 0 ? c[4] : Real(0);
        // A by the closure, with the P_0 of the patient.
        const Real A0 = antithrombin0 - plasmaProthrombin() + P + T;
        const Real A = A0 > 0 ? A0 : Real(0);
        // Thrombin seen by antithrombin (d = q_T T) and by the procoagulant
        // reactions (z = (1 - chi) d); Xa seen by prothrombinase, q_X X.
        const Real qT = activeFraction(T);
        const Real z = (1 - chi) * qT * T;
        const Real qX = 1 / (1 + xaOccupancy);
        const Real kxi = xiRate * phi * (1 - warfarin);
        // Xa, eq. (10).
        const Real Xn =
          xaDone ? X : (X + dt * (source + kxi * z)) / (1 + dt * xaDecay * (1 + heparinXa));
        // Prothrombin activation, eq. (8), M1: q_X multiplies both routes.
        const Real theta = xaFloor + (1 - xaFloor) * z / (amplificationHalf + z);
        const Real rate = phi * qX *
          (amplification * z * z / (amplificationHalf + z) + xaRate * theta * Xn) /
          prothrombin0;
        const Real Pn = P / (1 + dt * rate);
        const Real dP = P - Pn;
        // Inhibition, eq. (9), with q_T frozen: the quadratic in the amount
        // inhibited, solved exactly.
        const Real a = dt * inhibition * (1 + heparinIIa) * qT;
        const Real b = 1 + a * (A + T + dP);
        const Real q = a * A * (T + dP);
        const Real disc = b * b - 4 * a * q;
        const Real dI = 2 * q / (b + ::Kokkos::sqrt(disc > 0 ? disc : Real(0)));
        const Real Tn = T + dP - dI > 0 ? T + dP - dI : Real(0);
        // Conversion, eq. (11), from the thrombin of the end of the step, then
        // the precursor and its deposit, R_p = k_p M^2 with one M frozen.
        const Real zn = (1 - chi) * activeThrombin(Tn);
        const Real Gn = G / (1 + dt * conversion * zn / (conversionHalf + G));
        const Real dG = G - Gn;
        Real Mn = 0, dF = dG;
        if (precursor)
        {
          Mn = (M + dG) / (1 + dt * deposition * M);
          dF = dt * deposition * M * Mn;
        }
        c[0] = Pn;
        c[1] = Tn;
        c[2] = Gn;
        c[3] = Xn;
        c[4] = Mn;
        F = (F > 0 ? F : Real(0)) + dF;
        C = (C > 0 ? C : Real(0)) + dG;
      }

      /**
       * @brief One step of the wall film at a vertex of the wall, eq. (4),
       *          delta dc_w/dt = J + delta S(c_w) - H (c_w - c_int),
       *        H = 2 D/delta, J_X = j_X E. The exchange first, implicit in c_w
       *        against c_int (the fluid is lagged); X with its dose, decay and
       *        exchange in one implicit step, so that the steady film does not
       *        depend on dt; then the reaction step with chi and phi read from
       *        the wall thrombin at the start of the step.
       * @param f P, T, G, X, M, F and C of the film, updated.
       * @param cInt P, T, G, X, M of the fluid off the wall (volume mean).
       * @param delta Thickness of the film (m). @param E Activation.
       * @param flux j_X (mol m^-2 s^-1).
       * @param out Moles per unit area that went into the fluid, by species
       *        (negative: taken from it).
       */
      KOKKOS_INLINE_FUNCTION void film(Real f[NF], const Real cInt[NS], Real dt,
        Real delta, Real E, Real flux, Real out[NS]) const
      {
        const Real scale = 2 * dt / (delta * delta);
        const Real r[NS] = {scale * diffusivity, scale * diffusivity,
          scale * diffusivityFibrinogen, scale * diffusivityXa,
          scale * diffusivityFibrinogen};
        Real c[NS];
        for (int k = 0; k < NS; ++k)
        {
          if (k == 3)
            continue;
          c[k] = (f[k] + r[k] * cInt[k]) / (1 + r[k]);
          out[k] = delta * (f[k] - c[k]);
        }
        const Real T = f[1] > 0 ? f[1] : Real(0);
        const Real X = f[3] > 0 ? f[3] : Real(0);
        const Real chi = sequestered(E, T);
        const Real d = activeThrombin(T);
        const Real phi = proteinCBrake(chi, d);
        const Real kxi = xiRate * phi * (1 - warfarin);
        c[3] = (X + r[3] * cInt[3] + dt * (flux * E / delta + kxi * (1 - chi) * d)) /
          (1 + r[3] + dt * xaDecay * (1 + heparinXa));
        out[3] = delta * r[3] * (c[3] - cInt[3]);
        react(c, f[NS], f[NS + 1], dt, 0, chi, phi, true);
        for (int k = 0; k < NS; ++k)
          f[k] = c[k];
      }

      /**
       * @brief delta of section 04, the sum of the Leveque scale of a wall
       *        with a prescribed flux and the reach of Xa,
       *          1/delta = c_L (g/(D_X xi))^(1/3) + (k_dX/D_X)^(1/2),
       *        c_L = Gamma(2/3)/9^(1/3) = 0.651.
       * @param shear g, the cycle mean of the wall shear rate (1/s).
       * @param xi Diameter of the ostium (m).
       */
      Real filmThickness(Real shear, Real xi) const
      {
        const Real cL = std::tgamma(Real(2) / 3) / std::cbrt(Real(9));
        const Real leveque = shear > 0 ? cL * std::cbrt(shear / (diffusivityXa * xi)) : Real(0);
        return 1 / (leveque + std::sqrt(xaDecay / diffusivityXa));
      }
  };

  /**
   * @brief E = E_gamma E_tau of section 04, the endothelial activation by
   *        low shear and old blood,
   *            E = 1/(1 + (TAWSS/tau_a)^n) . tau_R/(tau_R + K_tau).
   * @param tawss TAWSS of the simulated rhythm (Pa). @param tauA tau_a (Pa).
   * @param n Exponent (2). @param tauR Residence time (s).
   * @param kTau K_tau (s).
   */
  inline Real endothelialActivation(Real tawss, Real tauA, Real n, Real tauR, Real kTau)
  {
    const Real tr = tauR > 0 ? tauR : Real(0);
    return 1 / (1 + std::pow(tawss / tauA, n)) * tr / (tr + kTau);
  }

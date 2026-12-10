  // PTAGX-c, version 2.2 of the formulation: the constants, the reaction step
  // of a vertex, the step of the wall film and the laws that set up the wall.
  // Included verbatim by AtriumThrombosis.cpp and by the CPU tests, which
  // define Real, KOKKOS_INLINE_FUNCTION and Kokkos::sqrt before including it.

  /**
   * @brief Constants of PTAGX-c and its reaction step, usable in device
   *        kernels. Equation numbers are those of the formulation, v2.2.
   */
  struct Chemistry
  {
      /// P_ref of eq. (9): normal plasma prothrombin, a fixed constant. It is
      /// not the P_0 of the patient: with P_ref = P_0 the factor P/P_ref would
      /// not see a lower P_0 and warfarin would cancel itself at t = 0.
      static constexpr Real prothrombinRef = 1.4e-3;

      Real prothrombin0 = 1.4e-3;   ///< P_0 (mol/m^3) before warfarin.
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0 (2.5 g/L; 4 g/L = 11.76e-3)
      Real amplification = 0.035;   ///< k_a (1/s); see setGain().
      Real amplificationHalf = 1e-5;///< K_T (mol/m^3), shared by (9) and (10).
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real xaRate = 10.0;           ///< kappa (1/s), assembled prothrombinase.
      Real xaFloor = 0.1;           ///< eps of theta_X.
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s); see setGain().
      Real diffusivity = 4.6e-11;   ///< D = D_P = D_T = D_A (m^2/s), eq. (2).
      Real diffusivityXa = 4.6e-11; ///< D_X (m^2/s)
      Real diffusivityFibrinogen = 4.6e-11; ///< D_G (m^2/s)
      Real thrombomodulinHalf = 1e-5; ///< K_TM (mol/m^3): governs chi and phi_APC.
      Real thrombomodulinFloor = 0.7; ///< beta of eq. (20), in [0.6, 0.8].
      bool proteinC = true;           ///< phi_APC; false freezes phi_APC = 1.
      Real thrombinOccupancy = 0.0;   ///< c_IIa/Ki_IIa (dabigatran).
      Real xaOccupancy = 0.0;         ///< c_Xa/Ki_Xa (apixaban, rivaroxaban).
      Real heparinIIa = 0.0;          ///< alpha_H^IIa, multiplies k_on.
      Real heparinXa = 0.0;           ///< alpha_H^Xa, multiplies k_dX.
      Real warfarin = 0.0;            ///< w in [0, 1).
      Real burst = 1e-4;              ///< 100 nM: "it has ignited".

      /**
       * @brief Places the autocatalysis on the iso-dynamic axis of eq. (28),
       *            k_a + g (1 - eps) = gain,   g = kappa k_XI/k_dX,
       *        with the share f on the Xa route: k_a = (1 - f) gain and
       *        k_XI = f gain k_dX/((1 - eps) kappa). f = 0 is pure k_a.
       */
      void setGain(Real gain, Real f)
      {
        amplification = (1 - f) * gain;
        xiRate = f * gain * xaDecay / ((1 - xaFloor) * xaRate);
      }

      /// @return P_0 of the patient, (1 - w) P_0 by eq. (17): the plasma that
      ///         fills the atrium and enters by the veins.
      KOKKOS_INLINE_FUNCTION Real plasmaProthrombin() const
      {
        return (1 - warfarin) * prothrombin0;
      }

      /// @return f_TM(E) = 1 - beta E of eq. (20).
      KOKKOS_INLINE_FUNCTION Real available(Real E) const
      {
        const Real f = 1 - thrombomodulinFloor * E;
        return f > 0 ? f : Real(0);
      }

      /// @return chi(T_w) of eq. (21), the fraction of the wall thrombin whose
      ///         exosite I thrombomodulin holds. A partition, not a sink.
      KOKKOS_INLINE_FUNCTION Real sequestered(Real E, Real Tw) const
      {
        const Real T = Tw > 0 ? Tw : Real(0);
        return available(E) * thrombomodulinHalf / (thrombomodulinHalf + T);
      }

      /// @return phi_APC(T_w) of eq. (22), in [1/(1 + (1 - w) f_TM), 1].
      KOKKOS_INLINE_FUNCTION Real proteinCBrake(Real E, Real Tw) const
      {
        if (!proteinC)
          return 1;
        const Real T = Tw > 0 ? Tw : Real(0);
        return 1 / (1 + (1 - warfarin) * available(E) * T / (thrombomodulinHalf + T));
      }

      /// @return Threshold of the bistable volume loop with k_a alone, T_th
      ///         (mol/m^3), or a negative number when it is subcritical.
      Real ignitionThreshold() const
      {
        const Real lambda = inhibition * antithrombin0;
        if (amplification <= lambda)
          return -1;
        return lambda * amplificationHalf / (amplification - lambda);
      }

      /**
       * @brief One reaction step of eqs. (3)-(16) at a vertex, modified
       *        Patankar-Euler: positive for any dt, exact for G + F, and the
       *        closure (8) holds because the inhibition takes T and A one for
       *        one.
       * @param c P, T, G, X on input, updated on output.
       * @param fibrin F, updated. @param dt Time step (s).
       * @param source s_X (mol m^-3 s^-1).
       * @param chi Thrombin held by thrombomodulin, eq. (21); 0 off the wall.
       * @param phiAPC Brake on k_a, theta_X and k_XI, eq. (23); 1 off the wall.
       * @param xaDone c[3] is already the Xa of the end of the step (the film
       *        solves it with its exchange).
       */
      KOKKOS_INLINE_FUNCTION void react(
        Real c[4], Real& fibrin, Real dt, Real source,
        Real chi = 0, Real phiAPC = 1, bool xaDone = false) const
      {
        const Real P = c[0] > 0 ? c[0] : Real(0);
        const Real T = c[1] > 0 ? c[1] : Real(0);
        const Real G = c[2] > 0 ? c[2] : Real(0);
        const Real X = c[3] > 0 ? c[3] : Real(0);
        const Real F = fibrin > 0 ? fibrin : Real(0);
        // A by the closure (8), with the P_0 of the patient.
        const Real A0 = antithrombin0 - plasmaProthrombin() + P + T;
        const Real A = A0 > 0 ? A0 : Real(0);
        // Free enzyme, eqs. (13)-(15): T_d is seen by antithrombin, T_free by
        // the procoagulant reactions.
        const Real Td = T / (1 + thrombinOccupancy);
        const Real Tf = (1 - chi) * Td;
        const Real decayX = xaDecay * (1 + heparinXa);
        const Real kxi = xiRate * phiAPC * (1 - warfarin);
        // Xa, eq. (5).
        const Real Xn = xaDone ? X : (X + dt * (source + kxi * Tf)) / (1 + dt * decayX);
        const Real Xf = Xn / (1 + xaOccupancy);
        // Prothrombin activation, eqs. (9)-(10), braked by phi_APC (23).
        const Real thetaX = (xaFloor + (1 - xaFloor) * Tf / (amplificationHalf + Tf)) * phiAPC;
        const Real rate =
          amplification * phiAPC * Tf * Tf / ((amplificationHalf + Tf) * prothrombinRef) +
          xaRate * Xf * thetaX / prothrombinRef;
        const Real Pn = P / (1 + dt * rate);
        const Real dP = P - Pn;
        // Inhibition (11) on the free active site: the quadratic in the
        // amount inhibited, solved exactly.
        const Real a = dt * inhibition * (1 + heparinIIa) / (1 + thrombinOccupancy);
        const Real b = 1 + a * (A + T + dP);
        const Real q = a * A * (T + dP);
        const Real disc = b * b - 4 * a * q;
        const Real dI = 2 * q / (b + ::Kokkos::sqrt(disc > 0 ? disc : Real(0)));
        const Real Tn = T + dP - dI;
        // Fibrin (12) from the free thrombin of the end of the step.
        const Real Tnf = (1 - chi) * Tn / (1 + thrombinOccupancy);
        const Real Gn = G / (1 + dt * conversion * Tnf / (conversionHalf + G));
        c[0] = Pn;
        c[1] = Tn > 0 ? Tn : Real(0);
        c[2] = Gn;
        c[3] = Xn;
        fibrin = F + (G - Gn);
      }

      /**
       * @brief One step of the wall film at a vertex of the wall, eq. (24),
       *          delta dc_w/dt = J + delta R(c_w) - (2 D_c/delta)(c_w - c_int),
       *        with J_X = j_X E. The exchange first, implicit in c_w against
       *        c_int (the fluid is lagged); X with its dose, decay and
       *        exchange in one implicit step, so that the steady film does
       *        not depend on dt; then the reaction step with chi and phi_APC
       *        read from the wall thrombin at the start of the step.
       * @param f P, T, G, X and F of the film, updated.
       * @param cInt P, T, G, X of the fluid off the wall (volume mean).
       * @param delta Thickness of the film (m). @param E Activation, eq. (18).
       * @param flux j_X (mol m^-2 s^-1).
       * @param out Moles per unit area that went into the fluid, for P, T,
       *        G, X (negative: taken from it).
       */
      KOKKOS_INLINE_FUNCTION void film(Real f[5], const Real cInt[4], Real dt,
        Real delta, Real E, Real flux, Real out[4]) const
      {
        const Real scale = 2 * dt / (delta * delta);
        const Real r[3] = {scale * diffusivity, scale * diffusivity,
          scale * diffusivityFibrinogen};
        const Real rX = scale * diffusivityXa;
        Real c[4];
        for (int k = 0; k < 3; ++k)
        {
          c[k] = (f[k] + r[k] * cInt[k]) / (1 + r[k]);
          out[k] = delta * (f[k] - c[k]);
        }
        const Real T = f[1] > 0 ? f[1] : Real(0);
        const Real X = f[3] > 0 ? f[3] : Real(0);
        const Real chi = sequestered(E, T);
        const Real phi = proteinCBrake(E, T);
        const Real kxi = xiRate * phi * (1 - warfarin);
        const Real Tf = (1 - chi) * T / (1 + thrombinOccupancy);
        c[3] = (X + rX * cInt[3] + dt * (flux * E / delta + kxi * Tf)) /
          (1 + rX + dt * xaDecay * (1 + heparinXa));
        out[3] = delta * rX * (c[3] - cInt[3]);
        Real F = f[4];
        react(c, F, dt, 0, chi, phi, true);
        for (int k = 0; k < 4; ++k)
          f[k] = c[k];
        f[4] = F;
      }

      /**
       * @brief delta_c of eq. (19), the harmonic sum of the Leveque film and
       *        the reach of Xa,
       *            1/delta_c = 0.538 (gamma_w/(D xi))^(1/3) + sqrt(k_dX/D_X).
       * @param shear gamma_w, the cycle mean of the wall shear rate (1/s).
       * @param xi Diameter of the ostium (m).
       */
      Real filmThickness(Real shear, Real xi) const
      {
        const Real leveque = shear > 0 ? 0.538 * std::cbrt(shear / (diffusivity * xi)) : Real(0);
        return 1 / (leveque + std::sqrt(xaDecay / diffusivityXa));
      }
  };

  /**
   * @brief E of eq. (18), the endothelial activation by low shear and old
   *        blood,
   *            E = 1/(1 + (TAWSS/tau_a)^n) . tau_R/(tau_R + K_tau).
   * @param tawss TAWSS of the simulated rhythm (Pa). @param tauA tau_a (Pa).
   * @param n Exponent (2 in v2.2). @param tauR Residence time (s).
   * @param kTau K_tau (s).
   */
  inline Real endothelialActivation(Real tawss, Real tauA, Real n, Real tauR, Real kTau)
  {
    const Real tr = tauR > 0 ? tauR : Real(0);
    return 1 / (1 + std::pow(tawss / tauA, n)) * tr / (tr + kTau);
  }

  struct Chemistry
  {
      Real prothrombin0 = 1.4e-3;   ///< P_0 (mol/m^3)
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0 (2.5 g/L; 4 g/L = 11.76e-3)
      Real prothrombinRef = 1.4e-3; ///< P_ref
      Real amplification = 0.035;   ///< k_a (1/s), fitted on Thrombodynamics
      Real amplificationHalf = 1e-5;///< K_T (mol/m^3) = 10 nM; K_A of version 1
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real xaRate = 10.0;           ///< kappa (1/s), assembled prothrombinase
      Real xaFloor = 0.1;           ///< eps of theta_X, fitted on the thrombogram
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s) of the lumped FXI loop
      Real diffusivity = 4.6e-11;   ///< D_P (m^2/s)
      Real burst = 1e-4;            ///< 100 nM: "it has ignited"

      // ---- Version 2.1 of the formulation. --------------------------------
      // Every member below is inert at its default, and with @p v21 false the
      // reaction step reproduces version 1 bit for bit: the factors that carry
      // the new physics are exactly 1 or exactly 0 there, and multiplying or
      // dividing by exactly 1 is exact in IEEE 754. test_chem checks it.

      /// @brief Thrombomodulin as the saturable reversible partition chi(T_w)
      ///        of eq. (20) instead of the linear sink R_TM of version 1, the
      ///        activated protein C brake of eq. (21), the free-enzyme
      ///        pharmacology of eqs. (13)-(15) and D_X on the Xa.
      bool v21 = false;
      Real thrombinOccupancy = 0.0;   ///< c_IIa/Ki_IIa (dabigatran).
      Real xaOccupancy = 0.0;         ///< c_Xa/Ki_Xa (apixaban, rivaroxaban).
      Real heparinIIa = 0.0;          ///< alpha_H^IIa, multiplies k_on.
      Real heparinXa = 0.0;           ///< alpha_H^Xa, multiplies k_dX.
      Real warfarin = 0.0;            ///< w in [0, 1).
      Real thrombomodulinHalf = 1e-5; ///< K_TM (mol/m^3): governs chi and phi_APC.
      Real thrombomodulinFloor = 1.0; ///< beta of eq. (20); 1 is version 2.1.
      bool proteinC = true;           ///< phi_APC; false freezes phi_APC = 1.
      Real diffusivityXa = -1.0;      ///< D_X (m^2/s); < 0 takes D_P.

      /// @return D_X: the diffusivity of the Xa, in the reach of eq. (19) and
      ///         in the film exchange. Exactly D_P when it is not given, so
      ///         that the expression is unchanged in version 1.
      KOKKOS_INLINE_FUNCTION Real xaDiffusivity() const
      {
        return diffusivityXa > 0 ? diffusivityXa : diffusivity;
      }

      /**
       * @brief f_TM(E) = 1 - beta E of eq. (20): how much thrombomodulin the
       *        surface still carries. A fibrillating endocardium downregulates
       *        it but does not shed it, so beta < 1 leaves 1 - beta of basal
       *        protection even where E = 1.
       * @details beta = 1 gives the 1 - E of version 2.1, which is what a
       *        surface with no endothelium at all would have, and is why the
       *        appendage used to behave like bare acrylic: with E saturated at
       *        1 over the whole pouch, chi and phi_APC both vanished there and
       *        the two wall modules could only act in the thin band where E
       *        was intermediate. The floor is what makes them act where the
       *        dose is.
       */
      KOKKOS_INLINE_FUNCTION Real available(Real E) const
      {
        const Real f = 1 - thrombomodulinFloor * E;
        return f > 0 ? f : Real(0);
      }

      /**
       * @brief chi(T_w) of eq. (21): the fraction of the wall thrombin whose
       *        exosite I thrombomodulin has taken, so that it no longer
       *        recognises fibrinogen or FV/FVIII. It is a partition, not a
       *        sink: the mass stays, only the activity goes, which is what
       *        makes the closure A = A_0 - P_0 + P + T exact in the film.
       * @param E Activation of the vertex. @param Tw Wall thrombin.
       * @return chi in (0, f_TM]; zero off the wall and zero in version 1.
       */
      KOKKOS_INLINE_FUNCTION Real sequestered(Real E, Real Tw) const
      {
        if (!v21)
          return 0;
        const Real T = Tw > 0 ? Tw : Real(0);
        return available(E) * thrombomodulinHalf / (thrombomodulinHalf + T);
      }

      /**
       * @brief phi_APC(T_w) of eq. (22). Activated protein C is made only
       *        through the thrombin-thrombomodulin complex, so the brake is
       *        tied to the same K_TM and saturates with it, at
       *        1/(1 + (1 - w) f_TM).
       * @return One off the wall, in version 1, and with proteinC false.
       */
      KOKKOS_INLINE_FUNCTION Real proteinCBrake(Real E, Real Tw) const
      {
        if (!v21 || !proteinC)
          return 1;
        const Real T = Tw > 0 ? Tw : Real(0);
        return 1 / (1 + (1 - warfarin) * available(E) * T / (thrombomodulinHalf + T));
      }

      /// @return Threshold of the bistable volume loop, T_th (mol/m^3), or a
      ///         negative number when the loop is subcritical (no ignition).
      Real ignitionThreshold() const
      {
        const Real lambda = inhibition * antithrombin0;
        if (amplification <= lambda)
          return -1;
        return lambda * amplificationHalf / (amplification - lambda);
      }

      /**
       * @brief One reaction step at a vertex, modified Patankar-Euler: positive
       *        for any dt, and exactly conservative for G + F.
       * @param c Concentrations P, T, G, X on input, updated on output.
       * @param fibrin Fibrin, updated. @param dt Time step.
       * @param source s_X of the layer (mol m^-3 s^-1).
       * @param sink (k_TM/delta) q of the layer (1/s). Version 1 only: in
       *        version 2.1 thrombomodulin is @p chi and this is zero.
       * @param chi Fraction of T sequestered by thrombomodulin, eq. (20).
       * @param phiAPC Protein C brake on k_a, theta_X and k_XI, eq. (22).
       * @param xaDone c[3] is already the Xa of the end of the step (the film
       *        solves it together with its exchange).
       */
      KOKKOS_INLINE_FUNCTION void react(
        Real c[4], Real& fibrin, Real dt, Real source, Real sink,
        Real chi = 0, Real phiAPC = 1, bool xaDone = false) const
      {
        const Real P = c[0] > 0 ? c[0] : Real(0);
        const Real T = c[1] > 0 ? c[1] : Real(0);
        const Real G = c[2] > 0 ? c[2] : Real(0);
        const Real X = c[3] > 0 ? c[3] : Real(0);
        const Real F = fibrin > 0 ? fibrin : Real(0);
        // A by the closure; >= A_0 - P_0 >= 0.
        const Real A0 = antithrombin0 - prothrombin0 + P + T;
        const Real A = A0 > 0 ? A0 : Real(0);
        // Free enzyme, eqs. (13)-(15). T_d is what antithrombin still sees;
        // T_libre is what the procoagulant reactions see.
        const Real Td = T / (1 + thrombinOccupancy);
        const Real Tf = (1 - chi) * Td;
        const Real decayX = xaDecay * (1 + heparinXa);
        const Real kxi = xiRate * phiAPC * (1 - warfarin);
        // Xa: the layer emits, the plasma inhibits, the FXI loop feeds back.
        const Real Xn = xaDone ? X : (X + dt * (source + kxi * Tf)) / (1 + dt * decayX);
        const Real Xf = Xn / (1 + xaOccupancy);
        // Prothrombin: the two routes, with the Va cofactor on the Xa route.
        const Real thetaX = (xaFloor + (1 - xaFloor) * Tf / (amplificationHalf + Tf)) * phiAPC;
        const Real rate =
          amplification * phiAPC * Tf * Tf / ((amplificationHalf + Tf) * prothrombinRef) +
          xaRate * Xf * thetaX / prothrombinRef;
        const Real Pn = P / (1 + dt * rate);
        const Real dP = P - Pn;
        // Antithrombin attacks the free active site: the quadratic of
        // k_on (1 + alpha_H) A T_d solved exactly.
        const Real a = dt * inhibition * (1 + heparinIIa) / (1 + thrombinOccupancy);
        const Real b = 1 + a * (A + T + dP);
        const Real q = a * A * (T + dP);
        const Real disc = b * b - 4 * a * q;
        const Real dI = 2 * q / (b + ::Kokkos::sqrt(disc > 0 ? disc : Real(0)));
        Real Tn = T + dP - dI;
        // Thrombomodulin of version 1: a sink on T alone. Zero in v2.1.
        if (sink > 0)
          Tn /= (1 + dt * sink);
        // Fibrin is cleaved by the free thrombin, eq. (12).
        const Real Tnf = (1 - chi) * Tn / (1 + thrombinOccupancy);
        const Real Gn = G / (1 + dt * conversion * Tnf / (conversionHalf + G));
        c[0] = Pn;
        c[1] = Tn > 0 ? Tn : Real(0);
        c[2] = Gn;
        c[3] = Xn;
        fibrin = F + (G - Gn);
      }

      /**
       * @brief One step of the wall film at a vertex of the wall, eq. (23),
       *          delta dc_w/dt = J + delta R(c_w) - (2 D_c/delta)(c_w - c_int),
       *        with version 1 keeping its - k_TM (1 - E) T_w.
       *        The exchange first, implicit in c_w against c_int (the fluid
       *        is lagged), then the reaction step of the volume with the dose
       *        j_X E/delta. What the exchange takes from the film is exactly
       *        what @p out gives to the fluid.
       * @param f P, T, G, X and F of the film, updated.
       * @param cInt P, T, G, X of the fluid off the wall (volume mean).
       * @param delta Thickness of the film (m). @param E Activation.
       * @param flux j_X. @param tm k_TM (version 1 only).
       * @param out Moles per unit area of the wall that went into the fluid,
       *        for P, T, G, X (negative: taken from it).
       */
      KOKKOS_INLINE_FUNCTION void film(Real f[5], const Real cInt[4], Real dt,
        Real delta, Real E, Real flux, Real tm, Real out[4]) const
      {
        const Real r = 2 * diffusivity * dt / (delta * delta);
        const Real rX = 2 * xaDiffusivity() * dt / (delta * delta);
        Real c[4];
        for (int k = 0; k < 3; ++k)
        {
          c[k] = (f[k] + r * cInt[k]) / (1 + r);
          out[k] = delta * (f[k] - c[k]);
        }
        // Xa is linear: its dose, decay and exchange in one implicit step, so
        // that the steady film does not depend on dt. It carries D_X.
        const Real T = f[1] > 0 ? f[1] : Real(0);
        const Real X = f[3] > 0 ? f[3] : Real(0);
        // Thrombomodulin and protein C are read from the wall thrombin at the
        // start of the step, so that the film stays a single implicit solve.
        const Real chi = sequestered(E, T);
        const Real phi = proteinCBrake(E, T);
        const Real kxi = xiRate * phi * (1 - warfarin);
        const Real Tf = (1 - chi) * T / (1 + thrombinOccupancy);
        c[3] = (X + rX * cInt[3] + dt * (flux * E / delta + kxi * Tf)) /
          (1 + rX + dt * xaDecay * (1 + heparinXa));
        out[3] = delta * rX * (c[3] - cInt[3]);
        Real F = f[4];
        react(c, F, dt, 0, v21 ? Real(0) : tm * (1 - E) / delta, chi, phi, true);
        for (int k = 0; k < 4; ++k)
          f[k] = c[k];
        f[4] = F;
      }
  };

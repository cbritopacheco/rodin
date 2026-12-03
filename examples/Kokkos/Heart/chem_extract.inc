  /**
   * @brief Constants of PTAGX-c and its reaction step, usable in device
   *        kernels. The values are those of LeftAtrium2DPTAGX.
   */
  struct Chemistry
  {
      Real prothrombin0 = 1.4e-3;   ///< P_0 (mol/m^3)
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0 (2.5 g/L; 4 g/L = 11.76e-3)
      Real prothrombinRef = 1.4e-3; ///< P_ref
      Real amplification = 0.035;   ///< k_a (1/s), fitted on Thrombodynamics
      Real amplificationHalf = 1e-5;///< K_A (mol/m^3) = 10 nM
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real xaRate = 10.0;           ///< kappa (1/s), assembled prothrombinase
      Real xaFloor = 0.1;           ///< eps of theta_X, fitted on the thrombogram
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s) of the lumped FXI loop
      Real diffusivity = 4.6e-11;   ///< D_P (m^2/s)
      Real burst = 1e-4;            ///< 100 nM: "it has ignited"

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
       * @param sink (k_TM/delta) q of the layer (1/s).
       * @param xaDone c[3] is already the Xa of the end of the step (the film
       *        solves it together with its exchange).
       */
      KOKKOS_INLINE_FUNCTION void react(
        Real c[4], Real& fibrin, Real dt, Real source, Real sink, bool xaDone = false) const
      {
        const Real P = c[0] > 0 ? c[0] : Real(0);
        const Real T = c[1] > 0 ? c[1] : Real(0);
        const Real G = c[2] > 0 ? c[2] : Real(0);
        const Real X = c[3] > 0 ? c[3] : Real(0);
        const Real F = fibrin > 0 ? fibrin : Real(0);
        // A by the closure; >= A_0 - P_0 >= 0.
        const Real A0 = antithrombin0 - prothrombin0 + P + T;
        const Real A = A0 > 0 ? A0 : Real(0);
        // Xa: the layer emits, the plasma inhibits, the FXI loop feeds back.
        const Real Xn = xaDone ? X : (X + dt * (source + xiRate * T)) / (1 + dt * xaDecay);
        // Prothrombin: the two routes, with the Va cofactor on the Xa route.
        const Real thetaX = xaFloor + (1 - xaFloor) * T / (amplificationHalf + T);
        const Real rate = amplification * T * T / ((amplificationHalf + T) * prothrombinRef) +
          xaRate * Xn * thetaX / prothrombinRef;
        const Real Pn = P / (1 + dt * rate);
        const Real dP = P - Pn;
        // Antithrombin: the quadratic of k_on A T solved exactly.
        const Real a = dt * inhibition;
        const Real b = 1 + a * (A + T + dP);
        const Real q = a * A * (T + dP);
        const Real disc = b * b - 4 * a * q;
        const Real dI = 2 * q / (b + ::Kokkos::sqrt(disc > 0 ? disc : Real(0)));
        Real Tn = T + dP - dI;
        // Thrombomodulin of the intact endocardium: a sink on T alone.
        if (sink > 0)
          Tn /= (1 + dt * sink);
        const Real Gn = G / (1 + dt * conversion * Tn / (conversionHalf + G));
        c[0] = Pn;
        c[1] = Tn > 0 ? Tn : Real(0);
        c[2] = Gn;
        c[3] = Xn;
        fibrin = F + (G - Gn);
      }

      /**
       * @brief One step of the wall film at a vertex of the wall,
       *          delta dc_w/dt = J + delta R(c_w) - k_TM (1 - E) T_w
       *                          - (2 D/delta)(c_w - c_int).
       *        The exchange first, implicit in c_w against c_int (the fluid
       *        is lagged), then the reaction step of the volume with the dose
       *        j_X E/delta and the thrombomodulin k_TM (1 - E)/delta of the
       *        film. What the exchange takes from the film is exactly what
       *        @p out gives to the fluid.
       * @param f P, T, G, X and F of the film, updated.
       * @param cInt P, T, G, X of the fluid off the wall (volume mean).
       * @param delta Thickness of the film (m). @param E Activation.
       * @param flux j_X. @param tm k_TM.
       * @param out Moles per unit area of the wall that went into the fluid,
       *        for P, T, G, X (negative: taken from it).
       */
      KOKKOS_INLINE_FUNCTION void film(Real f[5], const Real cInt[4], Real dt,
        Real delta, Real E, Real flux, Real tm, Real out[4]) const
      {
        const Real r = 2 * diffusivity * dt / (delta * delta);
        Real c[4];
        for (int k = 0; k < 3; ++k)
        {
          c[k] = (f[k] + r * cInt[k]) / (1 + r);
          out[k] = delta * (f[k] - c[k]);
        }
        // Xa is linear: its dose, decay and exchange in one implicit step, so
        // that the steady film does not depend on dt.
        const Real T = f[1] > 0 ? f[1] : Real(0);
        const Real X = f[3] > 0 ? f[3] : Real(0);
        c[3] = (X + r * cInt[3] + dt * (flux * E / delta + xiRate * T)) /
          (1 + r + dt * xaDecay);
        out[3] = delta * r * (c[3] - cInt[3]);
        Real F = f[4];
        react(c, F, dt, 0, tm * (1 - E) / delta, true);
        for (int k = 0; k < 4; ++k)
          f[k] = c[k];
        f[4] = F;
      }
  };

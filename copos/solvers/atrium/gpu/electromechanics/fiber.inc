  // Active stress along the fibres of the wall on the device: the law of
  // Rodin::Solid::ActiveFiberLaw, which the CPU model of the electromechanical atrium
  // uses (Rodin::Solid::ActiveContraction), with its three internal variables solved
  // in the triangle in place of being unknowns of the global system.
  // Included verbatim by AtriumElectromechanics.cpp and by test_electromechanics.cpp,
  // which define Real, KOKKOS_INLINE_FUNCTION and the functions of Kokkos.

  /**
   * @brief Cross-bridges in series with an elastic element. SI units.
   *
   * The extension c of the contractile part, the square root gamma of the stiffness of
   * the cross-bridges and beta, their stress over gamma, advance a step dt with the
   * drive u (1/s) and the strain e of the fibre, by backward Euler for gamma and beta:
   *   gamma^2 = (gamma_n^2 + dt n0 k0 u+) / (1 + dt |u| + alpha |c - c_n|),
   *   beta [1 + dt n0 k0 u+/(2 gamma^2) + dt |u|/2 + alpha |c - c_n|/2]
   *     = beta_n + gamma (c - c_n) + dt n0 sigma0 u+ / gamma,
   *   (1 + 2 cm)^3 [gamma beta + mu (c - c_n)/dt] = E (em - cm) (1 + 2 em),
   * with cm and em the means of the two ends of the step and n0(c_n) the relation
   * between length and tension. The stress is E (em - cm) / (1 + 2 cm)^2.
   */
  struct ActiveFiber
  {
      Real stiffness = 5e4;            ///< E (Pa), of the element in series.
      Real damping = 1e2;              ///< mu (Pa s), of the contractile part.
      Real crossBridgeStiffness = 1e5; ///< k0 (Pa)
      Real contractility = 12e6;       ///< sigma0 (Pa)
      Real destruction = 3;            ///< alpha

      /// Smallest gamma^2 (Pa), that of ActiveFiberLaw in its units.
      static constexpr Real leastStiffness = 1e-16;
      static constexpr int maxIterations = 60;

      /// @brief Internal variables of a triangle.
      struct State
      {
          Real extension = 0, gamma = 0, beta = 0;
      };

      /// @brief Stress of a step and its derivative with the strain em, the internal
      ///        variables following.
      struct Response
      {
          Real stress = 0;
          Real tangent = 0;
          bool converged = true;
      };

      /// @brief Relation between length and tension, by the extension.
      KOKKOS_INLINE_FUNCTION static Real starling(Real c)
      {
        constexpr int points = 6;
        constexpr Real x[points] = {-0.4, 0.3, 0.73, 1, 1.3, 2.4};
        constexpr Real y[points] = {0, 0.38, 0.74, 1, 1, 0};
        if (c <= x[0] || c >= x[points - 1])
          return 0;
        int k = 0;
        while (c > x[k + 1])
          ++k;
        return y[k] + (y[k + 1] - y[k]) * (c - x[k]) / (x[k + 1] - x[k]);
      }

      /// @brief Equation of the extension and what it is made of, at one extension.
      struct Evaluation
      {
          Real gamma, beta;
          Real residual, slope; ///< And its derivative with c, gamma and beta following.
      };

      KOKKOS_INLINE_FUNCTION Evaluation evaluate(
        Real dt, const State& old, Real c, Real em, Real drive) const
      {
        const Real rate = drive < 0 ? -drive : drive;
        const Real source = drive > 0 ? dt * starling(old.extension) * drive : Real(0);
        const Real delta = c - old.extension;
        const Real sign = delta > 0 ? Real(1) : (delta < 0 ? Real(-1) : Real(0));
        const Real broken = destruction * sign * delta;
        const Real numerator = old.gamma * old.gamma + source * crossBridgeStiffness;
        const Real denominator = 1 + dt * rate + broken;
        Real squared = numerator / denominator;
        Real dSquared = -squared * destruction * sign / denominator;
        if (squared <= leastStiffness)
        {
          squared = leastStiffness;
          dSquared = 0;
        }
        Evaluation out;
        out.gamma = ::Kokkos::sqrt(squared);
        const Real dGamma = dSquared / (2 * out.gamma);
        const Real pull = source * crossBridgeStiffness / (2 * squared);
        const Real bottom = 1 + pull + dt * rate / 2 + broken / 2;
        const Real dBottom = -pull * dSquared / squared + destruction * sign / 2;
        const Real push = source * contractility / out.gamma;
        out.beta = (old.beta + out.gamma * delta + push) / bottom;
        const Real dBeta =
          (dGamma * delta + out.gamma - push * dGamma / out.gamma - out.beta * dBottom) / bottom;
        const Real d = 1 + c + old.extension;
        const Real branch = out.gamma * out.beta + damping * delta / dt;
        const Real dBranch = dGamma * out.beta + out.gamma * dBeta + damping / dt;
        const Real cm = (c + old.extension) / 2;
        out.residual = d * d * d * branch - stiffness * (em - cm) * (1 + 2 * em);
        out.slope =
          3 * d * d * branch + d * d * d * dBranch + stiffness * (1 + 2 * em) / 2;
        return out;
      }

      /**
       * @brief Solves the internal variables of a step and evaluates the stress.
       *
       * Newton's method on the equation of the extension, kept inside the interval
       * where the equation changes sign.
       * @param dt Step. @param old Variables at its start.
       * @param em Mean strain of the fibre in the step. @param drive u at its end.
       * @param[out] next Variables at its end.
       */
      KOKKOS_INLINE_FUNCTION Response respond(
        Real dt, const State& old, Real em, Real drive, State& next) const
      {
        // Below, the stretch of the contractile part would not be positive. Above, the
        // element in series would be compressed and the contractile part in tension.
        Real low = -1 - old.extension, high = 0;
        Real c = old.extension;
        Evaluation at = evaluate(dt, old, c, em, drive);
        bool bounded = false;
        Response out;
        out.converged = false;
        const Real scale = stiffness * (1 + 2 * em);
        for (int k = 0; k < maxIterations; ++k)
        {
          if (at.residual > 0)
          {
            high = c;
            bounded = true;
          }
          else
            low = c;
          const Real size = at.residual < 0 ? -at.residual : at.residual;
          if (size <= Real(1e-13) * scale)
          {
            out.converged = true;
            break;
          }
          Real trial = c - at.residual / at.slope;
          if (!(at.slope > 0) || trial <= low || (bounded && trial >= high))
            trial = bounded ? (low + high) / 2 : c + 1;
          if (trial == c)
          {
            out.converged = true;
            break;
          }
          c = trial;
          at = evaluate(dt, old, c, em, drive);
        }
        next.extension = c;
        next.gamma = at.gamma;
        next.beta = at.beta;
        const Real cm = (c + old.extension) / 2;
        const Real d = 1 + 2 * cm;
        out.stress = stiffness * (em - cm) / (d * d);
        // dc/dem from the equation of the extension, and dcm = dc/2.
        const Real follow = stiffness * (1 + 4 * em - 2 * cm) / at.slope;
        out.tangent = stiffness / (d * d)
          + stiffness * (2 * cm - 4 * em - 1) / (d * d * d) * follow / 2;
        return out;
      }
  };

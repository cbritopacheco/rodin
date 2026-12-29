  // The blood around the wall, on the host: the pulmonary veins, the mitral valve and
  // the lumped ventricle, with the balance of the cavity of examples/Heart/atriumShell.
  // Included verbatim by AtriumElectromechanics.cpp, after atrium/ventricle.inc.

  /// A millimetre of mercury in pascal and a millilitre in cubic metres.
  constexpr Real mmHg = 133.322387415;
  constexpr Real millilitre = 1e-6;

  /// @brief Pressure of the pulmonary veins, periodic, and their resistance.
  struct Veins
  {
      Real base = 8;           ///< mmHg
      Real aAmplitude = 2;     ///< Of the wave of the atrial contraction (mmHg).
      Real aTime = 0.10;       ///< Its centre in the cycle (s)
      Real aWidth = 0.04;      ///< and its width (s).
      Real vAmplitude = 4;     ///< Of the wave of the ventricular systole (mmHg).
      Real vTime = 0.42;
      Real vWidth = 0.07;
      Real resistance = 0.015; ///< mmHg s/mL

      /// @return The pressure at a time (Pa).
      Real getPressure(Real time, Real period) const
      {
        const auto wave = [&](Real centre, Real width) {
          const Real distance = time - centre;
          const Real wrapped = distance - period * std::round(distance / period);
          return std::exp(-wrapped * wrapped / (2 * width * width));
        };
        return mmHg *
          (base + aAmplitude * wave(aTime, aWidth) + vAmplitude * wave(vTime, vWidth));
      }
  };

  /**
   * @brief Balance of the blood of the cavity, incompressible and at one pressure P:
   *
   *   (V^{n+1} - V^n)/dt = G (p_veins - P) - K (P - p_v),
   *
   * K being the conductance of the open mitral valve if P >= p_v and its leakage
   * otherwise. The outflow grows with P, so there is one solution, in closed form. The
   * ventricle advances before the wall with the pressure of the last step.
   */
  class CavityBalance
  {
    public:
      /// @brief Flows at a pressure of the cavity (m^3/s).
      struct Flows
      {
        Real venous;
        Real mitral;
        bool open;
      };

      /// @param veins Pressure and resistance of the veins. @param period Of the heart.
      CavityBalance(const Veins& veins, Real period)
        : m_veins(veins),
          m_period(period),
          m_pressure(std::make_shared<Real>(0)),
          m_input(ventricleInput(period, [p = m_pressure](Real) { return *p; })),
          m_ventricle(m_input),
          m_conductance(millilitre / (mmHg * veins.resistance)),
          m_venous(veins.getPressure(0, period))
      {}

      CavityBalance(const CavityBalance&) = delete;
      CavityBalance& operator=(const CavityBalance&) = delete;

      /// @return Pressure at which the inflow equals the outflow at the start, with the
      ///         ventricle at its first pressure below the cavity.
      Real getRestPressure() const
      {
        return m_venous - m_input.Kat * ventricleOffset / m_conductance;
      }

      /// @brief Starts the ventricle. @param pressure First pressure of the cavity.
      void start(Real pressure)
      {
        *m_pressure = pressure;
        startVentricle(m_ventricle, m_input);
      }

      /// @brief Advances the ventricle and the veins. @param dt Step.
      void advance(Real dt)
      {
        if (!m_ventricle.step(dt).converged)
          throw std::runtime_error("The lumped ventricle did not converge.");
        m_venous = m_veins.getPressure(m_ventricle.getState().t, m_period);
      }

      /// @brief Solves the balance. @param rate dV/dt (m^3/s).
      /// @return The pressure, and its derivative with the rate in slope.
      CavityPressure solve(Real rate) const
      {
        const Real behind = getVentriclePressure();
        const auto with = [&](Real valve) {
          const Real sum = m_conductance + valve;
          return CavityPressure{
            (m_conductance * m_venous + valve * behind - rate) / sum, -1 / sum};
        };
        const CavityPressure open = with(m_input.Kat);
        return open.pressure >= behind ? open : with(m_input.Kp);
      }

      /// @brief Flows at a pressure of the cavity.
      Flows getFlows(Real pressure) const
      {
        const Real behind = getVentriclePressure();
        const bool open = pressure >= behind;
        return {m_conductance * (m_venous - pressure),
          (open ? m_input.Kat : m_input.Kp) * (pressure - behind), open};
      }

      /// @brief Keeps the pressure of a step for the ventricle.
      void accept(Real pressure)
      {
        *m_pressure = pressure;
      }

      Real getVenousPressure() const
      {
        return m_venous;
      }

      Real getVentriclePressure() const
      {
        return m_ventricle.getState().pv;
      }

      Real getAorticPressure() const
      {
        return m_ventricle.getState().par;
      }

    private:
      const Veins m_veins;
      const Real m_period;
      const std::shared_ptr<Real> m_pressure; ///< That the ventricle sees.
      Ventricle::Input m_input;
      Ventricle m_ventricle;
      const Real m_conductance; ///< Of the veins (m^3/(Pa s)).
      Real m_venous;
  };

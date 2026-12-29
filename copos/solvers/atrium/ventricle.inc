  // The lumped ventricle that closes the mitral plane of the left atrium,
  // Rodin::Heart::CCMLC2014, with the same parameters in all the drivers.
  // Included verbatim inside the anonymous namespace of the drivers, which
  // declare Real and the alias Ventricle.

  /// @brief Smooth step on [0, 1].
  Real smooth(Real s)
  {
    s = s < 0 ? 0 : (s > 1 ? 1 : s);
    return s * s * (3 - 2 * s);
  }

  /// Time of the cycle at which the ventricle starts to contract (s).
  constexpr Real activationOnset = 0.15;

  /// @brief Ventricular activation, periodic.
  Real activation(Real period, Real t)
  {
    constexpr Real rampStart = activationOnset, rampEnd = 0.21, plateauEnd = 0.36,
                   relaxEnd = 0.45, negativeEnd = 0.6, positive = 35, negative = -20;
    const Real tau = t - period * std::floor(t / period);
    if (tau < rampStart)
      return 0;
    if (tau < rampEnd)
      return positive * smooth((tau - rampStart) / (rampEnd - rampStart));
    if (tau < plateauEnd)
      return positive;
    if (tau < relaxEnd)
    {
      return positive +
        (negative - positive) * smooth((tau - plateauEnd) / (relaxEnd - plateauEnd));
    }
    if (tau < negativeEnd)
      return negative;
    return negative * (1 - smooth((tau - negativeEnd) / (period - negativeEnd)));
  }

  /**
   * @brief Parameters of the lumped ventricle.
   * @param period Cardiac period.
   * @param atrialPressure Atrial pressure that fills the ventricle, by time.
   * @param stiffness Factor on C0 and C2 of the passive law: the diastolic
   *        stiffness of the chamber.
   * @return Input of the ventricle.
   */
  Ventricle::Input ventricleInput(
    Real period, const std::function<Real(Real)>& atrialPressure, Real stiffness = 1)
  {
    Ventricle::Input input;
    input.rho = 1.0e3;
    input.R0 = 2.45e-2;
    input.d0 = 1.4e-2;
    input.Es = 3.0e6;
    input.mu = 70.0;
    input.eta = 70.0;
    input.alpha = 1.5;
    input.alphaR = 0.12;
    input.k0 = 1.0e5;
    input.sigma0 = 1.2e5;
    input.Rp = 5.0e7;
    input.Cp = 5.0e-9;
    input.Rd = 1.0e8;
    input.Cd = 5.0e-10;
    input.proximalRadius = 0.0125;
    input.proximalLength = 0.4;
    input.distalRadius = 0.00175;
    input.distalLength = 0.2;
    input.mu_0 = 0.301;
    input.mu_Inf = 0.0055;
    input.lambda = 16.152;
    input.n = 0.21;
    input.yasuda = 0.77;
    input.Kat = 1.0e-6;
    input.Kp = 5.0e-10;
    input.Kar = 2.0e-7;
    input.cavityCapacity = 5.0e-12;
    input.localTolerance = 1.0e-12;
    input.localMaxIterations = 50;
    input.localDamping = 1.0;
    input.absRegularization = 1.0e-14;
    input.pSv = [](Real) { return Real(1.0e3); };
    input.pAt = atrialPressure;
    input.u = [period](Real t) { return activation(period, t); };
    input.m0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec >= highEc)
        return high;
      if (ec <= lowEc)
        return low;
      const Real s = (ec - lowEc) / (highEc - lowEc);
      return (1 - s) * low + s * high;
    };
    input.dm0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec <= lowEc || ec >= highEc)
        return Real(0);
      return (high - low) / (highEc - lowEc);
    };
    using PassiveEnergy = std::decay_t<decltype(input.passiveEnergy)>;
    typename PassiveEnergy::Parameters hp;
    hp.C0 = 1.9e3 * stiffness;
    hp.C1 = 1.1e-1;
    hp.C2 = 1.9e3 * stiffness;
    hp.C3 = 1.1e-1;
    input.passiveEnergy = PassiveEnergy(hp);
    return input;
  }

  /// How far below the atrium the pressure of the ventricle starts (Pa).
  constexpr Real ventricleOffset = 100;

  /**
   * @brief Sets the solver of the lumped ventricle and its state at time zero.
   * @param ventricle Ventricle.
   * @param input Its input.
   */
  [[maybe_unused]] void startVentricle(Ventricle& ventricle, const Ventricle::Input& input)
  {
    Ventricle::State state;
    state.pv = input.pAt(0) - ventricleOffset;
    state.par = 11000.0;
    state.pd = 10000.0;
    state.w = input.m0(state.ec);
    ventricle.setMaxIterations(200)
      .setAbsoluteTolerance(1.0e-8)
      .setRelativeTolerance(1.0e-8)
      .setStepTolerance(1.0e-10)
      .setDampingFactor(1.0);
    ventricle.initialize(state);
  }

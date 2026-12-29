  // What AtriumRheology.cpp and AtriumThrombosis.cpp share of the blood: its settings,
  // the steps 1 to 3 and 5 of the scheme (file header of AtriumRheology.cpp) and what a run
  // records of it. Included verbatim inside the anonymous namespace of the drivers, after
  // rheology/run.inc, flow.inc and transport.inc.

  /// @brief Settings of the flow of a blood of any fluid.
  struct FlowParameters : RunParameters
  {
    Fluid fluid = Fluid::Thixotropic;
    std::string fluidName = "TVE";
    bool residual = true; ///< stab=asgs
    bool wallBalance = false; ///< wall_shear=balance
    int order = 2; ///< Of the time scheme.
    bool developedInlet = true;
    Real inletSize = 1.5; ///< Not positive: the steady one at rest.
    Real initialSize = -1; ///< Negative: the steady one at rest; 0: that of the inlet.
    Real devss = 1;
    Real implicit = 2;
    Real ptt = 0;
    Real etaPlasma = 1.2e-3;
    Real lambdaH = 0.005;
    int transport = 1; ///< Order of the advection of psi, n and the tracers.
    Real blend = 0.8; ///< Fraction of the quadratic term, transport=2.
    bool fused = true; ///< assembly=fused
    bool renumber = true; ///< Mesh along a Morton curve.
    size_t tauOrder = 2; ///< Quadrature of the convective terms of tau.
    std::string restart;
    size_t checkpointEvery = 0; ///< Steps between checkpoints; 0: one cycle.
    bool tracers = false;
    std::array<Real, 4> region{0, 0, 0, -1}; ///< Centre and radius, mesh units.
    std::string regionFile; ///< region_file: vertices of the region, one x y z a line.
    Real ageThreshold = -1; ///< -1: three periods.

    /**
     * @brief Reads the keys of the flow.
     * @param settings Command line. @param fluids Names of the fluids of the program.
     */
    void read(
      const Copos::Run::Settings& settings, std::initializer_list<const char*> fluids)
    {
      RunParameters::read(settings);
      readSolver(settings);
      fluidName = settings.get("fluid", fluidName);
      std::transform(fluidName.begin(), fluidName.end(), fluidName.begin(),
        [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
      if (std::find(fluids.begin(), fluids.end(), fluidName) == fluids.end())
      {
        std::string all;
        for (const char* name : fluids)
          all += (all.empty() ? "" : ", ") + std::string(name);
        throw std::invalid_argument("fluid is one of: " + all + ".");
      }
      fluid = fluidName == "N" ? Fluid::Newtonian
        : fluidName == "VE"    ? Fluid::Viscoelastic
        : fluidName == "TVE"   ? Fluid::Thixotropic
        : fluidName == "PTT"   ? Fluid::Multimode
                               : Fluid::CarreauYasuda; // CY, and GNP with its modes.
      residual = settings.choose("stab", {"asgs", "split"}) == "asgs";
      wallBalance = settings.choose("wall_shear", {"gradient", "balance"}) == "balance";
      settings.read("order", order);
      if (order != 1 && order != 2)
        throw std::invalid_argument("order is 1 or 2.");
      developedInlet =
        settings.choose("inlet", {"developed", "relaxed"}) == "developed";
      settings.read("n_in", inletSize);
      settings.read("n_init", initialSize);
      settings.read("devss", devss);
      settings.read("implicit", implicit);
      settings.read("ptt", ptt);
      settings.read("eta_plasma", etaPlasma);
      settings.read("lambda_h", lambdaH);
      fused = settings.choose("assembly", {"fused", "generic"}) == "fused";
      settings.read("renumber", renumber);
      settings.read("tau_order", tauOrder);
      settings.read("restart", restart);
      settings.read("checkpoint_every", checkpointEvery);
      settings.read("tracers", tracers);
      settings.readNumbers("region", "x,y,z,r", region);
      settings.read("region_file", regionFile);
      settings.read("age_threshold", ageThreshold);
    }

    /// @return Aggregate size of the blood that enters with inlet=relaxed.
    Real getInletSize(const Rheology& model) const
    {
      return inletSize > 0 ? inletSize : model.steadySize(0);
    }

    /// @return Aggregate size of the blood at the start.
    Real getInitialSize(const Rheology& model) const
    {
      if (initialSize > 0)
        return initialSize;
      return initialSize < 0 ? model.steadySize(0) : getInletSize(model);
    }
  };

  /// @brief Starts the line of the console that says the fluid, which the program ends.
  void printFluid(const FlowParameters& P, const Rheology& model)
  {
    std::cout << "[fluid] " << P.fluidName << "  stabilisation "
              << (P.residual ? "asgs" : "split");
    if (P.fluid == Fluid::Newtonian)
    {
      std::cout << "  mu = " << P.mu << " Pa s";
      return;
    }
    if (model.modes > 0)
    {
      Real sum = model.etaPlasma;
      std::cout << "  solvent " << model.etaPlasma
                << " Pa s  modes (eta, lambda, epsilon):";
      for (int m = 0; m < model.modes; ++m)
      {
        sum += model.modeEta[m];
        std::cout << " (" << model.modeEta[m] << ", " << model.modeLambda[m] << ", "
                  << model.modeEpsilon[m] << ")";
      }
      std::cout << "  eta(0) = " << sum << " Pa s";
      return;
    }
    std::cout << "  eta_CY(0) = " << model.viscosity(0)
              << "  eta_CY(inf) = " << model.etaInf << " Pa s";
    if (isElastic(P.fluid))
    {
      std::cout << "  G = " << model.modulus
                << " Pa  lambda(0) = " << model.steadyRelaxation(0)
                << " s  lambda_H = " << model.lambdaH
                << " s  n_st(0) = " << model.steadySize(0);
    }
    if (P.fluid == Fluid::Thixotropic)
    {
      std::cout << "  n_in = " << P.getInletSize(model)
                << "  n_init = " << P.getInitialSize(model)
                << "  b floor = " << model.bPeak << " 1/s above " << model.gdPeak
                << " 1/s";
    }
  }

  /// @brief Sets the blood at rest: psi = 0 and the initial aggregate size.
  void startBlood(const FlowData& d, const Rheology& model, const FlowParameters& P)
  {
    ::Kokkos::deep_copy(d.size, P.getInitialSize(model));
    ::Kokkos::deep_copy(d.relaxation,
      P.fluid == Fluid::Multimode ? model.modeLambda[0] : model.steadyRelaxation(0));
    ::Kokkos::deep_copy(d.trace, Real(3));
  }

  /**
   * @brief Steps 1 to 3: the gradient, the advection and the prediction of the stress, and
   *        its terms of the momentum equation. The tracers are advected with it.
   *
   * A fluid that is not elastic has only the viscosity and the stress of u*.
   *
   * @param d Vertex data. @param advecting u*. @param current u^n. @param previous
   *        u^{n-1}, or u^n for order 1. @param dt Time step.
   * @param fromSteady Whether psi and n start from the steady flow of this gradient.
   */
  void predictBlood(const FlowData& d, const Rheology& model, const FlowParameters& P,
    const RealView& advecting, const RealView& current, const RealView& previous, Real dt,
    bool fromSteady = false)
  {
    const bool elastic = isElastic(P.fluid);
    const bool thixotropic = P.fluid == Fluid::Thixotropic;
    ::Kokkos::deep_copy(d.velocity, elastic ? current : advecting);
    recoverGradient(d);
    if (elastic || P.tracers)
    {
      if (elastic)
      {
        if (fromSteady)
          steadyStructure(d, model, thixotropic);
        inflowValues(
          d, model, thixotropic, P.developedInlet, P.getInletSize(model), P.ptt);
      }
      combine(d.velocity, 1.5, current, -0.5, previous); // u^{n+1/2}
      locateFeet(d, dt);
    }
    if (elastic)
    {
      advect(d, P.transport, P.blend);
      advanceStructure(d, d.psiPredicted, d.sizePredicted, model, thixotropic, dt, P.ptt);
    }
    momentumStress(
      d, elastic ? d.psiPredicted : d.psi, model, P.fluid, P.mu, dt, P.devss, P.implicit);
    if (P.tracers)
      advectTracers(d, P.transport, P.blend);
  }

  /**
   * @brief Step 5: the correction of psi and n with the gradient of the midpoint, from
   *        d.next. @return Integrals of the stress and of the energy.
   */
  Diagnostics correctBlood(const FlowData& d, const Rheology& model,
    const FlowParameters& P, const RealView& current, Real dt)
  {
    const bool elastic = isElastic(P.fluid);
    if (elastic)
    {
      if (P.order == 2)
        combine(d.velocity, 0.5, current, 0.5, d.next);
      else
        ::Kokkos::deep_copy(d.velocity, d.next);
      recoverGradient(d);
      advanceStructure(d, d.psi, d.size, model, P.fluid == Fluid::Thixotropic, dt, P.ptt);
    }
    return diagnose(d, model, elastic);
  }

  /// @brief Records the blood: the flow and, of the elastic fluids, its structure.
  template <class Recorder, class VectorField, class ScalarField>
  void recordBlood(Recorder& file, const FlowData& d, bool elastic, VectorField& velocity,
    ScalarField& pressure)
  {
    const size_t vectors = 3 * static_cast<size_t>(d.nodes);
    file.add("velocity", velocity)
      .add("pressure", pressure)
      .add("shear_rate", d.shearRate)
      .add("viscosity", d.viscosity);
    if (elastic)
    {
      file.add("relaxation_time", d.relaxation)
        .add("aggregate_size", d.size)
        .add("trace_conformation", d.trace)
        .add("elastic_stress", d.stress)
        .add("psi_diagonal", d.psi, 0, vectors) // Of the first mode.
        .add("psi_off_diagonal", d.psi, vectors, vectors);
    }
  }

  /// @brief Records the tracers.
  template <class Recorder>
  void recordTracers(Recorder& file, const FlowData& d)
  {
    const size_t nodes = static_cast<size_t>(d.nodes);
    file.add("age", d.tracer, 0, nodes)
      .add("stress_accumulation", d.tracer, nodes, nodes)
      .add("max_stress", d.tracer, 2 * nodes, nodes)
      .add("scalar_stress", d.scalarStress);
  }

  /// Columns of writeBlood().
  constexpr const char* bloodColumns =
    ",viscousDissipation,polymerPower,elasticEnergy,maxWeissenberg,"
    "maxTraceConformation,meanAggregateSize,rheology,assembly,solve,iterations";

  /// @brief Writes the diagnostics of a step and its cost in the table of the run.
  void writeBlood(std::ostream& csv, const Diagnostics& diagnostics,
    const StageTimes& times, long iterations)
  {
    csv << ',' << diagnostics.solventDissipation << ',' << diagnostics.polymerPower << ','
        << diagnostics.elasticEnergy << ',' << diagnostics.maxWeissenberg << ','
        << diagnostics.maxTrace << ',' << diagnostics.meanSize << ',' << times.rheology
        << ',' << times.assembly << ',' << times.solve << ',' << iterations;
  }

  /// @brief Ends the line of a step on the console.
  void printBlood(bool elastic, const Diagnostics& diagnostics, const StageTimes& times,
    long iterations)
  {
    if (elastic)
    {
      std::cout << "  Wi_max=" << diagnostics.maxWeissenberg
                << "  tr(c)_max=" << diagnostics.maxTrace
                << "  n_mean=" << diagnostics.meanSize;
    }
    std::cout << "  rheology " << times.rheology << " s  assembly " << times.assembly
              << " s  solve " << times.solve << " s  its=" << iterations << std::endl;
  }

  /// @brief Prints the seconds of the stages of the run.
  void printTimes(const StageTimes& times, size_t steps, size_t fallbacks)
  {
    std::cout << "Rheology " << times.rheology << " s, assembly " << times.assembly
              << " s, solve " << times.solve << " s in " << steps << " steps, "
              << fallbacks << " solved again with GMRES" << std::endl;
  }

  /// @return a/b, or not a number where b is not positive.
  Real ratio(Real a, Real b)
  {
    return b > 0 ? a / b : std::numeric_limits<Real>::quiet_NaN();
  }

  /// Columns of writeTracers().
  constexpr const char* tracerColumns =
    ",meanAge,regionMeanAge,regionAgeAbove,meanAccumulation,regionMeanAccumulation,"
    "meanMaxStress,regionMeanMaxStress,meanScalarStress,maxScalarStress,outflowAge,"
    "outflowAccumulation,outflowMaxStress";

  /**
   * @brief Writes the tracers of a step in the table of the run: their means off the wall
   *        and in the region, and those of the blood that leaves by the mitral plane.
   * @param mesh Host data of setupFlow(). @param velocity Velocity of the step.
   * @param mitralFlux Openings::mitralFluxHost.
   * @param oldest Age above which blood counts as old.
   */
  void writeTracers(std::ostream& csv, const FlowData& d, const FlowMesh& mesh,
    const RealView& velocity, const Rodin::Math::Vector<Real>& mitralFlux, Real oldest)
  {
    constexpr Real leastOutflow = 1e-7; // m^3/s: 0.1 mL/s
    const size_t nodes = static_cast<size_t>(d.nodes);
    const auto u = toHost(velocity);
    const auto tracer = toHost(d.tracer);
    const auto stress = toHost(d.scalarStress);
    // Of the volume off the wall, of the region and of the flow that leaves.
    Real volume = 0, regionVolume = 0, flow = 0, old = 0, largest = 0, scalar = 0;
    Real mean[3] = {0, 0, 0}, regionMean[3] = {0, 0, 0}, outflow[3] = {0, 0, 0};
    for (size_t i = 0; i < nodes; ++i)
    {
      Real f = 0;
      for (size_t c = 0; c < 3; ++c)
        f += mitralFlux(i + c * nodes) * u(i + c * nodes);
      if (f != 0)
      {
        flow += f;
        for (int k = 0; k < 3; ++k)
          outflow[k] += f * tracer(i + k * nodes);
      }
      if (!mesh.interior[i])
        continue;
      const Real w = mesh.lumpedVolume(i);
      volume += w;
      for (int k = 0; k < 3; ++k)
        mean[k] += w * tracer(i + k * nodes);
      scalar += w * stress(i);
      largest = std::max(largest, stress(i));
      if (mesh.region[i])
      {
        regionVolume += w;
        for (int k = 0; k < 3; ++k)
          regionMean[k] += w * tracer(i + k * nodes);
        if (tracer(i) > oldest)
          old += w;
      }
    }
    csv << ',' << ratio(mean[0], volume) << ',' << ratio(regionMean[0], regionVolume)
        << ',' << ratio(old, regionVolume);
    for (int k = 1; k < 3; ++k)
      csv << ',' << ratio(mean[k], volume) << ',' << ratio(regionMean[k], regionVolume);
    csv << ',' << ratio(scalar, volume) << ',' << largest;
    for (const Real value : outflow)
      csv << ',' << ratio(value, flow > leastOutflow ? flow : 0);
  }

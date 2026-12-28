  // What a run of the flow programs of the atrium does outside the scheme, on the host:
  // its settings, the mesh, the openings with the lumped ventricle, the balance of a step
  // and the files of the output. Included verbatim inside the anonymous namespace of the
  // drivers, after rheology/base.inc.

  /// @brief Settings of a run that every program takes.
  struct RunParameters
  {
    Real scale = 1e-3; ///< Of the coordinates of the mesh, to metres.
    Real period = 0.85;
    size_t cycles = 2;
    size_t steps = 850; ///< Per cycle.
    Real endTime = -1; ///< Where it is positive, the run stops there.
    Real rho = 1060;
    Real mu = 0.0049;
    Real inletPressureMean = 1200;
    Real inletPressureAmplitude = 200;
    Real rampCycles = 0.25;
    Real inletImpedance = 1000;
    bool ventricle = true;
    Real outletPressure = 0; ///< Without the ventricle.
    std::string output;
    size_t outputEvery = 17;

    bool schur = false; ///< solver=schur, else BiCGStab with Jacobi.
    Real tolerance = 0; ///< 0: that of the solver, 1e-8 or schurTolerance.
    size_t maxIterations = 5000;
    size_t preconditionerLag = 0; ///< 0: that of the solver, 1 or schurLag.
    size_t checkAssembly = 0; ///< Step whose fused system is compared, 0: none.

    /// @brief Reads the keys of the flow and of the output.
    void read(const Copos::Run::Settings& settings)
    {
      settings.read("scale", scale);
      settings.read("period", period);
      settings.read("cycles", cycles);
      settings.read("steps", steps);
      settings.read("t_end", endTime);
      settings.read("rho", rho);
      settings.read("mu", mu);
      settings.read("p_in", inletPressureMean);
      settings.read("p_in_amplitude", inletPressureAmplitude);
      settings.read("ramp", rampCycles);
      settings.read("z_in", inletImpedance);
      settings.read("lv", ventricle);
      settings.read("p_out", outletPressure);
      settings.read("output", output);
      settings.read("output_every", outputEvery);
      if (steps == 0 || outputEvery == 0)
        throw std::invalid_argument("steps and output_every must be positive.");
    }

    /// @brief Reads the keys of the PETSc solver (rheology/solver.inc).
    void readSolver(const Copos::Run::Settings& settings)
    {
      schur = settings.choose("solver", {"jacobi", "schur"}) == "schur";
      settings.read("tolerance", tolerance);
      settings.read("max_iterations", maxIterations);
      settings.read("pc_lag", preconditionerLag);
      settings.read("check_assembly", checkAssembly);
    }

    /// @return Time step.
    Real getStep() const
    {
      return period / static_cast<Real>(steps);
    }

    /// @return Steps of the run: all the cycles, or those before the end time.
    size_t getStepCount() const
    {
      const size_t all = cycles * steps;
      if (!(endTime > 0))
        return all;
      return std::min(all, static_cast<size_t>(std::llround(endTime / getStep())));
    }
  };

  /**
   * @brief Loads the mesh of the blood, in metres, with the incidences that the programs
   *        read.
   * @param path Tetrahedral MEDIT mesh.
   * @param scale Scale of its coordinates to metres.
   * @param renumbered Whether its vertices and cells go along a Morton curve: near in
   *        space, near in memory.
   */
  Rodin::Geometry::Mesh<Rodin::Context::Local> loadAtrium(
    const std::string& path, Real scale, bool renumbered)
  {
    using Rodin::Geometry::Polytope;
    Rodin::Geometry::Mesh<Rodin::Context::Local> mesh;
    mesh.load(path, Rodin::IO::FileFormat::MEDIT);
    if (mesh.getDimension() != 3 || mesh.getCellCount() == 0 ||
      mesh.getPolytopeCount(Polytope::Type::Tetrahedron) != mesh.getCellCount())
    {
      throw std::runtime_error(path +
        " is not a tetrahedral mesh of the fluid (a Git LFS pointer, "
        "or a combined fluid-solid mesh?).");
    }
    mesh.scale(scale);
    if (renumbered)
      mesh = mesh.renumber(Rodin::Geometry::Ordering::Morton{});
    computeIncidences(mesh);
    const size_t nodes = mesh.getVertexCount();
    std::cout << "[mesh] " << path << "  cells=" << mesh.getCellCount()
              << " vertices=" << nodes << " unknowns=" << 4 * nodes << std::endl;
    return mesh;
  }

  /// @brief Areas of the openings, and the functionals of P1 that give their flow rates
  ///        and mean pressures, assembled once on the device.
  struct Openings
  {
    RealView veinFlux, mitralFlux; ///< Integral of phi n on the opening.
    RealView veinMean, mitralMean; ///< Integral of psi.
    Real veinArea = 0, mitralArea = 0;
    Rodin::Math::Vector<Real> mitralFluxHost; ///< Copy on the host.
  };

  /**
   * @brief Assembles the functionals of the openings.
   * @param mesh Mesh on the host. @param normal Outward normal of the device mesh.
   * @param v Test function of the velocity, of Rodin and not of PETSc.
   * @param q The same for the pressure.
   */
  template <class Mesh, class Normal, class VectorTest, class ScalarTest>
  Openings makeOpenings(
    const Mesh& mesh, const Normal& normal, VectorTest& v, ScalarTest& q)
  {
    using namespace Rodin::Variational;
    const auto assembled = [](auto& test, const auto& integral) {
      LinearForm form(test);
      form = integral;
      form.assemble();
      return RealView(form.getVector().getView());
    };
    const RealFunction one(1);
    Openings res;
    res.veinFlux = assembled(
      v, BoundaryIntegral(normal, v).over(veins[0], veins[1], veins[2], veins[3]));
    res.mitralFlux = assembled(v, BoundaryIntegral(normal, v).over(mitral));
    res.veinMean =
      assembled(q, BoundaryIntegral(one, q).over(veins[0], veins[1], veins[2], veins[3]));
    res.mitralMean = assembled(q, BoundaryIntegral(one, q).over(mitral));
    res.veinArea = toHost(res.veinMean).sum();
    res.mitralArea = toHost(res.mitralMean).sum();
    res.mitralFluxHost = toHost(res.mitralFlux);

    const Real volume = mesh.getVolume();
    const Real h = std::cbrt(volume / static_cast<Real>(mesh.getCellCount()));
    std::cout << "[boundary] venous area = " << res.veinArea
              << " m^2  mitral area = " << res.mitralArea
              << " m^2  volume = " << 1e6 * volume << " mL  mean cell size = " << 1e3 * h
              << " mm" << std::endl;
    if (!(res.veinArea > 0) || !(res.mitralArea > 0))
    {
      throw std::runtime_error(
        "No venous or mitral faces: labels 1, 2, 3, 5 and 6 are expected.");
    }
    return res;
  }

  /// @brief What the openings impose in a step.
  struct OpeningStep
  {
    Real pIn; ///< Pressure of the veins.
    Real pOut; ///< Pressure beyond the mitral plane.
    Real mitralImpedance = 0; ///< 0 without the ventricle.
    bool valveOpen = true;
  };

  /**
   * @brief The circulation beyond the openings: a pulsatile pressure in the veins, and the
   *        lumped ventricle with its valve, or a prescribed pressure, beyond the mitral
   *        plane.
   *
   * The ventricle runs on the host. It reads its atrial pressure from the last step.
   */
  class Circulation
  {
    public:
      /// @brief What only some of the programs change.
      struct Options
      {
        Real stiffness = 1; ///< Factor on the passive law of the ventricle.
        Real mitralScale = 1; ///< Open fraction of the mitral area.

        /// With a moving wall, the pressure at which the wall and the blood at rest are in
        /// equilibrium: the ramp starts from it.
        std::optional<Real> restPressure;
      };

      /**
       * @brief Starts the ventricle.
       * @param P Settings of the run. @param mitralArea Area of the mitral plane.
       * @param options What departs from a rigid atrium without stenosis.
       */
      Circulation(const RunParameters& P, Real mitralArea, const Options& options)
        : m_parameters(P),
          m_mitralArea(mitralArea),
          m_restPressure(options.restPressure),
          m_atrialPressure(options.restPressure.value_or(
            P.rampCycles > 0 ? Real(0) : P.inletPressureMean)),
          m_input(makeInput(options)),
          m_ventricle(m_input)
      {
        startVentricle(m_ventricle, m_input);
      }

      // The ventricle keeps the address of the atrial pressure.
      Circulation(const Circulation&) = delete;
      Circulation& operator=(const Circulation&) = delete;

      /// @brief Advances the ventricle to a time. @return What the openings impose there.
      OpeningStep step(Real time, Real dt)
      {
        const RunParameters& P = m_parameters;
        const Real pi = Rodin::Math::Constants::pi();
        const Real rampTime = P.rampCycles * P.period;
        const Real ramp = rampTime > 0 && time < rampTime
          ? 0.5 * (1 - std::cos(pi * time / rampTime))
          : Real(1);
        const Real from = m_restPressure.value_or(0);
        m_step.pIn = from +
          ramp *
            (P.inletPressureMean +
              P.inletPressureAmplitude * std::sin(2 * pi * time / P.period) - from);
        m_step.pOut = from + ramp * (P.outletPressure - from);
        if (P.ventricle)
        {
          if (!m_ventricle.step(dt).converged)
          {
            throw std::runtime_error("The lumped ventricle did not converge at t = " +
              std::to_string(time) + ".");
          }
          m_step.pOut = m_ventricle.getState().pv;
          m_step.valveOpen = m_atrialPressure > m_step.pOut;
          m_step.mitralImpedance =
            m_mitralArea / (m_step.valveOpen ? m_input.Kat : m_input.Kp);
          if (m_restPressure)
            m_step.pOut = from + ramp * (m_step.pOut - from);
        }
        return m_step;
      }

      /**
       * @brief Gives the ventricle the atrial pressure of the step.
       *
       * With the skew-symmetric convection, the natural condition of the mitral plane
       * balances p + rho (u.n)^2/2, not p, against p_out + Z u.n. The ventricle reads the
       * mean of that balance, p_out + Q/K: its inflow K (p_at - p_v) is then the flow rate
       * of the plane, and the valve closes when the flow reverses rather than when the jet
       * lowers p.
       *
       * @param flowRate Of the mitral plane, positive out of the atrium.
       * @param pressure Mean of p on it, which is read without the ventricle.
       */
      void close(Real flowRate, Real pressure)
      {
        m_atrialPressure = m_parameters.ventricle
          ? m_step.pOut + m_step.mitralImpedance * flowRate / m_mitralArea
          : pressure;
      }

      /// @return Pressure that the ventricle reads as that of the atrium.
      Real getAtrialPressure() const
      {
        return m_atrialPressure;
      }

      /// @return Lumped ventricle.
      Ventricle& getVentricle()
      {
        return m_ventricle;
      }

      /// @brief Changes the atrial pressure, for a run that continues another.
      void setAtrialPressure(Real pressure)
      {
        m_atrialPressure = pressure;
      }

    private:
      Ventricle::Input makeInput(const Options& options)
      {
        Ventricle::Input input =
          ventricleInput(m_parameters.period, &m_atrialPressure, options.stiffness);
        // A stenosis scales the conductance of the valve, open and closed, and with it the
        // impedance of the plane, area / K. The ventricle receives exactly the flow rate
        // that crosses the plane, as without it.
        input.Kat *= options.mitralScale;
        input.Kp *= options.mitralScale;
        return input;
      }

      const RunParameters m_parameters;
      const Real m_mitralArea;
      const std::optional<Real> m_restPressure;
      Real m_atrialPressure;
      const Ventricle::Input m_input;
      Ventricle m_ventricle;
      OpeningStep m_step;
  };

  /// @brief Flow rates, pressures and energies of a step.
  struct StepBalance
  {
    Real qIn, qOut; ///< Through the veins, inwards, and the mitral plane.
    Real pVein, pMitral; ///< Means on the openings.
    Real speed; ///< Largest component of the velocity.
    Real kinetic; ///< Kinetic energy.
    Real timeDissipation; ///< Energy that the time scheme removes per unit time.
  };

  /**
   * @brief Measures a step in one pass over the data of the device. A velocity that has
   *        grown out of bounds stops the program.
   * @param step Number of the step. @param second Whether it is of BDF2.
   * @param next u^{n+1}. @param current u^n. @param previous u^{n-1}, for BDF2.
   * @param pressure p^{n+1}.
   */
  StepBalance balanceStep(const P1Mesh& mesh, const Openings& openings, size_t step,
    bool second, Real rho, Real dt, const RealView& next, const RealView& current,
    const RealView& previous, const RealView& pressure)
  {
    constexpr Real fastest = 50; // m/s
    FlowSums::value_type sums;
    ::Kokkos::parallel_reduce("Flow::sums", ::Kokkos::RangePolicy<Exec>(0, mesh.nodes),
      FlowSums{mesh.nodes, second, next, current, previous, pressure, mesh.volume,
        openings.veinFlux, openings.mitralFlux, openings.veinMean, openings.mitralMean},
      sums);
    if (!std::isfinite(sums.speed) || sums.speed > fastest)
    {
      throw std::runtime_error("Diverged at step " + std::to_string(step) +
        ": max |u_i| = " + std::to_string(sums.speed) + " m/s.");
    }
    // The normal is outward: the venous flux is negated to read as the inflow. The time
    // scheme removes rho/(2 dt) |u^{n+1} - u^n|^2 with backward Euler, and
    // rho/(4 dt) |u^{n+1} - 2 u^n + u^{n-1}|^2 with BDF2 (lumped mass).
    return {-sums.veinFlux, sums.mitralFlux, sums.veinPressure / openings.veinArea,
      sums.mitralPressure / openings.mitralArea, sums.speed, 0.5 * rho * sums.kinetic,
      rho / ((second ? 4 : 2) * dt) * sums.jump};
  }

  /// @brief Seconds of each stage of a step, or of a run.
  struct StageTimes
  {
    double rheology = 0, assembly = 0, solve = 0;

    StageTimes& operator+=(const StageTimes& other)
    {
      rheology += other.rheology;
      assembly += other.assembly;
      solve += other.solve;
      return *this;
    }
  };

  /// @brief Clock of the stages of a step.
  class Stopwatch
  {
    public:
      /// @return Seconds since the last call, or since the start.
      double lap()
      {
        const auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double>(now - std::exchange(m_last, now)).count();
      }

    private:
      std::chrono::steady_clock::time_point m_last = std::chrono::steady_clock::now();
  };

  /// Columns of writeBalance().
  constexpr const char* balanceColumns =
    "t,cycle,pVenous,pOut,valveOpen,qIn,qOut,pInletMean,pOutletMean,"
    "maxSpeedComponent,kineticEnergy,timeDissipation";

  /// @brief Writes the balance of a step in the table of the run.
  void writeBalance(std::ostream& csv, Real time, size_t cycle,
    const OpeningStep& opening, const StepBalance& balance)
  {
    csv << time << ',' << cycle << ',' << opening.pIn << ',' << opening.pOut << ','
        << (opening.valveOpen ? 1 : 0) << ',' << balance.qIn << ',' << balance.qOut << ','
        << balance.pVein << ',' << balance.pMitral << ',' << balance.speed << ','
        << balance.kinetic << ',' << balance.timeDissipation;
  }

  /// @brief Starts the line of a step on the console, which the program ends.
  void printStep(size_t step, size_t last, Real time, const OpeningStep& opening,
    const StepBalance& balance)
  {
    std::cout << Copos::Run::progress(step, last) << "Step " << step << " / " << last
              << "  t=" << time << " s  p_pv=" << opening.pIn
              << "  p_out=" << opening.pOut << " Pa  valve "
              << (opening.valveOpen ? "open" : "closed") << "  qIn=" << balance.qIn
              << "  qOut=" << balance.qOut << " m^3/s  max|u_i|=" << balance.speed
              << " m/s";
  }

  /**
   * @brief The spaces of the flow on the host, for the files of the output. Built once: to
   *        download a space copies its mesh.
   * @tparam ScalarSpace P1 space of the device. @tparam VectorSpace The same, of vectors.
   */
  template <class ScalarSpace, class VectorSpace>
  struct HostSpaces
  {
    using Mesh = Rodin::Geometry::Mesh<Rodin::Context::Local>;
    using Scalars = decltype(std::declval<const ScalarSpace&>().download(
      std::declval<const Mesh&>()));
    using Vectors = decltype(std::declval<const VectorSpace&>().download(
      std::declval<const Mesh&>()));

    const Mesh& mesh;
    const Scalars scalars;
    const Vectors vectors;

    /// @param host Mesh on the host. @param qh Scalar space. @param vh Vector space.
    HostSpaces(const Mesh& host, const ScalarSpace& qh, const VectorSpace& vh)
      : mesh(host),
        scalars(qh.download(host)),
        vectors(vh.download(host))
    {}
  };

  /**
   * @brief Writes fields by vertex to an XDMF file.
   *
   * It keeps the fields on the host, built once. A device field registered in the file
   * itself would build its space again, with a copy of the mesh, at every write.
   *
   * @tparam Spaces HostSpaces, which outlive the recorder.
   */
  template <class Spaces>
  class FieldRecorder
  {
    using HostVector = Rodin::Math::Vector<Real>;

    public:
      /// @brief Opens a file. @param name Name without extension. @param spaces Spaces on
      ///        the host.
      FieldRecorder(const std::string& name, const Spaces& spaces)
        : m_spaces(spaces),
          m_file(name)
      {
        m_file.grid().setMesh(spaces.mesh);
      }

      /// @brief Records data of the device, of one or three components by vertex.
      FieldRecorder& add(const std::string& name, const RealView& data)
      {
        return record(name, data.extent(0), [data] { return toHost(data); });
      }

      /// @brief Records a part of some data of the device.
      FieldRecorder& add(
        const std::string& name, const RealView& data, size_t first, size_t count)
      {
        return add(name, ::Kokkos::subview(data, std::make_pair(first, first + count)));
      }

      /// @brief Records data of the host. They are read at every write.
      FieldRecorder& add(const std::string& name, const HostVector& data)
      {
        return record(name, static_cast<size_t>(data.size()), [&data] { return data; });
      }

      /// @brief Records a grid function of the device.
      template <class FES, class Data>
      FieldRecorder& add(
        const std::string& name, Rodin::Variational::GridFunction<FES, Data>& field)
      {
        return record(name, coefficients(field).extent(0),
          [&field] { return toHost(coefficients(field)); });
      }

      /// @brief Writes a frame with the current values.
      FieldRecorder& write(Real time)
      {
        for (const auto& load : m_loads)
          load();
        m_file.write(time);
        return *this;
      }

      /// @brief Sends what is written to the disk.
      void flush()
      {
        m_file.flush();
      }

    private:
      /// Fields of a space. They do not move in memory.
      template <class Space>
      using Fields = std::deque<Rodin::Variational::GridFunction<Space, HostVector>>;

      template <class Read>
      FieldRecorder& record(const std::string& name, size_t size, Read read)
      {
        const auto addTo = [&](auto& fields, const auto& space) {
          auto& field = fields.emplace_back(space);
          m_file.grid().add(name, field);
          m_loads.push_back([&field, read] { field.getData() = read(); });
        };
        if (size == m_spaces.scalars.getSize())
          addTo(m_scalars, m_spaces.scalars);
        else
          addTo(m_vectors, m_spaces.vectors);
        return *this;
      }

      const Spaces& m_spaces;
      Fields<typename Spaces::Scalars> m_scalars;
      Fields<typename Spaces::Vectors> m_vectors;
      std::vector<std::function<void()>> m_loads;
      Rodin::IO::XDMF m_file;
  };

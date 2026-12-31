/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Simulation.cpp
 * @brief Time loop of the artery with an aneurysm with the blood on the device.
 */
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>

#include <Rodin/Alert.h>

#include "Copos/Aneurysm/CouplingSweeps.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Simulation.h"

namespace Copos::Aneurysm::Device
{
  namespace
  {
    /// Stages whose time is kept.
    enum Stage
    {
      WallStage, ///< Solves of the wall.
      MeshStage, ///< Motion of the mesh.
      BloodStage, ///< Assembly and solves of the blood.
      TransferStage, ///< Copies between the host and the device.
      StageCount ///< Number of stages.
    };

    /// @brief Adds the time of its life to a sum.
    class Timer
    {
      public:
        /// @brief Starts the clock. @param[in,out] seconds Sum that receives the time.
        explicit Timer(Real& seconds)
          : m_seconds(seconds),
            m_start(std::chrono::steady_clock::now())
        {}

        /// @brief Adds the time.
        ~Timer()
        {
          m_seconds +=
            std::chrono::duration<Real>(std::chrono::steady_clock::now() - m_start)
              .count();
        }

      private:
        Real& m_seconds; ///< Sum that receives the time.
        std::chrono::steady_clock::time_point m_start; ///< Start.
    };

    /// @brief Energies of a run as a CSV file.
    class EnergyHistory
    {
      public:
        /// @brief Opens the file and writes its columns. @param[in] path File.
        explicit EnergyHistory(const std::string& path)
          : m_file(path)
        {
          if (!m_file)
            throw std::runtime_error("The energies " + path + " cannot be written.");
          m_file << "t,kinetic,wall_kinetic,wall_elastic,outlet_energy,kinetic_rate,"
                    "inlet_power,outlet_power,windkessel_power,windkessel_dissipation,"
                    "viscous_power,stress_power,time_dissipation,stabilization_power,"
                    "kinetic_outflow,tangential_power,blood_wall_power,wall_power,"
                    "blood_defect,solver_power\n"
                 << std::setprecision(12);
        }

        /// @brief Writes a step. @param[in] e Energies of the step.
        void write(const EnergyRecord& e)
        {
          m_file << e.time << ',' << e.kinetic << ',' << e.wallKinetic << ','
                 << e.wallElastic << ',' << e.outletEnergy << ',' << e.kineticRate << ','
                 << e.inletPower << ',' << e.outletPower << ',' << e.windkesselPower
                 << ',' << e.windkesselDissipation << ',' << e.viscousPower << ','
                 << e.stressPower << ',' << e.timeDissipation << ','
                 << e.stabilizationPower << ',' << e.kineticOutflow << ','
                 << e.tangentialPower << ',' << e.bloodWallPower << ',' << e.wallPower
                 << ',' << e.getBloodDefect() << ',' << e.solverPower << '\n';
          m_file.flush();
        }

      private:
        std::ofstream m_file; ///< CSV file.
    };

    /// @brief Law of the device for a law of the data.
    Law getLaw(Rheology rheology)
    {
      switch (rheology)
      {
        case Rheology::Newtonian:
          return Law::Newtonian;
        case Rheology::CarreauYasuda:
          return Law::CarreauYasuda;
        default:
          return Law::Viscoelastic;
      }
    }

    /// @brief Mesh of the blood of a run. @param[in] data Data of the run.
    BloodMesh readMesh(const Case& data)
    {
      return readBloodMesh(data.mesh, data.meshScale, data.labels.getOpenings(),
        {data.labels.artery, data.labels.sac});
    }
  }

  void BloodOptions::readOptions()
  {
    const std::string p = "-aneurysm_";
    Run::readOption(p + "cy_mu0", zeroShearViscosity, 1.0e-9);
    Run::readOption(p + "cy_lambda", shearTime, 0.0);
    Run::readOption(p + "cy_n", shearIndex, 0.0, 1.0);
    Run::readOption(p + "cy_a", shearYasuda, 1.0e-3);
    Run::readOption(p + "ve_model", elasticModel);
    if (elasticModel != "owens" && elasticModel != "oldroyd")
    {
      throw std::invalid_argument(
        "The elastic model is owens or oldroyd, not " + elasticModel + ".");
    }
    Run::readOption(p + "ve_solvent_viscosity", solventViscosity, 1.0e-9);
    Run::readOption(p + "ve_cell_relaxation", cellRelaxation, 1.0e-9);
    Run::readOption(p + "ve_polymer_viscosity", polymerViscosity, 0.0);
    Run::readOption(p + "ve_relaxation", relaxation, 1.0e-12);
    Run::readOption(p + "ve_ptt", stretchFactor, 0.0);
    Run::readOption(p + "ve_devss", gradientFactor, 0.0);
    Run::readOption(p + "ve_implicit", implicitFactor, 0.0);
    Run::readOption(p + "inlet_tangential_damping", inletDamping, 0.0);
  }

  BloodLaw BloodOptions::getLaw(const Case& data) const
  {
    BloodLaw law;
    law.law = Device::getLaw(data.rheology);
    law.viscosity = data.viscosity;
    law.zeroShearViscosity = zeroShearViscosity;
    law.shearTime = shearTime;
    law.shearIndex = shearIndex;
    law.shearYasuda = shearYasuda;
    law.plasmaViscosity = solventViscosity;
    law.relaxationTime = cellRelaxation;
    law.stretchFactor = stretchFactor;
    law.gradientFactor = gradientFactor;
    law.implicitFactor = implicitFactor;
    if (law.law == Law::Viscoelastic && elasticModel == "oldroyd")
    {
      // Oldroyd-B is Owens' blood without shear thinning: one viscosity, one time.
      law.viscosity = solventViscosity + polymerViscosity;
      law.zeroShearViscosity = law.viscosity;
      law.relaxationTime = relaxation;
    }
    if (law.law != Law::Newtonian && !(law.zeroShearViscosity >= law.viscosity))
    {
      throw std::invalid_argument(
        "The viscosity at rest of Carreau-Yasuda, -aneurysm_cy_mu0, must not be below "
        "the plateau -aneurysm_viscosity.");
    }
    return law;
  }

  /// @brief Everything of a run.
  struct Simulation::Data
  {
    /// @brief Reads the mesh and builds the wall over its lumen.
    Data(const Case& data, const BloodOptions& options, RunControls controls)
      : data(data),
        options(options),
        controls(std::move(controls)),
        mesh(readMesh(data)),
        lumen(extractLumen(readMedit(data.mesh, data.meshScale), data.labels)),
        wall(lumen.surface, data.wall),
        scheme(data.coupling, getWaveImpedance(data, lumen.getDiameter()))
    {}

    Case data; ///< Data of the run.
    BloodOptions options; ///< Options of the blood.
    RunControls controls; ///< Changes for the checks.
    BloodMesh mesh; ///< Mesh of the blood on the host.
    Lumen lumen; ///< Wall of the mesh.
    ShellWall wall; ///< Wall.
    Coupling::ExplicitCoupling scheme; ///< Coefficient of the coupling.
    VentricleInlet ventricle; ///< Ventricle of the inlet.
    std::vector<Windkessel> windkessels; ///< One per outlet.
    std::vector<int> sacVertices; ///< Vertices of the wall on the sac.
    std::vector<OutletProfile> profiles; ///< Profile of each outlet.
    std::unique_ptr<WallCoupling> coupling; ///< Wall side of the coupling.
    std::unique_ptr<CouplingSweeps> sweeps; ///< Coupling iterations of a step.
    Real reference = 0; ///< Reference pressure (Pa).
    PreloadReport preload; ///< Report of the preload.
    bool readsPreload = false; ///< Whether the state of the wall was read.

    BloodState state; ///< Fields of the blood on the device.
    std::unique_ptr<FlowSystem> system; ///< System of a step.
    std::unique_ptr<FlowSolver> solver; ///< Its solver.
    std::unique_ptr<MeshMover> mover; ///< Motion of the mesh.
    std::unique_ptr<BloodRheology> rheology; ///< Stress of the blood.
    StepData stepData; ///< Scalars of the step.
    std::vector<Real> nodal; ///< Work values, three per vertex of the blood.

    std::unique_ptr<History> history; ///< History of the run.
    std::unique_ptr<EnergyHistory> energies; ///< Energies of the run.
    StepRecord record; ///< History of the last step.
    EnergyRecord energy; ///< Energies of the last step.
    BloodSums sums; ///< Integrals of the last step.
    StressReport stress; ///< Stress after the last step.
    MeshReport meshReport; ///< Motion of the mesh of the last step.
    std::size_t step = 0; ///< Steps done.
    std::size_t linearIterations = 0; ///< Iterations of the linear solver so far.
    Real seconds[StageCount] = {0, 0, 0, 0}; ///< Time of each stage (s).

    /// @brief Sends a field of the vertices of the wall to a view of the blood.
    template <class Value>
    void sendWallField(const Value& getValue, const RealView& view)
    {
      const Timer timer(seconds[TransferStage]);
      const std::size_t N = static_cast<std::size_t>(mesh.nodes);
      std::fill(nodal.begin(), nodal.end(), 0.0);
      for (std::size_t v = 0; v < lumen.vertex.size(); ++v)
      {
        const Vector3 value = getValue(static_cast<int>(v));
        for (std::size_t k = 0; k < 3; ++k)
          nodal[static_cast<std::size_t>(lumen.vertex[v]) + k * N] = value(k);
      }
      sendToDevice(nodal, view);
    }

    /// @brief Takes the mesh of the blood to the wall. @param[in] dt Time step (s).
    void moveMesh(Real dt)
    {
      sendWallField([&](int v) { return coupling->getMeshDisplacement(v); },
        state.wallDisplacement);
      sendWallField(
        [&](int v) { return coupling->getWallVelocity(v); }, state.wallVelocity);
      const Timer timer(seconds[MeshStage]);
      meshReport = mover->move(state, dt);
    }

    /// @brief Solves the blood with the traction and the wall at hand.
    void solveBlood(const std::vector<Windkessel::Law>& laws)
    {
      sendWallField(
        [&](int v) { return Vector3(coupling->getTraction().segment<3>(3 * v)); },
        state.traction);
      {
        const Timer timer(seconds[BloodStage]);
        // The resistance of an outlet takes its present area and is divided by the
        // factor of the profile: it then takes from the blood the power that the
        // windkessel receives. The factor is that of the end of the step before in all
        // the sweeps, which must solve one problem.
        const auto areas = getOpeningAreas(state);
        for (std::size_t k = 0; k < laws.size(); ++k)
        {
          stepData.outletBase[k] = laws[k].base;
          stepData.outletResistance[k] = laws[k].impedance * areas[k + 1] /
            (data.correctsOutletProfile ? profiles[k].getDivisor() : 1);
        }
        rheology->predict(state, stepData.dt);
        system->assemble(state, stepData);
        linearIterations += static_cast<std::size_t>(solver->solve(*system));
        system->store(state);
      }
      const Timer timer(seconds[TransferStage]);
      const std::vector<Real> velocity = fetchToHost(state.next);
      const std::size_t N = static_cast<std::size_t>(mesh.nodes);
      Eigen::VectorXd& blood = coupling->getBloodVelocity();
      for (std::size_t v = 0; v < lumen.vertex.size(); ++v)
      {
        const std::size_t vertex = static_cast<std::size_t>(lumen.vertex[v]);
        for (std::size_t k = 0; k < 3; ++k)
          blood(3 * v + k) = velocity[vertex + k * N];
      }
    }

    /// @brief Writes the fields of the blood as a legacy VTK file.
    void writeFields() const
    {
      const std::string path = data.results + "/fields_" + data.getName() + "_fluid_" +
        std::to_string(step) + ".vtk";
      std::ofstream file(path);
      if (!file)
        throw std::runtime_error("The fields " + path + " cannot be written.");
      const std::size_t N = static_cast<std::size_t>(mesh.nodes);
      const auto x = fetchToHost(state.coordinates);
      const auto u = fetchToHost(state.velocity);
      const auto p = fetchToHost(state.pressure);
      const auto d = fetchToHost(state.displacement);
      const auto eta = fetchToHost(state.viscosity);
      file << "# vtk DataFile Version 3.0\nBlood of the aneurysm, step " << step
           << "\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS " << N << " double\n"
           << std::setprecision(9);
      for (std::size_t i = 0; i < N; ++i)
        file << x[i] << ' ' << x[i + N] << ' ' << x[i + 2 * N] << '\n';
      file << "CELLS " << mesh.cells << ' ' << 5 * mesh.cells << '\n';
      for (int c = 0; c < mesh.cells; ++c)
      {
        file << 4;
        for (int a = 0; a < 4; ++a)
          file << ' ' << mesh.cellVertices[4 * c + a];
        file << '\n';
      }
      static constexpr int Tetrahedron = 10; // Type of the cell in the VTK format.
      file << "CELL_TYPES " << mesh.cells << '\n';
      for (int c = 0; c < mesh.cells; ++c)
        file << Tetrahedron << '\n';
      file << "POINT_DATA " << N << "\nVECTORS velocity double\n";
      for (std::size_t i = 0; i < N; ++i)
        file << u[i] << ' ' << u[i + N] << ' ' << u[i + 2 * N] << '\n';
      file << "VECTORS displacement double\n";
      for (std::size_t i = 0; i < N; ++i)
        file << d[i] << ' ' << d[i + N] << ' ' << d[i + 2 * N] << '\n';
      file << "SCALARS pressure double 1\nLOOKUP_TABLE default\n";
      for (std::size_t i = 0; i < N; ++i)
        file << p[i] << '\n';
      file << "SCALARS viscosity double 1\nLOOKUP_TABLE default\n";
      for (std::size_t i = 0; i < N; ++i)
        file << eta[i] << '\n';
      if (data.rheology == Rheology::Viscoelastic)
      {
        // Trace of the conformation: that of the exponential of its logarithm.
        const auto psi = fetchToHost(rheology->getLogConformation());
        file << "SCALARS conformation_trace double 1\nLOOKUP_TABLE default\n";
        for (std::size_t i = 0; i < N; ++i)
        {
          Eigen::Matrix3d s;
          s << psi[i], psi[i + 3 * N], psi[i + 4 * N], psi[i + 3 * N], psi[i + N],
            psi[i + 5 * N], psi[i + 4 * N], psi[i + 5 * N], psi[i + 2 * N];
          const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(
            s, Eigen::EigenvaluesOnly);
          file << solver.eigenvalues().array().exp().sum() << '\n';
        }
      }
    }
  };

  Simulation::Simulation(
    const Case& data, const BloodOptions& options, RunControls controls)
    : m_data(std::make_unique<Data>(data, options, std::move(controls)))
  {
    Data& m = *m_data;
    Run::requireOneProcess();
    if (m.lumen.openingArea.size() != static_cast<std::size_t>(m.mesh.openings))
      throw std::logic_error("The wall and the blood do not have the same openings.");

    // ---- Ventricle of the inlet and reference pressure ----
    m.reference = data.referencePressure;
    if (!m.controls.inletPressure || !(m.reference > 0))
    {
      const Real mean = m.ventricle.warmUp(data.warmUpBeats);
      if (!(m.reference > 0))
        m.reference = mean;
    }

    // ---- Wall ----
    m.readsPreload = !data.preload.empty() ||
      std::filesystem::exists(data.results + "/preload_" + data.sac + ".bin");
    m.preload = prepareWall(data, m.lumen, m.reference, m.wall);
    {
      std::vector<char> isSac(m.lumen.surface.points.size(), 0);
      for (std::size_t t = 0; t < m.lumen.surface.triangles.size(); ++t)
      {
        if (m.lumen.surface.region[t] != Region::Sac)
          continue;
        for (const int v : m.lumen.surface.triangles[t])
          isSac[static_cast<std::size_t>(v)] = 1;
      }
      for (std::size_t v = 0; v < isSac.size(); ++v)
      {
        if (isSac[v])
          m.sacVertices.push_back(static_cast<int>(v));
      }
    }
    // The vertices of the wall are those of the blood: the same place, the same order.
    const std::size_t N = static_cast<std::size_t>(m.mesh.nodes);
    std::size_t onWall = 0;
    for (const int flag : m.mesh.onWall)
      onWall += flag ? 1 : 0;
    if (onWall != m.lumen.vertex.size())
      throw std::logic_error("The wall and the blood do not share their vertices.");
    for (std::size_t v = 0; v < m.lumen.vertex.size(); ++v)
    {
      const std::size_t i = static_cast<std::size_t>(m.lumen.vertex[v]);
      static constexpr Real Same = 1e-12;
      for (std::size_t k = 0; k < 3; ++k)
      {
        if (!m.mesh.onWall[i] ||
          std::abs(m.mesh.coordinates[i + k * N] - m.lumen.surface.points[v](k)) >
            Same * m.lumen.getDiameter())
          throw std::logic_error("A vertex of the wall is not where the blood has it.");
      }
    }

    // ---- Coupling ----
    const Real alpha = m.scheme.getCoefficient();
    m.coupling = std::make_unique<WallCoupling>(m.wall, m.lumen.surface.points, alpha);
    const Real start =
      m.controls.startPressure < 0 ? m.reference : m.controls.startPressure;
    m.coupling->setPressure(start);
    m.sweeps = std::make_unique<CouplingSweeps>(*m.coupling, data.coupling,
      data.acceleration, getWaveImpedance(data, m.lumen.getDiameter()),
      m.lumen.getDiameter(), data.largestChange);

    // ---- Blood ----
    BloodLaw law = options.getLaw(data);
    law.isCarriedRelative = m.controls.isCarriedRelative;
    m.state = makeBloodState(m.mesh);
    m.system = std::make_unique<FlowSystem>(m.state);
    m.solver = std::make_unique<FlowSolver>(*m.system, m.mesh.nodes);
    m.mover = std::make_unique<MeshMover>(m.mesh);
    m.rheology = std::make_unique<BloodRheology>(m.state, law);
    m.nodal.assign(3 * N, 0.0);
    ::Kokkos::deep_copy(m.state.pressure, start);
    ::Kokkos::deep_copy(m.state.pressureNext, start);
    m.stepData.dt = data.dt;
    m.stepData.density = data.density;
    m.stepData.law = law.law;
    m.stepData.robin = alpha;
    m.stepData.inletDamping = options.inletDamping;
    m.stepData.tractionSign = m.controls.tractionSign;
    // The wall of the preload is at most a hundredth of a diameter from the observed
    // lumen: the mesh starts on the wall, at rest.
    m.moveMesh(data.dt);
    ::Kokkos::deep_copy(m.state.displacementOld, m.state.displacement);
    ::Kokkos::deep_copy(m.state.meshVelocity, Real(0));
    ::Kokkos::deep_copy(m.state.wallVelocity, Real(0));
    setCellVolumes(m.state, m.state.volumeOld);
    ::Kokkos::deep_copy(m.state.volumeNew, m.state.volumeOld);

    // ---- Outlets ----
    for (std::size_t k = 0; k < data.labels.outlets.size(); ++k)
      m.windkessels.emplace_back(data.outlets[k], m.reference);
    m.profiles.resize(m.windkessels.size());

    // ---- Output ----
    m.energy.wallKinetic = m.wall.getKineticEnergy();
    m.energy.wallElastic = m.wall.getElasticEnergy();
    for (const Windkessel& windkessel : m.windkessels)
      m.energy.outletEnergy += windkessel.getEnergy();
    if (m.controls.writesFiles)
    {
      const std::string name = data.getName();
      m.history = std::make_unique<History>(data.results + "/history_" + name + ".csv");
      m.energies =
        std::make_unique<EnergyHistory>(data.results + "/energy_" + name + ".csv");
      if (data.saveEvery > 0)
        m.writeFields();
    }
    if (!m.controls.isQuiet)
    {
      Rodin::Alert::Info() << "Artery with an aneurysm on " << Exec::name() << ", sac "
                           << data.sac << ", blood " << getName(data.rheology) << ": "
                           << m.mesh.nodes << " vertices of blood, "
                           << m.wall.getVertexCount() << " of wall, reference pressure "
                           << m.reference << " Pa, preload "
                           << (m.readsPreload ? "read" : "computed") << " ("
                           << m.preload.rootMeanSquare << " D from the observed lumen"
                           << (m.readsPreload ? "" : "; " + m.preload.describeSearch())
                           << ")" << Rodin::Alert::Raise;
      Rodin::Alert::Info() << "The shell is a " << m.wall.describe()
                           << Rodin::Alert::Raise;
      m.scheme.print();
    }
  }

  Simulation::~Simulation() = default;

  const StepRecord& Simulation::advance()
  {
    Data& m = *m_data;
    const Real dt = m.data.dt;
    ++m.step;
    const Real time = static_cast<Real>(m.step) * dt;
    Real inletPressure = 0;
    if (m.controls.inletPressure)
      inletPressure = m.controls.inletPressure(time);
    else
    {
      m.ventricle.advance(dt);
      inletPressure =
        getInletPressure(m.reference, m.ventricle.getPressure(), time, m.data.ramp);
    }
    m.stepData.inletPressure = inletPressure;
    std::vector<Windkessel::Law> laws;
    for (const Windkessel& windkessel : m.windkessels)
      laws.push_back(windkessel.getLaw(dt));

    // The linear solver reads its options in the first step.
    Run::warnUnreadOptions();
    m.coupling->beginStep(dt);
    ::Kokkos::deep_copy(m.state.displacementOld, m.state.displacement);
    const auto report = m.sweeps->advance(
      [&] {
        const Timer timer(m.seconds[WallStage]);
        return m.coupling->solveWall();
      },
      [&] { m.moveMesh(dt); }, [&] { m.solveBlood(laws); }, dt);

    // ---- Integrals of the blood, with the data of its last solve ----
    m.sums = getBloodSums(m.state, m.stepData);
    const BloodSums& sums = m.sums;
    StepRecord record;
    EnergyRecord energy;
    record.time = energy.time = time;
    record.inletPressure = inletPressure;
    record.inletFlow = -sums.openings[0].flow;
    energy.kinetic = sums.kinetic;
    energy.kineticRate = (sums.kinetic - sums.kineticOld) / dt;
    energy.inletPower = sums.openings[0].pressurePower;
    energy.tangentialPower = -sums.openings[0].dampingPower;
    energy.kineticOutflow = -sums.openings[0].outflowPower;
    for (std::size_t k = 0; k < m.windkessels.size(); ++k)
    {
      const OpeningSums& outlet = sums.openings[k + 1];
      record.outletFlow[k] = outlet.flow;
      if (m.stepData.outletResistance[k] > 0)
      {
        m.profiles[k].update(outlet.area, outlet.flow,
          -outlet.resistancePower / m.stepData.outletResistance[k]);
      }
      energy.outletPower -= outlet.pressurePower + outlet.resistancePower;
      energy.kineticOutflow -= outlet.outflowPower;
      energy.windkesselDissipation += m.windkessels[k].advance(outlet.flow, dt) / dt;
      record.outletPressure[k] = m.windkessels[k].getOutletPressure();
      energy.windkesselPower += record.outletPressure[k] * outlet.flow;
      energy.outletEnergy += m.windkessels[k].getEnergy();
    }
    energy.viscousPower = sums.viscousPower;
    energy.stressPower = sums.stressPower;
    energy.timeDissipation = sums.timePower;
    energy.stabilizationPower = sums.stabilizationPower;
    energy.bloodWallPower = sums.interfacePower;
    energy.wallPower = m.coupling->getWallPower();
    energy.solverPower = m.system->getResidualPower();

    m.coupling->endStep();
    m.stress = m.rheology->correct(m.state, dt);
    energy.wallKinetic = m.wall.getKineticEnergy();
    energy.wallElastic = m.wall.getElasticEnergy();

    record.sacVolume = m.wall.getSacVolume(m.wall.getLumen());
    record.lumenVolume = m.meshReport.volume;
    for (int v = 0; v < m.wall.getVertexCount(); ++v)
    {
      record.largestDisplacement =
        std::max(record.largestDisplacement, m.coupling->getMeshDisplacement(v).norm());
    }
    for (const int v : m.sacVertices)
    {
      record.sacDisplacement =
        std::max(record.sacDisplacement, m.coupling->getMeshDisplacement(v).norm());
    }
    record.bloodEnergy = energy.kinetic;
    record.wallKinetic = energy.wallKinetic;
    record.wallElastic = energy.wallElastic;
    record.outletEnergy = energy.outletEnergy;
    record.boundaryPower = energy.inletPower - energy.outletPower;
    record.viscousPower = energy.viscousPower + energy.stressPower;
    record.interfacePower = energy.wallPower;
    record.slip = sums.slip;
    record.iterations = report.iterations;
    record.change = report.change;
    if (!std::isfinite(energy.getEnergy()) || !std::isfinite(record.slip) ||
      !std::isfinite(sums.largestSpeed))
    {
      throw std::runtime_error("The energy of step " + std::to_string(m.step) +
        " is not a number. Reduce -aneurysm_dt or raise -aneurysm_coupling_iterations.");
    }
    m.record = record;
    m.energy = energy;

    // ---- The step is done: its end is the start of the next one ----
    ::Kokkos::deep_copy(m.state.velocity, m.state.next);
    ::Kokkos::deep_copy(m.state.pressure, m.state.pressureNext);
    ::Kokkos::deep_copy(m.state.volumeOld, m.state.volumeNew);
    if (m.history)
    {
      m.history->write(record);
      m.energies->write(energy);
      if (m.data.saveEvery > 0 &&
        (m.step % m.data.saveEvery == 0 || m.step == m.data.steps))
        m.writeFields();
    }
    return m.record;
  }

  void Simulation::run()
  {
    Data& m = *m_data;
    static constexpr std::size_t Printed = 50; // Steps that a run prints, about.
    const std::size_t every = std::max<std::size_t>(1, m.data.steps / Printed);
    while (m.step < m.data.steps)
    {
      const StepRecord& record = advance();
      if (!m.controls.isQuiet && (m.step % every == 0 || m.step == m.data.steps))
      {
        Rodin::Alert::Info() << "Step " << m.step << ", t " << record.time << " s: inlet "
                             << record.inletPressure << " Pa, flow in "
                             << record.inletFlow << " and out "
                             << record.outletFlow[0] + record.outletFlow[1]
                             << " m^3/s, largest displacement "
                             << record.largestDisplacement << " m, slip " << record.slip
                             << " m/s, " << record.iterations << " coupling iterations, "
                             << m.meshReport.capIterations << " and "
                             << m.meshReport.iterations << " of the mesh"
                             << Rodin::Alert::Raise;
      }
    }
    m.sweeps->printUnfinishedSteps();
  }

  const StepRecord& Simulation::getRecord() const
  {
    return m_data->record;
  }

  const EnergyRecord& Simulation::getEnergy() const
  {
    return m_data->energy;
  }

  const BloodSums& Simulation::getSums() const
  {
    return m_data->sums;
  }

  const StressReport& Simulation::getStress() const
  {
    return m_data->stress;
  }

  const MeshReport& Simulation::getMeshReport() const
  {
    return m_data->meshReport;
  }

  const StepData& Simulation::getStepData() const
  {
    return m_data->stepData;
  }

  const BloodState& Simulation::getState() const
  {
    return m_data->state;
  }

  const BloodMesh& Simulation::getMesh() const
  {
    return m_data->mesh;
  }

  BloodRheology& Simulation::getRheology()
  {
    return *m_data->rheology;
  }

  FlowSystem& Simulation::getSystem()
  {
    return *m_data->system;
  }

  WallCoupling& Simulation::getCoupling()
  {
    return *m_data->coupling;
  }

  const Lumen& Simulation::getLumen() const
  {
    return m_data->lumen;
  }

  Real Simulation::getReferencePressure() const
  {
    return m_data->reference;
  }

  Real Simulation::getRobin() const
  {
    return m_data->scheme.getCoefficient();
  }

  const PreloadReport& Simulation::getPreload() const
  {
    return m_data->preload;
  }

  bool Simulation::readsPreload() const
  {
    return m_data->readsPreload;
  }

  std::size_t Simulation::getStep() const
  {
    return m_data->step;
  }

  std::size_t Simulation::getLinearIterations() const
  {
    return m_data->linearIterations;
  }

  Real Simulation::getSeconds(int stage) const
  {
    return m_data->seconds[stage];
  }
}

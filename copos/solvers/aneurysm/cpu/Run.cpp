/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Run.cpp
 * @brief Time loop of the artery with an aneurysm on the CPU.
 */
#include "Run.h"

#include <chrono>

#include <Rodin/Alert.h>

#include "BloodBalance.h"
#include "BloodElasticity.h"
#include "Copos/Aneurysm/CouplingSweeps.h"
#include "Copos/Aneurysm/RheologyOutput.h"
#include "Copos/Flow/CarreauYasuda.h"
#include "Copos/Run/Program.h"

namespace Copos::Aneurysm
{
  namespace
  {
    /// @brief Adds the time of a piece of a step to a total.
    class Timer
    {
      public:
        /// @brief Starts the clock. @param[in,out] total Seconds that it adds to.
        explicit Timer(Real& total)
          : m_total(total),
            m_start(std::chrono::steady_clock::now())
        {}

        /// @brief Adds the time since the start.
        ~Timer()
        {
          m_total +=
            std::chrono::duration<Real>(std::chrono::steady_clock::now() - m_start)
              .count();
        }

      private:
        Real& m_total; ///< Seconds of the piece.
        std::chrono::steady_clock::time_point m_start; ///< Start of this call.
    };

    /**
     * @brief Writes the lumen face of the wall as a legacy VTK file.
     * @param[in] path File.
     * @param[in] lumen Wall of the mesh.
     * @param[in] coupling Wall side of the coupling.
     * @param[in] shear Shear stress of the blood at the vertices of the wall.
     */
    void writeWall(const std::string& path, const Lumen& lumen, WallCoupling& coupling,
      const WallShear& shear)
    {
      const ShellWall& wall = coupling.getWall();
      const int count = wall.getVertexCount();
      const auto& triangles = lumen.surface.triangles;
      std::ofstream file(path);
      if (!file)
        throw std::runtime_error("The file " + path + " cannot be written.");
      file << "# vtk DataFile Version 3.0\nLumen face of the wall\nASCII\n"
           << "DATASET POLYDATA\nPOINTS " << count << " double\n"
           << std::setprecision(12);
      for (int v = 0; v < count; ++v)
        file << wall.getPosition(v).transpose() << '\n';
      file << "POLYGONS " << triangles.size() << ' ' << 4 * triangles.size() << '\n';
      for (const auto& t : triangles)
        file << "3 " << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
      file << "CELL_DATA " << triangles.size() << "\nSCALARS region int 1\n"
           << "LOOKUP_TABLE default\n";
      for (const Region region : lumen.surface.region)
        file << static_cast<int>(region) << '\n';
      file << "POINT_DATA " << count << "\nVECTORS displacement double\n";
      for (int v = 0; v < count; ++v)
        file << coupling.getMeshDisplacement(v).transpose() << '\n';
      file << "SCALARS wall_pressure double 1\nLOOKUP_TABLE default\n";
      for (int v = 0; v < count; ++v)
        file << wall.getState()(ShellWall::Unknowns * v + 3) << '\n';
      file << "VECTORS wss double\n";
      for (const Vector3& stress : shear.getStress())
        file << stress.transpose() << '\n';
      file << "SCALARS wall_viscosity double 1\nLOOKUP_TABLE default\n";
      for (const Real viscosity : shear.getViscosity())
        file << viscosity << '\n';
    }

    /// @brief History of the energies of a run as a CSV file.
    class EnergyHistory
    {
      public:
        /// @brief Opens the file and writes its columns. @param[in] path File.
        explicit EnergyHistory(const std::string& path)
          : m_file(path)
        {
          if (!m_file)
            throw std::runtime_error("The history " + path + " cannot be written.");
          m_file << "t,kinetic,wall_kinetic,wall_elastic,outlet_energy,inlet_power,"
                    "outlet_power,windkessel_power,windkessel_dissipation,viscous_power,"
                    "stabilization_power,time_dissipation,kinetic_outflow,"
                    "tangential_power,"
                    "blood_wall_power,wall_power,blood_remainder,wall_remainder\n"
                 << std::setprecision(12);
        }

        /**
         * @brief Writes a step.
         * @param[in] r Energies of the step.
         * @param[in] last Those of the step before.
         */
        void write(const EnergyRecord& r, const EnergyRecord& last)
        {
          m_file << r.time << ',' << r.kinetic << ',' << r.wallKinetic << ','
                 << r.wallElastic << ',' << r.outletEnergy << ',' << r.inletPower << ','
                 << r.outletPower << ',' << r.windkesselPower << ','
                 << r.windkesselDissipation << ',' << r.viscousPower << ','
                 << r.stabilizationPower << ',' << r.timeDissipation << ','
                 << r.kineticOutflow << ',' << r.tangentialPower << ','
                 << r.bloodWallPower << ',' << r.wallPower << ','
                 << r.getBloodRemainder(last) << ',' << r.getWallRemainder(last) << '\n';
          m_file.flush();
        }

      private:
        std::ofstream m_file; ///< CSV file.
    };

    const char* const ShearRateField = "ShearRate"; ///< Shear rate of the blood (1/s).
    const char* const ViscosityField = "Viscosity"; ///< Viscosity of the law (Pa s).
    const char* const StressField = "ElasticStress"; ///< Norm of the elastic stress (Pa).
    const char* const EnergyField = "ElasticEnergy"; ///< Elastic energy (J/m^3).
    const char* const WeissenbergField = "Weissenberg"; ///< Weissenberg number.

    /**
     * @brief Displacement of the vertices of the wall that moves the mesh.
     * @param[in] coupling Wall side of the coupling.
     * @return Three components per vertex of the wall (m).
     */
    Eigen::VectorXd getMeshDisplacement(WallCoupling& coupling)
    {
      const int count = coupling.getWall().getVertexCount();
      Eigen::VectorXd displacement(3 * count);
      for (int v = 0; v < count; ++v)
        displacement.segment<3>(3 * v) = coupling.getMeshDisplacement(v);
      return displacement;
    }

    /// @brief Stops the run when an option of the program has not been read by anybody.
    void requireKnownOptions()
    {
      const std::string unknown = Run::getUnreadOptions([](const std::string& name) {
        return name.starts_with("aneurysm_") && !Run::getDefaultOptions().contains(name);
      });
      if (!unknown.empty())
      {
        throw std::invalid_argument("Nobody has read these options:" + unknown +
          ". Check their spelling: the run would not be the one asked for.");
      }
    }
  }

  void BloodOptions::readOptions()
  {
    const std::string p = "-aneurysm_";
    Run::readOption(p + "cy_mu0", carreau.mu0, 1.0e-9);
    Run::readOption(p + "cy_lambda", carreau.lambda, 0.0);
    Run::readOption(p + "cy_n", carreau.n, 0.0, 1.0);
    Run::readOption(p + "cy_a", carreau.yasuda, 1.0e-3);
    std::string model = elastic.model == ElasticModel::Owens ? "owens" : "oldroyd";
    Run::readOption(p + "ve_model", model);
    elastic.model = ElasticLaw::getModel(model);
    Run::readOption(p + "ve_solvent_viscosity", elastic.solventViscosity, 1.0e-9);
    Run::readOption(p + "ve_cell_relaxation", elastic.cellRelaxation, 1.0e-9);
    Run::readOption(p + "ve_polymer_viscosity", elastic.polymerViscosity, 0.0);
    Run::readOption(p + "ve_relaxation", elastic.relaxation, 1.0e-12);
    Run::readOption(p + "ve_ptt", elastic.ptt, 0.0);
    Run::readOption(p + "ve_devss", elastic.devss, 0.0);
    Run::readOption(p + "ve_implicit", elastic.implicit, 0.0);
    Run::readOption(p + "inlet_tangential_damping", tangentialDamping, 0.0);
    Run::readOption(p + "mesh_stiffening", meshStiffening, 0.0);
  }

  RunResult run(
    const Case& data, const BloodOptions& options, const RunControls& controls)
  {
    Run::requireOneProcess();
    using Rodin::Alert::Info;
    using Rodin::Alert::Raise;
    RunResult result;
    const Real dt = data.dt;
    const bool isElastic = data.rheology == Rheology::Viscoelastic;

    // ---- Ventricle of the inlet and reference pressure ----
    const bool usesVentricle = !controls.inletPressure;
    VentricleInlet ventricle;
    Real reference = data.referencePressure;
    if (usesVentricle || !(reference > 0))
    {
      const Real mean = ventricle.warmUp(data.warmUpBeats);
      if (!(reference > 0))
        reference = mean;
    }
    result.referencePressure = reference;

    // ---- Wall ----
    const BoundaryFaces faces = readMedit(data.mesh, data.meshScale);
    const Lumen lumen = extractLumen(faces, data.labels);
    ShellWall wall(lumen.surface, data.wall);
    result.readsPreload = !data.preload.empty() ||
      std::filesystem::exists(data.results + "/preload_" + data.sac + ".bin");
    result.preload = prepareWall(data, lumen, reference, wall);
    result.diameter = lumen.getDiameter();
    std::vector<int> sacVertices;
    {
      std::vector<char> isSac(lumen.surface.points.size(), 0);
      for (std::size_t t = 0; t < lumen.surface.triangles.size(); ++t)
      {
        if (lumen.surface.region[t] != Region::Sac)
          continue;
        for (const int v : lumen.surface.triangles[t])
          isSac[v] = 1;
      }
      for (std::size_t v = 0; v < isSac.size(); ++v)
      {
        if (isSac[v])
          sacVertices.push_back(static_cast<int>(v));
      }
    }

    // ---- Coupling ----
    const Real impedance = getWaveImpedance(data, lumen.getDiameter());
    const Coupling::ExplicitCoupling scheme(data.coupling, impedance);
    const Real alpha = scheme.getCoefficient();
    result.robin = alpha;
    WallCoupling coupling(wall, lumen.surface.points, alpha);
    const Real start = controls.startPressure < 0 ? reference : controls.startPressure;
    coupling.setPressure(start);

    // ---- Blood ----
    CarreauYasudaLaw carreau = options.carreau;
    carreau.muInf = data.viscosity;
    if (data.rheology != Rheology::Newtonian && !(carreau.mu0 > carreau.muInf))
    {
      throw std::invalid_argument(
        "The viscosity at rest of Carreau-Yasuda, -aneurysm_cy_mu0, must be above the "
        "plateau -aneurysm_viscosity.");
    }
    const auto carreauViscosity = [carreau](Real squaredShear) {
      return Flow::getCarreauYasuda(carreau, squaredShear).value;
    };
    const ElasticLaw& elastic = options.elastic;
    Blood::Parameters parameters{.mesh = data.mesh,
      .meshScale = data.meshScale,
      .labels = data.labels,
      .density = data.density,
      .dt = dt,
      .robin = alpha,
      .tangentialDamping = options.tangentialDamping,
      .meshStiffening = options.meshStiffening};
    switch (data.rheology)
    {
      case Rheology::Newtonian:
        parameters.viscosity = [mu = data.viscosity](Real) { return mu; };
        break;
      case Rheology::CarreauYasuda:
        parameters.viscosity = carreauViscosity;
        break;
      case Rheology::Viscoelastic:
        // The momentum has the solvent; the stabilisation sees the whole viscosity.
        parameters.viscosity = [mu = elastic.solventViscosity](Real) { return mu; };
        if (elastic.model == ElasticModel::Owens)
          parameters.stabilizationViscosity = carreauViscosity;
        else
        {
          parameters.stabilizationViscosity = [mu = elastic.solventViscosity +
                                                  elastic.polymerViscosity](
                                                Real) { return mu; };
        }
        break;
    }
    Blood blood(parameters, faces, lumen);
    blood.start(start, getMeshDisplacement(coupling));
    const BloodMesh& mesh = blood.getMesh();
    const std::array<int, 2> walls{data.labels.artery, data.labels.sac};

    std::unique_ptr<BloodElasticity> elasticity;
    if (isElastic)
    {
      elasticity =
        std::make_unique<BloodElasticity>(BloodElasticity::Parameters{.law = elastic,
                                            .carreau = carreau,
                                            .dt = dt,
                                            .inlet = data.labels.inlet,
                                            .outlets = data.labels.outlets,
                                            .walls = {walls[0], walls[1]}},
          mesh);
    }

    // ---- Shear stress of the wall and rheology, which only read the fields ----
    BloodShear::Law shearLaw;
    shearLaw.lowShear = data.lowShear;
    switch (data.rheology)
    {
      case Rheology::Newtonian:
        shearLaw.viscosity = [mu = data.viscosity](Real) { return mu; };
        break;
      case Rheology::CarreauYasuda:
        shearLaw.viscosity = [carreauViscosity](Real shearRate) {
          return carreauViscosity(shearRate * shearRate);
        };
        break;
      case Rheology::Viscoelastic:
        shearLaw.viscosity = [model = elasticity.get()](Real shearRate) {
          return model->getSteadyViscosity(shearRate);
        };
        shearLaw.stressViscosity = [mu = elastic.solventViscosity](Real) { return mu; };
        shearLaw.relaxation = [model = elasticity.get()](Real shearRate) {
          return model->getRelaxation(shearRate);
        };
        break;
    }
    BloodShear shear(shearLaw, mesh, lumen.surface);
    shear.update(0.0, blood.getVelocity(), elasticity.get());
    ShearIndices indices(shear.getWall().getVertexCount());
    BeatSums beatSums;
    const std::size_t indicesSteps = getIndicesSteps(data);

    // ---- Outlets ----
    const std::size_t outletCount = data.labels.outlets.size();
    std::vector<Windkessel> windkessels;
    for (std::size_t k = 0; k < outletCount; ++k)
      windkessels.emplace_back(data.outlets[k], reference);
    const auto getOutletEnergy = [&] {
      Real energy = 0;
      for (const Windkessel& windkessel : windkessels)
        energy += windkessel.getEnergy();
      return energy;
    };

    // ---- Output ----
    const std::string name = data.getName();
    History history(data.results + "/history_" + name + ".csv");
    EnergyHistory energies(data.results + "/energy_" + name + ".csv");
    RheologyHistory rheology(data.results + "/rheology_" + name + ".csv");
    BeatHistory beats(data.results + "/beats_" + name + ".csv");
    const std::string fields = data.results + "/fields_" + name;
    const auto writeFields = [&](std::size_t step) {
      blood.setScalar(ShearRateField, shear.getShearRate());
      blood.setScalar(ViscosityField, shear.getViscosity());
      if (elasticity)
      {
        blood.setScalar(elasticity->getTrace());
        blood.setScalar(StressField, shear.getElasticStress());
        blood.setScalar(EnergyField, shear.getElasticEnergy());
        blood.setScalar(WeissenbergField, shear.getWeissenberg());
      }
      blood.write(step * dt);
      writeWall(fields + "_wall_" + std::to_string(step) + ".vtk", lumen, coupling,
        shear.getWall());
    };
    if (data.saveEvery > 0)
    {
      std::vector<std::string> scalars{ShearRateField, ViscosityField};
      if (isElastic)
      {
        scalars.insert(scalars.end(),
          {Blood::DefaultScalar, StressField, EnergyField, WeissenbergField});
      }
      blood.openOutput(fields + "_fluid", scalars);
      writeFields(0);
    }
    // A window of the indices ends: a line of its file and its fields on the wall.
    const auto closeWindow = [&](bool isComplete) {
      const BeatRecord beat = makeBeatRecord(result.beats.size() + 1, isComplete, indices,
        beatSums, shear.getWall(), data.lowShear);
      beats.write(beat);
      writeIndices(
        data.results + "/indices_" + name + "_beat" + std::to_string(beat.beat) + ".vtk",
        shear.getWallPoints(), shear.getWall(), indices);
      result.beats.push_back(beat);
      if (!controls.isQuiet)
      {
        static constexpr int Sac = static_cast<int>(Region::Sac);
        Info() << "Window " << beat.beat << " of the wall shear stress, " << beat.seconds
               << " s" << (isComplete ? "" : " (not complete)") << ": on the sac TAWSS "
               << beat.tawss[Sac] << " Pa, OSI " << beat.osi[Sac] << ", "
               << 100 * beat.lowShearArea << " % of its area below " << data.lowShear
               << " Pa; mean viscosity " << beat.viscosity << " Pa s, mean shear rate "
               << beat.shearRate << " 1/s" << Raise;
      }
      indices.reset();
      beatSums = BeatSums();
    };
    if (!controls.isQuiet)
    {
      Info() << "Artery with an aneurysm, sac " << data.sac << ", blood "
             << getName(data.rheology) << ": " << mesh.getVertexCount()
             << " vertices of blood, " << wall.getVertexCount()
             << " of wall, reference pressure " << reference << " Pa, preload "
             << (result.readsPreload ? "read" : "computed") << " ("
             << result.preload.rootMeanSquare << " D from the observed lumen"
             << (result.readsPreload ? "" : "; " + result.preload.describeSearch()) << ")"
             << Raise;
      Info() << "The shell is a " << wall.describe() << Raise;
      scheme.print();
    }

    EnergyRecord last;
    last.kinetic = getKineticEnergy(mesh, blood.getVelocity(), data.density);
    last.wallKinetic = wall.getKineticEnergy();
    last.wallElastic = wall.getElasticEnergy();
    last.outletEnergy = getOutletEnergy();
    result.energy.push_back(last);

    // Profile of each outlet, and the resistance of its last solve (Pa s/m).
    std::vector<OutletProfile> profiles(outletCount);
    std::vector<Real> resistances(outletCount, 0.0);

    // ---- Time steps ----
    CouplingSweeps sweeps(coupling, data.coupling, data.acceleration, impedance,
      result.diameter, data.largestChange);
    Eigen::VectorXd tractionOfBlood = coupling.getTraction();
    for (std::size_t step = 1; step <= data.steps; ++step)
    {
      const Real time = step * dt;
      Real inletPressure = 0;
      if (usesVentricle)
      {
        ventricle.advance(dt);
        inletPressure =
          getInletPressure(reference, ventricle.getPressure(), time, data.ramp);
      }
      else
      {
        inletPressure = controls.inletPressure(time);
      }
      std::vector<Windkessel::Law> laws;
      for (const Windkessel& windkessel : windkessels)
        laws.push_back(windkessel.getLaw(dt));

      coupling.beginStep(dt);
      std::vector<Real> changes;
      std::vector<Real> slips;
      const auto solveWall = [&] {
        const Timer timer(result.wallSeconds);
        try
        {
          changes.push_back(coupling.solveWall());
        }
        catch (const std::runtime_error& error)
        {
          throw std::runtime_error(std::string(error.what()) + " Step " +
            std::to_string(step) + ", coupling iteration " +
            std::to_string(changes.size() + 1) + ". Reduce -aneurysm_dt.");
        }
        return changes.back();
      };
      const auto moveMesh = [&] {
        const Timer timer(result.meshSeconds);
        blood.moveMesh(getMeshDisplacement(coupling));
      };
      const auto solveBlood = [&] {
        const Timer timer(result.bloodSeconds);
        blood.setOpening(data.labels.inlet, inletPressure, 0.0);
        for (std::size_t k = 0; k < outletCount; ++k)
        {
          // The resistance takes the present area of the outlet and is divided by the
          // factor of the profile: it then takes from the blood the power that the
          // windkessel receives. The factor is that of the end of the step before in
          // all the sweeps, which must solve one problem.
          const int label = data.labels.outlets[k];
          resistances[k] = laws[k].impedance * mesh.getArea(label) /
            (data.correctsOutletProfile ? profiles[k].getDivisor() : 1);
          blood.setOpening(label, laws[k].base, resistances[k]);
        }
        if (elasticity)
        {
          elasticity->predict(mesh, blood.getOldVelocity(), blood.getMeshVelocity());
          blood.setCellLaw(elasticity->getCellViscosity(), elasticity->getCellStress());
        }
        tractionOfBlood = coupling.getTraction();
        blood.setTraction(tractionOfBlood);
        blood.solve();
        blood.getWallVelocity(coupling.getBloodVelocity());
        Real slip = 0;
        for (int v = 0; v < wall.getVertexCount(); ++v)
        {
          slip = std::max(slip,
            (coupling.getBloodVelocity().segment<3>(3 * v) - coupling.getWallVelocity(v))
              .norm());
        }
        slips.push_back(slip);
      };
      const auto report = sweeps.advance(solveWall, moveMesh, solveBlood, dt);

      // ---- Flows and windkessels ----
      const auto& u = blood.getVelocity();
      const auto& uOld = blood.getOldVelocity();
      const auto& w = blood.getMeshVelocity();
      StepRecord record;
      EnergyRecord energy;
      record.time = energy.time = time;
      record.inletPressure = inletPressure;
      const OpeningFlow inlet = getOpeningFlow(
        mesh, data.labels.inlet, u, uOld, w, blood.getPressure(), data.density);
      record.inletFlow = -inlet.relative;
      energy.inletPower = -inletPressure * inlet.absolute;
      energy.kineticOutflow = inlet.kinetic;
      energy.tangentialPower = options.tangentialDamping * inlet.tangential;
      for (std::size_t k = 0; k < outletCount; ++k)
      {
        const OpeningFlow outlet = getOpeningFlow(
          mesh, data.labels.outlets[k], u, uOld, w, blood.getPressure(), data.density);
        record.outletFlow[k] = outlet.relative;
        profiles[k].update(outlet.area, outlet.relative, outlet.resisted);
        energy.outletPower +=
          laws[k].base * outlet.absolute + resistances[k] * outlet.resisted;
        energy.kineticOutflow += outlet.kinetic;
        energy.windkesselDissipation += windkessels[k].advance(outlet.relative, dt) / dt;
        record.outletPressure[k] = windkessels[k].getOutletPressure();
        energy.windkesselPower += record.outletPressure[k] * outlet.relative;
      }

      // ---- Energies ----
      BloodMesh::Field traction = BloodMesh::Field::Zero(3 * mesh.getVertexCount());
      for (std::size_t k = 0; k < mesh.wall.size(); ++k)
        traction.segment<3>(3 * mesh.wall[k]) = tractionOfBlood.segment<3>(3 * k);
      energy.kinetic = getKineticEnergy(mesh, u, data.density);
      energy.timeDissipation =
        getTimeDissipation(mesh, blood.getOldPoints(), u, uOld, data.density, dt);
      energy.viscousPower = getViscousPower(mesh, u, uOld, parameters.viscosity,
        elasticity ? elasticity->getCellViscosity() : std::vector<Real>());
      if (elasticity)
        energy.viscousPower -= getStressPower(mesh, u, elasticity->getCellStress());
      energy.stabilizationPower = blood.getStabilizationPower();
      energy.bloodWallPower = getWallPower(mesh, walls, u, w, traction, alpha);
      energy.wallPower = coupling.getWallPower();

      coupling.endStep();
      if (elasticity)
      {
        elasticity->correct(mesh, u);
        result.largestTrace =
          std::max(result.largestTrace, elasticity->getLargestTrace());
        result.smallestEigenvalue =
          std::min(result.smallestEigenvalue, elasticity->getSmallestEigenvalue());
      }
      energy.wallKinetic = wall.getKineticEnergy();
      energy.wallElastic = wall.getElasticEnergy();
      energy.outletEnergy = getOutletEnergy();
      {
        const Timer timer(result.shearSeconds);
        shear.update(time, u, elasticity.get());
        indices.add(dt, shear.getWall());
        beatSums.add(dt, shear.getBulk());
      }

      record.sacVolume = wall.getSacVolume(wall.getLumen());
      record.lumenVolume = mesh.getVolume();
      for (int v = 0; v < wall.getVertexCount(); ++v)
      {
        record.largestDisplacement =
          std::max(record.largestDisplacement, coupling.getMeshDisplacement(v).norm());
      }
      for (const int v : sacVertices)
      {
        record.sacDisplacement =
          std::max(record.sacDisplacement, coupling.getMeshDisplacement(v).norm());
      }
      record.slip = slips.back();
      record.bloodEnergy = energy.kinetic;
      record.wallKinetic = energy.wallKinetic;
      record.wallElastic = energy.wallElastic;
      record.outletEnergy = energy.outletEnergy;
      record.boundaryPower = energy.inletPower - energy.outletPower;
      record.viscousPower = energy.viscousPower;
      record.interfacePower = energy.wallPower;
      record.iterations = report.iterations;
      record.change = report.change;
      if (!std::isfinite(energy.getEnergy()) || !std::isfinite(record.slip))
      {
        throw std::runtime_error("The energy of step " + std::to_string(step) +
          " is not a number. Reduce -aneurysm_dt or raise "
          "-aneurysm_coupling_iterations.");
      }

      history.write(record);
      energies.write(energy, last);
      rheology.write(shear.getRecord());
      result.history.push_back(record);
      result.energy.push_back(energy);
      result.rheology.push_back(shear.getRecord());
      if (controls.observe)
      {
        controls.observe(StepView{step, lumen, blood, coupling, record, energy,
          elasticity.get(), profiles, slips, changes, shear});
      }
      last = energy;
      if (indices.getSteps() == indicesSteps)
        closeWindow(true);

      blood.commit();
      // The linear solvers have read their options in the first step: one that nobody
      // has read by now is misspelled, and the run would not be the one asked for.
      if (step == 1)
        requireKnownOptions();
      if (data.saveEvery > 0 && (step % data.saveEvery == 0 || step == data.steps))
        writeFields(step);
      if (!controls.isQuiet)
      {
        Info() << "Step " << step << " of " << data.steps << ": inlet " << inletPressure
               << " Pa and " << record.inletFlow << " m^3/s, outlets "
               << record.outletFlow[0] << " and " << record.outletFlow[1]
               << " m^3/s, largest displacement " << record.largestDisplacement
               << " m, slip " << record.slip << " m/s, " << report.iterations
               << " coupling iterations (change " << report.change << ")" << Raise;
      }
    }
    // A run shorter than a window leaves what it has, and its length says so.
    if (result.beats.empty() && indices.getSteps() > 0)
      closeWindow(false);
    sweeps.printUnfinishedSteps();
    result.unfinishedSteps = sweeps.getUnfinishedSteps();
    return result;
  }
}

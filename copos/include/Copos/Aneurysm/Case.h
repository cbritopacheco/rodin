/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Case.h
 * @brief Data of a run of the artery with an aneurysm, the ventricle of its inlet, the
 *        start of its wall and its history, shared by the CPU and the device programs.
 */
#ifndef COPOS_ANEURYSM_CASE_H
#define COPOS_ANEURYSM_CASE_H

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

#include "Copos/Aneurysm/LumenMesh.h"
#include "Copos/Aneurysm/Preload.h"
#include "Copos/Aneurysm/WallShear.h"
#include "Copos/Aneurysm/Windkessel.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/InterfaceQuasiNewton.h"
#include "Copos/Coupling/Options.h"
#include "Copos/Run/Options.h"

namespace Copos::Aneurysm
{
  /// @brief Law of the blood.
  enum class Rheology
  {
    Newtonian, ///< Constant viscosity.
    CarreauYasuda, ///< Viscosity that falls with the shear rate.
    Viscoelastic ///< Polymeric stress on top of a solvent.
  };

  /**
   * @brief Law of a name.
   * @param[in] name `N`, `CY` or `VE`, or the whole word in lower case.
   * @return The law.
   */
  inline Rheology getRheology(const std::string& name)
  {
    if (name == "N" || name == "newtonian")
      return Rheology::Newtonian;
    if (name == "CY" || name == "carreau")
      return Rheology::CarreauYasuda;
    if (name == "VE" || name == "viscoelastic")
      return Rheology::Viscoelastic;
    throw std::invalid_argument(
      "The rheology is N (Newtonian), CY (Carreau-Yasuda) or VE (viscoelastic), not " +
      name + ".");
  }

  /// @brief Short name of a law. @param[in] rheology Law. @return `N`, `CY` or `VE`.
  inline const char* getName(Rheology rheology)
  {
    switch (rheology)
    {
      case Rheology::Newtonian:
        return "N";
      case Rheology::CarreauYasuda:
        return "CY";
      default:
        return "VE";
    }
  }

  /**
   * @brief Data of a run.
   *
   * The options start with `-aneurysm_`. The two sacs differ only in `sac`; a run of
   * each of the three laws of the blood starts from the same state of its sac, which
   * `preload` names or which is computed and written into the results.
   * `-aneurysm_outlet_count 1` is for a tube, whose only outlet has the label of the
   * first one.
   */
  struct Case
  {
    std::string mesh; ///< MEDIT file of the blood.
    Real meshScale = 1.0e-3; ///< Factor of its coordinates; the meshes are in mm.
    LumenLabels labels; ///< Labels of the faces.

    std::string sac = "S"; ///< Sac of the wall: `H`, the stiffer one, or `S`.
    Rheology rheology = Rheology::Newtonian; ///< Law of the blood.
    Real density = 1060.0; ///< Density of the blood (kg/m^3).
    Real viscosity = 3.5e-3; ///< Viscosity, the one of high shear rate for CY (Pa s).

    Real dt = 1.0e-3; ///< Time step (s).
    std::size_t steps = 850; ///< Number of steps: one beat of the ventricle.
    std::size_t warmUpBeats = 8; ///< Beats of the ventricle alone before the run.

    /**
     * Pressure of the lumen at which the shape of the mesh was observed (Pa). Zero
     * takes the mean arterial pressure of the last beat of the warm-up: an image whose
     * phase is unknown is taken as the shape under the mean pressure.
     */
    Real referencePressure = 0.0;

    Real ramp = 0.05; ///< Time over which the inlet leaves the reference pressure (s).
    WindkesselParameters outlets[2]; ///< Windkessel of each outlet.
    ShellParameters wall; ///< Wall; `sac` chooses its sac.

    /**
     * Robin-Robin coupling. The sweeps of a step go on until the wall changes by less
     * than the tolerance over its largest motion in a step so far, and not a fixed
     * number of times: after a few sweeps blood still crosses the wall.
     */
    Coupling::Parameters coupling{.iterations = 20, .tolerance = 1.0e-3};

    /// Quasi-Newton acceleration of those sweeps; `isOn` zero leaves them plain.
    Coupling::QuasiNewtonParameters acceleration;

    /**
     * Largest change of the wall in the last sweep of a step, over its largest motion
     * in a step so far. Above it the sweeps do not contract and the run stops.
     */
    Real largestChange = 1.0;

    /// Whether the resistance of each outlet is divided by the factor of its profile.
    bool correctsOutletProfile = true;

    std::string preload; ///< File of the state of the wall; empty computes it.

    /// Most corrections of the search of the unloaded shape of the wall.
    int preloadCorrections = PreloadOptions().iterations;

    /**
     * Distance to the observed lumen, over the diameter of the inlet, at which that
     * search stops. It is not the goal of the protocol, which is PreloadReport's.
     */
    Real preloadTolerance = PreloadOptions().tolerance;

    std::string results = "results/aneurysm"; ///< Folder of the results.
    std::size_t saveEvery = 0; ///< Steps between fields written; zero writes none.

    /**
     * Steps of a window of the indices of the wall shear stress; zero takes a beat of
     * the ventricle, see getIndicesSteps().
     */
    std::size_t indicesSteps = 0;

    /// Shear stress below which the wall of the sac counts as of low shear (Pa).
    Real lowShear = LowShearStress;

    /// @brief Reads the options of the command line and checks them.
    void readOptions()
    {
      const std::string p = "-aneurysm_";
      Run::readOption(p + "mesh", mesh);
      Run::readOption(p + "mesh_scale", meshScale, 1.0e-12);
      std::size_t outletCount = labels.outlets.size();
      Run::readOption(p + "outlet_count", outletCount, 1, 2);
      labels.outlets.resize(outletCount);
      Run::readOption(p + "sac", sac);
      std::string law = Aneurysm::getName(rheology);
      Run::readOption(p + "rheology", law);
      rheology = getRheology(law);
      Run::readOption(p + "density", density, 1.0);
      Run::readOption(p + "viscosity", viscosity, 1.0e-9);
      Run::readTimeSteps(p + "dt", p + "steps", dt, steps);
      Run::readOption(p + "warm_up_beats", warmUpBeats);
      Run::readOption(p + "reference_pressure", referencePressure, 0.0);
      Run::readOption(p + "ramp", ramp, 0.0);
      for (int k = 0; k < 2; ++k)
      {
        const std::string o = p + "outlet" + std::to_string(k + 1) + "_";
        Run::readOption(o + "proximal", outlets[k].proximal, 0.0);
        Run::readOption(o + "distal", outlets[k].distal, 1.0);
        Run::readOption(o + "compliance", outlets[k].compliance, 1.0e-30);
        Run::readOption(o + "venous", outlets[k].venous);
      }
      Run::readOption(p + "wall_density", wall.density, 1.0);
      Run::readOption(p + "artery_thickness", wall.arteryThickness, 1.0e-9);
      // The law of the artery is rebuilt only when an option asks for another one.
      static constexpr Real SmallestYoung = 1.0;
      static constexpr Real LargestPoisson = 0.4999;
      Real young = ParentArteryYoung;
      Real poisson = ParentArteryPoisson;
      const bool changesYoung =
        Run::readOption(p + "artery_young", young, SmallestYoung);
      const bool changesPoisson =
        Run::readOption(p + "artery_poisson", poisson, 0.0, LargestPoisson);
      if (changesYoung || changesPoisson)
        wall.artery = WallMaterial::makeNeoHookean(young, poisson);
      Run::readOption(p + "sac_thickness", wall.sacThickness, 1.0e-9);
      Run::readOption(p + "external_pressure", wall.externalPressure);
      Run::readOption(p + "external_stiffness", wall.externalStiffness, 0.0);
      Run::readOption(p + "wall_stabilization", wall.stabilization, 0.0);
      Run::readOption(p + "wall_stabilization_across", wall.stabilizationAcross, 0.0);
      Run::readOption(p + "wall_beta", wall.scheme.beta);
      Run::readOption(p + "wall_gamma", wall.scheme.gamma, 0.5);
      Coupling::readOptions(coupling, "aneurysm_");
      Coupling::readOptions(acceleration, "aneurysm_");
      Run::readOption(p + "coupling_largest_change", largestChange, 0.0);
      Run::readOption(p + "outlet_profile_correction", correctsOutletProfile);
      Run::readOption(p + "preload", preload);
      Run::readOption(p + "preload_corrections", preloadCorrections, 0);
      Run::readOption(
        p + "preload_tolerance", preloadTolerance, 0.0, PreloadReport::DistanceGoal);
      Run::readOption(p + "results", results);
      Run::readOption(p + "save_every", saveEvery);
      Run::readOption(p + "indices_steps", indicesSteps);
      Run::readOption(p + "low_shear", lowShear, 0.0);
      wall.sac = makeSac(sac);
      if (mesh.empty())
        throw std::invalid_argument("Give the mesh of the blood with -aneurysm_mesh.");
    }

    /// @brief Name of the run. @return Sac and law, such as `H_CY`.
    std::string getName() const
    {
      return sac + "_" + Aneurysm::getName(rheology);
    }
  };

  /**
   * @brief Impedance of the pressure wave of the parent artery.
   *
   * It is @f$ \rho c @f$ with the speed of Moens and Korteweg
   * @f$ c = \sqrt{E e / (\rho D)} @f$, which relates the pressure and the velocity of a
   * wave that travels along the artery. The programs take the Robin coefficient as
   * `-aneurysm_robin_gamma` times it unless `-aneurysm_robin_alpha` gives it.
   *
   * @param[in] data Data of the run.
   * @param[in] diameter Diameter of the inlet (m).
   * @return Impedance (Pa s/m).
   */
  inline Real getWaveImpedance(const Case& data, Real diameter)
  {
    static constexpr Real YoungOverShear = 3.0;
    const Real young = YoungOverShear * data.wall.artery.getShearModulus();
    return data.density *
      std::sqrt(young * data.wall.arteryThickness / (data.density * diameter));
  }

  /**
   * @brief Ventricle of the inlet: its arterial pressure is the one of the inlet.
   *
   * It is the reduced ventricle of the coronary programs, with its own closed
   * circulation. The artery of the run is a small branch of that circulation, so the
   * flow that it takes is not fed back: the coupling is from the ventricle to the artery.
   */
  class VentricleInlet
  {
    public:
      /// @brief Builds the ventricle at rest.
      VentricleInlet()
        : m_input(Coronary::makeVentricleInput(
            Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda)),
          m_model(m_input)
      {
        Coronary::initializeVentricle(m_model, m_input);
      }

      /**
       * @brief Runs the ventricle alone until its beats repeat.
       *
       * The time step is always WarmUpStep and not that of the run: the mean pressure
       * is the reference of the preload, which must not depend on the step.
       *
       * @param[in] beats Number of beats.
       * @return Mean arterial pressure of the last beat (Pa).
       */
      Real warmUp(std::size_t beats)
      {
        const auto perBeat = static_cast<std::size_t>(std::llround(Period / WarmUpStep));
        Real mean = m_model.getState().par;
        for (std::size_t beat = 0; beat < beats; ++beat)
        {
          mean = 0;
          for (std::size_t step = 0; step < perBeat; ++step)
          {
            Coronary::advance(m_model, WarmUpStep);
            mean += m_model.getState().par / static_cast<Real>(perBeat);
          }
        }
        return mean;
      }

      /// @brief Advances a step. @param[in] dt Time step (s).
      void advance(Real dt)
      {
        Coronary::advance(m_model, dt);
      }

      /// @brief Arterial pressure. @return Pressure at the end of the last step (Pa).
      Real getPressure() const
      {
        return m_model.getState().par;
      }

      /// @brief State of the ventricle. @return Its unknowns.
      const Coronary::Ventricle::State& getState() const
      {
        return m_model.getState();
      }

      static constexpr Real Period = 0.85; ///< Length of a beat (s).

      static constexpr Real WarmUpStep = 1.0e-3; ///< Time step of the warm-up (s).

    private:
      Coronary::Ventricle::Input m_input; ///< Data of the ventricle.
      Coronary::Ventricle m_model; ///< Reduced model.
  };

  /**
   * @brief Steps of a window of the indices of the wall shear stress.
   * @param[in] data Data of the run.
   * @return `indicesSteps`, or the steps of a beat of the ventricle when it is zero.
   */
  inline std::size_t getIndicesSteps(const Case& data)
  {
    if (data.indicesSteps > 0)
      return data.indicesSteps;
    return static_cast<std::size_t>(
      std::max(std::llround(VentricleInlet::Period / data.dt), 1LL));
  }

  /**
   * @brief Pressure of the inlet during the start.
   * @param[in] reference Pressure of the preload (Pa).
   * @param[in] arterial Arterial pressure of the ventricle (Pa).
   * @param[in] time Time of the run (s).
   * @param[in] ramp Length of the start (s).
   * @return The reference at time zero, the arterial pressure after the ramp.
   */
  inline Real getInletPressure(Real reference, Real arterial, Real time, Real ramp)
  {
    if (time >= ramp)
      return arterial;
    const Real s = time / ramp;
    // Smooth step: no jump of the pressure or of its rate at either end.
    return reference + s * s * (3 - 2 * s) * (arterial - reference);
  }

  /**
   * @brief Leaves the wall in equilibrium with the reference pressure on the observed
   *        lumen.
   *
   * It reads the state of `-aneurysm_preload`, or else that of the results if a run of
   * the same sac wrote it, or else computes it and writes it there. The reference
   * pressure is applied here once: the run starts with the blood at that pressure.
   *
   * A state, read or computed, is accepted when it meets the two goals of the protocol
   * (PreloadReport::isAccepted). A search that ends within them but above its own
   * tolerance warns and the run goes on. A state that misses a goal stops the run and
   * is not written.
   *
   * @param[in] data Data of the run.
   * @param[in] lumen Wall of the mesh.
   * @param[in] pressure Reference pressure of the lumen (Pa).
   * @param[in,out] wall Wall built over the observed lumen.
   * @return Report of the preload, with zero corrections when the state was read.
   */
  inline PreloadReport prepareWall(
    const Case& data, const Lumen& lumen, Real pressure, ShellWall& wall)
  {
    std::filesystem::create_directories(data.results);
    const std::string own = data.results + "/preload_" + data.sac + ".bin";
    const std::string path = !data.preload.empty() ? data.preload
      : std::filesystem::exists(own)               ? own
                                                   : std::string();
    PreloadReport report;
    if (!path.empty())
    {
      const Real read = readPreload(path, wall);
      static constexpr Real Same = 1.0e-9;
      if (std::abs(read - pressure) > Same * std::abs(pressure))
      {
        throw std::runtime_error("The state " + path + " balances " +
          std::to_string(read) + " Pa, but the reference pressure of this run is " +
          std::to_string(pressure) + " Pa. Remove it or give the same pressure.");
      }
      // The state read is checked as a computed one is: the lumen must be the observed.
      Real sum = 0;
      for (int v = 0; v < wall.getVertexCount(); ++v)
        sum += (wall.getPosition(v) - lumen.surface.points[v]).squaredNorm();
      report.isConverged = true;
      report.rootMeanSquare =
        std::sqrt(sum / wall.getVertexCount()) / lumen.getDiameter();
      report.sacVolume = wall.getSacVolume(lumen.surface.points);
      if (report.sacVolume > 0)
        report.sacVolumeError = wall.getSacVolume(wall.getLumen()) / report.sacVolume - 1;
      report.largestDisplacement = wall.getLargestDisplacement();
      if (!report.isAccepted())
      {
        throw std::runtime_error("The preload " + report.describeGoals() +
          "; its state was read from " + path + ". Remove it to compute another.");
      }
      return report;
    }
    PreloadOptions options;
    // The wall adds its own outer pressure, so the load here is that of the lumen.
    options.pressure = pressure;
    options.diameter = lumen.getDiameter();
    options.iterations = data.preloadCorrections;
    options.tolerance = data.preloadTolerance;
    report = recoverUnloaded(wall, options);
    if (!report.isAccepted())
    {
      throw std::runtime_error("The preload " + report.describeGoals() + "; " +
        report.describeSearch() +
        (report.isConverged ? "." : ". -aneurysm_preload_corrections gives more."));
    }
    if (!report.isConverged)
    {
      Rodin::Alert::Warning()
        << "The preload " << report.describeGoals() << ", but " << report.describeSearch()
        << ". The run goes on from that state; -aneurysm_preload_corrections gives "
           "more corrections."
        << Rodin::Alert::Raise;
    }
    writePreload(own, wall, lumen.surface.points);
    return report;
  }

  /// @brief What a step of a run leaves in its history, in SI units.
  struct StepRecord
  {
    Real time = 0; ///< Time (s).
    Real inletPressure = 0; ///< Pressure of the inlet (Pa).
    Real inletFlow = 0; ///< Flow into the artery (m^3/s).
    Real outletFlow[2] = {0, 0}; ///< Flow out of each outlet (m^3/s).
    Real outletPressure[2] = {0, 0}; ///< Pressure of each outlet (Pa).
    Real sacVolume = 0; ///< Volume of the sac (m^3).
    Real lumenVolume = 0; ///< Volume of the blood (m^3).
    Real largestDisplacement = 0; ///< Largest displacement from the observed lumen (m).
    Real sacDisplacement = 0; ///< The same over the sac alone (m).
    Real bloodEnergy = 0; ///< Kinetic energy of the blood (J).
    Real wallKinetic = 0; ///< Kinetic energy of the wall (J).
    Real wallElastic = 0; ///< Elastic energy of the wall (J).
    Real outletEnergy = 0; ///< Energy of the two compliances (J).
    Real boundaryPower =
      0; ///< Power that the inlet and the outlets give the blood (W).
    Real viscousPower = 0; ///< Power that the blood dissipates (W).
    Real interfacePower = 0; ///< Power that the wall takes from the blood (W).
    Real slip = 0; ///< Largest difference of the two velocities on the wall (m/s).
    std::size_t iterations = 0; ///< Coupling iterations.
    Real change = 0; ///< Relative change of the wall in the last one.
  };

  /// @brief History of a run as a CSV file, the same for every program.
  class History
  {
    public:
      /// @brief Opens the file and writes its columns. @param[in] path File.
      explicit History(const std::string& path)
        : m_file(path)
      {
        if (!m_file)
          throw std::runtime_error("The history " + path + " cannot be written.");
        m_file << "t,p_in,q_in,q_out1,q_out2,p_out1,p_out2,sac_volume,lumen_volume,"
                  "largest_displacement,sac_displacement,blood_energy,wall_kinetic,"
                  "wall_elastic,outlet_energy,boundary_power,viscous_power,"
                  "interface_power,slip,iterations,change\n"
               << std::setprecision(12);
      }

      /// @brief Writes a step. @param[in] r What the step left.
      void write(const StepRecord& r)
      {
        m_file << r.time << ',' << r.inletPressure << ',' << r.inletFlow << ','
               << r.outletFlow[0] << ',' << r.outletFlow[1] << ',' << r.outletPressure[0]
               << ',' << r.outletPressure[1] << ',' << r.sacVolume << ',' << r.lumenVolume
               << ',' << r.largestDisplacement << ',' << r.sacDisplacement << ','
               << r.bloodEnergy << ',' << r.wallKinetic << ',' << r.wallElastic << ','
               << r.outletEnergy << ',' << r.boundaryPower << ',' << r.viscousPower << ','
               << r.interfacePower << ',' << r.slip << ',' << r.iterations << ','
               << r.change << '\n';
        m_file.flush();
      }

    private:
      std::ofstream m_file; ///< CSV file.
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PoroelasticArtery.h
 * @brief Setup of the programs that couple an artery with the poroelastic ventricle.
 *
 * The artery takes its blood from the aorta of the ventricle and gives it to the
 * tissue of the ventricle. The programs share the labels of the meshes, the
 * parameters, the start of the ventricle and the calibration of the outlets. They
 * differ in the coupling of the fluid and the wall.
 */
#ifndef COPOS_CORONARY_POROELASTICARTERY_H
#define COPOS_CORONARY_POROELASTICARTERY_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solid.h>
#include <Rodin/Types.h>

#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/NewmarkOptions.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/TissueOutlet.h"
#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Coronary/WallLayers.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /// @brief Labels of the mesh of the fluid.
  struct BoundaryFluid
  {
    using Attribute = Rodin::Geometry::Attribute;
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{7, 8, 9, 10, 14, 15}};
    static constexpr Attribute FSIRing = 99;
  };

  /// @brief Labels of the mesh of the wall.
  struct BoundarySolid
  {
    using Attribute = Rodin::Geometry::Attribute;
    static constexpr Attribute FSI = 1;
    static constexpr Attribute Inlet = 150;
    static constexpr std::array<Attribute, 6> Outlets{{151, 152, 153, 154, 155, 156}};
    static constexpr Attribute FSIRing = 99;
    static constexpr Attribute Contact = 101;
    static constexpr std::array<Attribute, 2> Outer{{2, 101}};
  };

  /// @brief Weight of the contact with the heart on the ends of the wall.
  inline const std::map<Rodin::Geometry::Attribute, Rodin::Real> ContactWeights{
    {BoundarySolid::Inlet, 0.0},
    {BoundarySolid::Outlets[0], 0.75},
    {BoundarySolid::Outlets[1], 0.75},
    {BoundarySolid::Outlets[2], 0.75},
    {BoundarySolid::Outlets[3], 0.95},
    {BoundarySolid::Outlets[4], 0.85},
    {BoundarySolid::Outlets[5], 0.45},
  };

  /// @brief Coordinate across the wall: zero on the inner face and one on the outer one.
  inline const std::map<Rodin::Geometry::Attribute, Rodin::Real> TransmuralCoordinates{
    {BoundarySolid::FSI, 0.0},
    {BoundarySolid::FSIRing, 0.0},
    {BoundarySolid::Outer[0], 1.0},
    {BoundarySolid::Outer[1], 1.0},
  };

  /**
   * @brief Stops the program when a mesh has no face for a boundary condition.
   * @tparam Boundary Labels of the mesh, BoundaryFluid or BoundarySolid.
   * @param[in] mesh Whole mesh.
   */
  template <class Boundary>
  void requireBoundary(const LocalMesh& mesh)
  {
    Rodin::FlatSet<Rodin::Geometry::Attribute> labels(
      Boundary::Outlets.begin(), Boundary::Outlets.end());
    labels.insert({Boundary::FSI, Boundary::Inlet});
    if constexpr (std::is_same_v<Boundary, BoundarySolid>)
      labels.insert(Boundary::Outer.begin(), Boundary::Outer.end());
    requireFaces(mesh, labels);
  }

  /**
   * @brief Checks a mesh and labels the ring of the wall that touches the inlet.
   *
   * The ring is clamped. The ends of the outlets are free, with springs and dampers.
   *
   * @tparam Boundary Labels of the mesh, BoundaryFluid or BoundarySolid.
   * @param[in,out] mesh Whole mesh.
   */
  template <class Boundary>
  void prepareMesh(LocalMesh& mesh)
  {
    requireBoundary<Boundary>(mesh);
    const std::size_t faces =
      tagRing(mesh, Boundary::FSI, Boundary::FSIRing, Boundary::Inlet);
    std::cout << "Ring of the "
              << (std::is_same_v<Boundary, BoundarySolid> ? "wall" : "fluid") << ": "
              << faces << " face(s)\n";
  }

  /// @brief Parameters of the artery, in SI units.
  struct PoroelasticArtery
  {
    using Real = Rodin::Real;

    std::string scenario = "healthy";
    std::string resultsDir; ///< When empty, a folder named after the scenario.
    std::string fluidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/Stenosis80.mesh";
    std::string solidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/Prismatic80.mesh";
    Real meshScale = 1.0e-3;

    Real cyclePeriod = 0.85;
    Real dt = 1.0e-3;
    std::size_t nsteps = 4 * static_cast<std::size_t>(0.85 / 1.0e-3);

    /// Beats of the ventricle alone before the coupling. The resolved tree is
    /// replaced by its conductance, so the coupled run starts from a periodic state.
    std::size_t zeroDWarmupCycles = 2;

    /// Pressure of the tissue that gives the conductance of the resolved tree.
    Real restingTissuePressure = 4.6e3;

    /// Conductance of the vessels of the muscle that the tree does not resolve. With
    /// zero the tree feeds the whole muscle.
    Real lumpedSupplyConductance = 0.0;

    // Calibration of the outlets; see calibrateOutlets.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 1.5e-6; // m^3/s
    Real newtonianCalibrationViscosity = 0.0035;
    Real coronaryComplianceTotal = 4e-10; // m^3/Pa
    Real venularPressureFraction = 0.13;

    // Radius and velocity of the blood at rest in each limb.
    Real arteriolarRadius = 25.0e-6;
    Real arteriolarVelocity = 5.0e-3;
    Real venularRadius = 30.0e-6;
    Real venularVelocity = 3.0e-3;
    Real referenceTransitTime = 1.5;

    Real fluidDensity = 1060.0;
    Rodin::Examples::Heart::BloodRheology viscosity;

    Real inletImpedance = 1e3;
    Real inletTangentialDamping = 1e3;
    Real outletResistanceScale = 1.0;

    /// The prestress goes up to the arterial pressure of the ventricle, so a fixed
    /// number of increments would make them grow with it.
    StartLoad load{.prestressSteps = 50,
      .prestressFraction = 0.975,
      .prestressRampSteps = 10,
      .prestressMaxIncrement = 150.0};

    Real vmsScale = 1.0;
    Real gradDivScale = 1.0;
    Real pgpScale = 1.0;

    /// Weight of the harmonic extension: h_K to the power -aleStiffPower.
    Real aleStiffPower = 0.75;

    bool subtractHeartHandoffOffset = true;

    /// The contact follows the displacement y of the middle surface of the ventricle,
    /// or with true the one of the epicardium, y + (h - h0) / 2.
    bool heartEpicardialDisplacement = false;

    /// Law of the media, with its constants in Pa. The layers multiply its energy.
    Rodin::Solid::Yeoh wallLaw{80000.0, 400000.0, 5000000.0, 12000000.0};
    Real solidDensity = 1060.0;
    Real solidViscosity = 4.e3;
    NewmarkParameters newmark;

    Real heartDisplacementPenalty = 1.e7;
    Real heartDisplacementScale = 1.0;

    // Springs and dampers that hold the ends of the outlets (Pa/m, Pa s/m). They are
    // the only reaction to the pressure of the lumen on the cut ends. The pull is
    // p times the area of the lumen, about 4e-2 N at 12 kPa. With 1e5 Pa/m the ends
    // would move 0.1 m before the balance and Newton would fail in the prestress; with
    // 1e9 Pa/m they move 5 um.
    Real aViscCondition = 1.0e9;
    Real bViscCondition = 1.0e3;

    WallLayers layers;

    /**
     * @brief Returns the faces that load and hold the wall during the prestress.
     * @return Clamped inlet and ring, and outlets on their springs.
     */
    WallSupport getWallSupport() const
    {
      return {.interface = BoundarySolid::FSI,
        .clamped = {BoundarySolid::Inlet, BoundarySolid::FSIRing},
        .springs = {BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end()},
        .stiffness = aViscCondition};
    }

    /**
     * @brief Returns the root of the density of the wall by its Young modulus at rest.
     * @return Impedance of the wall to a wave (Pa s/m).
     */
    Real getWallImpedance() const
    {
      const Real shear = 2.0 * wallLaw.getMaterialConstantC1();
      const Real bulk = wallLaw.getBulkModulus();
      return std::sqrt(solidDensity * getYoungModulus(shear, bulk));
    }
  };

  /**
   * @brief Reads the options that all the programs have.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  inline void readOptions(PoroelasticArtery& cfg)
  {
    using Run::readOption;
    using Run::readTimeSteps;
    readOption("-coronary_scenario", cfg.scenario);
    readOption("-coronary_results_dir", cfg.resultsDir);
    readOption("-coronary_fluid_mesh", cfg.fluidMeshPath);
    readOption("-coronary_solid_mesh", cfg.solidMeshPath);
    readOption("-coronary_lumped_supply", cfg.lumpedSupplyConductance, 0.0);
    readOption("-coronary_heart_disp_epicardial", cfg.heartEpicardialDisplacement);
    readTimeSteps("-coronary_dt", "-coronary_nsteps", cfg.dt, cfg.nsteps);
    readOption("-coronary_warmup_cycles", cfg.zeroDWarmupCycles);
    readOption("-coronary_resting_tissue_pressure", cfg.restingTissuePressure, 0.0);
    cfg.load.readOptions();
    readOption("-coronary_outlet_tether", cfg.aViscCondition, 0.0);
    readOption("-coronary_outlet_damping", cfg.bViscCondition, 0.0);
    readOption("-coronary_vms_scale", cfg.vmsScale, 0.0);
    readOption("-coronary_graddiv_scale", cfg.gradDivScale, 0.0);
    readOption("-coronary_pgp_scale", cfg.pgpScale, 0.0);
    readOption("-coronary_inlet_impedance", cfg.inletImpedance, 0.0);
    readOption("-coronary_heart_disp_penalty", cfg.heartDisplacementPenalty, 0.0);
    readOption("-coronary_heart_disp_scale", cfg.heartDisplacementScale);
    readOption("-coronary_subtract_heart_offset", cfg.subtractHeartHandoffOffset);
    readNewmarkOptions(cfg.newmark, "coronary_");
    readOption("-coronary_solid_viscosity", cfg.solidViscosity, 0.0);
    readOption("-coronary_ale_stiff_power", cfg.aleStiffPower, 0.0);
    readOption("-coronary_outlet_resistance_scale", cfg.outletResistanceScale, 0.0);
    readOption("-coronary_auto_calibrate", cfg.autoCalibrateOutlets);
    readOption("-coronary_lca_flow", cfg.lcaTargetFlow, 1.0e-12);
    readOption("-coronary_grade_intima", cfg.layers.intima, 0.0);
    readOption("-coronary_grade_media", cfg.layers.media, 0.0);
    readOption("-coronary_grade_adventitia", cfg.layers.adventitia, 0.0);
  }

  /// @brief Data of the open faces of the blood, by label.
  struct OpenFaces
  {
    std::map<Rodin::Geometry::Attribute, Rodin::Real> pressure; ///< In Pa.

    /// Resistance of the arterioles times the area of the outlet, which acts on the new
    /// velocity (Pa s/m).
    std::map<Rodin::Geometry::Attribute, Rodin::Real> resistance;
  };

  /// @brief Flows of the blood through the open faces, positive outwards, in m^3/s.
  struct ArteryFlows
  {
    Rodin::Real inlet = 0.0;
    Rodin::Real outlets = 0.0; ///< Sum of all the outlets.
    std::map<Rodin::Geometry::Attribute, Rodin::Real> byOutlet;
  };

  /// @brief Pressures at the two ends of the small vessels, in Pa.
  struct PerfusionPressures
  {
    Rodin::Real arterial; ///< Pressure of the aorta.
    Rodin::Real tissue; ///< Pressure of the fluid of the muscle.
  };

  /**
   * @brief Ventricle in closed loop with the artery.
   *
   * The flows of the artery are data of each step of the ventricle, with the values of
   * the step before.
   */
  class CoupledVentricle
  {
    public:
      using Real = Rodin::Real;
      using Model = Rodin::Examples::Heart::PoroelasticLV;

      /**
       * @brief Sets the ventricle at rest.
       * @param[in] scenario Case of the study.
       * @param[in] supply Conductance of the vessels of the muscle that the artery does
       *            not resolve.
       */
      CoupledVentricle(const Rodin::Examples::Heart::Scenario& scenario, Real supply)
        : m_input(makeInput(scenario, supply)),
          m_model(m_input)
      {
        m_model.setMaxIterations(200)
          .setAbsoluteTolerance(1.0e-8)
          .setRelativeTolerance(1.0e-8)
          .setStepTolerance(1.0e-10)
          .setDampingFactor(1.0);
        m_model.initialize(
          Rodin::Examples::Heart::makePoroelasticLVInitialState(m_input));
      }

      // The input refers to the flows of this object.
      CoupledVentricle(const CoupledVentricle&) = delete;
      CoupledVentricle& operator=(const CoupledVentricle&) = delete;

      /**
       * @brief Runs the ventricle alone, with a conductance in place of the artery.
       *
       * The time goes back to zero after these whole beats.
       *
       * @param[in] cfg Parameters, with the number of beats.
       * @param[in] viscosity Factor of the viscosity of the blood in the scenario.
       * @return Pressures at the end.
       */
      PerfusionPressures warmUp(const PoroelasticArtery& cfg, Real viscosity)
      {
        if (cfg.zeroDWarmupCycles == 0)
          return {m_model.getState().par, cfg.restingTissuePressure};

        const Real conductance = cfg.lcaTargetFlow /
          std::max<Real>(m_model.getState().par - cfg.restingTissuePressure, 1.0) /
          viscosity;
        const std::size_t steps = cfg.zeroDWarmupCycles *
          static_cast<std::size_t>(std::llround(cfg.cyclePeriod / cfg.dt));
        for (std::size_t k = 0; k < steps; ++k)
        {
          advance(cfg.dt);
          const auto& s = m_model.getState();
          arterialFlow = conductance * (s.par - s.pf);
          tissueFlow = arterialFlow;
        }
        auto state = m_model.getState();
        auto history = m_model.getHistory();
        const Real shift = state.t;
        state.t -= shift;
        history.n.t -= shift;
        history.nm1.t -= shift;
        if (history.nm2)
          history.nm2->t -= shift;
        m_model.restore(state, history, m_model.getUnknowns(), m_model.getReport());
        return {state.par, state.pf};
      }

      /**
       * @brief Advances one step. It stops the program when Newton does not converge.
       * @param[in] dt Time step (s).
       */
      void advance(Real dt)
      {
        if (!m_model.step(dt).converged)
        {
          throw std::runtime_error("The ventricle did not converge at t = " +
            std::to_string(m_model.getState().t) + " s.");
        }
      }

      /**
       * @brief Sets the flows of the next step.
       * @param[in] arterial Flow that the artery takes from the aorta (m^3/s).
       * @param[in] outlets Outlets by label. Their venules feed the tissue.
       */
      void setFlows(
        Real arterial, const std::map<Rodin::Geometry::Attribute, TissueOutlet>& outlets)
      {
        arterialFlow = arterial;
        tissueFlow = 0.0;
        for (const auto& [label, outlet] : outlets)
          tissueFlow += outlet.qv;
      }

      /// @brief Returns the state of the reduced model.
      const auto& getState() const
      {
        return m_model.getState();
      }

      /// @brief Returns the data of the reduced model.
      const Model::Input& getInput() const
      {
        return m_input;
      }

      /// @brief Flow that the artery takes from the aorta (m^3/s).
      Real arterialFlow = 0.0;

      /// @brief Flow that the artery gives to the tissue (m^3/s).
      Real tissueFlow = 0.0;

    private:
      /**
       * @brief Returns the data of the scenario, with the flows of this object.
       * @param[in] scenario Case of the study.
       * @param[in] supply Conductance of the vessels that the artery does not resolve.
       * @return Data of the reduced model.
       */
      Model::Input makeInput(
        const Rodin::Examples::Heart::Scenario& scenario, Real supply) const
      {
        Model::Input in =
          Rodin::Examples::Heart::makePoroelasticLVInput(scenario, supply);
        in.qArterialExternal = [this](Real) { return arterialFlow; };
        in.qPerfusionExternal = [this](Real) { return tissueFlow; };
        return in;
      }

      Model::Input m_input;
      Model m_model;
  };

  /**
   * @brief Finds the scenario, gives its blood to the artery and makes the folder of the
   *        results.
   * @param[in,out] cfg Parameters, with the name of the scenario.
   * @param[in] prefix Start of the name of the folder when the command line gives none.
   *            The scenario follows it.
   * @return Case of the study.
   */
  inline Rodin::Examples::Heart::Scenario prepareScenario(
    PoroelasticArtery& cfg, const std::string& prefix)
  {
    const auto scenario = Rodin::Examples::Heart::Scenario::make(cfg.scenario);
    cfg.viscosity = scenario.blood();
    if (cfg.resultsDir.empty())
      cfg.resultsDir = prefix + scenario.name;
    std::filesystem::create_directories(cfg.resultsDir);
    if (!Run::isRoot())
      return scenario;
    int processes = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &processes);
    Rodin::Alert::Info() << "Processes: " << processes << Rodin::Alert::Raise;
    Rodin::Alert::Info() << "Scenario '" << scenario.name << "': aortic conductance x"
                         << scenario.aorticConductance << ", blood viscosity x"
                         << scenario.bloodViscosity << ", wall thickness x"
                         << scenario.wallThickness << ", passive stiffness x"
                         << scenario.passiveStiffness << ", vascular compliance x"
                         << scenario.storageCompliance << ", permeability x"
                         << scenario.permeability << "  -> " << cfg.resultsDir
                         << Rodin::Alert::Raise;
    return scenario;
  }

  /**
   * @brief Prints the state of the ventricle and the flows that it takes.
   * @param[in] ventricle Ventricle.
   * @param[in] heartMotion Displacement that the heart gives to the wall (m).
   */
  inline void printState(const CoupledVentricle& ventricle, Rodin::Real heartMotion)
  {
    constexpr Rodin::Real MillilitersPerMinute = 6.0e7; // in 1 m^3/s
    const auto& s = ventricle.getState();
    Rodin::Alert::Info() << "  [0D] t=" << s.t << " s  p_ar=" << s.par << "  p_v=" << s.pv
                         << "  p~=" << s.pf << " Pa  phi=" << s.phi << "  y=" << s.y
                         << " m  heart motion=" << heartMotion << " m  Q_in^lag="
                         << ventricle.arterialFlow * MillilitersPerMinute
                         << " mL/min  Q_tissue^lag="
                         << ventricle.tissueFlow * MillilitersPerMinute << " mL/min"
                         << Rodin::Alert::Raise;
  }

  /**
   * @brief Returns the pressures that set the vessels after the outlets.
   *
   * The vessels belong to the artery, so the healthy ventricle sets them in every
   * scenario.
   *
   * @param[in] cfg Parameters, with the scenario.
   * @param[in] start Pressures at the start of the coupled run.
   * @return Pressures of the healthy ventricle after the same beats.
   */
  inline PerfusionPressures getRestingPressures(
    const PoroelasticArtery& cfg, const PerfusionPressures& start)
  {
    if (cfg.scenario == "healthy" || cfg.zeroDWarmupCycles == 0)
      return start;
    const PerfusionPressures rest =
      CoupledVentricle(Rodin::Examples::Heart::Scenario::make("healthy"), 0.0)
        .warmUp(cfg, 1.0);
    if (Run::isRoot())
      Rodin::Alert::Info() << "[calib] healthy reference budget: p_ar=" << rest.arterial
                           << " Pa  p~=" << rest.tissue << " Pa" << Rodin::Alert::Raise;
    return rest;
  }

  /**
   * @brief Sets the resistances, the compliance and the state at rest of the outlets.
   *
   * The flow of the tree divides as the cube of the radius of each outlet (Murray). The
   * flow @f$ Q_i @f$ of an outlet and the pressure drop at rest @f$ \Delta p @f$ give
   * @f[
   *   R_{v,i} = f_v \Delta p / Q_i, \qquad R_{a,i} = (1 - f_v) \Delta p / Q_i, \qquad
   *   C_i = C_{tot} \, w_i .
   * @f]
   * Without calibration all the outlets get the same fixed values.
   *
   * @param[in] cfg Parameters.
   * @param[in] viscosity Apparent viscosity of the blood in a tube.
   * @param[in] rest Pressures of the healthy ventricle, which set the resistances.
   * @param[in] start Pressures at the start of the coupled run.
   * @param[in,out] outlets Outlets by label, with their areas.
   */
  inline void calibrateOutlets(const PoroelasticArtery& cfg,
    const TubeViscosity& viscosity, const PerfusionPressures& rest,
    const PerfusionPressures& start,
    std::map<Rodin::Geometry::Attribute, TissueOutlet>& outlets)
  {
    using Rodin::Real;
    if (!cfg.autoCalibrateOutlets)
    {
      const Real count = static_cast<Real>(outlets.size());
      for (auto& [label, outlet] : outlets)
      {
        outlet.q0 = cfg.lcaTargetFlow / count;
        outlet.Ra = 4.5e9;
        outlet.Rv = 6.8e8;
        outlet.C = cfg.coronaryComplianceTotal / count;
        outlet.ptm = 1400.0;
        outlet.pc = outlet.ptm + start.tissue;
        outlet.qv = outlet.q0;
        outlet.gammaA = 4.0 * cfg.arteriolarVelocity / cfg.arteriolarRadius;
        outlet.gammaV = 4.0 * cfg.venularVelocity / cfg.venularRadius;
        outlet.vol = outlet.C * outlet.ptm;
      }
      return;
    }

    const Real dP = std::max<Real>(rest.arterial - rest.tissue, 1.0);
    const Real fv = cfg.venularPressureFraction;
    const Real dPv = std::max<Real>(fv * dP, 1.0);
    const Real dPa = std::max<Real>((1.0 - fv) * dP, 1.0);
    const Real muN = cfg.newtonianCalibrationViscosity;
    const bool print = Run::isRoot();

    // Radius r and velocity v at rest of each limb give the shear rate g = 4 v / r, the
    // length L = r dp / (2 mu g) and the transit time T = L / v.
    const Real ra = cfg.arteriolarRadius;
    const Real va = cfg.arteriolarVelocity;
    const Real rv = cfg.venularRadius;
    const Real vv = cfg.venularVelocity;
    const Real gammaA = 4.0 * va / ra;
    const Real gammaV = 4.0 * vv / rv;
    const Real Ta = ra * dPa / (2.0 * muN * gammaA) / va;
    const Real Tv = rv * dPv / (2.0 * muN * gammaV) / vv;

    const Real phiA = viscosity(gammaA) / muN;
    const Real phiV = viscosity(gammaV) / muN;
    const Real ptm = dPv * phiV;

    std::map<Rodin::Geometry::Attribute, Real> radius;
    Real sumR3 = 0.0;
    for (const auto& [label, outlet] : outlets)
    {
      const Real r = std::sqrt(outlet.area / std::numbers::pi_v<Real>);
      radius[label] = r;
      sumR3 += r * r * r;
    }
    for (auto& [label, outlet] : outlets)
    {
      const Real r = radius.at(label);
      const Real weight = (r * r * r) / std::max(sumR3, 1e-30);
      const Real Q = std::max<Real>(cfg.lcaTargetFlow * weight, 1e-12);

      outlet.q0 = Q;
      outlet.Ra = dPa / Q;
      outlet.Rv = dPv / Q;
      outlet.C = std::max<Real>(cfg.coronaryComplianceTotal * weight, 1e-300);
      outlet.gammaA = gammaA;
      outlet.gammaV = gammaV;
      outlet.ptm = ptm;
      outlet.pc = ptm + start.tissue;
      outlet.qv = Q;
      outlet.vol = outlet.C * ptm;
      outlet.phiA = phiA;
      outlet.phiV = phiV;

      if (print)
      {
        Rodin::Alert::Info() << "  [calib] outlet " << label << "  A=" << outlet.area
                             << " m^2  Q=" << (Q * 6.0e7) << " mL/min  Ra=" << outlet.Ra
                             << "  Rv=" << outlet.Rv << " Pa s/m^3  C=" << outlet.C
                             << " m^3/Pa  tau=C*Rv=" << (outlet.C * outlet.Rv)
                             << " s  ptm0=" << ptm << "  pc0=" << outlet.pc
                             << " Pa (par=" << start.arterial << ", pf=" << start.tissue
                             << ")" << Rodin::Alert::Raise;
      }
    }

    if (!print)
      return;
    const Real Tref = cfg.referenceTransitTime;
    Rodin::Alert::Info() << "  [calib] WRMS nodes=" << viscosity.getSize()
                         << "  rheology=Carreau-Yasuda  Phi_a0=" << phiA
                         << "  Phi_v0=" << phiV << "  |  T_a=" << Ta << " s  T_v=" << Tv
                         << " s  (reference " << Tref << " s)" << Rodin::Alert::Raise;
    if (Ta < 0.5 * Tref || Ta > 2.0 * Tref || Tv < 0.5 * Tref || Tv > 2.0 * Tref)
    {
      Rodin::Alert::Warning()
        << "  [calib] derived transit time departs more than 2x from the reference: "
           "radius, velocity and pressure split are not consistent with a single "
           "effective segment per limb."
        << Rodin::Alert::Raise;
    }
  }

  /**
   * @brief Opens the table of the results and writes the names of its columns.
   * @param[in] path Name of the file.
   * @param[in] ownColumns Names of the columns that only one program has, each one after
   *            a comma.
   * @return File in the first process. In the others it is closed, so what they write is
   *         lost.
   */
  inline std::ofstream openTable(const std::string& path, const std::string& ownColumns)
  {
    std::ofstream csv;
    if (!Run::isRoot())
      return csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    csv.open(path);
    csv << std::setprecision(12);
    csv << "t,lv_y,lv_y_epi,lv_h,lv_phi,lv_pv,lv_par,lv_pd,lv_pf,lv_pP,lv_lambda_bar"
        << ",lv_q_ar,lv_q_ven,lv_shear_rate,lv_nu_eff"
        << ",q_in,q_out_total,q_tissue,q_lumped";
    for (const auto outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_c_" << outlet;
    csv << ",ptm_mean,phi_a_mean,phi_v_mean,stored_volume" << ownColumns << '\n';
    return csv;
  }

  /**
   * @brief Writes the common values at the end of a step.
   * @param[in,out] csv Table of the results. The line stays open.
   * @param[in] ventricle Ventricle.
   * @param[in] flows Flows of the artery.
   * @param[in] outlets Outlets by label.
   */
  inline void writeValues(std::ostream& csv, const CoupledVentricle& ventricle,
    const ArteryFlows& flows,
    const std::map<Rodin::Geometry::Attribute, TissueOutlet>& outlets)
  {
    using Rodin::Real;
    const auto& s = ventricle.getState();
    csv << s.t << ',' << s.y << ',' << s.yEpi << ',' << s.thickness << ',' << s.phi << ','
        << s.pv << ',' << s.par << ',' << s.pd << ',' << s.pf << ',' << s.pP << ','
        << s.lambdaBar << ',' << s.qArterial << ',' << s.qVenous << ',' << s.shearRate
        << ',' << s.poreViscosity << ',' << flows.inlet << ',' << flows.outlets << ','
        << ventricle.tissueFlow << ',' << ventricle.getInput().gammaAr * (s.par - s.pf);
    Real ptm = 0.0, phiA = 0.0, phiV = 0.0, volume = 0.0;
    for (const auto& [label, outlet] : outlets)
    {
      csv << ',' << flows.byOutlet.at(label) << ',' << outlet.pc;
      ptm += outlet.ptm;
      phiA += outlet.phiA;
      phiV += outlet.phiV;
      volume += outlet.vol;
    }
    const Real count = static_cast<Real>(outlets.size());
    csv << ',' << (ptm / count) << ',' << (phiA / count) << ',' << (phiV / count) << ','
        << volume;
  }
}

#endif

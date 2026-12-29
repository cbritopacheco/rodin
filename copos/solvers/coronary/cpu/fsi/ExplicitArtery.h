/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExplicitArtery.h
 * @brief Common part of the programs that solve the blood and the wall of a coronary tree
 *        one after the other.
 *
 * It has their parameters and the messages of a step, and it includes the pieces of COPOS
 * that all of them use.
 */
#ifndef COPOS_CORONARY_CPU_FSI_EXPLICITARTERY_H
#define COPOS_CORONARY_CPU_FSI_EXPLICITARTERY_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <map>
#include <numbers>
#include <string>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "ArteryTable.h"

#include "Copos/Coronary/ArteryLabels.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/NewmarkOptions.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/TwinInterface.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/WallStep.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/Options.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/CarreauYasuda.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/ReusedSolve.h"
#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Parameters of every program, in SI units.
   *
   * The constructor of a program changes the values that it has different.
   */
  struct ExplicitArtery
  {
    using Real = Rodin::Real;

    std::string fluidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSIFluid.mesh";
    std::string solidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    std::string resultsDir = ".";
    std::size_t outputEvery = 10; ///< Time steps between two outputs of the fields.
    Real meshScale = 1.0e-3; ///< The meshes are in millimetres.

    /// Steps of a beat of 0.85 s with the default time step.
    static constexpr std::size_t StepsPerBeat = 850;
    Real dt = 1.0e-3; ///< Time step (s).
    std::size_t nsteps = 3 * StepsPerBeat;

    /// Part of the pressure drop between the inlet and an outlet that acts on the blood.
    Real pressureDropScale = 1.0;
    Real inletImpedance = 1.0e3; ///< Normal resistance of the inlet (Pa s/m).
    Real inletTangentialDamping = 1.0e3; ///< Tangential resistance (Pa s/m).

    Real fluidDensity = 1060.0;
    Rodin::Examples::Heart::BloodRheology viscosity{.mu0 = 0.0186058,
      .muInf = 0.0042963,
      .lambda = 0.2435,
      .n = 0.2079,
      .yasuda = 1.5410,
      .gammaRegularization = 1.0e-3};

    Real solidDensity = 1060.0;

    /// Newmark: with gamma above 1/2 the scheme damps the fast vibrations of the wall.
    NewmarkParameters newmark{.beta = 0.3025, .gamma = 0.6};

    /// Exchange between the wall and the blood.
    Coupling::Parameters coupling;

    /// Pressures of the first steps. The wall starts without load.
    StartLoad start{.prestressSteps = 0};

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      using Run::readOption;
      readOption("-coronary_fluid_mesh", fluidMeshPath);
      readOption("-coronary_solid_mesh", solidMeshPath);
      readOption("-coronary_results_dir", resultsDir);
      readOption("-coronary_output_every", outputEvery, 1);
      start.readOptions();
      Run::readTimeSteps("-coronary_dt", "-coronary_nsteps", dt, nsteps);
      Coupling::readOptions(coupling, "coronary_");
      readNewmarkOptions(
        newmark, "coronary_", getSmallestNewmarkGamma(coupling.scheme));
    }
  };

  /**
   * @brief Parameters of the programs with the contact of the heart, a stabilized blood
   *        and outlets that share a given flow.
   */
  struct BeatingArtery : ExplicitArtery
  {
    Real epicardialDrop = 0.0; ///< Pressure subtracted from every outlet (Pa).

    /// Sizes the vessels after each outlet for its share of the flow.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 3.0e-6; ///< Flow of the whole tree (m^3/s).

    /// Factor of the resistance of the outlets in the matrix of the flow.
    Real outletResistanceScale = 1.0;

    Real vmsScale = 1.0; ///< Factor of the stabilization of the convection.
    Real gradDivScale = 1.0; ///< Factor of the stabilization of the divergence.
    Real aleStiffPower = 0.5; ///< Stiffening of small cells, see MeshLift.

    Real solidViscosity = 0.0; ///< Viscosity of the wall (Pa s).

    /// Stiffness of the contact with the heart (Pa/m).
    Real heartDisplacementPenalty = 1.0e6;
    Real heartDisplacementScale = 1.0; ///< Factor of the displacement of the heart.

    /// Measures the displacement of the heart and the wall from the start of the run.
    /// Without it they are measured from the position at rest, and the prestress has the
    /// contact too.
    bool subtractHeartHandoffOffset = true;

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      using Run::readOption;
      ExplicitArtery::readOptions();
      readOption("-coronary_vms_scale", vmsScale, 0.0);
      readOption("-coronary_graddiv_scale", gradDivScale, 0.0);
      readOption("-coronary_inlet_impedance", inletImpedance, 0.0);
      readOption("-coronary_outlet_resistance_scale", outletResistanceScale, 0.0);
      readOption("-coronary_pressure_drop_scale", pressureDropScale, 0.0);
      readOption("-coronary_epicardial_drop", epicardialDrop, 0.0);
      readOption("-coronary_auto_calibrate", autoCalibrateOutlets);
      readOption("-coronary_lca_flow", lcaTargetFlow, 1.0e-12);
      readOption("-coronary_heart_disp_penalty", heartDisplacementPenalty, 0.0);
      readOption("-coronary_heart_disp_scale", heartDisplacementScale);
      readOption("-coronary_subtract_heart_offset", subtractHeartHandoffOffset);
      readOption("-coronary_solid_viscosity", solidViscosity, 0.0);
      readOption("-coronary_ale_stiff_power", aleStiffPower, 0.0);
    }

    /**
     * @brief Pressure of the blood on an outlet.
     * @param[in] arterial Pressure of the inlet (Pa).
     * @param[in] outlet Pressure of the vessels after the outlet (Pa).
     * @return Pressure (Pa).
     */
    Real getOutletPressure(Real arterial, Real outlet) const
    {
      return arterial - pressureDropScale * (arterial - outlet) - epicardialDrop;
    }
  };

  /**
   * @brief Divides a flow between the outlets as the cube of their radii (Murray).
   * @param[in] areas Area of each outlet (m^2), by label.
   * @return Part of the flow of each outlet, by label. They add up to one.
   */
  inline std::map<Rodin::Geometry::Attribute, Rodin::Real> getMurrayShares(
    const std::map<Rodin::Geometry::Attribute, Rodin::Real>& areas)
  {
    using Rodin::Real;
    std::map<Rodin::Geometry::Attribute, Real> shares;
    Real sum = 0.0;
    for (const auto& [outlet, area] : areas)
    {
      const Real radius = std::sqrt(area / std::numbers::pi_v<Real>);
      shares[outlet] = radius * radius * radius;
      sum += shares[outlet];
    }
    for (auto& [outlet, share] : shares)
      share /= sum;
    return shares;
  }

  /**
   * @brief Prints the line of a time step.
   * @tparam Pressure Scalar grid function.
   * @param[in] step Number of the step, from one.
   * @param[in] steps Steps of the run.
   * @param[in] pressure Pressure of the blood.
   * @param[in] balance Sum of the flows of the open faces (m^3/s).
   * @param[in] coupling Iterations of the step.
   * @param[in] others What the program adds to the line, with a comma at the end.
   */
  template <class Pressure>
  void printStep(std::size_t step, std::size_t steps, const Pressure& pressure,
    Rodin::Real balance, const Coupling::ExplicitCoupling::Report& coupling,
    const std::string& others = "")
  {
    Rodin::Alert::Info() << Run::progress(step, steps) << "Step " << step << " of "
                         << steps << ": pressure from " << pressure.min() << " to "
                         << pressure.max() << " Pa, inflow plus outflow " << balance
                         << " m^3/s, " << others << coupling.iterations
                         << " coupling iterations, last change " << coupling.change
                         << Rodin::Alert::Raise;
  }
}

#endif

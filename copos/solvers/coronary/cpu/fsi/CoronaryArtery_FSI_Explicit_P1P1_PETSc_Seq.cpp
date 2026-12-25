/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq.cpp
 * @brief Blood and wall of a coronary tree, solved one after the other. P1/P1 blood,
 *        P1 wall.
 *
 * The scheme is the one of `CoronaryArtery_FSI_Explicit_PETSc_Seq`, with these
 * differences:
 *
 * - The velocity has degree one, so the pressure needs its own stabilization.
 * - The Yeoh wall changes through its thickness, from the intima to the adventitia.
 * - The outlets of the wall are on springs and dashpots. The mesh of the blood follows
 *   them.
 * - The motion of the heart acts with a weight that grows from the inlet to the outlets.
 * - Each outlet ends in arterioles, a compliance inside the muscle of the heart and
 *   venules, which collapse when the muscle presses them. The resistance of the
 *   arterioles acts with the new flow.
 * - The program writes the shear stress on the wall.
 *
 * Labels of the blood: 2 interface, 4 inlet, 7 to 10, 14 and 15 outlets. Labels of the
 * wall: 1 interface, 150 inlet, 151 to 156 outlets, 101 contact with the heart, 2 and
 * 101 outer face. The faces of the interface that touch the inlet get the label 99 and
 * do not move.
 */

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/WallLayers.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/GradedYeoh.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;
using Copos::Run::readOption;
using namespace Rodin::Examples::Heart;

namespace
{
  using Vector = Math::SpatialVector<Real>;

  struct BoundaryFluid
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{7, 8, 9, 10, 14, 15}};
    static constexpr Attribute FSIRing = 99;
  };

  struct BoundarySolid
  {
    static constexpr Attribute FSI = 1;
    static constexpr Attribute Inlet = 150;
    static constexpr std::array<Attribute, 6> Outlets{{151, 152, 153, 154, 155, 156}};
    static constexpr Attribute FSIRing = 99;
    static constexpr Attribute Contact = 101;
    static constexpr std::array<Attribute, 2> Outer{{2, 101}};
  };

  struct Config
  {
    std::string fluidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/Stenosis80.mesh";
    std::string solidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/Prismatic80.mesh";
    std::string resultsDir = "results_p1p1_laplacian";
    std::size_t outputEvery = 10; ///< Time steps between two outputs of the fields.
    Real meshScale = 1.0e-3;      ///< The meshes are in millimetres.

    Real dt = 1.0e-3; ///< Time step (s).
    std::size_t nsteps = 4 * static_cast<int>(0.85 / 1.0e-3);

    /// Part of the pressure drop between the inlet and an outlet that acts on the blood.
    Real pressureDropScale = 1.0;
    Real epicardialDrop = 0.0; ///< Pressure subtracted from every outlet (Pa).

    /// Finds the resistances and the compliance of each outlet for its share of the
    /// flow, with the law of Murray.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 1.5e-6; ///< Flow of the whole tree (m^3/s).

    /// Viscosity of the resistances of the calibration (Pa s).
    Real newtonianCalibrationViscosity = 0.0035;
    Real coronaryComplianceTotal = 4e-10; ///< Compliance of all the outlets (m^3/Pa).
    Real venularPressureFraction = 0.13; ///< Part of the pressure drop in the venules.

    /// Part of the pressure of the ventricle that the muscle has.
    Real intramyocardialFraction = 0.7;
    Real rightAtrialPressure = 1800.0; ///< Pressure after the venules (Pa).
    Real arteriolarRadius = 25.0e-6; ///< Radius of the arterioles (m).
    Real arteriolarVelocity = 5.0e-3; ///< Velocity at rest in the arterioles (m/s).
    Real venularRadius = 30.0e-6; ///< Radius of the venules (m).
    Real venularVelocity = 3.0e-3; ///< Velocity at rest in the venules (m/s).

    /// Time that the blood needs to cross each limb (s). It only checks the data above.
    Real referenceTransitTime = 1.5;

    Real fluidDensity = 1060.0;
    BloodRheology viscosity{.mu0 = 0.301,
      .muInf = 0.0055,
      .lambda = 16.15,
      .n = 0.21,
      .yasuda = 0.77,
      .gammaRegularization = 1.0e-3};

    Real inletImpedance = 1e3; ///< Normal resistance of the inlet (Pa s/m).
    Real inletTangentialDamping = 1e3; ///< Tangential resistance of the inlet (Pa s/m).

    /// Factor of the resistance of the arterioles.
    Real outletResistanceScale = 1.0;

    /// The wall takes 97.5 % of the pressure before the first step.
    StartLoad start{
      .prestressSteps = 50, .prestressFraction = 0.975, .prestressRampSteps = 10};

    Real vmsScale = 1.0; ///< Factor of the stabilization of the convection.
    Real gradDivScale = 1.0; ///< Factor of the stabilization of the divergence.
    Real pgpScale = 1.0; ///< Factor of the stabilization of the pressure.
    Real aleStiffPower = 0.75; ///< Stiffening of small cells, see MeshLift.

    Real solidDensity = 1060.0;
    Real solidViscosity = 4.e3; ///< Viscosity of the wall (Pa s).

    /// Newmark: these values keep the energy of the wall. A gamma above 1/2 damps its fast
    /// vibrations.
    Real newmarkBeta = 0.25;
    Real newmarkGamma = 0.5;
    Real aViscCondition = 1.0e5; ///< Springs of the outlets of the wall (Pa/m).
    Real bViscCondition = 1.0e3; ///< Dashpots of the outlets of the wall (Pa s/m).
    WallLayers layers; ///< Stiffness of the wall through its thickness.

    std::size_t couplingIterations = 1; ///< Solves of the wall and the blood per step.
    Real couplingTolerance = 1.0e-6; ///< Relative change of the wall that ends them.

    /// Coefficient of the Robin condition (Pa s/m). If it is zero, the program takes
    /// robinGamma times the root of the density by the Young modulus of the wall.
    Real robinAlpha = 0.0;
    Real robinGamma = 1.0;

    /// Stiffness of the contact with the heart (Pa/m).
    Real heartDisplacementPenalty = 1.e7;
    Real heartDisplacementScale = 1.0; ///< Factor of the displacement of the heart.

    /// Measures the displacement of the heart and the wall from the start of the run.
    bool subtractHeartHandoffOffset = true;
  };

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  void readOptions(Config& cfg)
  {
    readOption("-coronary_fluid_mesh", cfg.fluidMeshPath);
    readOption("-coronary_solid_mesh", cfg.solidMeshPath);
    readOption("-coronary_results_dir", cfg.resultsDir);
    readOption("-coronary_output_every", cfg.outputEvery, 1);
    cfg.start.readOptions();
    readOption("-coronary_dt", cfg.dt, 1.0e-9);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance);
    readOption("-coronary_vms_scale", cfg.vmsScale, 0.0);
    readOption("-coronary_graddiv_scale", cfg.gradDivScale, 0.0);
    readOption("-coronary_pgp_scale", cfg.pgpScale, 0.0);
    readOption("-coronary_inlet_impedance", cfg.inletImpedance, 0.0);
    readOption("-coronary_outlet_resistance_scale", cfg.outletResistanceScale, 0.0);
    readOption("-coronary_pressure_drop_scale", cfg.pressureDropScale, 0.0);
    readOption("-coronary_epicardial_drop", cfg.epicardialDrop, 0.0);
    readOption("-coronary_auto_calibrate", cfg.autoCalibrateOutlets);
    readOption("-coronary_lca_flow", cfg.lcaTargetFlow, 1.0e-12);
    readOption("-coronary_heart_disp_penalty", cfg.heartDisplacementPenalty, 0.0);
    readOption("-coronary_heart_disp_scale", cfg.heartDisplacementScale);
    readOption("-coronary_subtract_heart_offset", cfg.subtractHeartHandoffOffset);
    readOption("-coronary_solid_viscosity", cfg.solidViscosity, 0.0);
    readOption("-coronary_grade_intima", cfg.layers.intima, 0.0);
    readOption("-coronary_grade_media", cfg.layers.media, 0.0);
    readOption("-coronary_grade_adventitia", cfg.layers.adventitia, 0.0);
    readOption("-coronary_ale_stiff_power", cfg.aleStiffPower, 0.0);
    readOption("-coronary_robin_alpha", cfg.robinAlpha);
    readOption("-coronary_robin_gamma", cfg.robinGamma);
    if (readOption("-coronary_newmark_gamma", cfg.newmarkGamma, 0.5))
    {
      // The scheme is stable for any time step with this value.
      const Real g = cfg.newmarkGamma + 0.5;
      cfg.newmarkBeta = 0.25 * g * g;
    }
    readOption("-coronary_newmark_beta", cfg.newmarkBeta, 1.0e-6);
  }

  /**
   * @brief Returns the data of the ventricle and of its circulation, in SI units.
   *
   * The contraction, the circulation and the blood have other values than the common
   * ones, and the waveforms are smooth.
   *
   * @return Input of the reduced model.
   */
  Ventricle::Input makeModelInput()
  {
    Ventricle::Input in = makeVentricleInput(
      Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);

    in.sigma0 = 1.5e5;

    in.Cp = 8.e-9;
    in.Cd = 5.0e-10;

    in.mu_0 = 0.301;
    in.mu_Inf = 0.0055;
    in.lambda = 16.152;
    in.n = 0.21;
    in.yasuda = 0.77;
    in.proximalRadius = 0.0125;
    in.distalRadius = 0.00175;
    in.distalLength = 0.2;

    in.Kat = 2.0e-6;
    in.Kar = 2.0e-7;

    in.pAt = Rodin::Examples::Heart::atrialPressure;
    in.u = Rodin::Examples::Heart::periodicActivation;

    return in;
  }

  /**
   * @brief Small vessels after an outlet, inside the muscle of the heart.
   *
   * The arterioles bring the flow @f$ Q @f$ to a compartment of compliance @f$ C @f$ and
   * the venules drain it to the right atrium. The muscle has the pressure
   * @f$ p_{im} @f$. The transmural pressure @f$ p_{tm} = p_c - p_{im} @f$ obeys
   * @f[
   *   C \dot p_{tm} = Q - q_v, \qquad
   *   q_v = (p_c - \max(p_{im}, p_{RA})) / (R_v \Phi_v) .
   * @f]
   * When the muscle has more pressure than the atrium, the venules without transmural
   * pressure collapse and @f$ q_v = 0 @f$ (Starling). The factors
   * @f$ \Phi = \mu_{ap} / \mu_N @f$ correct the resistances, given at the viscosity
   * @f$ \mu_N @f$, for the shear rate of each limb.
   */
  struct MuscleOutlet
  {
    Real ptm = 0.0; ///< Transmural pressure, the unknown (Pa).
    Real pim = 0.0; ///< Pressure of the muscle (Pa).
    Real pc = 0.0; ///< Pressure of the compartment, the datum of the outlet (Pa).
    Real qv = 0.0; ///< Flow of the venules (m^3/s).
    Real Ra = 0.0; ///< Resistance of the arterioles (Pa s/m^3).
    Real Rv = 0.0; ///< Resistance of the venules (Pa s/m^3).
    Real C = 0.0; ///< Compliance (m^3/Pa).
    Real q0 = 0.0; ///< Flow at rest (m^3/s).
    Real gammaA = 0.0; ///< Shear rate at rest in the arterioles (1/s).
    Real gammaV = 0.0; ///< Shear rate at rest in the venules (1/s).
    Real phiA = 1.0; ///< Viscosity factor of the arterioles.
    Real phiV = 1.0; ///< Viscosity factor of the venules.

    /**
     * @brief Advances one time step with the implicit Euler scheme.
     *
     * Newton solves for the transmural pressure, with the viscosity factor of the
     * iteration before.
     *
     * @param[in] viscosity Apparent viscosity of the blood in a tube.
     * @param[in] cfg Viscosity of the resistances and pressure of the atrium.
     * @param[in] ventricle Pressure of the ventricle at the end of the step (Pa).
     * @param[in] Q Flow of the outlet (m^3/s).
     */
    void advance(
      const TubeViscosity& viscosity, const Config& cfg, Real ventricle, Real Q)
    {
      constexpr Real StepTolerance = 1.0e-9;
      constexpr int MaxIterations = 50;
      constexpr Real ZeroFlow = 1.0e-16;

      const auto factor = [&](Real q, Real shearAtRest) -> Real {
        const Real shear =
          (std::abs(q) < ZeroFlow) ? ZeroFlow : shearAtRest * std::abs(q) / q0;
        return viscosity(shear) / cfg.newtonianCalibrationViscosity;
      };

      pim = cfg.intramyocardialFraction * ventricle;
      const Real drain = std::max(pim, cfg.rightAtrialPressure);
      const auto isOpen = [&] { return pim <= cfg.rightAtrialPressure || ptm > 0.0; };

      const Real old = ptm;
      bool converged = false;
      for (int it = 0; it < MaxIterations && !converged; ++it)
      {
        const Real conductance = isOpen() ? 1.0 / (Rv * factor(qv, gammaV)) : 0.0;
        qv = conductance * (ptm + pim - drain);
        const Real residual = C * (ptm - old) / cfg.dt - Q + qv;
        const Real step = -residual / (C / cfg.dt + conductance);
        ptm += step;
        converged = std::abs(step) < StepTolerance * (1.0 + std::abs(ptm));
      }
      if (!converged)
        throw std::runtime_error("The pressure of an outlet did not converge.");

      pc = ptm + pim;
      phiA = factor(Q, gammaA);
      phiV = factor(qv, gammaV);
      qv = isOpen() ? (pc - drain) / (Rv * phiV) : 0.0;
    }
  };

  /**
   * @brief Prepares the outlets at rest.
   *
   * The pressure drop from the aorta to the right atrium divides between the arterioles
   * and the venules. The flow of an outlet grows with the cube of its radius (Murray).
   *
   * @param[in] cfg Data of the small vessels.
   * @param[in] viscosity Apparent viscosity of the blood in a tube.
   * @param[in] state Ventricle at the start.
   * @param[in] areas Area of each outlet (m^2).
   * @return Outlets in the steady state of their flow at rest.
   */
  std::map<Attribute, MuscleOutlet> makeOutlets(const Config& cfg,
    const TubeViscosity& viscosity, const Ventricle::State& state,
    const std::map<Attribute, Real>& areas)
  {
    const Real gammaA = 4.0 * cfg.arteriolarVelocity / cfg.arteriolarRadius;
    const Real gammaV = 4.0 * cfg.venularVelocity / cfg.venularRadius;
    std::map<Attribute, MuscleOutlet> outlets;

    if (!cfg.autoCalibrateOutlets)
    {
      const Real count = static_cast<Real>(areas.size());
      for (const auto& [outlet, area] : areas)
      {
        outlets[outlet] = {.ptm = 1400.0,
          .pc = 1400.0,
          .qv = cfg.lcaTargetFlow / count,
          .Ra = 4.5e9,
          .Rv = 6.8e8,
          .C = cfg.coronaryComplianceTotal / count,
          .q0 = cfg.lcaTargetFlow / count,
          .gammaA = gammaA,
          .gammaV = gammaV};
      }
      return outlets;
    }

    const Real drop = std::max<Real>(state.par - cfg.rightAtrialPressure, 1.0);
    const Real dropV = cfg.venularPressureFraction * drop;
    const Real dropA = (1.0 - cfg.venularPressureFraction) * drop;

    // The drop, the radius and the velocity of a limb give its length, and this gives
    // the time that the blood needs to cross it.
    const auto checkTransit = [&](const char* limb, Real pressureDrop, Real radius,
                                Real velocity, Real shearRate) {
      const Real length =
        radius * pressureDrop / (2.0 * cfg.newtonianCalibrationViscosity * shearRate);
      const Real time = length / velocity;
      Alert::Info() << "The blood crosses the " << limb << " in " << time << " s"
                    << Alert::Raise;
      if (time < 0.5 * cfg.referenceTransitTime || time > 2.0 * cfg.referenceTransitTime)
      {
        Alert::Warning() << "This time is far from " << cfg.referenceTransitTime
                         << " s. The radius, the velocity and the pressure drop of the "
                         << limb << " do not fit together." << Alert::Raise;
      }
    };
    checkTransit(
      "arterioles", dropA, cfg.arteriolarRadius, cfg.arteriolarVelocity, gammaA);
    checkTransit("venules", dropV, cfg.venularRadius, cfg.venularVelocity, gammaV);

    const Real phiA = viscosity(gammaA) / cfg.newtonianCalibrationViscosity;
    const Real phiV = viscosity(gammaV) / cfg.newtonianCalibrationViscosity;
    const Real pim = cfg.intramyocardialFraction * state.pv;
    const Real ptm = cfg.rightAtrialPressure + dropV * phiV - pim;

    const auto cubedRadius = [](Real area) {
      const Real r = std::sqrt(area / std::numbers::pi_v<Real>);
      return r * r * r;
    };
    Real sum = 0.0;
    for (const auto& [outlet, area] : areas)
      sum += cubedRadius(area);
    for (const auto& [outlet, area] : areas)
    {
      const Real share = cubedRadius(area) / sum;
      const Real flow = cfg.lcaTargetFlow * share;
      outlets[outlet] = {.ptm = ptm,
        .pim = pim,
        .pc = ptm + pim,
        .qv = flow,
        .Ra = dropA / flow,
        .Rv = dropV / flow,
        .C = cfg.coronaryComplianceTotal * share,
        .q0 = flow,
        .gammaA = gammaA,
        .gammaV = gammaV,
        .phiA = phiA,
        .phiV = phiV};
      Alert::Info() << "Outlet " << outlet << ": area " << area << " m^2, flow " << flow
                    << " m^3/s, resistances " << outlets[outlet].Ra << " and "
                    << outlets[outlet].Rv << " Pa s/m^3, compliance " << outlets[outlet].C
                    << " m^3/Pa, pressure " << outlets[outlet].pc << " Pa"
                    << Alert::Raise;
    }
    return outlets;
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    Config cfg;
    readOptions(cfg);
    std::filesystem::create_directories(cfg.resultsDir);
    const std::string output = cfg.resultsDir + "/CoronaryArtery_FSI_Explicit_P1P1";

    const Ventricle::Input modelInput = makeModelInput();
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    LocalMesh meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    LocalMesh meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    const std::size_t dim = meshFluid.getSpaceDimension();
    tagRing(meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
    tagRing(meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    FlatSet<Attribute> openFaces = outletFaces;
    openFaces.insert(BoundaryFluid::Inlet);
    const FlatSet<Attribute> solidOutletFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());
    const FlatSet<Attribute> clampedFaces{BoundarySolid::Inlet, BoundarySolid::FSIRing};
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"inlet of the wall", {BoundarySolid::Inlet}},
        {"outlets of the wall", solidOutletFaces},
        {"contact with the heart", {BoundarySolid::Contact}}});

    // ---- Spaces and fields ----
    using VelocityFES = H1<1, Vector, LocalMesh>;
    using PressureFES = H1<1, Real, LocalMesh>;
    using DisplacementFES = H1<1, Vector, LocalMesh>;
    VelocityFES uh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    PressureFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    DisplacementFES dfh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    DisplacementFES dh(std::integral_constant<size_t, 1>{}, meshSolid, dim);
    using VelocityField = PETSc::Variational::GridFunction<VelocityFES>;
    using PressureField = PETSc::Variational::GridFunction<PressureFES>;
    using DisplacementField = PETSc::Variational::GridFunction<DisplacementFES>;
    const VectorFunction zero(0.0, 0.0, 0.0);

    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);
    u.setName("u");
    p.setName("p");
    VelocityField uOld(uh); // velocity at the start of the step
    auto& uCur = u.getSolution();
    auto& pCur = p.getSolution();

    PETSc::Variational::TrialFunction d(dh);
    PETSc::Variational::TestFunction w(dh);
    DisplacementField dState(dh); // displacement that Newton solves for
    DisplacementField dOld(dh); // displacement at the start of the step
    DisplacementField dIter(dh); // displacement of the last coupling iteration
    DisplacementField dHandoff(dh); // displacement of the prestress

    // Traction of the blood on the wall per current area, lambda = -sigma n. Only its
    // values on the interface are used.
    VelocityField interfaceTraction(uh);

    // Integral of a function over faces of the blood.
    PressureField one(ph);
    one = 1.0;
    PETSc::Variational::TestFunction constant(ph);
    LinearForm<PressureFES, ::Vec> functional(constant);
    const auto integrate = [&](const auto& f, const FlatSet<Attribute>& faces) -> Real {
      functional = BoundaryIntegral(f, constant).over(faces);
      functional.assemble();
      return functional(one);
    };

    // ---- Outlets ----
    std::map<Attribute, Real> outletArea;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outletArea[outlet] = integrate(one, {outlet});
    const TubeViscosity tubeViscosity(cfg.viscosity);
    std::map<Attribute, MuscleOutlet> outlets =
      makeOutlets(cfg, tubeViscosity, model.getState(), outletArea);

    // Data of the open faces, by label: the pressure, and the resistance of the
    // arterioles times the area, which acts on the new velocity.
    std::map<Attribute, Real> facePressure, faceResistance;
    const auto byLabel = [](const std::map<Attribute, Real>& values) {
      return RealFunction(
        [&values](const Point& x) { return values.at(*x.getPolytope().getAttribute()); });
    };

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real yeohC1 = 80000.0;
    const Real yeohC2 = 400000.0;
    const Real yeohC3 = 5000000.0;
    const Real yeohKappa = 12000000.0;

    // Harmonic function on the wall with given values on some faces. At a node of two of
    // them the order decides.
    using ScalarFES = H1<1, Real, LocalMesh>;
    ScalarFES sh(std::integral_constant<size_t, 1>{}, meshSolid);
    const auto solveHarmonic = [&](
                                 const std::vector<std::pair<Attribute, Real>>& values) {
      PETSc::Variational::TrialFunction f(sh);
      PETSc::Variational::TestFunction g(sh);
      Problem laplacian(f, g);
      laplacian = Integral(Grad(f), Grad(g));
      for (const auto& [label, value] : values)
        laplacian += DirichletBC(f, RealFunction(value)).on(label);
      laplacian.assemble();
      Copos::Run::solve(laplacian, "");
      return f.getSolution();
    };
    // Position through the thickness, from 0 on the lumen to 1 on the outer face.
    const auto depth = solveHarmonic({{BoundarySolid::FSI, 0.0},
      {BoundarySolid::Outer[0], 1.0}, {BoundarySolid::Outer[1], 1.0}});
    // Part of the motion of the heart that each point of the contact takes.
    const auto heartWeight = solveHarmonic({{BoundarySolid::Inlet, 0.0},
      {BoundarySolid::Outlets[3], 0.95}, {BoundarySolid::Outlets[4], 0.85},
      {BoundarySolid::Outlets[0], 0.75}, {BoundarySolid::Outlets[1], 0.75},
      {BoundarySolid::Outlets[2], 0.75}, {BoundarySolid::Outlets[5], 0.45}});
    {
      IO::XDMF file(output + "laplacian");
      file.setMesh(meshSolid);
      file.add("laplacian", heartWeight);
      file.add("xi", depth);
      file.write().flush();
    }

    const Rodin::Examples::Heart::GradedYeoh law(
      Solid::Yeoh(yeohC1, yeohC2, yeohC3, yeohKappa),
      [&](const Point& x) { return cfg.layers(depth.getValue(x)); });
    const auto normalSolid = BoundaryNormal(meshSolid);
    Newmark newmark(dState, dt, cfg.newmarkBeta, cfg.newmarkGamma);

    // Coefficient of the Robin condition, with the Young modulus of small strains.
    const Real shearModulus = 2.0 * yeohC1;
    const Real youngModulus =
      9.0 * yeohKappa * shearModulus / (3.0 * yeohKappa + shearModulus);
    const Real robinAlpha = (cfg.robinAlpha > 0.0)
      ? cfg.robinAlpha
      : cfg.robinGamma * std::sqrt(cfg.solidDensity * youngModulus);
    Alert::Info() << "Coefficient of the Robin condition: " << robinAlpha << " Pa s/m"
                  << Alert::Raise;

    // ---- Mesh of the blood ----
    const auto wallDisplacement = VectorFunction(dim, [&](const Point& x) -> Vector {
      return dIter.getValue(movePointToTwin(x, meshSolid, twins.fluidToSolid));
    });
    MeshLift lift(meshFluid, dfh, wallDisplacement, BoundaryFluid::FSI,
      {BoundaryFluid::Inlet, BoundaryFluid::FSIRing}, cfg.aleStiffPower);
    const auto& meshVelocity = lift.getVelocity();

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);
    const auto backflow =
      0.5 * cfg.fluidDensity * Copos::Flow::entering(transport, normalFluid);
    const auto normalVelocity = Dot(u, normalFluid) * normalFluid;

    SplitSubscalesParameters flowParameters;
    flowParameters.density = cfg.fluidDensity;
    flowParameters.timeStep = dt;
    flowParameters.convectionScale = cfg.vmsScale;
    flowParameters.divergenceScale = cfg.gradDivScale;
    flowParameters.pressureScale = cfg.pgpScale;
    flowParameters.viscosity = [&](Real squaredShear) {
      const Real smallest = cfg.viscosity.gammaRegularization;
      return cfg.viscosity(std::sqrt(smallest * smallest + squaredShear));
    };
    SplitSubscales<VelocityField, PressureField, DisplacementField> subscales(
      flowParameters, ph, dfh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);

    // Robin condition of the blood, sigma n + alpha u = alpha w - lambda, with the
    // velocity w of the mesh and the last traction lambda. The other term cancels the
    // flux of the convection through the interface. The orders are exact on flat faces.
    auto robinReaction = BoundaryIntegral(
      (robinAlpha - 0.5 * cfg.fluidDensity * Dot(transport, normalFluid)) * Dot(u, v));
    auto robinLoad = BoundaryIntegral(robinAlpha * meshVelocity - interfaceTraction, v);
    robinReaction.over(BoundaryFluid::FSI).setOrder(3);
    robinLoad.over(BoundaryFluid::FSI).setOrder(2);
    // New traction. It is the reaction of the blood in the equations that it solves, so
    // the wall receives the force that the blood loses.
    const auto newTraction = interfaceTraction + robinAlpha * (uCur - meshVelocity);

    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    outletReaction.over(outletFaces).setOrder(2);

    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) +
      BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      outletReaction +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(normalVelocity, v)).over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(u - normalVelocity, v)).over(BoundaryFluid::Inlet) +
      robinReaction - robinLoad + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    addPressureStabilization(flow, subscales, p, q);
    Solver::KSP flowSolver(flow);

    // ---- Equations of the wall ----
    // Robin condition of the wall, per reference area: the blood pushes it with the last
    // traction and pulls it towards the last velocity of the blood. The velocity of the
    // wall is the one that moves the mesh, (d - d^n) / dt.
    const auto arealStretch =
      RealFunction([&](const Point& x) { return getArealStretch(x, dIter); });
    const auto robinForce = VectorFunction(dim, [&](const Point& x) -> Vector {
      const Point twin = movePointToTwin(x, meshFluid, twins.solidToFluid);
      const Vector velocity = (dState.getValue(x) - dOld.getValue(x)) / dt;
      return getArealStretch(x, dIter) *
        (robinAlpha * (velocity - uCur.getValue(twin)) -
          interfaceTraction.getValue(twin));
    });
    auto robinTangent = BoundaryIntegral(arealStretch * Dot(d, w));
    auto robinResidual = BoundaryIntegral(robinForce, w);
    robinTangent.over(BoundarySolid::FSI).setOrder(2);
    robinResidual.over(BoundarySolid::FSI).setOrder(2);

    // The outward normal of the contact faces points to the heart. A heart that grows by
    // heartMotion pushes them the other way.
    Real heartMotion = 0.0;
    auto contactResidual = BoundaryIntegral(Dot(dState - dHandoff, normalSolid) +
        RealFunction([&](const Point&) { return heartMotion; }) * heartWeight,
      Dot(w, normalSolid));
    contactResidual.over(BoundarySolid::Contact).setOrder(2);

    // Velocity of the Newmark scheme over the displacement.
    const Real velocityFactor = cfg.newmarkGamma / (cfg.newmarkBeta * dt);
    Problem wall(d, w);
    wall = cfg.solidDensity / (cfg.newmarkBeta * dt * dt) * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidViscosity * velocityFactor * Integral(Jacobian(d), Jacobian(w)) +
      (cfg.aViscCondition + cfg.bViscCondition * velocityFactor) *
        BoundaryIntegral(d, w).over(solidOutletFaces) +
      cfg.heartDisplacementPenalty *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact) +
      robinAlpha / dt * robinTangent +
      // Residual
      cfg.solidDensity * Integral(newmark.getAcceleration(), w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      cfg.solidViscosity * Integral(Jacobian(newmark.getVelocity()), Jacobian(w)) +
      cfg.aViscCondition * BoundaryIntegral(dState, w).over(solidOutletFaces) +
      cfg.bViscCondition *
        BoundaryIntegral(newmark.getVelocity(), w).over(solidOutletFaces) +
      cfg.heartDisplacementPenalty * contactResidual + robinResidual +
      DirichletBC(d, zero).on(clampedFaces);
    wall.assemble();
    Solver::KSP wallSolver(wall);
    Solver::SNES newton(wallSolver);
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    // The unknown is the change of the displacement in the step.
    newton.setStateUpdate([&](const PETSc::Math::Vector& state) {
      dState.setData(state, 0);
      dState += dOld;
      newmark.update(dState);
    });

    // ---- Output ----
    DisplacementField fluidTraction(dfh);
    WallStress wallStress(
      uCur, pCur, cfg.viscosity, BoundaryFluid::FSI, "coronary_mass_");
    IO::XDMF fluidFile(output + "fluid");
    fluidFile.setMesh(meshFluid);
    fluidFile.add("FluidVelocity", uCur);
    fluidFile.add("FluidPressure", pCur);
    fluidFile.add("ALEMeshVelocity", lift.getVelocity());
    fluidFile.add("FluidTraction", fluidTraction);
    fluidFile.add("ALEDisp", lift.getDisplacement());
    fluidFile.add("shearStress", wallStress.getShear());
    IO::XDMF solidFile(output + "solid");
    solidFile.setMesh(meshSolid);
    solidFile.add("Displacement", dState);
    solidFile.add("SolidVelocity", newmark.getVelocity());
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
      wallStress.update();
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    // The files keep the mesh of the first output, which is the reference one.
    writeFields(0.0);

    std::ofstream csv(output + ".csv");
    if (!csv)
      throw std::runtime_error("The file " + output + ".csv cannot be written.");
    csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
    for (const Attribute outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_out_" << outlet;
    csv << ",pim,ptm_mean,phi_a_mean,phi_v_mean,stored_volume,e_interface,coupling_rel\n";

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      prestressWall(law, pressure, cfg.start,
        {.interface = BoundarySolid::FSI,
          .clamped = clampedFaces,
          .springs = solidOutletFaces,
          .stiffness = cfg.aViscCondition},
        dState);
      Alert::Info() << "Wall in equilibrium under " << pressure << " Pa" << Alert::Raise;
      dOld = dState;
      dIter = dState;
      if (cfg.subtractHeartHandoffOffset)
        dHandoff = dState;
      lift.start();
      Copos::Flow::setPressureTraction(
        interfaceTraction, pressure, normalFluid, RealFunction(1.0), BoundaryFluid::FSI);
    }

    // ---- Time steps ----
    Real heartStart = 0.0;
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      if (!model.step(dt).converged)
      {
        throw std::runtime_error(
          "The ventricle did not converge in step " + std::to_string(step) + ".");
      }
      const auto& heart = model.getState();
      if (step == 1 && cfg.subtractHeartHandoffOffset)
        heartStart = heart.y;
      heartMotion = cfg.heartDisplacementScale * (heart.y - heartStart);

      const Real load = cfg.start.getFactor(step);
      facePressure[BoundaryFluid::Inlet] = load * heart.par;
      for (const auto& [outlet, vessels] : outlets)
      {
        facePressure[outlet] = load *
          (heart.par - cfg.pressureDropScale * (heart.par - vessels.pc) -
            cfg.epicardialDrop);
        faceResistance[outlet] =
          cfg.outletResistanceScale * vessels.Ra * vessels.phiA * outletArea[outlet];
      }

      newmark.predict(dOld);
      dIter = newmark.getDisplacementPredictor();
      Real change = 0.0;
      std::size_t iteration = 0;
      while (iteration < cfg.couplingIterations)
      {
        ++iteration;
        newton.solve();
        if (!newton.converged())
        {
          throw std::runtime_error("Newton of the wall did not converge in step " +
            std::to_string(step) + ", iteration " + std::to_string(iteration) + ".");
        }
        dIter -= dState;
        const Real size = dState.norm();
        change = size > 0.0 ? dIter.norm() / size : 0.0;
        dIter = dState;
        if (iteration > 1 && change < cfg.couplingTolerance)
          break;

        lift.move(dt);
        subscales.setTransport(uOld, meshVelocity);
        flow.assemble().setFieldSplits();
        Copos::Run::solve(flowSolver);
        VelocityField traction(uh);
        traction.project(Region::Faces, newTraction, BoundaryFluid::FSI);
        interfaceTraction = traction;
      }

      const auto flux = Dot(uCur, normalFluid);
      const Real inflow = integrate(flux, {BoundaryFluid::Inlet});
      Real outflow = 0.0;
      std::map<Attribute, Real> outletFlow;
      for (auto& [outlet, vessels] : outlets)
      {
        outletFlow[outlet] = integrate(flux, {outlet});
        outflow += outletFlow[outlet];
        vessels.advance(tubeViscosity, cfg, heart.pv, outletFlow[outlet]);
      }
      // Work per second of the traction on the slip between the wall and the blood.
      const Real slipPower =
        integrate(Dot(interfaceTraction, meshVelocity - uCur), {BoundaryFluid::FSI});

      Alert::Info() << "Step " << step << " of " << cfg.nsteps << ": pressure from "
                    << pCur.min() << " to " << pCur.max() << " Pa, inflow plus outflow "
                    << inflow + outflow << " m^3/s, power of the slip " << slipPower
                    << " W, displacement of the heart " << heartMotion << " m, "
                    << iteration << " coupling iterations, last change " << change
                    << Alert::Raise;

      subscales.advance(uOld, uCur, pCur, meshVelocity);
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0)
        writeFields(heart.t);

      csv << heart.t << ',' << heart.y << ',' << heart.v << ',' << heart.pv << ','
          << heart.par << ',' << heart.pd << ',' << inflow << ',' << outflow;
      Real transmural = 0.0, phiA = 0.0, phiV = 0.0, volume = 0.0;
      for (const auto& [outlet, vessels] : outlets)
      {
        csv << ',' << outletFlow[outlet] << ',' << vessels.pc;
        transmural += vessels.ptm / outlets.size();
        phiA += vessels.phiA / outlets.size();
        phiV += vessels.phiV / outlets.size();
        volume += vessels.C * std::max<Real>(vessels.ptm, 0.0);
      }
      csv << ',' << cfg.intramyocardialFraction * heart.pv << ',' << transmural << ','
          << phiA << ',' << phiV << ',' << volume << ',' << slipPower << ',' << change
          << std::endl;
    }
    return EXIT_SUCCESS;
  });
}

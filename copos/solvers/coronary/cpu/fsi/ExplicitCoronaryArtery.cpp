/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExplicitCoronaryArtery.cpp
 * @brief Blood and wall of a coronary tree, solved one after the other. P1/P1 blood,
 *        P1 wall. `CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq` and
 *        `CoronaryArtery_FSI_Theta_PETSc_Seq` run it, each with its coupling.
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

#include "ExplicitCoronaryArtery.h"

#include <format>

#include "ExplicitArtery.h"
#include "MuscleOutlet.h"

#include "Copos/Coronary/Harmonic.h"
#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Coronary/WallLayers.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Solid/GradedYeoh.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;

namespace
{
  /// @brief Parameters of this program, in SI units.
  struct Config : BeatingArtery
  {
    /// @brief Sets the values that ExplicitArtery.h has different.
    Config()
    {
      fluidMeshPath = "../resources/examples/Heart/CoronaryArtery/Stenosis80.mesh";
      solidMeshPath = "../resources/examples/Heart/CoronaryArtery/Prismatic80.mesh";
      resultsDir = "results_p1p1_laplacian";
      nsteps = 4 * StepsPerBeat;
      lcaTargetFlow = 1.5e-6;
      viscosity = {.mu0 = 0.301,
        .muInf = 0.0055,
        .lambda = 16.15,
        .n = 0.21,
        .yasuda = 0.77,
        .gammaRegularization = 1.0e-3};
      // The wall takes 97.5 % of the pressure before the first step.
      start = {
        .prestressSteps = 50, .prestressFraction = 0.975, .prestressRampSteps = 10};
      aleStiffPower = 0.75;
      solidViscosity = 4.0e3;
      newmark = {.beta = 0.25, .gamma = 0.5};
      heartDisplacementPenalty = 1.0e7;
    }

    MuscleVessels vessels; ///< Small vessels after the outlets.
    Real pgpScale = 1.0; ///< Factor of the stabilization of the pressure.
    Real aViscCondition = 1.0e5; ///< Springs of the outlets of the wall (Pa/m).
    Real bViscCondition = 1.0e3; ///< Dashpots of the outlets of the wall (Pa s/m).
    WallLayers layers; ///< Stiffness of the wall through its thickness.

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      using Copos::Run::readOption;
      BeatingArtery::readOptions();
      readOption("-coronary_pgp_scale", pgpScale, 0.0);
      readOption("-coronary_grade_intima", layers.intima, 0.0);
      readOption("-coronary_grade_media", layers.media, 0.0);
      readOption("-coronary_grade_adventitia", layers.adventitia, 0.0);
    }
  };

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
}

int runExplicitCoronaryArtery(
  int argc, char** argv, const std::string& name, Copos::Coupling::Scheme scheme)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();
    Copos::Run::setFactorizedSolver("coronary_fluid_");

    Config cfg;
    cfg.coupling.scheme = scheme;
    cfg.readOptions();
    std::filesystem::create_directories(cfg.resultsDir);
    const std::string output = cfg.resultsDir + "/" + name;

    const Ventricle::Input modelInput = makeModelInput();
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    LocalMesh meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    LocalMesh meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    const std::size_t dim = meshFluid.getSpaceDimension();
    tagRing(meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
    tagRing(meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
    const auto outletFaces = joinLabels(BoundaryFluid::Outlets);
    const auto openFaces = joinLabels(BoundaryFluid::Outlets, {BoundaryFluid::Inlet});
    const auto solidOutletFaces = joinLabels(BoundarySolid::Outlets);
    const FlatSet<Attribute> clampedFaces{BoundarySolid::Inlet, BoundarySolid::FSIRing};
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"inlet of the wall", {BoundarySolid::Inlet}},
        {"outlets of the wall", solidOutletFaces},
        {"contact with the heart", {BoundarySolid::Contact}}});

    // ---- Spaces and fields ----
    H1 uh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    H1 ph(std::integral_constant<size_t, 1>{}, meshFluid);
    H1 dfh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    H1 dh(std::integral_constant<size_t, 1>{}, meshSolid, dim);
    using VelocityField = PETSc::Variational::GridFunction<decltype(uh)>;
    using PressureField = PETSc::Variational::GridFunction<decltype(ph)>;
    using DisplacementField = PETSc::Variational::GridFunction<decltype(dh)>;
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

    Copos::Flow::BoundaryFunctional boundary(ph);

    // ---- Outlets ----
    std::map<Attribute, Real> outletArea;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outletArea[outlet] = boundary.measure(outlet);
    const TubeViscosity tubeViscosity(cfg.viscosity);
    std::map<Attribute, MuscleOutlet> outlets = cfg.autoCalibrateOutlets
      ? makeOutlets(
          cfg.vessels, cfg.lcaTargetFlow, tubeViscosity, model.getState(), outletArea)
      : makeEqualOutlets(cfg.vessels, cfg.lcaTargetFlow, outletArea);

    // Data of the open faces, by label: the pressure, and the resistance of the
    // arterioles times the area, which acts on the new velocity.
    std::map<Attribute, Real> facePressure, faceResistance;

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real yeohC1 = 80000.0;
    const Real yeohC2 = 400000.0;
    const Real yeohC3 = 5000000.0;
    const Real yeohKappa = 12000000.0;

    H1 sh(std::integral_constant<size_t, 1>{}, meshSolid);
    // Position through the thickness, from 0 on the lumen to 1 on the outer face.
    PETSc::Variational::GridFunction depth(sh);
    setHarmonic(depth, TransmuralCoordinates, "");
    // Part of the motion of the heart that each point of the contact takes.
    PETSc::Variational::GridFunction heartWeight(sh);
    setHarmonic(heartWeight, ContactWeights, "");
    IO::XDMF(output + "laplacian")
      .setMesh(meshSolid)
      .add("laplacian", heartWeight)
      .add("xi", depth)
      .write()
      .flush();

    const Rodin::Examples::Heart::GradedYeoh law(
      Solid::Yeoh(yeohC1, yeohC2, yeohC3, yeohKappa),
      [&](const Point& x) { return cfg.layers(depth.getValue(x)); });
    const auto normalSolid = BoundaryNormal(meshSolid);
    Newmark newmark(dState, dt, cfg.newmark);

    const Copos::Coupling::ExplicitCoupling coupling(cfg.coupling,
      std::sqrt(cfg.solidDensity * getYoungModulus(2.0 * yeohC1, yeohKappa)));
    coupling.print();
    const Real robinAlpha = coupling.getCoefficient();
    TwinInterface interface(
      uCur, BoundaryFluid::FSI, dIter, BoundarySolid::FSI, robinAlpha);
    const auto& interfaceTraction = interface.getTraction();

    // ---- Mesh of the blood ----
    MeshLift lift(meshFluid, dfh, interface.getWallDisplacement(), BoundaryFluid::FSI,
      {BoundaryFluid::Inlet, BoundaryFluid::FSIRing}, cfg.aleStiffPower);
    const auto& meshVelocity = lift.getVelocity();

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);
    const auto slip = uCur - meshVelocity; // of the blood on the wall
    const auto backflow =
      0.5 * cfg.fluidDensity * Copos::Flow::entering(transport, normalFluid);
    const auto normalVelocity = Dot(u, normalFluid) * normalFluid;

    const SplitSubscalesParameters flowParameters{.density = cfg.fluidDensity,
      .timeStep = dt,
      .convectionScale = cfg.vmsScale,
      .divergenceScale = cfg.gradDivScale,
      .pressureScale = cfg.pgpScale,
      .viscosity = [&](Real squaredShear) {
        return Copos::Flow::getCarreauYasuda(cfg.viscosity, squaredShear).value;
      }};
    SplitSubscales<VelocityField, PressureField, DisplacementField> subscales(
      flowParameters, ph, dfh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);

    // The arterioles resist the blood that crosses the outlet, which moves with the wall.
    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(meshVelocity, normalFluid) * normalFluid, v);
    outletReaction.over(outletFaces).setOrder(2);
    outletLoad.over(outletFaces).setOrder(2);

    // The last integrals are the Robin condition of the interface, see TwinInterface.h:
    // sigma n + alpha u = alpha w - lambda, with the velocity w of the mesh.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) +
      BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      outletReaction - outletLoad +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(normalVelocity, v)).over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(u - normalVelocity, v)).over(BoundaryFluid::Inlet) +
      interface.getBloodReaction(
        u, v, 0.5 * cfg.fluidDensity * Dot(transport, normalFluid)) -
      interface.getBloodLoad(v, meshVelocity) +
      DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    addPressureStabilization(flow, subscales, p, q);
    Solver::KSP flowSolver(flow);
    flowSolver.setPrefix("coronary_fluid_");
    Copos::Run::ReusedFactors blood(flowSolver);

    // ---- Equations of the wall ----
    // On the interface the velocity of the wall is the one that moves the mesh of the
    // blood, (d - d^n) / dt, and not the one of Newmark.
    //
    // The outward normal of the contact faces points to the heart. A heart that grows by
    // heartMotion pushes them the other way.
    Real heartMotion = 0.0;
    auto contactResidual = BoundaryIntegral(Dot(dState - dHandoff, normalSolid) +
        RealFunction([&](const Point&) { return heartMotion; }) * heartWeight,
      Dot(w, normalSolid));
    contactResidual.over(BoundarySolid::Contact).setOrder(2);

    // Velocity of the Newmark scheme over the displacement.
    const Real velocityFactor = cfg.newmark.gamma / (cfg.newmark.beta * dt);
    Problem wall(d, w);
    wall = cfg.solidDensity / (cfg.newmark.beta * dt * dt) * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidViscosity * velocityFactor * Integral(Jacobian(d), Jacobian(w)) +
      (cfg.aViscCondition + cfg.bViscCondition * velocityFactor) *
        BoundaryIntegral(d, w).over(solidOutletFaces) +
      cfg.heartDisplacementPenalty *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact) +
      robinAlpha / dt * interface.getWallTangent(d, w) +
      // Residual
      cfg.solidDensity * Integral(newmark.getAcceleration(), w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      cfg.solidViscosity * Integral(Jacobian(newmark.getVelocity()), Jacobian(w)) +
      cfg.aViscCondition * BoundaryIntegral(dState, w).over(solidOutletFaces) +
      cfg.bViscCondition *
        BoundaryIntegral(newmark.getVelocity(), w).over(solidOutletFaces) +
      cfg.heartDisplacementPenalty * contactResidual +
      interface.getWallResidual(w, (dState - dOld) / dt) +
      DirichletBC(d, zero).on(clampedFaces);
    WallStep wallStep(wall, dState, dOld, dIter,
      [&](const DisplacementField& state) { newmark.update(state); });

    // ---- Pieces of a coupling iteration ----
    const auto solveWall = [&] {
      wallStep.solve();
      return wallStep.accept();
    };
    const auto moveMesh = [&] { lift.move(dt); };
    const auto updateTraction = [&] { interface.updateTraction(slip); };
    const auto solveBlood = [&] {
      subscales.setTransport(uOld, meshVelocity);
      flow.assemble().setFieldSplits();
      if (!blood.solve())
        Copos::Run::checkConverged(flowSolver.getHandle());
    };

    // ---- Output ----
    DisplacementField fluidTraction(dfh);
    WallStress wallStress(
      uCur, pCur, cfg.viscosity, BoundaryFluid::FSI, "coronary_mass_");
    IO::XDMF fluidFile(output + "fluid");
    fluidFile.setMesh(meshFluid)
      .add("FluidVelocity", uCur)
      .add("FluidPressure", pCur)
      .add("ALEMeshVelocity", lift.getVelocity())
      .add("FluidTraction", fluidTraction)
      .add("ALEDisp", lift.getDisplacement())
      .add("shearStress", wallStress.getShear());
    IO::XDMF solidFile(output + "solid");
    solidFile.setMesh(meshSolid)
      .add("Displacement", dState)
      .add("SolidVelocity", newmark.getVelocity());
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
      wallStress.update();
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    // The files keep the mesh of the first output, which is the reference one.
    writeFields(0.0);

    ArteryTable table(output + ".csv", BoundaryFluid::Outlets, "p_c_",
      ",pim,ptm_mean,phi_a_mean,phi_v_mean,stored_volume,e_interface,coupling_rel");

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      WallSupport support{.interface = BoundarySolid::FSI,
        .clamped = clampedFaces,
        .springs = solidOutletFaces,
        .stiffness = cfg.aViscCondition};
      if (!cfg.subtractHeartHandoffOffset)
      {
        // The contact is then measured from the position at rest, where the heart is
        // before the first step, so it holds the wall already.
        support.contact = {BoundarySolid::Contact};
        support.contactStiffness = cfg.heartDisplacementPenalty;
      }
      prestressWall(law, pressure, cfg.start, support, dState);
      Alert::Info() << "Wall in equilibrium under " << pressure << " Pa" << Alert::Raise;
      dOld = dState;
      dIter = dState;
      if (cfg.subtractHeartHandoffOffset)
        dHandoff = dState;
      lift.start();
      Copos::Flow::setPressureTraction(interface.getTraction(), pressure, normalFluid,
        RealFunction(1.0), BoundaryFluid::FSI);
    }

    // ---- Time steps ----
    Real heartStart = 0.0;
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      advance(model, dt);
      const auto& heart = model.getState();
      if (step == 1 && cfg.subtractHeartHandoffOffset)
        heartStart = heart.y;
      heartMotion = cfg.heartDisplacementScale * (heart.y - heartStart);

      const Real load = cfg.start.getFactor(step);
      facePressure[BoundaryFluid::Inlet] = load * heart.par;
      for (const auto& [outlet, vessels] : outlets)
      {
        facePressure[outlet] = load * cfg.getOutletPressure(heart.par, vessels.pc);
        faceResistance[outlet] = cfg.outletResistanceScale * cfg.pressureDropScale *
          vessels.Ra * vessels.phiA * boundary.measure(outlet);
      }

      newmark.predict(dOld);
      wallStep.begin(newmark.getDisplacementPredictor());
      const auto report =
        coupling.advance(solveWall, moveMesh, updateTraction, solveBlood);

      const auto flux = Dot(slip, normalFluid);
      const Real inflow = boundary.integrate(flux, BoundaryFluid::Inlet);
      Real outflow = 0.0;
      std::map<Attribute, Real> outletFlow;
      for (auto& [outlet, vessels] : outlets)
      {
        outletFlow[outlet] = boundary.integrate(flux, outlet);
        outflow += outletFlow[outlet];
        vessels.advance(tubeViscosity, cfg.vessels, heart.pv, outletFlow[outlet], dt);
      }
      // Power that the blood gives and the wall does not receive: their velocities differ.
      const Real slipPower =
        boundary.integrate(Dot(interfaceTraction, slip), BoundaryFluid::FSI);

      Copos::Run::warnUnreadOptions();
      printStep(step, cfg.nsteps, pCur, inflow + outflow, report,
        std::format("power of the slip {:g} W, displacement of the heart {:g} m, ",
          slipPower, heartMotion));

      subscales.advance(uOld, uCur, pCur, meshVelocity);
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0)
        writeFields(heart.t);

      Real transmural = 0.0, phiA = 0.0, phiV = 0.0, volume = 0.0;
      for (const auto& [outlet, vessels] : outlets)
      {
        transmural += vessels.ptm / outlets.size();
        phiA += vessels.phiA / outlets.size();
        phiV += vessels.phiV / outlets.size();
        volume += vessels.C * std::max<Real>(vessels.ptm, 0.0);
      }
      table.write(heart, inflow, outflow, outletFlow,
        [&](Attribute outlet) { return outlets.at(outlet).pc; },
        {cfg.vessels.intramyocardialFraction * heart.pv, transmural, phiA, phiV, volume,
          slipPower, report.change});
    }
    return EXIT_SUCCESS;
  });
}

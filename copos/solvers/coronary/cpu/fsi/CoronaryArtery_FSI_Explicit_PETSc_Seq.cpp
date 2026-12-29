/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_PETSc_Seq.cpp
 * @brief Blood and wall of a coronary tree, solved one after the other. P2/P1 blood,
 *        P1 wall.
 *
 * The blood follows the law of Carreau and Yasuda in a mesh that moves with the wall.
 * The wall is a Yeoh solid, with the scheme of Newmark on its reference position. Both
 * exchange velocity and traction with the Robin conditions of Burman, Durst, Fernandez,
 * Guzman and Ruz (2025). A reduced ventricle gives the pressure of the inlet and moves
 * the faces in contact with the heart. Each outlet ends in a proximal tube, a compliance
 * and a distal tube.
 *
 * The run starts from the static equilibrium of the wall under a part of the pressure.
 * A step solves the ventricle, the wall, the position of the mesh and the blood, and
 * then the outlets. With more than one coupling iteration the wall, the mesh and the
 * blood are solved again with the last data of the interface.
 *
 * This is the complete program of the three with this scheme and P2/P1 blood.
 * `CoronaryArtery_FSI_Explicit_PETSc_MPI` has a simpler wall, no contact with the heart
 * and no stabilization.
 *
 * With `-coronary_time_order 2` the blood, its mesh and the wall take BDF2 with the same
 * coefficients (FlowHistory.h, BackwardWall.h) in place of backward Euler and Newmark.
 * The first iteration takes the data of the interface extrapolated to the new time, and
 * the next ones are accelerated (AcceleratedInterface.h). It needs `robin` and at least two
 * iterations, and it is better to iterate until the tolerance: with a few of them the
 * energy may grow in long steps (MultistepCouplingTest). The wall and the blood start
 * from rest. Terms of first order remain: the pressure and the resistance of the outlets,
 * the ventricle, and the subscales with the default of `-coronary_convection`. That option
 * says what the convection of the blood and its subscales take from the past:
 *
 * - `lagged` (default): the velocity extrapolated to the new time, and the projections of
 *   the last step. The subscales have order one, and `-coronary_vms_scale 0` with
 *   `-coronary_graddiv_scale 0` removes them.
 * - `extrapolated`: the projections are extrapolated too. Order two at the same price, but
 *   nothing bounds what they add to the energy (SplitSubscales.h).
 * - `iterated`: the first solve of a step is that of `extrapolated`, and each of the other
 *   ones takes the velocity and the projections of the solve before. Order two, and with
 *   P2/P1 the energy did not grow in any of the cases of StabilizedFlowEnergyTest.
 *
 * Labels of the blood: 2 interface, 4 inlet, 7 to 10, 14 and 15 outlets. Labels of the
 * wall: 2 interface, 17 inlet, 18 to 22 and 31 outlets, 110 to 120 contact with the
 * heart. The faces of the interface that touch an end get the label 99 and do not move.
 */

#include <format>
#include <stdexcept>
#include <string>

#include "ExplicitArtery.h"

#include "Copos/Coronary/BackwardWall.h"
#include "Copos/Coronary/Windkessel.h"
#include "Copos/Coupling/AcceleratedInterface.h"
#include "Copos/Flow/FlowHistory.h"
#include "Copos/Flow/FlowIterations.h"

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
      resultsDir = "results_p2p1";
      // The wall takes 97.5 % of the pressure before the first step.
      start = {
        .prestressSteps = 80, .prestressFraction = 0.975, .prestressRampSteps = 10};
    }

    Real pressurePenalty = 1.0e-9;

    /// Order in time of the blood, its mesh and the wall, 1 or 2. See the file.
    std::size_t timeOrder = 1;

    /// What the convection takes from the past with the order two. See the file.
    std::string convection = "lagged";

    Real rcrTau = 0.2; ///< Time constant of the outlets (s).
    Real proximalResistanceFraction = 0.05; ///< Proximal part of the resistance.

    /// Tubes after each outlet: proximal radius and length, distal radius and length (m).
    std::map<Attribute, Windkessel> outlets{
      {7, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
    };

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      BeatingArtery::readOptions();
      Copos::Run::readOption("-coronary_rcr_tau", rcrTau, 1.0e-6);
      Copos::Run::readOption("-coronary_time_order", timeOrder, 1, 2);
      if (timeOrder == 2 &&
        (coupling.iterations < 2 || coupling.scheme != Copos::Coupling::Scheme::Robin))
      {
        throw std::invalid_argument("-coronary_time_order 2 needs -coronary_coupling "
                                    "robin and two iterations or more.");
      }
      const bool isGiven = Copos::Run::readOption("-coronary_convection", convection);
      if (convection != "lagged" && convection != "extrapolated" &&
        convection != "iterated")
      {
        throw std::invalid_argument(
          "-coronary_convection is lagged, extrapolated or iterated.");
      }
      if (isGiven && timeOrder == 1)
        throw std::invalid_argument(
          "-coronary_convection needs -coronary_time_order 2.");
    }
  };

  /**
   * @brief Sizes the tubes of the outlets for a flow that grows with the cube of the
   *        radius (Murray).
   * @param[in,out] cfg Flow of the tree, time constant and proximal part of the
   *                resistance. The radii and the compliances of the outlets change.
   * @param[in] state Ventricle at the start. It gives the pressure drop.
   * @param[in] areas Area of each outlet (m^2).
   */
  void calibrateOutlets(
    Config& cfg, const Ventricle::State& state, const std::map<Attribute, Real>& areas)
  {
    const Real tissuePressure = Windkessel::Transmission * state.pv;
    const Real drop = std::max<Real>(state.par - tissuePressure, 1.0);
    // Radius of a tube with a given resistance to a very slow flow.
    const auto radiusOf = [&](Real length, Real resistance) {
      return std::pow(
        8.0 * cfg.viscosity.mu0 * length / (std::numbers::pi_v<Real> * resistance), 0.25);
    };
    for (const auto& [outlet, share] : getMurrayShares(areas))
    {
      const Real flow = cfg.lcaTargetFlow * share;
      const Real resistance = drop / flow;
      const Real distal = (1.0 - cfg.proximalResistanceFraction) * resistance;
      auto& tubes = cfg.outlets.at(outlet);
      tubes.Rd = radiusOf(tubes.Ld, distal);
      tubes.Rp = radiusOf(tubes.Lp, cfg.proximalResistanceFraction * resistance);
      tubes.C = cfg.rcrTau / distal;
      Alert::Info() << "Outlet " << outlet << ": area " << areas.at(outlet)
                    << " m^2, flow " << flow << " m^3/s, distal resistance " << distal
                    << " Pa s/m^3, compliance " << tubes.C << " m^3/Pa" << Alert::Raise;
    }
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();
    Copos::Run::setFactorizedSolver("coronary_fluid_");

    Config cfg;
    cfg.readOptions();
    std::filesystem::create_directories(cfg.resultsDir);
    const std::string output = cfg.resultsDir + "/CoronaryArtery_FSI_Explicit_P2P1";

    const Ventricle::Input modelInput = makeVentricleInput(
      Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    using BoundarySolid = BoundaryUniformSolid;
    LocalMesh meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    LocalMesh meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    const std::size_t dim = meshFluid.getSpaceDimension();
    tagRing(meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet,
      BoundaryFluid::Outlets);
    tagRing(meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet,
      BoundarySolid::Outlets);
    const auto outletFaces = joinLabels(BoundaryFluid::Outlets);
    const auto openFaces = joinLabels(BoundaryFluid::Outlets, {BoundaryFluid::Inlet});
    const auto fixedFluidFaces =
      joinLabels(BoundaryFluid::Outlets, {BoundaryFluid::Inlet, BoundaryFluid::FSIRing});
    const auto clampedFaces =
      joinLabels(BoundarySolid::Outlets, {BoundarySolid::Inlet, BoundarySolid::FSIRing});
    const auto contactFaces = joinLabels(BoundarySolid::Contact);
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"ends of the wall", clampedFaces},
        {"contact with the heart", contactFaces}});

    // ---- Spaces and fields ----
    H1 uh(std::integral_constant<size_t, 2>{}, meshFluid, dim);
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
    std::map<Attribute, Real> outletArea, outletFlow;
    for (const Attribute outlet : BoundaryFluid::Outlets)
    {
      outletArea[outlet] = boundary.measure(outlet);
      outletFlow[outlet] = 0.0;
    }
    if (cfg.autoCalibrateOutlets)
      calibrateOutlets(cfg, model.getState(), outletArea);
    std::map<Attribute, Windkessel>& outlets = cfg.outlets;

    // Data of the open faces, by label. The pressure of an outlet has the flow of the
    // last step. The resistance of its proximal tube, times the area, corrects it with
    // the new flow.
    std::map<Attribute, Real> facePressure, faceResistance;

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real yeohC1 = 70000.0;
    const Real yeohC2 = 200000.0;
    const Real yeohC3 = 19000000.0;
    const Real yeohKappa = 1400000.0;
    const Solid::Yeoh law(yeohC1, yeohC2, yeohC3, yeohKappa);
    const auto normalSolid = BoundaryNormal(meshSolid);
    // One of the two schemes advances the wall.
    const bool isSecondOrder = cfg.timeOrder == 2;
    const bool extrapolatesProjections = cfg.convection != "lagged";
    const bool iteratesConvection = cfg.convection == "iterated";
    Newmark newmark(dState, dt, cfg.newmark);
    BackwardWall backward(cfg.timeOrder, dState);
    const DisplacementField& wallAcceleration =
      isSecondOrder ? backward.getAcceleration() : newmark.getAcceleration();
    const DisplacementField& wallVelocity =
      isSecondOrder ? backward.getVelocity() : newmark.getVelocity();

    const Copos::Coupling::ExplicitCoupling coupling(cfg.coupling,
      std::sqrt(cfg.solidDensity * getYoungModulus(2.0 * yeohC1, yeohKappa)));
    coupling.print();
    const Real robinAlpha = coupling.getCoefficient();
    VelocityField receivedVelocity(uh); // of the blood, accelerated; only with BDF2
    TwinInterface interface(isSecondOrder ? receivedVelocity : uCur, BoundaryFluid::FSI,
      dIter, BoundarySolid::FSI, robinAlpha);
    auto& interfaceTraction = interface.getTraction();

    // ---- Mesh of the blood ----
    MeshLift lift(meshFluid, dfh, interface.getWallDisplacement(), BoundaryFluid::FSI,
      fixedFluidFaces, cfg.aleStiffPower);
    Copos::Flow::FlowHistory history(cfg.timeOrder, uOld, lift.getVelocity());
    history.rest(dt);
    const DisplacementField& meshVelocity =
      isSecondOrder ? history.getMeshVelocity() : lift.getVelocity();

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity that the convection takes.
    const VelocityField& advecting = isSecondOrder ? history.getExtrapolated() : uOld;
    const auto slip = uCur - meshVelocity; // of the blood on the wall
    const auto normalVelocity = Dot(u, normalFluid) * normalFluid;

    const SplitSubscalesParameters flowParameters{.density = cfg.fluidDensity,
      .timeStep = dt,
      .convectionScale = cfg.vmsScale,
      .divergenceScale = cfg.gradDivScale,
      .viscosity = [&](Real squaredShear) {
        return Copos::Flow::getCarreauYasuda(cfg.viscosity, squaredShear).value;
      }};
    SplitSubscales<VelocityField, PressureField, DisplacementField> subscales(
      flowParameters, ph, dfh);

    // Resistance of the outlets on the change of the flow.
    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(uOld, normalFluid) * normalFluid, v));
    outletReaction.over(outletFaces).setOrder(4);
    outletLoad.over(outletFaces).setOrder(4);

    // The last integrals are the Robin condition of the interface, see TwinInterface.h:
    // sigma n + alpha u = alpha w - lambda, with the velocity w of the mesh.
    //
    // The step in the cells and the mean velocity of the mesh over it change with the
    // order in time.
    Problem flow(u, p, v, q);
    const auto setFlow = [&](const auto& oseenStep, const auto& meshTransport) {
      const auto transport = advecting - meshTransport; // relative to the mesh
      const auto backflow =
        0.5 * cfg.fluidDensity * Copos::Flow::entering(transport, normalFluid);
      flow = FlowBilinearIntegrator(oseenStep, u, v) -
        FlowLinearIntegrator(oseenStep, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
        cfg.pressurePenalty * Integral(p, q) +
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
    };
    if (isSecondOrder)
    {
      setFlow(OseenStep(Copos::Flow::MultistepGalerkinStep(
                          history, cfg.fluidDensity, flowParameters.viscosity),
                subscales),
        Copos::Flow::MultistepTransport(history));
    }
    else
    {
      setFlow(OseenStep(uOld, meshVelocity, subscales),
        Copos::Flow::meshTransport(meshVelocity, dt));
    }
    Solver::KSP flowSolver(flow);
    flowSolver.setPrefix("coronary_fluid_");
    Copos::Run::ReusedFactors blood(flowSolver);

    // ---- Equations of the wall ----
    // On the interface the velocity of the wall is the one that moves the mesh of the
    // blood, (d - d^n) / dt, and not the one of Newmark. With BDF2 they are the same.
    const VectorFunction interfaceVelocity(dim, [&](const Point& x) {
      using Vector = Math::SpatialVector<Real>;
      if (isSecondOrder)
        return Vector(wallVelocity.getValue(x));
      return Vector((dState.getValue(x) - dOld.getValue(x)) / dt);
    });

    // The outward normal of the contact faces points to the heart. A heart that grows by
    // heartMotion pushes them the other way.
    Real heartMotion = 0.0;
    auto contactResidual = BoundaryIntegral(Dot(dState - dHandoff, normalSolid) +
        RealFunction([&](const Point&) { return heartMotion; }),
      Dot(w, normalSolid));
    contactResidual.over(contactFaces).setOrder(2);

    // Derivatives of the inertia and of the velocities with respect to the displacement.
    // BDF2 has the same ones in all the steps.
    backward.rest(dState, dt);
    backward.beginStep(dt);
    const Real rate = 1 / backward.getMassStep();
    const Real inertiaRate = isSecondOrder
      ? cfg.solidDensity * rate * rate
      : cfg.solidDensity / (cfg.newmark.beta * dt * dt);
    const Real viscosityRate = isSecondOrder
      ? cfg.solidViscosity * rate
      : cfg.solidViscosity * cfg.newmark.gamma / (cfg.newmark.beta * dt);
    const Real robinRate = isSecondOrder ? robinAlpha * rate : robinAlpha / dt;
    Problem wall(d, w);
    wall = inertiaRate * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidDensity * Integral(wallAcceleration, w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      cfg.heartDisplacementPenalty *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid)).over(contactFaces) +
      cfg.heartDisplacementPenalty * contactResidual +
      robinRate * interface.getWallTangent(d, w) +
      interface.getWallResidual(w, interfaceVelocity) +
      DirichletBC(d, zero).on(clampedFaces);
    if (cfg.solidViscosity > 0.0)
    {
      wall += viscosityRate * Integral(Jacobian(d), Jacobian(w));
      wall += cfg.solidViscosity * Integral(Jacobian(wallVelocity), Jacobian(w));
    }
    WallStep wallStep(wall, dState, dOld, dIter, [&](const DisplacementField& state) {
      if (isSecondOrder)
        backward.update(state);
      else
        newmark.update(state);
    });

    // ---- Pieces of a coupling iteration ----
    const auto solveWall = [&] {
      wallStep.solve();
      return wallStep.accept();
    };
    Copos::Coupling::AcceleratedInterface accelerated(
      interfaceTraction, receivedVelocity, BoundaryFluid::FSI, robinAlpha);
    const auto moveMesh = [&] {
      lift.move(dt);
      if (isSecondOrder)
        history.setMotion();
    };
    const auto updateTraction = [&] {
      if (isSecondOrder)
      {
        accelerated.advance(
          interface.getNewTraction(slip), uCur, interfaceTraction, receivedVelocity);
      }
      else
        interface.updateTraction(slip);
    };
    const Copos::Flow::FlowIterations flowIterations{.updatesProjections = true};
    bool isFirstSolve = true; // of the blood in the step
    const auto solveBlood = [&] {
      if (iteratesConvection && !isFirstSolve)
        Copos::Flow::takeIterate(flowIterations, history, subscales, uCur, pCur);
      isFirstSolve = false;
      subscales.setTransport(advecting, meshVelocity);
      flow.assemble().setFieldSplits();
      if (!blood.solve())
        Copos::Run::checkConverged(flowSolver.getHandle());
    };

    // ---- Output ----
    DisplacementField fluidTraction(dfh);
    IO::XDMF fluidFile(output + "fluid");
    fluidFile.setMesh(meshFluid)
      .add("FluidVelocity", uCur)
      .add("FluidPressure", pCur)
      .add("ALEMeshVelocity", lift.getVelocity())
      .add("FluidTraction", fluidTraction)
      .add("ALEDisp", lift.getDisplacement());
    IO::XDMF solidFile(output + "solid");
    solidFile.setMesh(meshSolid)
      .add("Displacement", dState)
      .add("SolidVelocity", wallVelocity);
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    // The files keep the mesh of the first output, which is the reference one.
    writeFields(0.0);

    ArteryTable table(
      output + ".csv", BoundaryFluid::Outlets, "p_out_", ",e_interface,coupling_rel");

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      WallSupport support{.interface = BoundarySolid::FSI, .clamped = clampedFaces};
      if (!cfg.subtractHeartHandoffOffset)
      {
        // The contact is then measured from the position at rest, where the heart is
        // before the first step, so it holds the wall already.
        support.contact = contactFaces;
        support.contactStiffness = cfg.heartDisplacementPenalty;
      }
      prestressWall(law, pressure, cfg.start, support, dState);
      Alert::Info() << "Wall in equilibrium under " << pressure << " Pa" << Alert::Raise;
      dOld = dState;
      dIter = dState;
      if (cfg.subtractHeartHandoffOffset)
        dHandoff = dState;
      lift.start();
      Copos::Flow::setPressureTraction(
        interfaceTraction, pressure, normalFluid, RealFunction(1.0), BoundaryFluid::FSI);
    }

    backward.rest(dState, dt);
    VelocityField oldTraction(interfaceTraction); // at the start of the step before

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
      for (const auto& [outlet, tubes] : outlets)
      {
        facePressure[outlet] = load * cfg.getOutletPressure(heart.par, tubes.pout);
        faceResistance[outlet] = cfg.outletResistanceScale * cfg.pressureDropScale *
          tubes.getResistance(cfg.viscosity, outletFlow[outlet]) * outletArea[outlet];
      }

      if (isSecondOrder)
      {
        history.beginStep(dt);
        if (extrapolatesProjections)
          subscales.beginStep(history.getScheme(), ProjectionStart::Extrapolated);
        isFirstSolve = true;
        backward.beginStep(dt);
        wallStep.begin(backward.getDisplacementPredictor());
        const VelocityField lastTraction(interfaceTraction);
        interfaceTraction *= 2;
        interfaceTraction -= oldTraction;
        oldTraction = lastTraction;
        receivedVelocity = advecting;
        accelerated.beginStep(interfaceTraction, receivedVelocity);
      }
      else
      {
        newmark.predict(dOld);
        wallStep.begin(newmark.getDisplacementPredictor());
      }
      const auto report =
        coupling.advance(solveWall, moveMesh, updateTraction, solveBlood);

      const auto flux = Dot(uCur, normalFluid);
      const Real inflow = boundary.integrate(flux, BoundaryFluid::Inlet);
      Real outflow = 0.0;
      for (auto& [outlet, tubes] : outlets)
      {
        outletFlow[outlet] = boundary.integrate(flux, outlet);
        outflow += outletFlow[outlet];
        tubes.advance(
          cfg.viscosity, heart.pv, model.getHistory().nm1.pv, outletFlow[outlet], dt);
      }
      // Power that the blood gives and the wall does not receive: their velocities differ.
      const Real slipPower =
        boundary.integrate(Dot(interfaceTraction, slip), BoundaryFluid::FSI);

      Copos::Run::warnUnreadOptions();
      printStep(step, cfg.nsteps, pCur, inflow + outflow, report,
        std::format("power of the slip {:g} W, displacement of the heart {:g} m, ",
          slipPower, heartMotion));

      subscales.advance(advecting, uCur, pCur, meshVelocity);
      if (isSecondOrder)
      {
        history.advance(uCur);
        backward.advance(dState);
      }
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0)
        writeFields(heart.t);

      table.write(heart, inflow, outflow, outletFlow,
        [&](Attribute outlet) { return outlets.at(outlet).pout; },
        {slipPower, report.change});
    }
    return EXIT_SUCCESS;
  });
}

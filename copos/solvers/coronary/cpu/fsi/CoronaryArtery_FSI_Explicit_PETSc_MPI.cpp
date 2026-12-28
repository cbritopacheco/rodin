/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_PETSc_MPI.cpp
 * @brief Blood and wall of a coronary tree, solved one after the other, with distributed
 *        meshes. P2/P1 blood, P1 wall.
 *
 * `CoronaryArtery_FSI_Explicit_PETSc_Seq` is the complete program and the one to use.
 * This one has the same scheme with these differences:
 *
 * - The matrices and the fields are distributed, but the transfer between the meshes is
 *   not. The program stops with more than one process.
 * - The wall is neo-Hookean and has no contact with the heart.
 * - The flow has no stabilization of the convection and of the divergence.
 * - Some coupling iterations per step, with the relaxation of Aitken. The theta coupling
 *   does not relax: its traction is that of the velocity the wall has just had.
 * - The wall starts without load, unless a prestress is asked.
 *
 * Labels of the blood: 2 interface, 4 inlet, 7 to 10, 14 and 15 outlets. Labels of the
 * wall: 2 interface, 17 inlet, 18 to 22 and 31 outlets. The faces of the interface that
 * touch an end get the label 99 and do not move.
 */

#include <boost/mpi.hpp>

#include "ExplicitArtery.h"

#include "Copos/Coronary/Windkessel.h"
#include "Copos/Run/DistributedMesh.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;

namespace
{
  /// @brief Parameters of this program, in SI units.
  struct Config : ExplicitArtery
  {
    /// @brief Sets the values that ExplicitArtery.h has different.
    Config()
    {
      pressureDropScale = 0.5;
    }

    Real pressurePenalty = 1.0e-12;

    /// Tubes after each outlet: proximal radius and length, distal radius and length (m).
    std::map<Attribute, Windkessel> outlets{
      {7, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
    };

    Real solidYoungModulus = 2.0e6;
    Real solidPoissonRatio = 0.4;

    /// Part of the change that the first iteration of the run keeps. Each step after it
    /// starts with the last value of Aitken.
    Real couplingRelaxation = 0.5;

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      ExplicitArtery::readOptions();
      Copos::Run::readOption("-coronary_coupling_relaxation", couplingRelaxation);
    }
  };
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();
    Copos::Run::setFactorizedSolver("coronary_fluid_");

    const boost::mpi::environment env(argc, argv);
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(env, world);

    Config cfg;
    cfg.readOptions();
    std::filesystem::create_directories(cfg.resultsDir);
    const std::string output = cfg.resultsDir + "/CoronaryArtery_FSI_Explicit";

    const Ventricle::Input modelInput = makeVentricleInput(
      Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    using BoundarySolid = BoundaryUniformSolid;
    DistributedMesh meshFluid =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        tagRing(mesh, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet,
          BoundaryFluid::Outlets);
      });
    DistributedMesh meshSolid =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        tagRing(mesh, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet,
          BoundarySolid::Outlets);
      });
    const std::size_t dim = meshFluid.getSpaceDimension();
    const auto outletFaces = joinLabels(BoundaryFluid::Outlets);
    const auto openFaces = joinLabels(BoundaryFluid::Outlets, {BoundaryFluid::Inlet});
    const auto fixedFluidFaces =
      joinLabels(BoundaryFluid::Outlets, {BoundaryFluid::Inlet, BoundaryFluid::FSIRing});
    const auto clampedFaces =
      joinLabels(BoundarySolid::Outlets, {BoundarySolid::Inlet, BoundarySolid::FSIRing});
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"ends of the wall", clampedFaces}});

    // ---- Spaces and fields ----
    H1 uh(std::integral_constant<size_t, 2>{}, meshFluid, dim);
    H1 ph(std::integral_constant<size_t, 1>{}, meshFluid);
    H1 dfh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    H1 dh(std::integral_constant<size_t, 1>{}, meshSolid, dim);
    using VelocityField = PETSc::Variational::GridFunction<decltype(uh)>;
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
    DisplacementField dIter(dh); // displacement of the last coupling iteration, relaxed

    Copos::Flow::BoundaryFunctional boundary(ph);

    // ---- Outlets ----
    std::map<Attribute, Windkessel>& outlets = cfg.outlets;
    std::map<Attribute, Real> outletArea, outletFlow;
    for (const Attribute outlet : BoundaryFluid::Outlets)
    {
      outletArea[outlet] = boundary.measure(outlet);
      outletFlow[outlet] = 0.0;
    }

    // Data of the open faces, by label. The pressure of an outlet has the flow of the
    // last step. The resistance of its proximal tube, times the area, corrects it with
    // the new flow.
    std::map<Attribute, Real> facePressure, faceResistance;

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real lambda = cfg.solidYoungModulus * cfg.solidPoissonRatio /
      ((1.0 + cfg.solidPoissonRatio) * (1.0 - 2.0 * cfg.solidPoissonRatio));
    const Real mu = cfg.solidYoungModulus / (2.0 * (1.0 + cfg.solidPoissonRatio));
    const Solid::NeoHookean law(lambda, mu);
    Newmark newmark(dState, dt, cfg.newmark);

    const Copos::Coupling::ExplicitCoupling coupling(
      cfg.coupling, std::sqrt(cfg.solidDensity * cfg.solidYoungModulus));
    coupling.print();
    const Real robinAlpha = coupling.getCoefficient();
    TwinInterface interface(
      uCur, BoundaryFluid::FSI, dIter, BoundarySolid::FSI, robinAlpha);
    const auto& interfaceTraction = interface.getTraction();

    // ---- Mesh of the blood ----
    MeshLift lift(meshFluid, dfh, interface.getWallDisplacement(), BoundaryFluid::FSI,
      fixedFluidFaces, 0.0);
    const auto& meshVelocity = lift.getVelocity();

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);
    const auto backflow =
      0.5 * cfg.fluidDensity * Copos::Flow::entering(transport, normalFluid);
    const auto normalVelocity = Dot(u, normalFluid) * normalFluid;

    const auto viscosity = [&](Real squaredShear) {
      return Copos::Flow::getCarreauYasuda(cfg.viscosity, squaredShear).value;
    };
    const GalerkinStep galerkinStep(uOld, meshVelocity, cfg.fluidDensity, dt, viscosity);

    // Resistance of the outlets on the change of the flow.
    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(uOld, normalFluid) * normalFluid, v));
    outletReaction.over(outletFaces).setOrder(4);
    outletLoad.over(outletFaces).setOrder(4);

    // The last integrals are the Robin condition of the interface, see TwinInterface.h:
    // sigma n + alpha u = alpha w - lambda, with the velocity w of the mesh.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(galerkinStep, u, v) -
      FlowLinearIntegrator(galerkinStep, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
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
    Solver::KSP flowSolver(flow);
    flowSolver.setPrefix("coronary_fluid_");
    Copos::Run::ReusedFactors blood(flowSolver);

    // ---- Equations of the wall ----
    // On the interface the velocity of the wall is the one that moves the mesh of the
    // blood, (d - d^n) / dt, and not the one of Newmark.
    Problem wall(d, w);
    wall = cfg.solidDensity / (cfg.newmark.beta * dt * dt) * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidDensity * Integral(newmark.getAcceleration(), w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      robinAlpha / dt * interface.getWallTangent(d, w) +
      interface.getWallResidual(w, (dState - dOld) / dt) +
      DirichletBC(d, zero).on(clampedFaces);
    WallStep wallStep(wall, dState, dOld, dIter,
      [&](const DisplacementField& state) { newmark.update(state); });

    // ---- Pieces of a coupling iteration ----
    const auto moveMesh = [&] { lift.move(dt); };
    const auto updateTraction = [&] { interface.updateTraction(uCur - meshVelocity); };
    const auto solveBlood = [&] {
      flow.assemble().setFieldSplits();
      if (!blood.solve())
        Copos::Run::checkConverged(flowSolver.getHandle());
    };

    // ---- Output ----
    DisplacementField fluidTraction(dfh);
    IO::XDMF fluidFile(world, output + "fluid");
    fluidFile.setMesh(meshFluid)
      .add("FluidVelocity", uCur)
      .add("FluidPressure", pCur)
      .add("ALEMeshVelocity", lift.getVelocity())
      .add("FluidTraction", fluidTraction)
      .add("ALEDisp", lift.getDisplacement());
    IO::XDMF solidFile(world, output + "solid");
    solidFile.setMesh(meshSolid)
      .add("Displacement", dState)
      .add("SolidVelocity", newmark.getVelocity());
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    // The files keep the mesh of the first output, which is the reference one.
    writeFields(0.0);

    ArteryTable table(output + ".csv", BoundaryFluid::Outlets, "p_out_");

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      prestressWall(law, pressure, cfg.start,
        {.interface = BoundarySolid::FSI, .clamped = clampedFaces}, dState);
      Alert::Info() << "Wall in equilibrium under " << pressure << " Pa" << Alert::Raise;
      dOld = dState;
      dIter = dState;
      lift.start();
      Copos::Flow::setPressureTraction(interface.getTraction(), pressure, normalFluid,
        RealFunction(1.0), BoundaryFluid::FSI);
    }

    // ---- Time steps ----
    // Part of the last change that an iteration keeps. Aitken corrects it from the second
    // one of each step. One iteration alone and theta keep the whole change.
    constexpr Real SmallestRelaxation = 0.05;
    const bool relaxes = cfg.coupling.iterations > 1 && !coupling.updatesBeforeFluid();
    Real relaxation =
      relaxes ? std::clamp(cfg.couplingRelaxation, SmallestRelaxation, 1.0) : 1.0;
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      advance(model, dt);
      const auto& heart = model.getState();
      const Real load = cfg.start.getFactor(step);
      facePressure[BoundaryFluid::Inlet] = load * heart.par;
      for (const auto& [outlet, tubes] : outlets)
      {
        facePressure[outlet] =
          load * (heart.par - cfg.pressureDropScale * (heart.par - tubes.pout));
        faceResistance[outlet] = cfg.pressureDropScale *
          tubes.getResistance(cfg.viscosity, outletFlow[outlet]) * outletArea[outlet];
      }

      newmark.predict(dOld);
      wallStep.begin(newmark.getDisplacementPredictor());
      DisplacementField difference(dh), previous(dh);
      bool hasPrevious = false;
      const auto solveWall = [&] {
        wallStep.solve();
        difference = dState;
        difference -= dIter;
        const Real size = dState.norm();
        const Real change = size > 0.0 ? difference.norm() / size : 0.0;
        if (relaxes && hasPrevious)
        {
          // Relaxation that cancels the difference if it changes linearly (Aitken).
          auto jump = difference;
          jump -= previous;
          PetscScalar product = 0.0, square = 0.0;
          Copos::Run::checkPETSc(VecDot(previous.getData(), jump.getData(), &product));
          Copos::Run::checkPETSc(VecDot(jump.getData(), jump.getData(), &square));
          if (square > 0.0)
          {
            relaxation =
              std::clamp(-relaxation * product / square, SmallestRelaxation, 1.0);
          }
        }
        previous = difference;
        hasPrevious = true;
        difference *= relaxation;
        dIter += difference;
        return change;
      };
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

      Copos::Run::warnUnreadOptions();
      printStep(step, cfg.nsteps, pCur, inflow + outflow, report);

      // The mesh and the blood follow the relaxed displacement.
      dState = dIter;
      newmark.update(dState);
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0)
        writeFields(heart.t);

      table.write(heart, inflow, outflow, outletFlow,
        [&](Attribute outlet) { return outlets.at(outlet).pout; });
    }
    return EXIT_SUCCESS;
  });
}

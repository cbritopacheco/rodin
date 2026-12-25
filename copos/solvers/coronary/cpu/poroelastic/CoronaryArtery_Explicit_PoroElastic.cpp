/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Explicit_PoroElastic.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        staggered coupling, on one process.
 *
 * The model is the one of CoronaryArtery_Explicit_PoroElastic_MPI.cpp, whose header
 * gives the equations. The differences are:
 *   - each linear system but the masses is solved with MUMPS;
 *   - the Robin iterations are plain, without IQN-ILS, and end when the displacement
 *     of the wall changes less than -coronary_coupling_tolerance. The last column of
 *     the CSV, coupling_change, is this relative change;
 *   - the fields are written in each step.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <petscsys.h>
#include <petscvec.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Harmonic.h"
#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/GradedYeoh.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Math;
using namespace Rodin::Solver;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;
using Copos::Run::readOption;

namespace
{
  using MeshType = LocalMesh;

  /// @brief Parameters of the coupling.
  struct Config : PoroelasticArtery
  {
    size_t couplingIterations = 1;
    Real couplingTolerance = 1.0e-6;

    // Parameter of the Robin coupling, or its factor when it is zero.
    Real robinAlpha = 0.0;
    Real robinGamma = 1.0;
  };

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  static void readOptions(Config& cfg)
  {
    Copos::Coronary::readOptions(cfg);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance, 0.0);
    readOption("-coronary_robin_alpha", cfg.robinAlpha);
    readOption("-coronary_robin_gamma", cfg.robinGamma);
  }
} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system but the masses.
    Copos::Run::setDirectSolver();
    Copos::Run::requireOneProcess();

    Config cfg;
    readOptions(cfg);

    const Scenario scenario = Scenario::make(cfg.scenario);
    cfg.viscosity = scenario.blood();
    if (cfg.resultsDir.empty())
      cfg.resultsDir = "results_poroelastic_" + scenario.name;
    const std::string xdmfBasename =
      cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic";
    const std::string csvPath =
      cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic.csv";
    std::filesystem::create_directories(cfg.resultsDir);
    printScenario(scenario, cfg.resultsDir);

    // The resolved tree feeds the muscle of the ventricle and takes its blood from the
    // aorta, with the flows of the step before.
    CoupledVentricle ventricle(scenario, cfg.lumpedSupplyConductance);
    const PerfusionPressures start = ventricle.warmUp(cfg, scenario.bloodViscosity);
    Alert::Info() << "[0D] warm-up: " << cfg.zeroDWarmupCycles << " cycle(s), "
                  << "p_ar=" << start.arterial << " Pa  p~=" << start.tissue
                  << " Pa  phi=" << ventricle.getState().phi
                  << "  y=" << ventricle.getState().y << " m" << Alert::Raise;

    const PerfusionPressures rest = getRestingPressures(cfg, start, true);
    const Real dt = cfg.dt;

    MeshType meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    requireBoundary<BoundaryFluid>(meshFluid);
    const size_t dimFluid = meshFluid.getSpaceDimension();

    MeshType meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    requireBoundary<BoundarySolid>(meshSolid);
    const size_t dimSolid = meshSolid.getSpaceDimension();

    const size_t dim = dimFluid;

    // Ring band only around the inlet; the outlet ends are held by the
    // viscoelastic tethering springs.
    const std::size_t fluidRingFaces = tagRing(
      meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
    const std::size_t solidRingFaces = tagRing(
      meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
    std::cout << "FSI ring band: fluid=" << fluidRingFaces
              << " face(s), solid=" << solidRingFaces << " face(s)\n";

    // Pairs of vertices through which the fields go from one mesh to the other.
    const auto interfaceVertices =
      matchVertices(meshFluid, {BoundaryFluid::FSI, BoundaryFluid::FSIRing}, meshSolid,
        {BoundarySolid::FSI, BoundarySolid::FSIRing});
    std::cout << "FSI interface: " << interfaceVertices.size() << " vertex pair(s)\n";

    // Reference measure of the fluid FSI faces; J_G = |face| / |face_0|.
    std::vector<Real> fluidFaceReferenceMeasure(meshFluid.getFaceCount(), 0.0);
    std::vector<Real> fluidFaceInverseStretch(meshFluid.getFaceCount(), 1.0);
    for (auto it = meshFluid.getBoundary(); it; ++it)
      if (it->getAttribute() == BoundaryFluid::FSI)
        fluidFaceReferenceMeasure[it->getIndex()] = it->getMeasure();
    auto updateInterfaceStretch = [&]() {
      for (auto it = meshFluid.getBoundary(); it; ++it)
      {
        const Index f = it->getIndex();
        if (it->getAttribute() == BoundaryFluid::FSI && it->getMeasure() > 0.0)
          fluidFaceInverseStretch[f] = fluidFaceReferenceMeasure[f] / it->getMeasure();
      }
    };

    using VelocityFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using PressureFES = H1<1, Real, MeshType>;
    using DisplacementFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using LaplacianFES = H1<1, Real, MeshType>;

    VelocityFES uh(std::integral_constant<size_t, 1>{}, meshFluid, dimFluid);
    PressureFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    DisplacementFES dh(std::integral_constant<size_t, 1>{}, meshSolid, dimSolid);
    LaplacianFES lh(std::integral_constant<size_t, 1>{}, meshSolid);

    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);

    PETSc::Variational::TrialFunction d(dh);
    PETSc::Variational::TestFunction w(dh);

    u.setName("u");
    p.setName("p");
    d.setName("disp");

    PETSc::Variational::GridFunction uOld(uh);
    PETSc::Variational::GridFunction pOld(ph);

    PETSc::Variational::GridFunction dState(dh);
    PETSc::Variational::GridFunction dOld(dh);
    PETSc::Variational::GridFunction dIter(dh);
    PETSc::Variational::GridFunction etaState(dh);
    // Prestressed displacement at the hand-off: reference of the attachment
    // target when the hand-off offset is subtracted.
    PETSc::Variational::GridFunction dHandoff(dh);

    // tractionTransfer: Robin traction T per reference area.
    // wallDisplacementFluid: solid displacement on the fluid interface nodes.
    // robinDataSolid: solid Robin datum T + alpha u_f on the solid nodes.
    PETSc::Variational::GridFunction tractionTransfer(uh);
    PETSc::Variational::GridFunction wallDisplacementFluid(uh);
    PETSc::Variational::GridFunction robinDataSolid(dh);

    PETSc::Variational::GridFunction contactWeight(lh);
    PETSc::Variational::GridFunction xi(lh);

    const VectorFunction zero(0.0, 0.0, 0.0);

    uOld.setName("FluidVelocity");
    pOld.setName("FluidPressure");
    dState.setName("Displacement");
    tractionTransfer.setName("InterfaceTraction");

    Newmark newmark(dState, dt, cfg.newmarkBeta, cfg.newmarkGamma);
    newmark.getVelocity().setName("SolidVelocity");
    const auto& dPred = newmark.getDisplacementPredictor();
    const auto& vPred = newmark.getVelocityPredictor();

    // The blood mesh follows the wall. Its outlets are free, so they follow the ends.
    MeshLift lift(meshFluid, uh, wallDisplacementFluid, BoundaryFluid::FSI,
      {BoundaryFluid::Inlet, BoundaryFluid::FSIRing}, cfg.aleStiffPower);
    const auto& meshVelocity = lift.getVelocity();
    lift.getVelocity().setName("ALEMeshVelocity");
    lift.getDisplacement().setName("ALEDisp");

    // Stress on the wall for the output. Nothing else uses it.
    WallStress wallStress(
      uOld, pOld, cfg.viscosity, BoundaryFluid::FSI, "coronary_mass_");

    IO::XDMF xdmf_fluid(xdmfBasename + "fluid");
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", wallStress.getTraction());
    xdmf_fluid.add("InterfaceTraction", tractionTransfer);
    xdmf_fluid.add("ALEDisp", lift.getDisplacement());
    xdmf_fluid.add("shearStress", wallStress.getShear());
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(xdmfBasename + "solid");
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", newmark.getVelocity());
    xdmf_solid.write(0.0).flush();

    IO::XDMF xdmf_laplacian(xdmfBasename + "laplacian");
    xdmf_laplacian.setMesh(meshSolid);
    xdmf_laplacian.add("laplacian", contactWeight);

    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    csv.open(csvPath);
    writeColumns(csv);
    csv << ",e_interface,slip_rms,q_interface_slip,coupling_change\n";

    Copos::Flow::BoundaryFunctional boundary(ph);

    // The areas of the outlets calibrate the vessels after them.
    std::map<Attribute, TissueOutlet> outlets;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outlets[outlet].area = boundary.measure(outlet);
    const TubeViscosity tubeViscosity(cfg.viscosity);
    calibrateOutlets(cfg, tubeViscosity, rest, start, true, outlets);

    // Data of the open faces, by label: the pressure, and the resistance of the
    // arterioles times the area, which acts on the new velocity.
    std::map<Attribute, Real> facePressure, faceResistance;

    const Real betaN = cfg.newmarkBeta;
    const Real gammaN = cfg.newmarkGamma;
    const Real solidMass = cfg.solidDensity / (betaN * dt * dt);
    const Real solidVelocityCoeff = gammaN / (betaN * dt);

    const Real robinAlpha =
      cfg.robinAlpha > 0.0 ? cfg.robinAlpha : cfg.robinGamma * cfg.getWallImpedance();
    Alert::Info() << "Robin parameter: " << robinAlpha << " Pa s/m" << Alert::Raise;
    // BDF1 interface rate v_G = (d - d^n)/dt on both sides of the Robin pair.
    const Real robinRateCoeff = robinAlpha / dt;

    const auto& cy = cfg.viscosity;
    const Real gammaReg = cy.gammaRegularization;

    const auto normalFluid = BoundaryNormal(meshFluid);

    // The factor of each layer multiplies the whole energy, so the tangent is exact.
    const auto wallGrade = [&](const Point& pt) { return cfg.layers(xi.getValue(pt)); };

    Rodin::Examples::Heart::GradedYeoh law(cfg.wallLaw, wallGrade);
    Solid::InternalVirtualWorkTangent solidTangent(law, d, w, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, w, dState);

    PETSc::Variational::GridFunction uCur(uh);
    PETSc::Variational::GridFunction pCur(ph);

    // Inverse interface stretch 1/J_G of the current fluid FSI face: Robin
    // data per reference area are integrated on the moving wall.
    RealFunction inverseStretchFn = [&](const Point& pp) -> Real {
      const Index f = pp.getPolytope().getIndex();
      return (f < fluidFaceInverseStretch.size()) ? fluidFaceInverseStretch[f] : 1.0;
    };

    // Node-by-node transfers on the conforming interface.
    std::vector<std::array<std::pair<Index, Index>, 3>> interfaceDofs;
    interfaceDofs.reserve(interfaceVertices.size());
    for (const auto& [vf, vs] : interfaceVertices)
    {
      std::array<std::pair<Index, Index>, 3> row;
      for (Index c = 0; c < 3; ++c)
        row[c] = {uh.getGlobalIndex({0, vf}, c), dh.getGlobalIndex({0, vs}, c)};
      interfaceDofs.push_back(row);
    }
    auto releaseAccess = [](auto& gf) {
      std::as_const(gf).flush();
      gf.flush();
    };
    // Variational fluid reaction T <- T + alpha (u_f - v_G) and solid datum
    // g = T + alpha u_f.  On the interface nodes v_G is the ALE mesh velocity.
    auto updateInterfaceTraction = [&]() {
      for (const auto& row : interfaceDofs)
        for (const auto& [f, sd] : row)
        {
          const Real uf = std::as_const(uCur)[f];
          const Real vg = std::as_const(meshVelocity)[f];
          Real& T = tractionTransfer[f];
          T += robinAlpha * (uf - vg);
          robinDataSolid[sd] = T + robinAlpha * uf;
        }
      releaseAccess(uCur);
      releaseAccess(meshVelocity);
      releaseAccess(tractionTransfer);
      releaseAccess(robinDataSolid);
    };
    auto updateSolidRobinData = [&]() {
      for (const auto& row : interfaceDofs)
        for (const auto& [f, sd] : row)
          robinDataSolid[sd] =
            std::as_const(tractionTransfer)[f] + robinAlpha * std::as_const(uCur)[f];
      releaseAccess(uCur);
      releaseAccess(tractionTransfer);
      releaseAccess(robinDataSolid);
    };

    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);

    const auto duNormal = Dot(u, normalFluid) * normalFluid;
    const auto duTangential = u - duNormal;

    const auto entering = Copos::Flow::entering(transport, normalFluid);
    const auto damping = 0.5 * cfg.fluidDensity * entering;

    SplitSubscalesParameters flowParameters;
    flowParameters.density = cfg.fluidDensity;
    flowParameters.timeStep = dt;
    flowParameters.convectionScale = cfg.vmsScale;
    flowParameters.divergenceScale = cfg.gradDivScale;
    flowParameters.pressureScale = cfg.pgpScale;
    // Carreau-Yasuda law of the squared shear rate.
    flowParameters.viscosity = [&](Real squaredShear) -> Real {
      return cy(std::sqrt(gammaReg * gammaReg + squaredShear));
    };
    SplitSubscales<decltype(uOld), decltype(pOld), decltype(uOld)> subscales(
      flowParameters, ph, uh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);

    // Robin-Robin (fluid side): J_G sigma_f n + alpha u = alpha v_G - T,
    // integrated on the current wall with dS_0 = dS / J_G, and the interface
    // convective stabilization -(rho/2)((u^n - w).n)(u.v). The degree of 1/J_G
    // is unknown: one order on both sides makes them cancel at u = v_G.
    const auto interfaceCoefficient = robinAlpha * inverseStretchFn -
      0.5 * cfg.fluidDensity * Dot(transport, normalFluid);
    auto interfaceReaction = BoundaryIntegral(interfaceCoefficient * Dot(u, v));
    auto interfaceLoad = BoundaryIntegral(
      inverseStretchFn * (robinAlpha * meshVelocity - tractionTransfer), v);
    interfaceReaction.over(BoundaryFluid::FSI).setOrder(3);
    interfaceLoad.over(BoundaryFluid::FSI).setOrder(3);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    FlatSet<Attribute> openFaces(outletFaces);
    openFaces.insert(BoundaryFluid::Inlet);
    const FlatSet<Attribute> solidOutletFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());

    // The arterioles resist the blood that crosses the outlet, which moves with the wall.
    auto outletReaction = BoundaryIntegral(byLabel(faceResistance) * Dot(duNormal, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(meshVelocity, normalFluid) * normalFluid, v);
    outletReaction.over(outletFaces).setOrder(2);
    outletLoad.over(outletFaces).setOrder(2);

    // Inertia, convection, viscosity and velocity stabilization live in one pair
    // of cell integrators; see OseenStep.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) +
      BoundaryIntegral(damping * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      outletReaction - outletLoad +
      cfg.inletImpedance * BoundaryIntegral(Dot(duNormal, v)).over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(duTangential, v)).over(BoundaryFluid::Inlet) +
      interfaceReaction - interfaceLoad + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    addPressureStabilization(flow, subscales, p, q);

    const auto copyWallDisplacement = [&]() {
      for (const auto& row : interfaceDofs)
        for (const auto& [f, sd] : row)
          wallDisplacementFluid[f] = std::as_const(dIter)[sd];
      releaseAccess(dIter);
      releaseAccess(wallDisplacementFluid);
    };

    // The contact patch follows the ventricle: d.n = -heartMotion * contactWeight, weakly.
    const auto normalSolid = BoundaryNormal(meshSolid);
    Real heartMotion = 0.0;
    Real heartStart = 0.0;
    auto heartTarget = RealFunction([&](const Point&) { return -heartMotion; });
    const Real heartK = cfg.heartDisplacementPenalty;

    const Real solidViscImpl = cfg.solidViscosity * solidVelocityCoeff;

    const Real a = cfg.aViscCondition;
    const Real b = cfg.bViscCondition;
    const Real aVel = b * gammaN / (betaN * dt);

    Problem solid(d, w);
    solid = solidMass * Integral(d, w) + solidTangent + solidMass * Integral(dState, w) -
      solidMass * Integral(dPred, w) +
      solidInternal
      // Kelvin-Voigt damping with the Newmark velocity vPred + rVC (dState - dPred).
      + solidViscImpl * Integral(Jacobian(d), Jacobian(w)) +
      solidViscImpl * Integral(Jacobian(dState), Jacobian(w)) -
      solidViscImpl * Integral(Jacobian(dPred), Jacobian(w)) +
      cfg.solidViscosity * Integral(Jacobian(vPred), Jacobian(w)) +
      DirichletBC(d, zero).on(BoundarySolid::Inlet) +
      DirichletBC(d, zero).on(BoundarySolid::FSIRing) +
      a * BoundaryIntegral(d, w).over(solidOutletFaces) +
      aVel * BoundaryIntegral(d, w).over(solidOutletFaces) +
      a * BoundaryIntegral(dState, w).over(solidOutletFaces) +
      aVel * BoundaryIntegral(dState, w).over(solidOutletFaces) -
      aVel * BoundaryIntegral(dPred, w).over(solidOutletFaces) +
      b * BoundaryIntegral(vPred, w).over(solidOutletFaces) +
      heartK *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0]) +
      heartK *
        BoundaryIntegral(Dot(dState, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0]) -
      heartK *
        BoundaryIntegral(Dot(dHandoff, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0]) -
      heartK *
        BoundaryIntegral(heartTarget * contactWeight, Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0])
      // Robin-Robin (solid side): P n_s + alpha v_G = alpha u_f + T, with the
      // BDF1 interface rate v_G = (d - d^n)/dt.
      + robinRateCoeff * BoundaryIntegral(Dot(d, w)).over(BoundarySolid::FSI) +
      robinRateCoeff * BoundaryIntegral(dState, w).over(BoundarySolid::FSI) -
      robinRateCoeff * BoundaryIntegral(dOld, w).over(BoundarySolid::FSI) -
      BoundaryIntegral(robinDataSolid, w).over(BoundarySolid::FSI);

    solid.assemble();
    Solver::KSP kspSolid(solid);
    Solver::SNES snes(kspSolid);
    snes.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    snes.setStateUpdate([&](const PETSc::Math::Vector& state) {
      etaState.setData(state, 0);
      dState = dOld;
      dState += etaState;
    });

    // The prestress reads the coordinate across the wall in every quadrature point.
    setHarmonic(contactWeight, ContactWeights, "");
    setHarmonic(xi, TransmuralCoordinates, "");
    Alert::Info() << "  [grade] transmural xi solved; multipliers"
                  << "  intima=" << cfg.layers.intima << "  media=" << cfg.layers.media
                  << "  adventitia=" << cfg.layers.adventitia
                  << "  (transition half-width " << cfg.layers.halfWidth << ")"
                  << Alert::Raise;

    xdmf_laplacian.add("xi", xi);
    xdmf_laplacian.write().flush();
    xdmf_laplacian.close();

    Real handoffPressure = 0.0;
    if (cfg.load.prestressSteps > 0)
    {
      // The first steps take the pressure from here to the one of the ventricle.
      handoffPressure = cfg.load.prestressFraction * start.arterial;
      const std::size_t increments =
        prestressWall(law, handoffPressure, cfg.load, cfg.getWallSupport(), dState);
      Alert::Info() << "Wall in equilibrium under " << handoffPressure << " Pa after "
                    << increments << " increments" << Alert::Raise;
      dOld.setData(dState.getData());
      dIter.setData(dState.getData());
      // Attachment target -contactWeight (y - y_0) about the preloaded wall: without it
      // the penalty would pull the preloaded contact patch back to d.n = 0.
      if (cfg.subtractHeartHandoffOffset)
        dHandoff.setData(dState.getData());
      copyWallDisplacement();
      lift.start();
      updateInterfaceStretch();

      // Seed the fluid pressure at p0 and the Robin traction with the
      // follower load of the prestress, so the wall is balanced at hand-off.
      pOld = handoffPressure;
      pCur = handoffPressure;
      Copos::Flow::setPressureTraction(tractionTransfer, handoffPressure, normalFluid,
        inverseStretchFn, BoundaryFluid::FSI);
      updateSolidRobinData();
    }

    // Closed-loop hand-off: until the first 3D fluxes exist, the 0D model
    // keeps receiving the calibrated resting flows.
    ventricle.setFlows(cfg.lcaTargetFlow, outlets);

    // ==================================================================
    // Time loop.  Step n -> n+1:
    //   (1) 0D poroelastic LV advanced with the lagged 3D fluxes;
    //   (2) p_in = p_ar^{n+1}, p_out,i = p_tm,i^n + p_f^{n+1};
    //   (3) coupling iterates: solid SNES -> ALE lift -> fluid Oseen;
    //   (4) fluxes, gradient recovery, WSS, outlet compartments with p_f^{n+1},
    //       lagged fluxes for the next 0D step, commit.
    // ==================================================================
    for (size_t step = 1; step <= cfg.nsteps; ++step)
    {
      ventricle.advance(dt);
      const auto& s = ventricle.getState();
      // Attachment target -contactWeight y (eq. 53): mid-surface displacement by default.
      const Real yHeart = cfg.heartEpicardialDisplacement ? s.yEpi : s.y;

      if (step == 1 && cfg.subtractHeartHandoffOffset)
        heartStart = yHeart;
      heartMotion = cfg.heartDisplacementScale * (yHeart - heartStart);

      // Boundary pressures ramped from the uniform hand-off pressure of the
      // preloaded lumen to their operating values (inlet and outlets alike),
      // so the first steps see no pressure jump against the seeded state.
      const Real ramp = cfg.load.getRamp(step);
      const auto ramped = [&](Real target) {
        return handoffPressure + ramp * (target - handoffPressure);
      };

      facePressure[BoundaryFluid::Inlet] = ramped(s.par);
      for (const auto& [label, outlet] : outlets)
      {
        facePressure[label] = ramped(outlet.ptm + s.pf);
        faceResistance[label] =
          cfg.outletResistanceScale * outlet.Ra * outlet.phiA * boundary.measure(label);
      }

      newmark.predict(dOld);
      dIter = dPred;

      Alert::Info() << "Coronary explicit ALE FSI step " << step << " / " << cfg.nsteps
                    << "  (coupling iterations: " << cfg.couplingIterations << ")"
                    << Alert::Raise;
      printState(ventricle, heartMotion);

      Real lastRel = 0.0;
      size_t couplesDone = 0;

      for (size_t couple = 1; couple <= cfg.couplingIterations; ++couple)
      {
        snes.solve();
        if (!snes.converged())
        {
          throw std::runtime_error("The wall did not converge in step " +
            std::to_string(step) + ", coupling iteration " + std::to_string(couple) +
            ".");
        }

        auto delta = dState;
        delta -= dIter;
        PetscReal deltaNorm = 0.0;
        PetscReal stateNorm = 0.0;
        VecNorm(delta.getData(), NORM_2, &deltaNorm);
        VecNorm(dState.getData(), NORM_2, &stateNorm);
        const Real rel = (stateNorm > 0.0)
          ? (static_cast<Real>(deltaNorm) / static_cast<Real>(stateNorm))
          : static_cast<Real>(deltaNorm);
        lastRel = rel;
        couplesDone = couple;
        dIter = dState;
        newmark.update(dIter);

        Alert::Info() << "  coupling iterate " << couple << " / "
                      << cfg.couplingIterations << "  relative interface change = " << rel
                      << "  |d - dPrev| = " << deltaNorm << Alert::Raise;

        if (couple > 1 && rel < cfg.couplingTolerance)
          break;

        copyWallDisplacement();
        lift.move(dt);
        updateInterfaceStretch();

        subscales.setTransport(uOld, meshVelocity);
        flow.assemble().setFieldSplits();

        Copos::Run::solve(flow, "");
        uCur.setData(u.getSolution().getData());
        pCur.setData(p.getSolution().getData());

        // Variational Robin reaction of the new iterate and the solid datum
        // of the next solid solve.
        updateInterfaceTraction();
      }

      const Real qIn = boundary.integrate(Dot(uCur, normalFluid), BoundaryFluid::Inlet);
      // The outlets move with the wall, and the inlet does not.
      const auto crossing = Dot(uCur - meshVelocity, normalFluid);
      Real qOutSum = 0.0;
      std::map<Attribute, Real> qOut;
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        qOut[outlet] = boundary.integrate(crossing, outlet);
        qOutSum += qOut[outlet];
      }

      // Three measures of the difference between the velocities of the two sides. They
      // vanish when the coupling converges: the power of the traction, the flow through
      // the wall and the mean of the slip.
      const auto slip = uCur - meshVelocity;
      const Real eInterface = boundary.integrate(
        inverseStretchFn * Dot(tractionTransfer, slip), BoundaryFluid::FSI);
      const Real qInterfaceSlip =
        boundary.integrate(Dot(slip, normalFluid), BoundaryFluid::FSI);
      const Real slipRms =
        std::sqrt(boundary.integrate(Dot(slip, slip), BoundaryFluid::FSI) /
          boundary.measure(BoundaryFluid::FSI));

      {
        PetscReal pMin = 0.0, pMax = 0.0;
        VecMin(pCur.getData(), PETSC_NULLPTR, &pMin);
        VecMax(pCur.getData(), PETSC_NULLPTR, &pMax);
        Alert::Info() << "  [diag] p in [" << pMin << ", " << pMax << "] Pa"
                      << "  mass(qIn+qOut) = " << (qIn + qOutSum)
                      << "  E_iface = " << eInterface << " W"
                      << "  slip(RMS|u_f-v_G|) = " << slipRms << " m/s"
                      << "  int(u_f-v_G).n = " << qInterfaceSlip << " m^3/s"
                      << "  | coupling: iters = " << couplesDone << "/"
                      << cfg.couplingIterations << "  interface change = " << lastRel
                      << Alert::Raise;
      }

      // Outlet compartments with the tissue pressure p_f^{n+1}; the lagged
      // fluxes handed to the next 0D step close the loop:
      //   Q_ar^ext = -q_in (inflow drawn from p_ar), Q_Phi^ext = sum_i q_v,i.
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        outlets.at(outlet).advance(
          tubeViscosity, cfg.newtonianCalibrationViscosity, s.pf, qOut[outlet], dt);
      }

      ventricle.setFlows(-qIn, outlets);

      subscales.advance(uOld, uCur, pCur, meshVelocity);
      uOld.setData(uCur.getData());
      pOld.setData(pCur.getData());
      dOld.setData(dState.getData());
      lift.commit();

      wallStress.update();
      xdmf_fluid.write(s.t).flush();
      xdmf_solid.write(s.t).flush();

      writeValues(csv, ventricle, qIn, qOutSum, qOut, outlets);
      csv << ',' << eInterface << ',' << slipRms << ',' << qInterfaceSlip << ','
          << lastRel << '\n';
      csv.flush();
    }

    xdmf_fluid.close();
    xdmf_solid.close();
    return EXIT_SUCCESS;
  });
}

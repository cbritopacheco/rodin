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
 * Labels of the blood: 2 interface, 4 inlet, 7 to 10, 14 and 15 outlets. Labels of the
 * wall: 2 interface, 17 inlet, 18 to 22 and 31 outlets, 110 to 120 contact with the
 * heart. The faces of the interface that touch an end get the label 99 and do not move.
 */

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>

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
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/Windkessel.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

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
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 17;
    static constexpr std::array<Attribute, 6> Outlets{{18, 19, 20, 21, 22, 31}};
    static constexpr Attribute FSIRing = 99;
    static constexpr std::array<Attribute, 11> Contact{
      {110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120}};
  };

  struct Config
  {
    std::string fluidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSIFluid.mesh";
    std::string solidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    std::string resultsDir = "results_p2p1";
    std::size_t outputEvery = 10; ///< Time steps between two outputs of the fields.
    Real meshScale = 1.0e-3;      ///< The meshes are in millimetres.

    Real dt = 1.0e-3; ///< Time step (s).
    std::size_t nsteps = 3 * static_cast<int>(0.85 / 1.0e-3);

    /// Part of the pressure drop between the inlet and an outlet that acts on the blood.
    Real pressureDropScale = 1.0;
    Real epicardialDrop = 0.0; ///< Pressure subtracted from every outlet (Pa).

    /// Sizes the tubes of each outlet for its share of the flow, with the law of Murray.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 3.0e-6; ///< Flow of the whole tree (m^3/s).
    Real rcrTau = 0.2; ///< Time constant of the outlets (s).
    Real proximalResistanceFraction = 0.05; ///< Proximal part of the resistance.

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 1.0e-9;
    BloodRheology viscosity{.mu0 = 0.0186058,
      .muInf = 0.0042963,
      .lambda = 0.2435,
      .n = 0.2079,
      .yasuda = 1.5410,
      .gammaRegularization = 1.0e-3};

    /// Tubes after each outlet: proximal radius and length, distal radius and length (m).
    std::map<Attribute, Windkessel> outlets{
      {7, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
    };

    Real inletImpedance = 1.e3; ///< Normal resistance of the inlet (Pa s/m).
    Real inletTangentialDamping = 1.e3; ///< Tangential resistance (Pa s/m).

    /// Factor of the resistance of the proximal tubes in the matrix of the flow.
    Real outletResistanceScale = 1.0;

    /// The wall takes 97.5 % of the pressure before the first step.
    StartLoad start{
      .prestressSteps = 80, .prestressFraction = 0.975, .prestressRampSteps = 10};

    Real vmsScale = 1.0; ///< Factor of the stabilization of the convection.
    Real gradDivScale = 1.0; ///< Factor of the stabilization of the divergence.
    Real aleStiffPower = 0.5; ///< Stiffening of small cells, see MeshLift.

    Real solidDensity = 1060.0;
    Real solidViscosity = 0.0; ///< Viscosity of the wall (Pa s).

    /// Newmark: with gamma above 1/2 the scheme damps the fast vibrations of the wall.
    Real newmarkBeta = 0.3025;
    Real newmarkGamma = 0.6;

    std::size_t couplingIterations = 1; ///< Solves of the wall and the blood per step.
    Real couplingTolerance = 1.0e-6; ///< Relative change of the wall that ends them.

    /// Coefficient of the Robin condition (Pa s/m). If it is zero, the program takes
    /// robinGamma times the root of the density by the Young modulus of the wall.
    Real robinAlpha = 0.0;
    Real robinGamma = 1.0;

    /// Stiffness of the contact with the heart (Pa/m).
    Real heartDisplacementPenalty = 1.0e6;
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
    readOption("-coronary_inlet_impedance", cfg.inletImpedance, 0.0);
    readOption("-coronary_outlet_resistance_scale", cfg.outletResistanceScale, 0.0);
    readOption("-coronary_pressure_drop_scale", cfg.pressureDropScale, 0.0);
    readOption("-coronary_epicardial_drop", cfg.epicardialDrop, 0.0);
    readOption("-coronary_auto_calibrate", cfg.autoCalibrateOutlets);
    readOption("-coronary_lca_flow", cfg.lcaTargetFlow, 1.0e-12);
    readOption("-coronary_rcr_tau", cfg.rcrTau, 1.0e-6);
    readOption("-coronary_heart_disp_penalty", cfg.heartDisplacementPenalty, 0.0);
    readOption("-coronary_heart_disp_scale", cfg.heartDisplacementScale);
    readOption("-coronary_subtract_heart_offset", cfg.subtractHeartHandoffOffset);
    readOption("-coronary_solid_viscosity", cfg.solidViscosity, 0.0);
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
   * @brief Sizes the tubes of the outlets for a flow that grows with the cube of the
   *        radius (Murray).
   * @param[in] cfg Flow of the tree, time constant and proximal part of the resistance.
   * @param[in] state Ventricle at the start. It gives the pressure drop.
   * @param[in] areas Area of each outlet (m^2).
   * @param[in,out] outlets Outlets. Their radii and compliances change.
   */
  void calibrateOutlets(const Config& cfg, const Ventricle::State& state,
    const std::map<Attribute, Real>& areas, std::map<Attribute, Windkessel>& outlets)
  {
    constexpr Real Pi = std::numbers::pi_v<Real>;
    const Real tissuePressure = 0.7 * state.pv;
    const Real drop = std::max<Real>(state.par - tissuePressure, 1.0);

    const auto cubedRadius = [](Real area) {
      const Real r = std::sqrt(area / Pi);
      return r * r * r;
    };
    Real sum = 0.0;
    for (const auto& [outlet, area] : areas)
      sum += cubedRadius(area);

    // Radius of a tube with a given resistance to a very slow flow.
    const auto radiusOf = [&](Real length, Real resistance) {
      return std::pow(8.0 * cfg.viscosity.mu0 * length / (Pi * resistance), 0.25);
    };
    for (const auto& [outlet, area] : areas)
    {
      const Real flow = cfg.lcaTargetFlow * (cubedRadius(area) / sum);
      const Real resistance = drop / flow;
      const Real distal = (1.0 - cfg.proximalResistanceFraction) * resistance;
      auto& tubes = outlets.at(outlet);
      tubes.Rd = radiusOf(tubes.Ld, distal);
      tubes.Rp = radiusOf(tubes.Lp, cfg.proximalResistanceFraction * resistance);
      tubes.C = cfg.rcrTau / distal;
      Alert::Info() << "Outlet " << outlet << ": area " << area << " m^2, flow " << flow
                    << " m^3/s, distal resistance " << distal << " Pa s/m^3, compliance "
                    << tubes.C << " m^3/Pa" << Alert::Raise;
    }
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
    const std::string output = cfg.resultsDir + "/CoronaryArtery_FSI_Explicit_P2P1";

    const Ventricle::Input modelInput = makeVentricleInput(
      Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    LocalMesh meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale, 3);
    LocalMesh meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale, 3);
    const std::size_t dim = meshFluid.getSpaceDimension();
    tagRing(meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet,
      BoundaryFluid::Outlets);
    tagRing(meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet,
      BoundarySolid::Outlets);
    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    FlatSet<Attribute> openFaces = outletFaces;
    openFaces.insert(BoundaryFluid::Inlet);
    FlatSet<Attribute> fixedFluidFaces = openFaces;
    fixedFluidFaces.insert(BoundaryFluid::FSIRing);
    FlatSet<Attribute> clampedFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());
    clampedFaces.insert({BoundarySolid::Inlet, BoundarySolid::FSIRing});
    const FlatSet<Attribute> contactFaces(
      BoundarySolid::Contact.begin(), BoundarySolid::Contact.end());
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"ends of the wall", clampedFaces},
        {"contact with the heart", contactFaces}});

    // ---- Spaces and fields ----
    using VelocityFES = H1<2, Vector, LocalMesh>;
    using PressureFES = H1<1, Real, LocalMesh>;
    using DisplacementFES = H1<1, Vector, LocalMesh>;
    VelocityFES uh(std::integral_constant<size_t, 2>{}, meshFluid, dim);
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
    std::map<Attribute, Windkessel> outlets = cfg.outlets;
    std::map<Attribute, Real> outletArea, outletFlow;
    for (const Attribute outlet : BoundaryFluid::Outlets)
    {
      outletArea[outlet] = integrate(one, {outlet});
      outletFlow[outlet] = 0.0;
    }
    if (cfg.autoCalibrateOutlets)
      calibrateOutlets(cfg, model.getState(), outletArea, outlets);

    // Data of the open faces, by label. The pressure of an outlet has the flow of the
    // last step. The resistance of its proximal tube, times the area, corrects it with
    // the new flow.
    std::map<Attribute, Real> facePressure, faceResistance;
    const auto byLabel = [](const std::map<Attribute, Real>& values) {
      return RealFunction(
        [&values](const Point& x) { return values.at(*x.getPolytope().getAttribute()); });
    };

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real yeohC1 = 70000.0;
    const Real yeohC2 = 200000.0;
    const Real yeohC3 = 19000000.0;
    const Real yeohKappa = 1400000.0;
    const Solid::Yeoh law(yeohC1, yeohC2, yeohC3, yeohKappa);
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
    MeshLift lift(meshFluid, dfh, wallDisplacement, BoundaryFluid::FSI, fixedFluidFaces,
      cfg.aleStiffPower);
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
    robinReaction.over(BoundaryFluid::FSI).setOrder(6);
    robinLoad.over(BoundaryFluid::FSI).setOrder(4);
    // New traction. It is the reaction of the blood in the equations that it solves, so
    // the wall receives the force that the blood loses.
    const auto newTraction = interfaceTraction + robinAlpha * (uCur - meshVelocity);

    // Resistance of the outlets on the change of the flow.
    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(uOld, normalFluid) * normalFluid, v));
    outletReaction.over(outletFaces).setOrder(4);
    outletLoad.over(outletFaces).setOrder(4);

    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) + cfg.pressurePenalty * Integral(p, q) +
      BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      outletReaction - outletLoad +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(normalVelocity, v)).over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(u - normalVelocity, v)).over(BoundaryFluid::Inlet) +
      robinReaction - robinLoad + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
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
    robinResidual.over(BoundarySolid::FSI).setOrder(3);

    // The outward normal of the contact faces points to the heart. A heart that grows by
    // heartMotion pushes them the other way.
    Real heartMotion = 0.0;
    auto contactResidual = BoundaryIntegral(Dot(dState - dHandoff, normalSolid) +
        RealFunction([&](const Point&) { return heartMotion; }),
      Dot(w, normalSolid));
    contactResidual.over(contactFaces).setOrder(2);

    Problem wall(d, w);
    wall = cfg.solidDensity / (cfg.newmarkBeta * dt * dt) * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidDensity * Integral(newmark.getAcceleration(), w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      cfg.heartDisplacementPenalty *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid)).over(contactFaces) +
      cfg.heartDisplacementPenalty * contactResidual + robinAlpha / dt * robinTangent +
      robinResidual + DirichletBC(d, zero).on(clampedFaces);
    if (cfg.solidViscosity > 0.0)
    {
      wall += cfg.solidViscosity * cfg.newmarkGamma / (cfg.newmarkBeta * dt) *
        Integral(Jacobian(d), Jacobian(w));
      wall += cfg.solidViscosity * Integral(Jacobian(newmark.getVelocity()), Jacobian(w));
    }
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
    IO::XDMF fluidFile(output + "fluid");
    fluidFile.setMesh(meshFluid);
    fluidFile.add("FluidVelocity", uCur);
    fluidFile.add("FluidPressure", pCur);
    fluidFile.add("ALEMeshVelocity", lift.getVelocity());
    fluidFile.add("FluidTraction", fluidTraction);
    fluidFile.add("ALEDisp", lift.getDisplacement());
    IO::XDMF solidFile(output + "solid");
    solidFile.setMesh(meshSolid);
    solidFile.add("Displacement", dState);
    solidFile.add("SolidVelocity", newmark.getVelocity());
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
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
    csv << ",e_interface,coupling_rel\n";

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      prestressWall(law, pressure, cfg.start,
        {.interface = BoundarySolid::FSI, .clamped = clampedFaces}, dState);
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
      for (const auto& [outlet, tubes] : outlets)
      {
        facePressure[outlet] = load *
          (heart.par - cfg.pressureDropScale * (heart.par - tubes.pout) -
            cfg.epicardialDrop);
        faceResistance[outlet] = cfg.outletResistanceScale * cfg.pressureDropScale *
          tubes.getResistance(cfg.viscosity, outletFlow[outlet]) * outletArea[outlet];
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
      for (auto& [outlet, tubes] : outlets)
      {
        outletFlow[outlet] = integrate(flux, {outlet});
        outflow += outletFlow[outlet];
        tubes.advance(
          cfg.viscosity, heart.pv, model.getHistory().nm1.pv, outletFlow[outlet], dt);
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
      for (const auto& [outlet, tubes] : outlets)
        csv << ',' << outletFlow[outlet] << ',' << tubes.pout;
      csv << ',' << slipPower << ',' << change << std::endl;
    }
    return EXIT_SUCCESS;
  });
}

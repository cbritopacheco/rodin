/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Monolithic_PoroElastic_MPI.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        monolithic coupling, on several processes.
 *
 * The model, the meshes, the options and the output are those of
 * CoronaryArtery_Explicit_PoroElastic_MPI.cpp, whose header gives the equations. Here
 * the fluid and the wall solve the same step together. The displacement d of the wall
 * satisfies (Fernandez and Moubachir, INRIA RR-5085)
 *   R(d) = d - S(F(d)) = 0,
 * where F solves the Oseen problem with the velocity (d - d^n) / dt on the wall and
 * gives its reaction, and S solves the wall under this load. Newton iterates with
 *   J z = z - dS dF z,
 * applied in GMRES without a matrix. The fluid is linear in the step, and dS uses the
 * factors of the last Newton iteration of the wall.
 *
 * The mesh of the fluid is fixed during these iterations, so J has no shape
 * derivatives. It starts at a prediction, -coronary_geometry_predictor, and then takes
 * the displacement of the solution, until |d - d_mesh| / |d - d^n| is below
 * -coronary_geometry_rtol or after -coronary_geometry_iterations passes. With one pass
 * the geometry is explicit.
 *
 * Each linear problem has a prefix for its options:
 *   coronary_newton_  iterations between fluid and wall   GMRES(100)
 *   coronary_fluid_   blood                               LU of MUMPS
 *   coronary_solid_   Newton of the wall                  LU of MUMPS
 *   coronary_ale_     motion of the fluid mesh            CG with GAMG
 *   coronary_aux_     two harmonic fields                 CG with GAMG
 *   coronary_mass_    gradient and load of the wall       CG with Jacobi
 *
 *   mpirun -n 50 CoronaryArtery_Monolithic_PoroElastic_MPI -coronary_scenario healthy
 */

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/mpi.hpp>

#include <petscsys.h>
#include <petscvec.h>
#include <petscsnes.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Harmonic.h"
#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/MassSolver.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/DistributedMesh.h"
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
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;
using Copos::Run::readOption;

namespace
{
  using MeshType = DistributedMesh;
  constexpr int RootRank = 0;

  /// Relative residual of the traction that has the load of the fluid. It is far below
  /// the tolerance of the Newton iterations.
  constexpr Real LoadTolerance = 1.0e-10;

  /// @brief Parameters of the coupling.
  struct Config : PoroelasticArtery
  {
    /// Steps between two outputs of the fields. The CSV has all the steps.
    size_t outputEvery = 10;

    /// Monolithic Newton: maximum iterations and tolerances on
    /// |R| / |d - d^n| (relative) and |R| [m] (absolute).
    size_t newtonMaxIterations = 15;
    Real newtonRelTolerance = 1.0e-5;
    Real newtonAbsTolerance = 1.0e-12;

    /// Order of the explicit geometry predictor: 0 d^n, 1 d^n + dt v^n,
    /// 2 Newmark predictor (+ dt^2 (1/2 - beta) a^n).
    size_t geometryPredictor = 1;

    /// Semi-implicit geometry: maximum passes (geometry <- converged d,
    /// re-solve) per step and tolerance on |d - d_geo| / |d - d^n|.
    /// 1 = explicit geometry.
    size_t geometryIterations = 3;
    Real geometryRelTolerance = 1.0e-3;
  };

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  static void readOptions(Config& cfg)
  {
    Copos::Coronary::readOptions(cfg);
    readOption("-coronary_output_every", cfg.outputEvery, 1);
    readOption("-coronary_newton_max_iterations", cfg.newtonMaxIterations);
    readOption("-coronary_newton_rtol", cfg.newtonRelTolerance, 0.0);
    readOption("-coronary_newton_atol", cfg.newtonAbsTolerance, 0.0);
    readOption("-coronary_geometry_predictor", cfg.geometryPredictor, 0, 2);
    readOption("-coronary_geometry_iterations", cfg.geometryIterations, 1);
    readOption("-coronary_geometry_rtol", cfg.geometryRelTolerance, 0.0);
  }
} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    // The Dirichlet fluid operator A_D is fixed within a step and solved
    // ~10-20 times (Newton + GMRES): factorize once per step (MUMPS) and reuse.
    // Iterative alternative: -coronary_fluid_ksp_type gmres -coronary_fluid_pc_type asm
    //   -coronary_fluid_sub_pc_type ilu -coronary_fluid_ksp_rtol 1e-10.
    Copos::Run::setDefaultOption("-coronary_fluid_ksp_type", "preonly");
    Copos::Run::setDefaultOption("-coronary_fluid_pc_type", "lu");
    Copos::Run::setDefaultOption("-coronary_fluid_pc_factor_mat_solver_type", "mumps");

    // Harmonic lifts (ALE, contact weight, transmural coordinate): SPD.
    Copos::Run::setDefaultOption("-coronary_ale_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_ale_pc_type", "gamg");
    Copos::Run::setDefaultOption("-coronary_ale_ksp_rtol", "1e-10");
    Copos::Run::setDefaultOption("-coronary_aux_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_aux_pc_type", "gamg");
    Copos::Run::setDefaultOption("-coronary_aux_ksp_rtol", "1e-10");

    // Outer Newton: Jacobian-free GMRES on the solid displacement.
    Copos::Run::setDefaultOption("-coronary_newton_ksp_type", "gmres");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_gmres_restart", "100");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_rtol", "1e-4");
    Copos::Run::setDefaultOption("-coronary_newton_ksp_max_it", "100");
    Copos::Run::setDefaultOption("-coronary_newton_pc_type", "none");

    // Wall Newton: nearly incompressible graded Yeoh with stiff penalties.
    Copos::Run::setDefaultOption("-coronary_solid_ksp_type", "preonly");
    Copos::Run::setDefaultOption("-coronary_solid_pc_type", "lu");
    Copos::Run::setDefaultOption("-coronary_solid_pc_factor_mat_solver_type", "mumps");

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);
    const auto& comm = context.getCommunicator();
    const bool isRoot = comm.rank() == RootRank;

    Config cfg;
    readOptions(cfg);

    const Scenario scenario = Scenario::make(cfg.scenario);
    cfg.viscosity = scenario.blood();
    if (cfg.resultsDir.empty())
      cfg.resultsDir = "results_monolithic_" + scenario.name;
    const std::string xdmfBasename =
      cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic";
    const std::string csvPath =
      cfg.resultsDir + "/CoronaryArtery_Explicit_PoroElastic.csv";
    if (isRoot)
      std::filesystem::create_directories(cfg.resultsDir);
    comm.barrier();
    if (isRoot)
      Alert::Info() << "MPI ranks: " << comm.size() << Alert::Raise;
    if (isRoot)
      printScenario(scenario, cfg.resultsDir);

    // The resolved tree feeds the muscle of the ventricle and takes its blood from the
    // aorta, with the flows of the step before.
    CoupledVentricle ventricle(scenario, cfg.lumpedSupplyConductance);
    const PerfusionPressures start = ventricle.warmUp(cfg, scenario.bloodViscosity);
    if (isRoot)
      Alert::Info() << "[0D] warm-up: " << cfg.zeroDWarmupCycles << " cycle(s), "
                    << "p_ar=" << start.arterial << " Pa  p~=" << start.tissue
                    << " Pa  phi=" << ventricle.getState().phi
                    << "  y=" << ventricle.getState().y << " m" << Alert::Raise;

    const PerfusionPressures rest = getRestingPressures(cfg, start, isRoot);
    const Real dt = cfg.dt;

    // The faces of the wall that touch the inlet get their own label. They are clamped.
    // The ends of the outlets are free, with springs and dampers.
    std::size_t fluidRingFaces = 0, solidRingFaces = 0;
    MeshType meshFluid =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        requireBoundary<BoundaryFluid>(mesh);
        fluidRingFaces =
          tagRing(mesh, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
      });
    const size_t dimFluid = meshFluid.getSpaceDimension();

    MeshType meshSolid =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        requireBoundary<BoundarySolid>(mesh);
        solidRingFaces =
          tagRing(mesh, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
      });
    const size_t dimSolid = meshSolid.getSpaceDimension();

    const size_t dim = dimFluid;

    if (isRoot)
      std::cout << "FSI ring band: fluid=" << fluidRingFaces
                << " face(s), solid=" << solidRingFaces << " face(s)\n";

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
    PETSc::Variational::GridFunction etaState(dh);
    PETSc::Variational::GridFunction dGeo(dh);
    // Prestressed displacement at the hand-off: reference of the attachment
    // target when the hand-off offset is subtracted.
    PETSc::Variational::GridFunction dHandoff(dh);

    // wallDisplacementFluid: solid displacement on the fluid interface nodes.
    // solidTraction: traction of the fluid per reference area of the solid.
    PETSc::Variational::GridFunction wallDisplacementFluid(uh);
    PETSc::Variational::GridFunction solidTraction(dh);

    PETSc::Variational::GridFunction contactWeight(lh);
    PETSc::Variational::GridFunction xi(lh);

    const VectorFunction zero(0.0, 0.0, 0.0);

    uOld.setName("FluidVelocity");
    pOld.setName("FluidPressure");
    dState.setName("Displacement");

    Newmark newmark(dState, dt, cfg.newmarkBeta, cfg.newmarkGamma);
    newmark.getVelocity().setName("SolidVelocity");
    const auto& dPred = newmark.getDisplacementPredictor();
    const auto& vPred = newmark.getVelocityPredictor();

    // The blood mesh follows the wall. Its outlets are free, so they follow the ends.
    MeshLift lift(meshFluid, uh, wallDisplacementFluid, BoundaryFluid::FSI,
      {BoundaryFluid::Inlet, BoundaryFluid::FSIRing}, cfg.aleStiffPower, "coronary_ale_");
    const auto& meshVelocity = lift.getVelocity();
    lift.getVelocity().setName("ALEMeshVelocity");
    lift.getDisplacement().setName("ALEDisp");

    // Stress on the wall for the output. Nothing else uses it.
    WallStress wallStress(
      uOld, pOld, cfg.viscosity, BoundaryFluid::FSI, "coronary_mass_");

    IO::XDMF xdmf_fluid(comm, xdmfBasename + "fluid", RootRank);
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", wallStress.getTraction());
    xdmf_fluid.add("ALEDisp", lift.getDisplacement());
    xdmf_fluid.add("shearStress", wallStress.getShear());
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(comm, xdmfBasename + "solid", RootRank);
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", newmark.getVelocity());
    xdmf_solid.write(0.0).flush();

    IO::XDMF xdmf_laplacian(comm, xdmfBasename + "laplacian", RootRank);
    xdmf_laplacian.setMesh(meshSolid);
    xdmf_laplacian.add("laplacian", contactWeight);

    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    if (isRoot)
    {
      csv.open(csvPath);
      writeColumns(csv);
      csv << ",slip_rms,q_interface_slip,coupling_rel,coupling_its,gmres_its\n";
    }

    Copos::Flow::BoundaryFunctional boundary(ph);

    // The areas of the outlets calibrate the vessels after them.
    std::map<Attribute, TissueOutlet> outlets;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outlets[outlet].area = boundary.measure(outlet);
    const TubeViscosity tubeViscosity(cfg.viscosity);
    calibrateOutlets(cfg, tubeViscosity, rest, start, isRoot, outlets);

    // Data of the open faces, by label: the pressure, and the resistance of the
    // arterioles times the area, which acts on the new velocity.
    std::map<Attribute, Real> facePressure, faceResistance;
    for (const auto& [label, outlet] : outlets)
      facePressure[label] = faceResistance[label] = 0.0;
    facePressure[BoundaryFluid::Inlet] = 0.0;

    const Real betaN = cfg.newmarkBeta;
    const Real gammaN = cfg.newmarkGamma;
    const Real solidMass = cfg.solidDensity / (betaN * dt * dt);
    const Real solidVelocityCoeff = gammaN / (betaN * dt);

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

    // Interface transfers through one solid -> fluid VecScatter of the
    // conforming interface nodes (built on the reference configuration).
    const InterfaceScatter interfaceScatter(dState,
      {BoundarySolid::FSI, BoundarySolid::FSIRing}, wallDisplacementFluid,
      {BoundaryFluid::FSI, BoundaryFluid::FSIRing});
    // Rows of the velocity on the wall that this process owns.
    const std::vector<PetscInt>& fluidInterfaceDofs = interfaceScatter.getFluidRows();
    if (isRoot)
      std::cout << "FSI interface: " << interfaceScatter.getSize() << " vertex pair(s)\n";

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
    // Interface convective stabilization -(rho/2)((u^n - w).n)(u.v), which
    // balances the convective flux of the wall. It is cubic.
    auto interfaceConvection =
      BoundaryIntegral(0.5 * cfg.fluidDensity * Dot(transport, normalFluid) * Dot(u, v));
    interfaceConvection.over(BoundaryFluid::FSI).setOrder(3);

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
        BoundaryIntegral(Dot(duTangential, v)).over(BoundaryFluid::Inlet) -
      interfaceConvection + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    addPressureStabilization(flow, subscales, p, q);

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
      // Traction of the fluid on the wall.
      - BoundaryIntegral(solidTraction, w).over(BoundarySolid::FSI);

    solid.assemble();
    Solver::KSP kspSolid(solid);
    Solver::SNES snes(kspSolid);
    SNESSetOptionsPrefix(snes.getHandle(), "coronary_solid_");
    snes.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    snes.setStateUpdate([&](const PETSc::Math::Vector& state) {
      etaState.setData(state, 0);
      dState = dOld;
      dState += etaState;
    });

    // The prestress reads the coordinate across the wall in every quadrature point.
    setHarmonic(contactWeight, ContactWeights, "coronary_aux_");
    setHarmonic(xi, TransmuralCoordinates, "coronary_aux_");
    if (isRoot)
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
      const std::size_t increments = prestressWall(
        law, handoffPressure, cfg.load, cfg.getWallSupport(), dState, "coronary_solid_");
      if (isRoot)
        Alert::Info() << "Wall in equilibrium under " << handoffPressure << " Pa after "
                      << increments << " increments" << Alert::Raise;
      dOld.setData(dState.getData());
      // Attachment target -contactWeight (y - y_0) about the preloaded wall: without it
      // the penalty would pull the preloaded contact patch back to d.n = 0.
      if (cfg.subtractHeartHandoffOffset)
        dHandoff.setData(dState.getData());
      interfaceScatter.copyToFluid(dState, wallDisplacementFluid);
      lift.start();

      // The fluid starts at the pressure of the prestress.
      pOld = handoffPressure;
      pCur = handoffPressure;
    }

    // Closed-loop hand-off: until the first 3D fluxes exist, the 0D model
    // keeps receiving the calibrated resting flows.
    ventricle.setFlows(cfg.lcaTargetFlow, outlets);

    // Objects of the Newton iterations between the fluid and the wall.
    const auto vecOf = [](auto& gf) -> ::Vec {
      std::as_const(gf).flush();
      gf.flush();
      return gf.getData();
    };
    PETSc::Variational::GridFunction interfaceVelocity(uh);
    PETSc::Variational::GridFunction interfaceReaction(uh);

    // Traction field whose load on the solid interface is a given vector. The
    // system is singular away from the interface and consistent there.
    PETSc::Variational::TrialFunction trace(dh);
    PETSc::Variational::TestFunction traceTest(dh);
    Problem loadToTraction(trace, traceTest);
    loadToTraction = BoundaryIntegral(trace, traceTest).over(BoundarySolid::FSI);
    loadToTraction.assemble();
    Solver::KSP loadSolver(loadToTraction);
    Copos::Flow::configureMassSolver(loadSolver, "coronary_mass_");
    loadSolver.setTolerances(LoadTolerance, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);

    // Solid vectors (layout of the solid linear system = dh).
    ::Vec solidTemplate = solid.getLinearSystem().getVector();
    ::Vec newtonState = nullptr, newtonResidual = nullptr, newtonUpdate = nullptr,
          solidWork = nullptr, solidZero = nullptr, solidTangentDisp = nullptr,
          solidFreeMask = nullptr;
    for (::Vec* v : {&newtonState, &newtonResidual, &newtonUpdate, &solidWork, &solidZero,
           &solidTangentDisp, &solidFreeMask})
      VecDuplicate(solidTemplate, v);
    // Free mask: 0 on the solid Dirichlet DOFs (inlet, ring), 1 elsewhere.
    {
      VecSet(solidFreeMask, 1.0);
      std::vector<PetscInt> fixed;
      for (const Index v :
        getSurfaceVertices(meshSolid, BoundarySolid::Inlet, BoundarySolid::FSIRing))
        for (Index c = 0; c < 3; ++c)
          fixed.push_back(static_cast<PetscInt>(dh.getGlobalIndex({0, v}, c)));
      std::vector<PetscScalar> zeros(fixed.size(), 0.0);
      VecSetValues(solidFreeMask, static_cast<PetscInt>(fixed.size()), fixed.data(),
        zeros.data(), INSERT_VALUES);
      VecAssemblyBegin(solidFreeMask);
      VecAssemblyEnd(solidFreeMask);
    }

    // Fluid: Dirichlet operator A_D (A_N with identity rows on Gamma) and
    // its KSP, block (u, p) work vectors and the Gamma-row scatter.
    ::Mat AD = nullptr;
    ::VecScatter blockScatter = nullptr;
    std::vector<PetscInt> blockRows;
    ::KSP kspFluid = nullptr;
    KSPCreate(comm, &kspFluid);
    KSPSetOptionsPrefix(kspFluid, "coronary_fluid_");
    KSPSetFromOptions(kspFluid);
    ::Vec fluidRhs = nullptr, fluidState = nullptr, fluidTangent = nullptr;
    {
      flow.assemble();
      ::Vec b0 = flow.getLinearSystem().getVector();
      VecDuplicate(b0, &fluidRhs);
      VecDuplicate(b0, &fluidState);
      VecDuplicate(b0, &fluidTangent);
    }
    size_t fluidKrylovIts = 0;

    // Outer GMRES: shell Jacobian z -> J z.
    std::function<PetscErrorCode(::Vec, ::Vec)> jacobianAction;
    ::Mat jacobian = nullptr;
    {
      PetscInt nLocal = 0, nGlobal = 0;
      VecGetLocalSize(solidTemplate, &nLocal);
      VecGetSize(solidTemplate, &nGlobal);
      MatCreateShell(comm, nLocal, nLocal, nGlobal, nGlobal, &jacobianAction, &jacobian);
      MatShellSetOperation(
        jacobian, MATOP_MULT,
        (void (*)(void)) + [](::Mat J, ::Vec z, ::Vec y) -> PetscErrorCode {
          void* ctx = nullptr;
          MatShellGetContext(J, &ctx);
          return (*static_cast<std::function<PetscErrorCode(::Vec, ::Vec)>*>(ctx))(z, y);
        });
    }
    ::KSP kspNewton = nullptr;
    KSPCreate(comm, &kspNewton);
    KSPSetOperators(kspNewton, jacobian, jacobian);
    KSPSetOptionsPrefix(kspNewton, "coronary_newton_");
    KSPSetFromOptions(kspNewton);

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

      // Explicit geometry predictor (only moves the fluid domain; the
      // Newmark update of the solid keeps using dPred).
      if (cfg.geometryPredictor >= 2)
        dGeo = dPred;
      else
      {
        dGeo = dOld;
        if (cfg.geometryPredictor == 1)
        {
          auto increment = newmark.getVelocity();
          increment *= dt;
          dGeo += increment;
        }
      }

      if (isRoot)
      {
        Alert::Info() << "Coronary monolithic ALE FSI step " << step << " / "
                      << cfg.nsteps << Alert::Raise;
        printState(ventricle, heartMotion);
      }

      // Each pass fixes the geometry and solves R(d) = 0; see the header.
      Real newtonRes = 0.0;
      size_t newtonIts = 0;
      size_t newtonItsTotal = 0;
      size_t gmresIts = 0;
      size_t geoPassesDone = 0;
      Real geoChange = 0.0;
      fluidKrylovIts = 0;
      VecCopy(vecOf(dPred), newtonState);
      for (size_t geoPass = 0; geoPass < cfg.geometryIterations; ++geoPass)
      {
        // (a) Geometry Omega(d_geo) (predictor on the first pass, last converged
        //     d afterwards), mesh velocity, VMS projections and fluid operators,
        //     all frozen during the Newton iterations of this pass.
        interfaceScatter.copyToFluid(dGeo, wallDisplacementFluid);
        lift.move(dt);

        subscales.setTransport(uOld, meshVelocity);
        flow.assemble().setFieldSplits();
        ::Vec bN = flow.getLinearSystem().getVector();
        ::Mat AN = flow.getLinearSystem().getOperator();
        // The trial and test fields share one layout, a block per process.
        const PetscInt vOff = flow.getFieldOffset(0, vecOf(interfaceVelocity));

        // Block (u, p) rows of the interface velocity DOFs <-> fluid velocity
        // vector: built once (the layout does not change).
        if (!blockScatter)
        {
          std::vector<PetscInt> rows(fluidInterfaceDofs.size());
          for (size_t k = 0; k < rows.size(); ++k)
            rows[k] = vOff + fluidInterfaceDofs[k];
          ::IS isB = nullptr, isU = nullptr;
          ISCreateGeneral(comm, static_cast<PetscInt>(rows.size()), rows.data(),
            PETSC_COPY_VALUES, &isB);
          ISCreateGeneral(comm, static_cast<PetscInt>(fluidInterfaceDofs.size()),
            fluidInterfaceDofs.data(), PETSC_COPY_VALUES, &isU);
          VecScatterCreate(bN, isB, vecOf(interfaceVelocity), isU, &blockScatter);
          ISDestroy(&isB);
          ISDestroy(&isU);
          blockRows = rows;
        }

        // A_D: A_N with identity rows on Gamma (Dirichlet), one PC setup/step.
        if (AD)
          MatDestroy(&AD);
        MatDuplicate(AN, MAT_COPY_VALUES, &AD);
        MatSetOption(AD, MAT_KEEP_NONZERO_PATTERN, PETSC_TRUE);
        MatZeroRows(AD, static_cast<PetscInt>(blockRows.size()), blockRows.data(), 1.0,
          PETSC_NULLPTR, PETSC_NULLPTR);
        KSPSetOperators(kspFluid, AD, AD);

        // Fluid solve with the interface velocity held in interfaceVelocity
        // (Gamma rows); homogeneous: all other data zero (tangent problem).
        auto fluidSolve = [&](bool homogeneous, ::Vec x) {
          if (homogeneous)
            VecSet(fluidRhs, 0.0);
          else
            VecCopy(bN, fluidRhs);
          ::Vec vel = vecOf(interfaceVelocity);
          VecScatterBegin(blockScatter, vel, fluidRhs, INSERT_VALUES, SCATTER_REVERSE);
          VecScatterEnd(blockScatter, vel, fluidRhs, INSERT_VALUES, SCATTER_REVERSE);
          KSPSolve(kspFluid, fluidRhs, x);
          PetscInt its = 0;
          KSPGetIterationNumber(kspFluid, &its);
          fluidKrylovIts += static_cast<size_t>(its);
        };
        // Load of the solid on the interface, opposite to the reaction A_N x - b_N
        // of the fluid (A_N x for a tangent). The fixed nodes take none: they may
        // lie outside the support of the trace system.
        auto getInterfaceLoad = [&](::Vec x, bool homogeneous, ::Vec load) {
          MatMult(AN, x, fluidRhs);
          if (!homogeneous)
            VecAXPY(fluidRhs, -1.0, bN);
          ::Vec reaction = vecOf(interfaceReaction);
          VecSet(reaction, 0.0);
          VecScatterBegin(
            blockScatter, fluidRhs, reaction, INSERT_VALUES, SCATTER_FORWARD);
          VecScatterEnd(blockScatter, fluidRhs, reaction, INSERT_VALUES, SCATTER_FORWARD);
          VecSet(load, 0.0);
          VecScatterBegin(interfaceScatter.getScatter(), reaction, load, INSERT_VALUES,
            SCATTER_REVERSE);
          VecScatterEnd(interfaceScatter.getScatter(), reaction, load, INSERT_VALUES,
            SCATTER_REVERSE);
          VecScale(load, -1.0);
          VecPointwiseMult(load, load, solidFreeMask);
        };
        // interfaceVelocity <- (s - sRef)/dt on Gamma (solid vectors s, sRef).
        auto setInterfaceVelocity = [&](::Vec s, ::Vec sRef) {
          VecWAXPY(solidWork, -1.0, sRef, s);
          VecScale(solidWork, 1.0 / dt);
          ::Vec vel = vecOf(interfaceVelocity);
          VecSet(vel, 0.0);
          VecScatterBegin(interfaceScatter.getScatter(), solidWork, vel, INSERT_VALUES,
            SCATTER_FORWARD);
          VecScatterEnd(interfaceScatter.getScatter(), solidWork, vel, INSERT_VALUES,
            SCATTER_FORWARD);
        };

        // Jacobian-vector product of R: z -> z - dS, eq. (15) then the solid
        // tangent at the last solid Newton state (factorization reused).
        jacobianAction = [&](::Vec z, ::Vec y) -> PetscErrorCode {
          VecSet(solidZero, 0.0);
          setInterfaceVelocity(z, solidZero); // du|_Gamma = z/dt
          fluidSolve(true, fluidTangent);
          getInterfaceLoad(fluidTangent, true, solidWork);
          KSPSolve(kspSolid.getHandle(), solidWork, solidTangentDisp);
          VecWAXPY(y, -1.0, solidTangentDisp, z); // y = z - dS z
          return PETSC_SUCCESS;
        };

        // (b) Newton iterations on the solid displacement (warm start from the
        //     previous pass).
        for (size_t k = 0; k <= cfg.newtonMaxIterations; ++k)
        {
          // F: fluid with u|_Gamma = (d_k - d^n)/dt.
          setInterfaceVelocity(newtonState, vecOf(dOld));
          fluidSolve(false, fluidState);
          Copos::Run::checkConverged(kspFluid);
          // S: solid loaded by the fluid reaction.
          getInterfaceLoad(
            fluidState, false, loadToTraction.getLinearSystem().getVector());
          Copos::Run::solve(loadSolver);
          solidTraction.setData(trace.getSolution().getData());
          snes.solve();
          if (!snes.converged())
          {
            throw std::runtime_error("The wall did not converge in step " +
              std::to_string(step) + ", iteration " + std::to_string(k) +
              " of the coupling.");
          }
          // R = d_k - S(F(d_k)), relative to the step increment.
          VecWAXPY(newtonResidual, -1.0, vecOf(dState), newtonState);
          VecWAXPY(solidWork, -1.0, vecOf(dOld), vecOf(dState));
          PetscReal rn = 0.0, incr = 0.0;
          VecNorm(newtonResidual, NORM_2, &rn);
          VecNorm(solidWork, NORM_2, &incr);
          newtonRes = (incr > 0.0) ? static_cast<Real>(rn / incr) : static_cast<Real>(rn);
          newtonIts = k;
          if (isRoot)
            Alert::Info() << "  Newton " << k << "  |R|/|d - d^n| = " << newtonRes
                          << "  |R| = " << rn << " m" << Alert::Raise;
          if (rn <= cfg.newtonAbsTolerance || newtonRes <= cfg.newtonRelTolerance)
            break;
          if (k == cfg.newtonMaxIterations)
          {
            throw std::runtime_error("The coupling did not converge in step " +
              std::to_string(step) + ": |R|/|d - d^n| = " + std::to_string(newtonRes) +
              " after " + std::to_string(k) + " iterations.");
          }
          // J dz = -R (GMRES, Jacobian-free), d_{k+1} = d_k + dz.
          VecScale(newtonResidual, -1.0);
          VecSet(newtonUpdate, 0.0);
          KSPSolve(kspNewton, newtonResidual, newtonUpdate);
          PetscInt its = 0;
          KSPGetIterationNumber(kspNewton, &its);
          gmresIts += static_cast<size_t>(its);
          Copos::Run::checkConverged(kspFluid);
          VecAXPY(newtonState, 1.0, newtonUpdate);
        }
        newtonItsTotal += newtonIts;
        ++geoPassesDone;
        // (c) Geometry update: |d - d_geo| relative to the step increment.
        {
          PetscReal gd = 0.0, gi = 0.0;
          VecWAXPY(solidWork, -1.0, vecOf(dGeo), vecOf(dState));
          VecNorm(solidWork, NORM_2, &gd);
          VecWAXPY(solidWork, -1.0, vecOf(dOld), vecOf(dState));
          VecNorm(solidWork, NORM_2, &gi);
          geoChange = (gi > 0.0) ? static_cast<Real>(gd / gi) : static_cast<Real>(gd);
        }
        if (isRoot && cfg.geometryIterations > 1)
          Alert::Info() << "  geometry pass " << geoPass
                        << "  |d - d_geo|/|d - d^n| = " << geoChange << Alert::Raise;
        if (geoChange <= cfg.geometryRelTolerance ||
          geoPass + 1 == cfg.geometryIterations)
          break;
        dGeo = dState;
      } // geometry passes
      if (isRoot)
        Alert::Info() << "  Newton-GMRES: " << geoPassesDone << " geometry pass(es), "
                      << newtonItsTotal << " Newton, " << gmresIts << " GMRES, "
                      << fluidKrylovIts << " fluid Krylov iterations" << Alert::Raise;

      // Fluid state of the last fluid solve (consistent with d_k).
      u.getSolution().setData(
        fluidState, flow.getFieldOffset(0, u.getSolution().getData()));
      p.getSolution().setData(
        fluidState, flow.getFieldOffset(1, p.getSolution().getData()));
      uCur.setData(u.getSolution().getData());
      pCur.setData(p.getSolution().getData());

      newmark.update(dState);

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

      // The velocities of the two sides differ by the geometry, which follows the wall
      // only up to the tolerance of its iterations.
      const auto slip = uCur - meshVelocity;
      const Real qInterfaceSlip =
        boundary.integrate(Dot(slip, normalFluid), BoundaryFluid::FSI);
      const Real slipRms =
        std::sqrt(boundary.integrate(Dot(slip, slip), BoundaryFluid::FSI) /
          boundary.measure(BoundaryFluid::FSI));

      {
        PetscReal pMin = 0.0, pMax = 0.0;
        VecMin(pCur.getData(), PETSC_NULLPTR, &pMin);
        VecMax(pCur.getData(), PETSC_NULLPTR, &pMax);
        if (isRoot)
          Alert::Info() << "  [diag] p in [" << pMin << ", " << pMax << "] Pa"
                        << "  mass(qIn+qOut) = " << (qIn + qOutSum)
                        << "  slip(RMS|u_f-v_G|) = " << slipRms << " m/s"
                        << "  int(u_f-v_G).n = " << qInterfaceSlip << " m^3/s"
                        << "  | coupling: Newton iterations = " << newtonItsTotal
                        << "  |R|/|d - d^n| = " << newtonRes << Alert::Raise;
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

      if (step % cfg.outputEvery == 0 || step == cfg.nsteps)
      {
        wallStress.update();
        xdmf_fluid.write(s.t).flush();
        xdmf_solid.write(s.t).flush();
      }

      if (isRoot)
      {
        writeValues(csv, ventricle, qIn, qOutSum, qOut, outlets);
        csv << ',' << slipRms << ',' << qInterfaceSlip << ',' << newtonRes << ','
            << newtonItsTotal << ',' << gmresIts << '\n';
        csv.flush();
      }
    }

    xdmf_fluid.close();
    xdmf_solid.close();
    for (::Vec* v : {&newtonState, &newtonResidual, &newtonUpdate, &solidWork, &solidZero,
           &solidTangentDisp, &solidFreeMask, &fluidRhs, &fluidState, &fluidTangent})
      VecDestroy(v);
    if (AD)
      MatDestroy(&AD);
    MatDestroy(&jacobian);
    KSPDestroy(&kspNewton);
    KSPDestroy(&kspFluid);
    if (blockScatter)
      VecScatterDestroy(&blockScatter);
    return EXIT_SUCCESS;
  });
}

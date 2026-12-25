/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Explicit_PoroElastic_MPI.cpp
 * @brief Coronary artery with an elastic wall and the poroelastic ventricle, with a
 *        staggered coupling, on several processes.
 *
 * The blood (P1/P1) moves in the lumen and the wall (P1) is a layered Yeoh solid. The
 * artery and the reduced ventricle of Rodin/Heart/PoroelasticSphere form a closed loop
 * with the values of the step before:
 *   ventricle -> artery : the arterial pressure enters the lumen, the pressure of the
 *                         tissue is the reference of the outlets, and the displacement
 *                         of the wall of the ventricle moves the patch in contact;
 *   artery -> ventricle : the flow through the inlet leaves the aorta, and the flow
 *                         q_v of the outlets feeds the tissue.
 * Outlet i has a resistance R_a, taken in the new step, and a compartment:
 *   p_out = p_c + R_a chi_a Q,   C dp_tm/dt = Q - q_v,   p_tm = p_c - p_tissue,
 *   q_v = max(p_tm, 0) / (R_v chi_v).
 * -coronary_scenario {healthy, aortic_stenosis, hyperviscosity, lvh} changes the blood
 * and the ventricle; see Copos/Ventricle/PoroelasticLV.h.
 *
 * The step of the fluid is OseenStep with orthogonal subscales: BDF1, transport and
 * viscosity of the step before, and the exact change of volume of the moving mesh. The
 * wall follows Newmark. A Robin condition on each side couples them (Burman, Durst,
 * Fernandez, Guzman and Ruz 2025):
 *   wall  : P n_s + alpha v = alpha u_f + T,
 *   fluid : J sigma n_f + alpha u_f = alpha v - T,
 *   T <- T + alpha (u_f - v),
 * with v = (d^{n+1} - d^n) / dt the velocity of the interface, T the traction per
 * reference area and J = dS / dS_0. When the iterations converge, u_f = v and
 * P n_s = -J sigma n_f for any alpha. IQN-ILS accelerates them.
 *
 * The meshes of the fluid and of the wall are divided on their own, and their nodes on
 * the interface coincide. Each linear problem has a prefix for its options:
 *   coronary_fluid_   blood                      GMRES(200), ASM(1) with ILU(1)
 *   coronary_solid_   Newton of the wall         LU of MUMPS
 *   coronary_ale_     motion of the fluid mesh   CG with GAMG
 *   coronary_aux_     two harmonic fields        CG with GAMG
 *   coronary_mass_    gradient of the velocity   CG with Jacobi
 *
 *   mpirun -n 50 CoronaryArtery_Explicit_PoroElastic_MPI -coronary_scenario healthy
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <filesystem>
#include <fstream>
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
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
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

  /// @brief Parameters of the coupling.
  struct Config : PoroelasticArtery
  {
    /// Steps between two outputs of the fields. The CSV has all the steps.
    size_t outputEvery = 10;

    size_t couplingIterations = 1;

    /// Relative residual of the interface fixed point (T, g) that ends the coupling
    /// iterations of a step (see the IQN-ILS loop).
    Real couplingTolerance = 1.0e-4;

    /// IQN-ILS acceleration of the Robin-Robin iterations (0: plain sweeps).
    size_t couplingIQN = 1;

    /// IQN-ILS(q): secant columns of the last q time steps are reused.
    size_t couplingIQNReuse = 4;

    /// Maximum number of IQN-ILS columns kept (oldest dropped first).
    size_t couplingIQNColumns = 40;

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
    readOption("-coronary_output_every", cfg.outputEvery, 1);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance, 0.0);
    readOption("-coronary_coupling_iqn", cfg.couplingIQN);
    readOption("-coronary_coupling_iqn_reuse", cfg.couplingIQNReuse);
    readOption("-coronary_coupling_iqn_columns", cfg.couplingIQNColumns, 1);
    readOption("-coronary_robin_alpha", cfg.robinAlpha);
    readOption("-coronary_robin_gamma", cfg.robinGamma);
  }
} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    // Fluid saddle point (stabilized P1/P1, BDF1 mass, non-symmetric): restarted
    // GMRES with additive Schwarz / ILU blocks, scale-free tolerance.
    Copos::Run::setDefaultOption("-coronary_fluid_ksp_type", "gmres");
    Copos::Run::setDefaultOption("-coronary_fluid_ksp_gmres_restart", "200");
    Copos::Run::setDefaultOption("-coronary_fluid_ksp_rtol", "1e-8");
    Copos::Run::setDefaultOption("-coronary_fluid_ksp_max_it", "2000");
    Copos::Run::setDefaultOption("-coronary_fluid_pc_type", "asm");
    Copos::Run::setDefaultOption("-coronary_fluid_pc_asm_overlap", "1");
    Copos::Run::setDefaultOption("-coronary_fluid_sub_pc_type", "ilu");
    Copos::Run::setDefaultOption("-coronary_fluid_sub_pc_factor_levels", "1");

    // Harmonic lifts (ALE, contact weight, transmural coordinate): SPD.
    Copos::Run::setDefaultOption("-coronary_ale_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_ale_pc_type", "gamg");
    Copos::Run::setDefaultOption("-coronary_ale_ksp_rtol", "1e-10");
    Copos::Run::setDefaultOption("-coronary_aux_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_aux_pc_type", "gamg");
    Copos::Run::setDefaultOption("-coronary_aux_ksp_rtol", "1e-10");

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
      cfg.resultsDir = "results_poroelastic_" + scenario.name;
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

    // Reference measure of the fluid FSI faces of the shard (owned and
    // ghost); J_G = |face| / |face_0|.
    const std::size_t fluidFaceCount =
      meshFluid.getShard().getPolytopeCount(meshFluid.getDimension() - 1);
    std::vector<Real> fluidFaceReferenceMeasure(fluidFaceCount, 0.0);
    std::vector<Real> fluidFaceInverseStretch(fluidFaceCount, 1.0);
    for (auto it = meshFluid.getFace(); it; ++it)
      if (it->getAttribute() == BoundaryFluid::FSI)
        fluidFaceReferenceMeasure[it->getIndex()] = it->getMeasure();
    auto updateInterfaceStretch = [&]() {
      for (auto it = meshFluid.getFace(); it; ++it)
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
    xdmf_fluid.add("InterfaceTraction", tractionTransfer);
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
      csv << ",e_interface,slip_rms,q_interface_slip,coupling_rel,coupling_its\n";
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

    const Real betaN = cfg.newmarkBeta;
    const Real gammaN = cfg.newmarkGamma;
    const Real solidMass = cfg.solidDensity / (betaN * dt * dt);
    const Real solidVelocityCoeff = gammaN / (betaN * dt);

    const Real robinAlpha =
      cfg.robinAlpha > 0.0 ? cfg.robinAlpha : cfg.robinGamma * cfg.getWallImpedance();
    if (isRoot)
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

    // Interface transfers through one solid -> fluid VecScatter of the
    // conforming interface nodes (built on the reference configuration).
    const InterfaceScatter interfaceScatter(dIter,
      {BoundarySolid::FSI, BoundarySolid::FSIRing}, wallDisplacementFluid,
      {BoundaryFluid::FSI, BoundaryFluid::FSIRing});
    if (isRoot)
      std::cout << "FSI interface: " << interfaceScatter.getSize() << " vertex pair(s)\n";

    // Mask of the interface DOFs on the fluid side (1 on Gamma, 0 elsewhere).
    PETSc::Variational::GridFunction interfaceMask(uh);
    PETSc::Variational::GridFunction interfaceTmp(uh);
    // Interface fixed-point iterates on the fluid nodes (IQN-ILS loop).
    PETSc::Variational::GridFunction interfaceTraction(uh);
    PETSc::Variational::GridFunction robinDataFluid(uh);
    {
      PETSc::Variational::GridFunction onesSolid(dh);
      onesSolid = VectorFunction(dim, [&](const Point&) {
        Math::SpatialVector<Real> o(dim);
        o.setConstant(1.0);
        return o;
      });
      interfaceScatter.copyToFluid(onesSolid, interfaceMask);
    }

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
      dIter.setData(dState.getData());
      // Attachment target -contactWeight (y - y_0) about the preloaded wall: without it
      // the penalty would pull the preloaded contact patch back to d.n = 0.
      if (cfg.subtractHeartHandoffOffset)
        dHandoff.setData(dState.getData());
      interfaceScatter.copyToFluid(dIter, wallDisplacementFluid);
      lift.start();
      updateInterfaceStretch();

      // Seed the fluid pressure at p0 and the Robin traction with the
      // follower load of the prestress, so the wall is balanced at hand-off.
      pOld = handoffPressure;
      pCur = handoffPressure;
      Copos::Flow::setPressureTraction(tractionTransfer, handoffPressure, normalFluid,
        inverseStretchFn, BoundaryFluid::FSI);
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
    // IQN-ILS secant columns (residual and output differences of the
    // interface fixed point), newest first, kept across time steps.
    struct IQNColumn
    {
      std::array<::Vec, 2> V, W;
      size_t step;
    };
    std::deque<IQNColumn> iqnColumns;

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

      if (isRoot)
      {
        Alert::Info() << "Coronary explicit ALE FSI step " << step << " / " << cfg.nsteps
                      << "  (coupling iterations: " << cfg.couplingIterations << ")"
                      << Alert::Raise;
        printState(ventricle, heartMotion);
      }

      Real lastRel = 0.0;
      size_t couplesDone = 0;

      // Interface fixed point x = (T, g) on the fluid interface nodes:
      // T the variational fluid reaction, g = T + alpha u_f the Robin datum
      // of the solid. One sweep x -> H(x): solid(g) -> ALE -> fluid(T) ->
      //   T~ = T + alpha (u_f - v_G),   g~ = T~ + alpha u_f   (masked to Gamma).
      // At the fixed point u_f = v_G (kinematic) and the solid receives the
      // fluid traction (dynamic), whatever alpha. IQN-ILS (Degroote et al.
      // 2009) accelerates the sweeps; the step ends when
      // |H(x) - x| <= tol |H(x)| or after couplingIterations sweeps.
      interfaceTmp = uCur;
      interfaceTmp *= robinAlpha;
      interfaceTmp += tractionTransfer;
      interfaceTmp *= interfaceMask;
      robinDataFluid = interfaceTmp;
      interfaceScatter.copyToSolid(robinDataFluid, robinDataSolid);

      std::array<::Vec, 2> iqnPrevR{nullptr, nullptr}, iqnPrevH{nullptr, nullptr};
      const auto vecOf = [](auto& gf) -> ::Vec {
        std::as_const(gf).flush();
        gf.flush();
        return gf.getData();
      };
      const auto newPair = [&]() {
        std::array<::Vec, 2> v{nullptr, nullptr};
        VecDuplicate(vecOf(tractionTransfer), &v[0]);
        VecDuplicate(vecOf(tractionTransfer), &v[1]);
        return v;
      };
      const auto freePair = [](std::array<::Vec, 2>& v) {
        for (auto& x : v)
          if (x)
            VecDestroy(&x);
      };
      const auto dotPair = [](const std::array<::Vec, 2>& a,
                             const std::array<::Vec, 2>& b) {
        PetscScalar d0 = 0, d1 = 0;
        VecDot(a[0], b[0], &d0);
        VecDot(a[1], b[1], &d1);
        return static_cast<Real>(PetscRealPart(d0) + PetscRealPart(d1));
      };
      // IQN-ILS(q): drop the columns older than q steps.
      while (!iqnColumns.empty() &&
        (cfg.couplingIQN == 0 || iqnColumns.back().step + cfg.couplingIQNReuse < step))
      {
        freePair(iqnColumns.back().V);
        freePair(iqnColumns.back().W);
        iqnColumns.pop_back();
      }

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
        couplesDone = couple;
        dIter = dState;
        newmark.update(dIter);

        if (isRoot)
          Alert::Info() << "  coupling iterate " << couple << " / "
                        << cfg.couplingIterations
                        << "  relative displacement change = " << rel << Alert::Raise;

        interfaceScatter.copyToFluid(dIter, wallDisplacementFluid);
        lift.move(dt);
        updateInterfaceStretch();

        subscales.setTransport(uOld, meshVelocity);
        flow.assemble().setFieldSplits();

        Copos::Run::solve(flow, "coronary_fluid_");
        uCur.setData(u.getSolution().getData());
        pCur.setData(p.getSolution().getData());

        // Sweep output H(x) = (T~, g~).
        interfaceTraction = uCur;
        interfaceTraction -= meshVelocity;
        interfaceTraction *= interfaceMask;
        interfaceTraction *= robinAlpha;
        interfaceTraction += tractionTransfer; // T~
        interfaceTmp = uCur;
        interfaceTmp *= robinAlpha;
        interfaceTmp += interfaceTraction;
        interfaceTmp *= interfaceMask; // g~

        std::array<::Vec, 2> H = newPair(), R = newPair();
        VecCopy(vecOf(interfaceTraction), H[0]);
        VecCopy(vecOf(interfaceTmp), H[1]);
        VecWAXPY(R[0], -1.0, vecOf(tractionTransfer), H[0]); // r = H(x) - x
        VecWAXPY(R[1], -1.0, vecOf(robinDataFluid), H[1]);
        const Real rNorm = std::sqrt(std::max(Real(0), dotPair(R, R)));
        const Real hNorm = std::sqrt(std::max(Real(0), dotPair(H, H)));
        lastRel = (hNorm > 0) ? rNorm / hNorm : rNorm;
        if (isRoot)
          Alert::Info() << "  coupling iterate " << couple
                        << "  interface residual |H(x)-x|/|H(x)| = " << lastRel
                        << Alert::Raise;

        const bool done =
          (lastRel <= cfg.couplingTolerance) || (couple == cfg.couplingIterations);

        // Next interface data: plain sweep x <- H(x) on the first iterate,
        // at convergence and without IQN; otherwise the IQN-ILS update
        //   x <- H_k + W c,  c = argmin |V c + r_k|,
        // V, W the differences of residuals / outputs of this step.
        std::array<::Vec, 2> X = newPair();
        VecCopy(H[0], X[0]);
        VecCopy(H[1], X[1]);
        if (cfg.couplingIQN > 0 && iqnPrevR[0])
        {
          // New secant pair of this step (also kept when the step converges,
          // for the next steps).
          IQNColumn col{newPair(), newPair(), step};
          VecWAXPY(col.V[0], -1.0, iqnPrevR[0], R[0]);
          VecWAXPY(col.V[1], -1.0, iqnPrevR[1], R[1]);
          VecWAXPY(col.W[0], -1.0, iqnPrevH[0], H[0]);
          VecWAXPY(col.W[1], -1.0, iqnPrevH[1], H[1]);
          if (dotPair(col.V, col.V) > 0.0)
            iqnColumns.push_front(col);
          else
          {
            freePair(col.V);
            freePair(col.W);
          }
          while (iqnColumns.size() > cfg.couplingIQNColumns)
          {
            freePair(iqnColumns.back().V);
            freePair(iqnColumns.back().W);
            iqnColumns.pop_back();
          }
        }
        if (!done && cfg.couplingIQN > 0 && !iqnColumns.empty())
        {
          const size_t m = iqnColumns.size();
          Eigen::MatrixXd G(m, m);
          Eigen::VectorXd b(m);
          for (size_t i = 0; i < m; ++i)
          {
            b(i) = -dotPair(iqnColumns[i].V, R);
            for (size_t j = 0; j <= i; ++j)
              G(i, j) = G(j, i) = dotPair(iqnColumns[i].V, iqnColumns[j].V);
          }
          Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(G);
          qr.setThreshold(1e-12);
          const Eigen::VectorXd c = qr.solve(b);
          if (c.allFinite())
            for (size_t i = 0; i < m; ++i)
            {
              VecAXPY(X[0], c(i), iqnColumns[i].W[0]);
              VecAXPY(X[1], c(i), iqnColumns[i].W[1]);
            }
        }
        freePair(iqnPrevR);
        freePair(iqnPrevH);
        iqnPrevR = R;
        iqnPrevH = H;

        // x <- X: fluid reaction T and solid datum g.
        VecCopy(X[0], vecOf(tractionTransfer));
        tractionTransfer *= Real(1.0);
        VecCopy(X[1], vecOf(robinDataFluid));
        robinDataFluid *= Real(1.0);
        freePair(X);
        interfaceScatter.copyToSolid(robinDataFluid, robinDataSolid);

        if (done)
          break;
      }
      freePair(iqnPrevR);
      freePair(iqnPrevH);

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
        if (isRoot)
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

      if (step % cfg.outputEvery == 0 || step == cfg.nsteps)
      {
        wallStress.update();
        xdmf_fluid.write(s.t).flush();
        xdmf_solid.write(s.t).flush();
      }

      if (isRoot)
      {
        writeValues(csv, ventricle, qIn, qOutSum, qOut, outlets);
        csv << ',' << eInterface << ',' << slipRms << ',' << qInterfaceSlip << ','
            << lastRel << ',' << couplesDone << '\n';
        csv.flush();
      }
    }

    xdmf_fluid.close();
    xdmf_solid.close();
    for (auto& col : iqnColumns)
      for (auto* pair : {&col.V, &col.W})
        for (auto& v : *pair)
          if (v)
            VecDestroy(&v);
    return EXIT_SUCCESS;
  });
}

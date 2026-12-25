/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Monolithic_PoroElastic_MPI.cpp
 * @brief Monolithic (Newton-GMRES) coronary FSI coupled to the 0D poroelastic LV.
 *
 * Built on CoronaryArtery_Explicit_PoroElastic_MPI.cpp (same model, meshes,
 * 0D closed loop, options and outputs). The Robin-Robin partitioned coupling
 * is replaced by the Dirichlet-Neumann Newton method of Fernandez &
 * Moubachir (INRIA RR-5085): per time step the interface equation
 *   R(d) = d - S(F(d)) = 0
 * is solved by Newton with a Jacobian-free GMRES. F is the Oseen fluid
 * (linear: semi-implicit convection) with the kinematic Dirichlet condition
 * u = (d - d^n)/dt on Gamma; S the nonlinear solid (SNES) loaded by the
 * variational fluid reaction (A_N x - b_N on Gamma). The geometry is
 * EXPLICIT (first-order predictor d^n + dt v^n by default, see
 * -coronary_geometry_predictor), so the shape derivatives of eq. (18) vanish
 * and the fluid tangent problem is eq. (15) with du|_Gamma = z/dt only; the
 * solid tangent reuses the factorization of the last solid Newton step.
 * Explicit as well: geometry, mesh velocity, VMS projections, viscosity
 * lag, 0D boundary data and outlet compartments.
 * Prefixes: coronary_newton_ (outer GMRES), coronary_fluid_ (fluid KSP on
 * the Dirichlet operator), coronary_solid_, coronary_ale_, coronary_aux_,
 * coronary_mass_. Options: -coronary_newton_max_iterations,
 * -coronary_newton_rtol (|R|/|d - d^n|), -coronary_newton_atol [m],
 * -coronary_geometry_predictor 0|1|2 (geometry from d^n | d^n + dt v^n |
 * full Newmark predictor; the order-2 one injects energy over cycles),
 * -coronary_geometry_iterations K (default 3), -coronary_geometry_rtol:
 * SEMI-IMPLICIT geometry. Within a step, Newton-GMRES is solved on the
 * frozen domain Omega(d_geo); then d_geo <- d and the step is re-solved,
 * until |d - d_geo| / |d - d^n| <= rtol or K passes. Each pass keeps the
 * shape derivatives out of the Jacobian (fixed point on the geometry only);
 * K = 1 recovers the explicit-geometry scheme.
 *
 * --- Explicit (Robin-Robin) original: ------------------------------------
 *
 * Same model, coupling and options as the sequential example; the fluid and
 * solid meshes are partitioned independently over the ranks (Sharder), every
 * form is assembled in parallel, and the interface fields travel through a
 * PETSc VecScatter built once from the reference coordinates of the
 * conforming interface nodes (solid -> fluid forward, fluid -> solid reverse).
 * Each problem has its own options prefix:
 *   coronary_fluid_  Oseen/VMS saddle point   (default GMRES + block Jacobi/ILU)
 *   coronary_solid_  Newton of the wall (SNES) (default LU / MUMPS)
 *   coronary_ale_    harmonic ALE lift          (default CG + GAMG)
 *   coronary_aux_    contact / transmural fields (default CG + GAMG)
 *   coronary_mass_   gradient and wall load    (default CG + Jacobi)
 *
 *   mpirun -n 50 ./CoronaryArtery_Explicit_PoroElastic_MPI -coronary_scenario healthy
 *
 * Explicit (staggered) PETSc coronary ALE FSI, P1/P1 fluid and P1 solid,
 * coupled in a CLOSED LOOP to the 0D poroelastic left ventricle
 * (Rodin/Heart/PoroelasticSphere).
 *
 * Closed loop (all exchanges lagged one step, staggered), Sec. 5.3:
 *   0D -> 3D : inlet pressure p_in = p_ar; effective pore pressure p~ as the
 *              reference of every outlet compartment; mid-surface
 *              displacement y as the target -l y of the myocardial attachment.
 *   3D -> 0D : the inlet flux q_in is drawn from the proximal Windkessel node;
 *              the compartment discharge sum_i q_v,i is the myocardial supply
 *              Q_ar of V_w0 dPhi/dt = Q_ar - Q_ven (and sets the pore shear).
 *   Outlet i : p_out = p_c + R_a chi_a Q (resistive part implicit),
 *              C dp_tm/dt = Q - q_v, q_v = max(p_tm, 0) / (R_v chi_v),
 *              p_tm = p_c - p~.
 *
 * One Carreau-Yasuda blood law (Table 1) feeds the 3D flow, the outlet
 * compartments, the pore drainage and the Windkessel; -coronary_scenario
 * {healthy, aortic_stenosis, hyperviscosity, lvh} modifies it or the cardiac
 * parameters consistently at all scales (CoronaryArtery/PoroelasticLV.h).
 *
 * Fluid: BDF1 on the moving mesh with the exact geometric conservation law
 * (OseenStep), IMEX (lagged transport, viscosity and projections), orthogonal
 * subscales (SplitSubscales: dynamic convective subscale kept per cell,
 * grad-div and projected pressure gradient).  Solid: graded Yeoh, total
 * Lagrangian, Newmark.  Coupling: Robin-Robin (Burman, Durst, Fernandez,
 * Guzman & Ruz 2025) on the conforming interface, transferred node by node:
 *   solid : P n_s + alpha v_G = alpha u_f + T,
 *   fluid : J_G sigma n_f + alpha u_f = alpha v_G - T,
 *   T <- T + alpha (u_f - v_G)        (variational fluid reaction),
 * with v_G = (d^{n+1} - d^n)/dt the BDF1 interface rate shared by both sides
 * (= ALE mesh velocity on Gamma), T the traction per reference area and
 * J_G = dS/dS_0.  The fixed point has u_f = v_G and P n_s = -J_G sigma n_f.
 * The recovered velocity gradient only serves WSS diagnostics.
 *
 * Attributes: fluid FSI 2, inlet 4, outlets 7,8,9,10,14,15; solid FSI 1,
 * inlet 150, outlets 151..156; 99 = clamped ring band; 101 = heart contact.
 */

#include <algorithm>
#include <array>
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

#include "Copos/Coronary/DistributedMesh.h"
#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MassSolver.h"
#include "Copos/Flow/MeshTransport.h"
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
      Alert::Info() << "Scenario '" << scenario.name << "': aortic conductance x"
                    << scenario.aorticConductance << ", blood viscosity x"
                    << scenario.bloodViscosity << ", wall thickness x"
                    << scenario.wallThickness << ", passive stiffness x"
                    << scenario.passiveStiffness << ", vascular compliance x"
                    << scenario.storageCompliance << ", permeability x"
                    << scenario.permeability << "  -> " << cfg.resultsDir << Alert::Raise;

    // The resolved tree feeds the muscle of the ventricle and takes its blood from the
    // aorta, with the flows of the step before.
    CoupledVentricle ventricle(scenario, cfg.lumpedSupplyConductance);
    auto& model = ventricle.getModel();
    const PerfusionPressures start = ventricle.warmUp(cfg, scenario.bloodViscosity);
    if (isRoot)
      Alert::Info() << "[0D] warm-up: " << cfg.zeroDWarmupCycles << " cycle(s), "
                    << "p_ar=" << start.arterial << " Pa  p~=" << start.tissue
                    << " Pa  phi=" << model.getState().phi << "  y=" << model.getState().y
                    << " m" << Alert::Raise;

    // The vessels after the outlets belong to the artery, so the healthy ventricle sets
    // them in every scenario.
    PerfusionPressures rest = start;
    if (scenario.name != "healthy" && cfg.zeroDWarmupCycles > 0)
    {
      rest = CoupledVentricle(Scenario::make("healthy"), 0.0).warmUp(cfg, 1.0);
      if (isRoot)
        Alert::Info() << "[calib] healthy reference budget: p_ar=" << rest.arterial
                      << " Pa  p~=" << rest.tissue << " Pa" << Alert::Raise;
    }

    const Real dt = cfg.dt;

    // The faces of the wall that touch the inlet get their own label. They are clamped.
    // The ends of the outlets are free, with springs and dampers.
    std::size_t fluidRingFaces = 0, solidRingFaces = 0;
    MeshType meshFluid =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, [&](LocalMesh& mesh) {
        fluidRingFaces =
          tagRing(mesh, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
      });
    const size_t dimFluid = meshFluid.getSpaceDimension();

    MeshType meshSolid =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, [&](LocalMesh& mesh) {
        solidRingFaces =
          tagRing(mesh, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
      });
    const size_t dimSolid = meshSolid.getSpaceDimension();

    const size_t dim = dimFluid;

    if (isRoot)
      std::cout << "FSI ring band: fluid=" << fluidRingFaces
                << " face(s), solid=" << solidRingFaces << " face(s)\n";

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(meshFluid);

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
    PETSc::Variational::GridFunction one(ph);

    PETSc::Variational::GridFunction aleDisp(uh);
    PETSc::Variational::GridFunction aleDispOld(uh);
    PETSc::Variational::GridFunction meshVelocity(uh);

    PETSc::Variational::GridFunction dState(dh);
    PETSc::Variational::GridFunction dOld(dh);
    PETSc::Variational::GridFunction etaState(dh);
    PETSc::Variational::GridFunction dPred(dh);
    PETSc::Variational::GridFunction dGeo(dh);
    PETSc::Variational::GridFunction vPred(dh);
    PETSc::Variational::GridFunction solidVelocity(dh);
    PETSc::Variational::GridFunction solidAcceleration(dh);
    PETSc::Variational::GridFunction solidVelocityOld(dh);
    PETSc::Variational::GridFunction solidAccelerationOld(dh);
    // Prestressed displacement at the hand-off: reference of the attachment
    // target when the hand-off offset is subtracted.
    PETSc::Variational::GridFunction dHandoff(dh);

    // wallDisplacementFluid: solid displacement on the fluid interface nodes.
    // solidTraction: traction of the fluid per reference area of the solid.
    PETSc::Variational::GridFunction wallDisplacementFluid(uh);
    PETSc::Variational::GridFunction solidTraction(dh);

    PETSc::Variational::TrialFunction l(lh);
    PETSc::Variational::TestFunction t(lh);

    // Transmural coordinate xi (0 lumen, 1 adventitia), harmonic.
    PETSc::Variational::TrialFunction xiT(lh);
    PETSc::Variational::TestFunction xiTest(lh);
    PETSc::Variational::GridFunction xi(lh);
    xi = 0.5;

    auto zero = VectorFunction(dim, [&](const Point&) {
      Math::SpatialVector<Real> value(dim);
      value.setZero();
      return value;
    });

    uOld = zero;
    pOld = 0.0;
    one = 1.0;
    dState = zero;
    dOld = zero;
    etaState = zero;
    dPred = zero;
    dGeo = zero;
    vPred = zero;
    solidVelocity = zero;
    solidAcceleration = zero;
    solidVelocityOld = zero;
    solidAccelerationOld = zero;
    dHandoff = zero;
    aleDisp = zero;
    aleDispOld = zero;
    meshVelocity = zero;
    wallDisplacementFluid = zero;
    solidTraction = zero;

    uOld.setName("FluidVelocity");
    pOld.setName("FluidPressure");
    dState.setName("Displacement");
    solidVelocity.setName("SolidVelocity");
    meshVelocity.setName("ALEMeshVelocity");
    aleDisp.setName("ALEDisp");

    // Stress on the wall for the output. Nothing else uses it.
    WallStress wallStress(
      uOld, pOld, cfg.viscosity, BoundaryFluid::FSI, "coronary_mass_");

    IO::XDMF xdmf_fluid(comm, xdmfBasename + "fluid", RootRank);
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", wallStress.getTraction());
    xdmf_fluid.add("ALEDisp", aleDisp);
    xdmf_fluid.add("shearStress", wallStress.getShear());
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(comm, xdmfBasename + "solid", RootRank);
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", solidVelocity);
    xdmf_solid.write(0.0).flush();

    IO::XDMF xdmf_laplacian(comm, xdmfBasename + "laplacian", RootRank);
    xdmf_laplacian.setMesh(meshSolid);
    xdmf_laplacian.add("laplacian", l.getSolution());

    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    if (isRoot)
    {
      csv.open(csvPath);
      writeColumns(csv);
      csv << ",slip_rms,q_interface_slip,coupling_rel,coupling_its,gmres_its\n";
    }

    // Areas of the outlets and calibration of the vessels after them.
    std::map<Attribute, TissueOutlet> wk;
    {
      PETSc::Variational::TestFunction qCal(ph);
      LinearForm<PressureFES, ::Vec> calForm(qCal);
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        calForm = BoundaryIntegral(one, qCal).over(tag);
        calForm.assemble();
        wk[tag].area = std::max<Real>(calForm(one), 1e-12);
      }
    }
    const TubeViscosity tubeViscosity(cfg.viscosity);
    calibrateOutlets(cfg, tubeViscosity, rest, start, isRoot, wk);

    Real pinValue = start.arterial;
    std::map<Attribute, Real> outletPressureValue;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outletPressureValue[outlet] = wk.at(outlet).pc;

    auto pin = RealFunction([&](const Point&) { return pinValue; });
    const auto pout = RealFunction([&](const Point& x) {
      return outletPressureValue.at(*x.getPolytope().getAttribute());
    });

    const Real betaN = cfg.newmarkBeta;
    const Real gammaN = cfg.newmarkGamma;
    const Real solidMass = cfg.solidDensity / (betaN * dt * dt);
    const Real solidVelocityCoeff = gammaN / (betaN * dt);

    const Real yeohC1 = 80000.0;
    const Real yeohC2 = 400000.0;
    const Real yeohC3 = 5000000.0;
    const Real yeohKappa = 12000000.0;

    const auto& cy = cfg.viscosity;
    const Real gammaReg = cy.gammaRegularization;

    const auto normalFluid = BoundaryNormal(meshFluid);

    // The factor of each layer multiplies the whole energy, so the tangent is exact.
    const auto wallGrade = [&](const Point& pt) { return cfg.layers(xi.getValue(pt)); };

    Rodin::Examples::Heart::GradedYeoh law(
      Solid::Yeoh(yeohC1, yeohC2, yeohC3, yeohKappa), wallGrade);
    Solid::InternalVirtualWorkTangent solidTangent(law, d, w, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, w, dState);

    PETSc::Variational::GridFunction uCur(uh);
    PETSc::Variational::GridFunction pCur(ph);
    uCur = zero;
    pCur = 0.0;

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
    const auto outletBackflow =
      0.5 * cfg.outletBackflowStabilization * cfg.fluidDensity * entering;
    const auto inletBackflow =
      0.5 * cfg.inletBackflowStabilization * cfg.fluidDensity * entering;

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
    SplitSubscales<decltype(uOld), decltype(pOld), decltype(meshVelocity)> subscales(
      flowParameters, ph, uh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);
    // Implicit outlet resistance R_a Phi_a A (u.n)(v.n): the resistive part
    // of p_out is not lagged, so the 0D-3D coupling is stable for any dt.
    const auto outletImpedance = RealFunction([&](const Point& x) {
      const auto& bc = wk.at(*x.getPolytope().getAttribute());
      return cfg.outletResistanceScale * bc.Ra * bc.phiA * bc.area;
    });

    // Interface convective stabilization -(rho/2)((u^n - w).n)(u.v), which
    // balances the convective flux of the wall. It is cubic.
    auto interfaceConvection =
      BoundaryIntegral(0.5 * cfg.fluidDensity * Dot(transport, normalFluid) * Dot(u, v));
    interfaceConvection.over(BoundaryFluid::FSI).setOrder(3);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    const FlatSet<Attribute> solidOutletFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());

    // Inertia, convection, viscosity and velocity stabilization live in one pair
    // of cell integrators; see OseenStep.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) +
      BoundaryIntegral(inletBackflow * Dot(u, v)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(outletBackflow * Dot(u, v)).over(outletFaces) +
      BoundaryIntegral(pin * Dot(v, normalFluid)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(pout * Dot(v, normalFluid)).over(outletFaces) +
      BoundaryIntegral(outletImpedance * Dot(Dot(u, normalFluid) * normalFluid, v))
        .over(outletFaces) +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(Dot(u, normalFluid) * normalFluid, v))
          .over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(duTangential, v)).over(BoundaryFluid::Inlet) -
      interfaceConvection + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    addPressureStabilization(flow, subscales, p, q);

    // Harmonic ALE lift on the reference configuration, element-size stiffened.
    PETSc::Variational::TrialFunction dMove(uh);
    PETSc::Variational::TestFunction vMove(uh);

    RealFunction aleStiffFn = [&](const Point& pp) -> Real {
      if (cfg.aleStiffPower <= 0.0)
        return 1.0;
      const Real hK =
        std::pow(pp.getPolytope().getMeasure(), 1.0 / pp.getPolytope().getDimension());
      return std::pow(cfg.aleRefSize / std::max(hK, 1.0e-30), cfg.aleStiffPower);
    };

    Problem ale(dMove, vMove);
    ale = Integral(aleStiffFn * Jacobian(dMove), Jacobian(vMove)) +
      DirichletBC(dMove, wallDisplacementFluid).on(BoundaryFluid::FSI) +
      DirichletBC(dMove, zero).on(BoundaryFluid::Inlet, BoundaryFluid::FSIRing);
    // The lift is always computed on the reference mesh, so its matrix never changes.
    ale.assemble();
    Solver::KSP aleSolver(ale);
    aleSolver.setPrefix("coronary_ale_");
    // Moves the fluid mesh with a displacement of the wall.
    auto liftWallDisplacement = [&](auto& displacement) {
      interfaceScatter.copyToFluid(displacement, wallDisplacementFluid);
      setVertices(meshFluid, referenceVertices);
      ale.assemble(AssemblyTarget::RHS);
      Copos::Run::solve(aleSolver);
      aleDisp.setData(dMove.getSolution().getData());
      displaceVertices(meshFluid, referenceVertices, aleDisp);
    };

    // 0D heart motion: weak d.n = disp_0D on the contact patch, weighted by
    // the heart-contact laplacian l.
    const auto normalSolid = BoundaryNormal(meshSolid);
    Real disp0D = 0.0;
    Real disp0DOffset = 0.0;
    auto disp0DFn = RealFunction([&](const Point&) { return -disp0D; });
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
        BoundaryIntegral(disp0DFn * l.getSolution(), Dot(w, normalSolid))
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

    // Heart-contact weight: harmonic between the inlet (0) and the outlets.
    Problem laplacian(l, t);
    laplacian = Integral(Grad(l), Grad(t)) +
      DirichletBC(l, RealFunction(0.0)).on(BoundarySolid::Inlet) +
      DirichletBC(l, RealFunction(0.95)).on(BoundarySolid::Outlets[3]) +
      DirichletBC(l, RealFunction(0.85)).on(BoundarySolid::Outlets[4]) +
      DirichletBC(l, RealFunction(0.75))
        .on(BoundarySolid::Outlets[0], BoundarySolid::Outlets[1],
          BoundarySolid::Outlets[2]) +
      DirichletBC(l, RealFunction(0.45)).on(BoundarySolid::Outlets[5]);

    {
      // Collective: every rank assembles, the root prints.
      PETSc::Variational::GridFunction oneSolid(lh);
      oneSolid = 1.0;
      LinearForm<LaplacianFES, ::Vec> solidArea(t);
      auto faceArea = [&](Attribute tag) -> Real {
        solidArea = BoundaryIntegral(oneSolid, t).over(tag);
        solidArea.assemble();
        return solidArea(oneSolid);
      };
      const Real aIn = faceArea(BoundarySolid::Inlet);
      const Real aFsi = faceArea(BoundarySolid::FSI);
      const Real aRing = faceArea(BoundarySolid::FSIRing);
      if (isRoot)
        Alert::Info() << "  [solid-bdr] Inlet(" << BoundarySolid::Inlet
                      << ") area=" << aIn << "  FSI(" << BoundarySolid::FSI
                      << ") area=" << aFsi << "  FSIRing(" << BoundarySolid::FSIRing
                      << ") area=" << aRing << Alert::Raise;
      for (size_t i = 0; i < BoundarySolid::Outlets.size(); ++i)
      {
        const Real aOut = faceArea(BoundarySolid::Outlets[i]);
        if (isRoot)
          Alert::Info() << "  [solid-bdr] Outlet(" << BoundarySolid::Outlets[i]
                        << ") area=" << aOut << Alert::Raise;
      }
    }

    laplacian.assemble();
    Copos::Run::solve(laplacian, "coronary_aux_");

    // xi must be solved before the prestress: the graded law reads it at
    // every quadrature point.
    Problem thickness(xiT, xiTest);
    thickness = Integral(Grad(xiT), Grad(xiTest)) +
      DirichletBC(xiT, RealFunction(0.0)).on(BoundarySolid::FSI) +
      DirichletBC(xiT, RealFunction(1.0))
        .on(BoundarySolid::Outer[0], BoundarySolid::Outer[1]);
    thickness.assemble();
    Copos::Run::solve(thickness, "coronary_aux_");
    xi.setData(xiT.getSolution().getData());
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
    if (cfg.prestressSteps > 0)
    {
      // Static follower-pressure prestress to prestressFraction * p_ar(0);
      // the dynamic loop ramps the remainder over prestressRampSteps.
      const Real p0 = cfg.prestressFraction * start.arterial;
      Real prestressPressure = 0.0;

      PETSc::Variational::TrialFunction dPre(dh);
      PETSc::Variational::TestFunction wPre(dh);
      Solid::InternalVirtualWorkTangent preTangent(law, dPre, wPre, dState);
      Solid::InternalVirtualWorkResidual preInternal(law, wPre, dState);

      Solid::FollowerPressureForce preLoad(prestressPressure, wPre, dState);
      preLoad.over(BoundarySolid::FSI);
      Solid::FollowerPressureTangent preLoadK(prestressPressure, dPre, wPre, dState);
      preLoadK.over(BoundarySolid::FSI);

      Problem prestress(dPre, wPre);
      prestress = preTangent + preInternal + preLoadK + preLoad +
        a * BoundaryIntegral(dPre, wPre).over(solidOutletFaces) +
        a * BoundaryIntegral(dState, wPre).over(solidOutletFaces) +
        DirichletBC(dPre, zero).on(BoundarySolid::Inlet, BoundarySolid::FSIRing);

      prestress.assemble();
      Solver::KSP kspPre(prestress);
      Solver::SNES snesPre(kspPre);
      SNESSetOptionsPrefix(snesPre.getHandle(), "coronary_solid_");
      snesPre.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
      snesPre.setStateUpdate([&](const PETSc::Math::Vector& state) {
        etaState.setData(state, 0);
        dState = dOld;
        dState += etaState;
      });

      // Increment capped in Pa (so the ramp follows the hand-off pressure) and
      // halved on failure, restoring the last converged state each time.
      const size_t steps = std::max<size_t>(cfg.prestressSteps,
        static_cast<size_t>(
          std::ceil(p0 / std::max<Real>(cfg.prestressMaxIncrement, 1.0))));

      ::Vec xSol = prestress.getLinearSystem().getSolution();
      ::Vec xSafe = PETSC_NULLPTR, dSafe = PETSC_NULLPTR;
      VecDuplicate(xSol, &xSafe);
      VecDuplicate(dState.getData(), &dSafe);
      VecCopy(xSol, xSafe);
      VecCopy(dState.getData(), dSafe);

      Real applied = 0.0;
      Real increment = p0 / static_cast<Real>(steps);
      size_t bisections = 0;
      size_t solves = 0;

      while (applied < p0 * (1.0 - 1.0e-12))
      {
        prestressPressure = std::min(applied + increment, p0);
        snesPre.solve();
        ++solves;

        if (snesPre.converged())
        {
          applied = prestressPressure;
          VecCopy(xSol, xSafe);
          VecCopy(dState.getData(), dSafe);
          continue;
        }

        std::as_const(dState).flush();
        dState.flush();
        VecCopy(xSafe, xSol);
        VecCopy(dSafe, dState.getData());
        dState *= Real(1.0); // refresh the ghost values

        if (++bisections > cfg.prestressMaxBisections)
        {
          if (isRoot)
            std::cerr << "Prestress stalled at " << applied << " / " << p0 << " Pa after "
                      << bisections << " increment bisection(s); "
                      << "continuing with the partial prestress state.\n";
          break;
        }
        increment *= 0.5;
      }

      prestressPressure = applied;
      VecDestroy(&xSafe);
      VecDestroy(&dSafe);

      if (isRoot)
        Alert::Info() << "Prestressed wall to " << applied << " / " << p0 << " Pa in "
                      << solves << " solve(s), " << steps << " nominal increment(s), "
                      << bisections << " bisection(s)" << Alert::Raise;

      dOld.setData(dState.getData());
      // Attachment target -l (y - y_0) about the preloaded wall: without it
      // the penalty would pull the preloaded contact patch back to d.n = 0.
      if (cfg.subtractHeartHandoffOffset)
        dHandoff.setData(dState.getData());
      liftWallDisplacement(dState);
      aleDispOld.setData(aleDisp.getData());

      // The fluid starts at the pressure of the prestress.
      handoffPressure = applied;
      pOld = applied;
      pCur = applied;
    }

    using FluxLinearForm = LinearForm<PressureFES, ::Vec>;
    PETSc::Variational::TestFunction qFlux(ph);
    FluxLinearForm flux(qFlux);
    // Integral of a function over the faces of one label.
    const auto integrate = [&](const auto& f, Attribute faces) -> Real {
      flux = BoundaryIntegral(f, qFlux).over(faces);
      flux.assemble();
      return flux(one);
    };

    Real qIn = 0.0;
    std::map<Attribute, Real> qOut;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      qOut[outlet] = 0.0;

    // Closed-loop hand-off: until the first 3D fluxes exist, the 0D model
    // keeps receiving the calibrated resting flows.
    ventricle.arterialFlow = cfg.lcaTargetFlow;
    ventricle.tissueFlow = 0.0;
    for (const auto& [tag, bc] : wk)
      ventricle.tissueFlow += bc.qv;

    // Uniform lumen pressure at the hand-off (the applied prestress load).
    const Real pHandoff = handoffPressure;

    // Objects of the Newton iterations between the fluid and the wall.
    const auto vecOf = [](auto& gf) -> ::Vec {
      std::as_const(gf).flush();
      gf.flush();
      return gf.getData();
    };
    PETSc::Variational::GridFunction interfaceVelocity(uh);
    PETSc::Variational::GridFunction interfaceReaction(uh);
    interfaceVelocity = zero;
    interfaceReaction = zero;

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
      if (!model.step(dt).converged)
      {
        throw std::runtime_error(
          "The ventricle did not converge in step " + std::to_string(step) + ".");
      }

      const auto& s = model.getState();
      // Attachment target -l y (eq. 53): mid-surface displacement by default.
      const Real yHeart = cfg.heartEpicardialDisplacement ? s.yEpi : s.y;

      if (cfg.subtractHeartHandoffOffset)
      {
        if (step == 1)
          disp0DOffset = yHeart;
        disp0D = cfg.heartDisplacementScale * (yHeart - disp0DOffset);
      }
      else
      {
        disp0D = cfg.heartDisplacementScale * yHeart;
      }

      // Boundary pressures ramped from the uniform hand-off pressure of the
      // preloaded lumen to their operating values (inlet and outlets alike),
      // so the first steps see no pressure jump against the seeded state.
      Real sRamp = 1.0;
      if (cfg.prestressRampSteps > 0)
        sRamp = smoothstep(std::min(Real(1.0),
          static_cast<Real>(step - 1) / static_cast<Real>(cfg.prestressRampSteps)));
      auto ramped = [&](Real target) { return pHandoff + sRamp * (target - pHandoff); };

      pinValue = ramped(s.par);
      for (const auto& [tag, bc] : wk)
        outletPressureValue[tag] = ramped(bc.ptm + s.pf);

      // Newmark predictors.
      dPred = dOld;
      auto tmp = solidVelocityOld;
      tmp *= dt;
      dPred += tmp;
      tmp = solidAccelerationOld;
      tmp *= dt * dt * (0.5 - betaN);
      dPred += tmp;

      // Explicit geometry predictor (only moves the fluid domain; the
      // Newmark update of the solid keeps using dPred).
      if (cfg.geometryPredictor >= 2)
        dGeo = dPred;
      else
      {
        dGeo = dOld;
        if (cfg.geometryPredictor == 1)
        {
          tmp = solidVelocityOld;
          tmp *= dt;
          dGeo += tmp;
        }
      }

      vPred = solidVelocityOld;
      tmp = solidAccelerationOld;
      tmp *= dt * (1.0 - gammaN);
      vPred += tmp;

      if (isRoot)
      {
        Alert::Info() << "Coronary monolithic ALE FSI step " << step << " / "
                      << cfg.nsteps << Alert::Raise;
        Alert::Info() << "  [0D] t=" << s.t << " s  p_ar=" << s.par << "  p_v=" << s.pv
                      << "  p~=" << s.pf << " Pa  phi=" << s.phi << "  y=" << s.y
                      << " m  disp0D=" << disp0D << " m"
                      << "  Q_in^lag=" << (ventricle.arterialFlow * 6.0e7) << " mL/min"
                      << "  Q_tissue^lag=" << (ventricle.tissueFlow * 6.0e7) << " mL/min"
                      << Alert::Raise;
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
        liftWallDisplacement(dGeo);
        meshVelocity = aleDisp;
        meshVelocity -= aleDispOld;
        meshVelocity *= 1.0 / dt;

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

      solidAcceleration = dState;
      solidAcceleration -= dPred;
      solidAcceleration *= 1.0 / (betaN * dt * dt);
      solidVelocity = vPred;
      tmp = solidAcceleration;
      tmp *= gammaN * dt;
      solidVelocity += tmp;

      qIn = integrate(Dot(uCur, normalFluid), BoundaryFluid::Inlet);
      Real qOutSum = 0.0;
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        qOut[outlet] = integrate(Dot(uCur, normalFluid), outlet);
        qOutSum += qOut[outlet];
      }

      // The velocities of the two sides differ by the geometry, which follows the wall
      // only up to the tolerance of its iterations.
      const auto slip = uCur - meshVelocity;
      const Real qInterfaceSlip = integrate(Dot(slip, normalFluid), BoundaryFluid::FSI);
      const Real slipRms = std::sqrt(integrate(Dot(slip, slip), BoundaryFluid::FSI) /
        integrate(RealFunction(1.0), BoundaryFluid::FSI));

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
        wk.at(outlet).advance(
          tubeViscosity, cfg.newtonianCalibrationViscosity, s.pf, qOut[outlet], dt);
      }

      ventricle.arterialFlow = -qIn;
      ventricle.tissueFlow = 0.0;
      for (const auto& [tag, bc] : wk)
        ventricle.tissueFlow += bc.qv;

      subscales.advance(uOld, uCur, pCur, meshVelocity);
      uOld.setData(uCur.getData());
      pOld.setData(pCur.getData());
      dOld.setData(dState.getData());
      solidVelocityOld.setData(solidVelocity.getData());
      solidAccelerationOld.setData(solidAcceleration.getData());
      aleDispOld.setData(aleDisp.getData());

      if (step % cfg.outputEvery == 0 || step == cfg.nsteps)
      {
        wallStress.update();
        xdmf_fluid.write(s.t).flush();
        xdmf_solid.write(s.t).flush();
      }

      if (isRoot)
      {
        writeValues(csv, ventricle, qIn, qOutSum, qOut, wk);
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

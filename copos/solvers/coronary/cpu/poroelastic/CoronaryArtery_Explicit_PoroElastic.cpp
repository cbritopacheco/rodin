/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_Explicit_PoroElastic.cpp
 * @brief Coronary FSI coupled in closed loop to the 0D poroelastic sphere.
 *
 * Explicit (staggered) sequential PETSc coronary ALE FSI, P1/P1 fluid and P1
 * solid, coupled in a CLOSED LOOP to the 0D poroelastic left ventricle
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

#include "Rodin/Solid/Integrators/InternalVirtualWorkResidual.h"
#include "Rodin/Solid/Integrators/InternalVirtualWorkTangent.h"
#include "Rodin/Variational/BoundaryIntegral.h"
#include "Rodin/Variational/ForwardDecls.h"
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

#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/NodalAverage.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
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
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    // The mass matrix of the recovered gradient is SPD.
    Copos::Run::setDefaultOption("-coronary_mass_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_mass_pc_type", "jacobi");
    // One unknown serves several loads, and a solve starts from the last solution.
    // The test for divergence would keep it when the new load is far smaller.
    Copos::Run::setDefaultOption("-coronary_mass_ksp_divtol", "1e30");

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
    {
      std::error_code ec;
      std::filesystem::create_directories(cfg.resultsDir, ec);
      if (ec)
        std::cerr << "Warning: could not create results directory '" << cfg.resultsDir
                  << "': " << ec.message() << '\n';
    }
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
      Alert::Info() << "[calib] healthy reference budget: p_ar=" << rest.arterial
                    << " Pa  p~=" << rest.tissue << " Pa" << Alert::Raise;
    }

    const Real dt = cfg.dt;

    MeshType meshFluid = loadMesh(cfg.fluidMeshPath, cfg.meshScale);
    const size_t dimFluid = meshFluid.getSpaceDimension();

    MeshType meshSolid = loadMesh(cfg.solidMeshPath, cfg.meshScale);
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

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(meshFluid);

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
    PETSc::Variational::GridFunction one(ph);
    PETSc::Variational::GridFunction shearWall(uh);
    PETSc::Variational::GridFunction gradRec0(uh);
    PETSc::Variational::GridFunction gradRec1(uh);
    PETSc::Variational::GridFunction gradRec2(uh);

    PETSc::Variational::GridFunction aleDisp(uh);
    PETSc::Variational::GridFunction aleDispOld(uh);
    PETSc::Variational::GridFunction meshVelocity(uh);

    PETSc::Variational::GridFunction dState(dh);
    PETSc::Variational::GridFunction dOld(dh);
    PETSc::Variational::GridFunction dIter(dh);
    PETSc::Variational::GridFunction etaState(dh);
    PETSc::Variational::GridFunction dPred(dh);
    PETSc::Variational::GridFunction vPred(dh);
    PETSc::Variational::GridFunction solidVelocity(dh);
    PETSc::Variational::GridFunction solidAcceleration(dh);
    PETSc::Variational::GridFunction solidVelocityOld(dh);
    PETSc::Variational::GridFunction solidAccelerationOld(dh);
    // Prestressed displacement at the hand-off: reference of the attachment
    // target when the hand-off offset is subtracted.
    PETSc::Variational::GridFunction dHandoff(dh);

    // fluidTraction: recovered traction p n - 2 mu D n (diagnostic only).
    // tractionTransfer: Robin traction T per reference area (exchanged).
    // wallDisplacementFluid: solid displacement on the fluid interface nodes.
    // robinDataSolid: solid Robin datum T + alpha u_f on the solid nodes.
    PETSc::Variational::GridFunction fluidTraction(uh);
    PETSc::Variational::GridFunction tractionTransfer(uh);
    PETSc::Variational::GridFunction wallDisplacementFluid(uh);
    PETSc::Variational::GridFunction robinDataSolid(dh);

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
    shearWall = zero;
    gradRec0 = zero;
    gradRec1 = zero;
    gradRec2 = zero;
    pOld = 0.0;
    one = 1.0;
    dState = zero;
    dOld = zero;
    dIter = zero;
    etaState = zero;
    dPred = zero;
    vPred = zero;
    solidVelocity = zero;
    solidAcceleration = zero;
    solidVelocityOld = zero;
    solidAccelerationOld = zero;
    dHandoff = zero;
    aleDisp = zero;
    aleDispOld = zero;
    meshVelocity = zero;
    fluidTraction = zero;
    tractionTransfer = zero;
    wallDisplacementFluid = zero;
    robinDataSolid = zero;

    uOld.setName("FluidVelocity");
    shearWall.setName("shearStress");
    pOld.setName("FluidPressure");
    dState.setName("Displacement");
    solidVelocity.setName("SolidVelocity");
    meshVelocity.setName("ALEMeshVelocity");
    fluidTraction.setName("FluidTraction");
    tractionTransfer.setName("InterfaceTraction");
    aleDisp.setName("ALEDisp");

    IO::XDMF xdmf_fluid(xdmfBasename + "fluid");
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", fluidTraction);
    xdmf_fluid.add("InterfaceTraction", tractionTransfer);
    xdmf_fluid.add("ALEDisp", aleDisp);
    xdmf_fluid.add("shearStress", shearWall);
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(xdmfBasename + "solid");
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", solidVelocity);
    xdmf_solid.write(0.0).flush();

    IO::XDMF xdmf_laplacian(xdmfBasename + "laplacian");
    xdmf_laplacian.setMesh(meshSolid);
    xdmf_laplacian.add("laplacian", l.getSolution());

    std::ofstream csv;
    csv.open(csvPath);
    writeColumns(csv);
    csv << ",e_interface,slip_rms,q_interface_slip,coupling_rel\n";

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
    calibrateOutlets(cfg, tubeViscosity, rest, start, true, wk);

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

    const Real solidShearEquiv = 2.0 * yeohC1;
    const Real solidYoungEquiv =
      9.0 * yeohKappa * solidShearEquiv / (3.0 * yeohKappa + solidShearEquiv);

    // Robin parameter alpha = gamma sqrt(rho_s E_eq) unless overridden.
    const Real robinAlpha = (cfg.robinAlpha > 0.0)
      ? cfg.robinAlpha
      : cfg.robinGamma * std::sqrt(cfg.solidDensity * solidYoungEquiv);
    Alert::Info() << "Robin parameter alpha = " << robinAlpha
                  << "  (gamma * sqrt(rho_s E_eq), gamma = " << cfg.robinGamma
                  << ", E_eq = " << solidYoungEquiv << " Pa)" << Alert::Raise;
    // BDF1 interface rate v_G = (d - d^n)/dt on both sides of the Robin pair.
    const Real robinRateCoeff = robinAlpha / dt;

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

    // ------------------------------------------------------------------
    // L2 gradient recovery: gradRec_i = Pi_h[row i of grad u].  A P1
    // gradient is elementwise constant; the recovered nodal field is what
    // the wall traction and the WSS are built from, pointwise.
    // ------------------------------------------------------------------
    PETSc::Variational::TrialFunction gradRecTrial(uh);
    PETSc::Variational::TestFunction gradRecTest(uh);
    const auto jacRow0 = VectorFunction(Component(Jacobian(uCur), 0, 0),
      Component(Jacobian(uCur), 0, 1), Component(Jacobian(uCur), 0, 2));
    const auto jacRow1 = VectorFunction(Component(Jacobian(uCur), 1, 0),
      Component(Jacobian(uCur), 1, 1), Component(Jacobian(uCur), 1, 2));
    const auto jacRow2 = VectorFunction(Component(Jacobian(uCur), 2, 0),
      Component(Jacobian(uCur), 2, 1), Component(Jacobian(uCur), 2, 2));
    Problem gradRecProj0(gradRecTrial, gradRecTest);
    gradRecProj0 = Integral(gradRecTrial, gradRecTest) - Integral(jacRow0, gradRecTest);
    Problem gradRecProj1(gradRecTrial, gradRecTest);
    gradRecProj1 = Integral(gradRecTrial, gradRecTest) - Integral(jacRow1, gradRecTest);
    Problem gradRecProj2(gradRecTrial, gradRecTest);
    gradRecProj2 = Integral(gradRecTrial, gradRecTest) - Integral(jacRow2, gradRecTest);

    auto solveMass = [](auto& problem) {
      problem.assemble();
      Solver::KSP ksp(problem);
      ksp.setPrefix("coronary_mass_");
      ksp.solve();
    };

    auto recoverGradient = [&]() {
      solveMass(gradRecProj0);
      gradRec0.setData(gradRecTrial.getSolution().getData());
      solveMass(gradRecProj1);
      gradRec1.setData(gradRecTrial.getSolution().getData());
      solveMass(gradRecProj2);
      gradRec2.setData(gradRecTrial.getSolution().getData());
    };

    // Pointwise wall stress sample at a boundary point of the fluid mesh:
    //   G = recovered grad u,  D = (G + G^T)/2,  gamma = sqrt(2 D:D),
    //   mu = mu_CY(gamma),  t_visc = 2 mu D n,
    //   traction = p n - t_visc (= -sigma_f n_f),  shear = t_visc - (t_visc.n) n.
    struct WallSample
    {
      Math::SpatialVector<Real> traction;
      Math::SpatialVector<Real> shear;
    };
    auto wallSampleAt = [&](const Point& pt) -> WallSample {
      const Math::SpatialVector<Real> nRaw = normalFluid.getValue(pt);
      const auto g0 = gradRec0(pt);
      const auto g1 = gradRec1(pt);
      const auto g2 = gradRec2(pt);

      Math::SpatialVector<Real> n(3);
      Math::SpatialMatrix<Real> G(3, 3);
      for (std::uint8_t j = 0; j < 3; ++j)
      {
        n(j) = nRaw(j);
        G(0, j) = g0(j);
        G(1, j) = g1(j);
        G(2, j) = g2(j);
      }

      Math::SpatialMatrix<Real> D(3, 3);
      Real dd = 0.0;
      for (std::uint8_t i = 0; i < 3; ++i)
        for (std::uint8_t j = 0; j < 3; ++j)
        {
          D(i, j) = 0.5 * (G(i, j) + G(j, i));
          dd += D(i, j) * D(i, j);
        }

      const Real shearRate = std::sqrt(gammaReg * gammaReg + 2.0 * dd);
      const Real mu = cy(shearRate);
      const Real pw = pCur.getValue(pt);

      WallSample s;
      s.shear.resize(3);
      s.traction.resize(3);
      Real tn = 0.0;
      for (std::uint8_t i = 0; i < 3; ++i)
      {
        Real Dn = 0.0;
        for (std::uint8_t j = 0; j < 3; ++j)
          Dn += D(i, j) * n(j);
        s.shear(i) = 2.0 * mu * Dn;
        s.traction(i) = pw * n(i) - s.shear(i);
        tn += s.shear(i) * n(i);
      }
      for (std::uint8_t i = 0; i < 3; ++i)
        s.shear(i) -= tn * n(i);

      if (!isFinite(s.traction) || !isFinite(s.shear))
      {
        static bool reported = false;
        if (!reported)
        {
          reported = true;
          Alert::Warning() << "wallSampleAt: non-finite wall sample; using zero "
                           << "there (warned once)." << Alert::Raise;
        }
        s.traction.setZero();
        s.shear.setZero();
      }
      return s;
    };

    auto tractionFSI =
      VectorFunction(dim, [&](const Point& pt) { return wallSampleAt(pt).traction; });
    auto wallShear =
      VectorFunction(dim, [&](const Point& pt) { return wallSampleAt(pt).shear; });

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
    // Solid displacement -> fluid interface nodes (Dirichlet datum of the lift).
    auto transferWallDisplacement = [&]() {
      for (const auto& row : interfaceDofs)
        for (const auto& [f, sd] : row)
          wallDisplacementFluid[f] = std::as_const(dIter)[sd];
      releaseAccess(dIter);
      releaseAccess(wallDisplacementFluid);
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

    const auto outletBeta = Copos::Flow::entering(transport, normalFluid);
    const auto inletBeta = Copos::Flow::entering(transport, normalFluid);
    const auto outletBackflow =
      0.5 * cfg.outletBackflowStabilization * cfg.fluidDensity * outletBeta;
    const auto inletBackflow =
      0.5 * cfg.inletBackflowStabilization * cfg.fluidDensity * inletBeta;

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
        BoundaryIntegral(Dot(duTangential, v)).over(BoundaryFluid::Inlet) +
      interfaceReaction - interfaceLoad + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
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

    PETSc::Variational::GridFunction oneSolid(lh);
    oneSolid = 1.0;
    LinearForm<LaplacianFES, ::Vec> solidArea(t);
    auto faceArea = [&](Attribute tag) -> Real {
      solidArea = BoundaryIntegral(oneSolid, t).over(tag);
      solidArea.assemble();
      return solidArea(oneSolid);
    };
    Alert::Info() << "  [solid-bdr] Inlet(" << BoundarySolid::Inlet
                  << ") area=" << faceArea(BoundarySolid::Inlet) << "  FSI("
                  << BoundarySolid::FSI << ") area=" << faceArea(BoundarySolid::FSI)
                  << "  FSIRing(" << BoundarySolid::FSIRing
                  << ") area=" << faceArea(BoundarySolid::FSIRing) << Alert::Raise;
    for (size_t i = 0; i < BoundarySolid::Outlets.size(); ++i)
      Alert::Info() << "  [solid-bdr] Outlet(" << BoundarySolid::Outlets[i]
                    << ") area=" << faceArea(BoundarySolid::Outlets[i]) << Alert::Raise;

    laplacian.assemble();
    Solver::KSP(laplacian).solve();

    // xi must be solved before the prestress: the graded law reads it at
    // every quadrature point.
    Problem thickness(xiT, xiTest);
    thickness = Integral(Grad(xiT), Grad(xiTest)) +
      DirichletBC(xiT, RealFunction(0.0)).on(BoundarySolid::FSI) +
      DirichletBC(xiT, RealFunction(1.0))
        .on(BoundarySolid::Outer[0], BoundarySolid::Outer[1]);
    thickness.assemble();
    Solver::KSP(thickness).solve();
    xi.setData(xiT.getSolution().getData());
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

        VecCopy(xSafe, xSol);
        VecCopy(dSafe, dState.getData());

        if (++bisections > cfg.prestressMaxBisections)
        {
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

      Alert::Info() << "Prestressed wall to " << applied << " / " << p0 << " Pa in "
                    << solves << " solve(s), " << steps << " nominal increment(s), "
                    << bisections << " bisection(s)" << Alert::Raise;

      dOld.setData(dState.getData());
      dIter.setData(dState.getData());
      // Attachment target -l (y - y_0) about the preloaded wall: without it
      // the penalty would pull the preloaded contact patch back to d.n = 0.
      if (cfg.subtractHeartHandoffOffset)
        dHandoff.setData(dState.getData());
      transferWallDisplacement();
      setVertices(meshFluid, referenceVertices);
      ale.assemble();
      Solver::KSP(ale).solve();
      aleDisp.setData(dMove.getSolution().getData());
      aleDispOld.setData(aleDisp.getData());
      displaceVertices(meshFluid, referenceVertices, aleDisp);

      // Seed the fluid pressure at p0 and the Robin traction with the
      // follower load of the prestress, so the wall is balanced at hand-off.
      updateInterfaceStretch();
      handoffPressure = applied;
      pOld = applied;
      pCur = applied;
      Copos::Flow::setPressureTraction(
        tractionTransfer, applied, normalFluid, inverseStretchFn, BoundaryFluid::FSI);
      updateSolidRobinData();
    }

    using FluxLinearForm = LinearForm<PressureFES, ::Vec>;
    PETSc::Variational::TestFunction qFlux(ph);
    FluxLinearForm flux(qFlux);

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
      const auto rep = model.step(dt);
      if (!rep.converged)
      {
        std::cerr << "0D model failed at step " << step << '\n';
        break;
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

      vPred = solidVelocityOld;
      tmp = solidAccelerationOld;
      tmp *= dt * (1.0 - gammaN);
      vPred += tmp;

      dIter = dPred;

      Alert::Info() << "Coronary explicit ALE FSI step " << step << " / " << cfg.nsteps
                    << "  (coupling iterations: " << cfg.couplingIterations << ")"
                    << Alert::Raise;
      Alert::Info() << "  [0D] t=" << s.t << " s  p_ar=" << s.par << "  p_v=" << s.pv
                    << "  p~=" << s.pf << " Pa  phi=" << s.phi << "  y=" << s.y
                    << " m  disp0D=" << disp0D << " m"
                    << "  Q_in^lag=" << (ventricle.arterialFlow * 6.0e7) << " mL/min"
                    << "  Q_tissue^lag=" << (ventricle.tissueFlow * 6.0e7) << " mL/min"
                    << Alert::Raise;

      Real qOutSum = 0.0;
      bool stepFailed = false;
      Real lastRel = 0.0;
      size_t couplesDone = 0;

      for (size_t couple = 1; couple <= cfg.couplingIterations; ++couple)
      {
        snes.solve();
        if (!snes.converged())
        {
          std::cerr << "Solid SNES failed at step " << step << " (coupling iterate "
                    << couple << ") after " << snes.getIterationNumber()
                    << " iterations.\n";
          stepFailed = true;
          break;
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

        solidAcceleration = dIter;
        solidAcceleration -= dPred;
        solidAcceleration *= 1.0 / (betaN * dt * dt);
        solidVelocity = vPred;
        tmp = solidAcceleration;
        tmp *= gammaN * dt;
        solidVelocity += tmp;

        Alert::Info() << "  coupling iterate " << couple << " / "
                      << cfg.couplingIterations << "  relative interface change = " << rel
                      << "  |d - dPrev| = " << deltaNorm << Alert::Raise;

        if (couple > 1 && rel < cfg.couplingTolerance)
          break;

        transferWallDisplacement();
        setVertices(meshFluid, referenceVertices);
        ale.assemble();
        Solver::KSP(ale).solve();
        aleDisp.setData(dMove.getSolution().getData());

        {
          PetscReal aleNorm = 0.0;
          VecNorm(aleDisp.getData(), NORM_INFINITY, &aleNorm);
          if (!std::isfinite(static_cast<Real>(aleNorm)))
          {
            std::cerr << "ALE lift non-finite at step " << step << " (coupling iterate "
                      << couple << "): the fluid mesh is tangling.\n";
            stepFailed = true;
            break;
          }
        }

        meshVelocity = aleDisp;
        meshVelocity -= aleDispOld;
        meshVelocity *= 1.0 / dt;

        displaceVertices(meshFluid, referenceVertices, aleDisp);
        updateInterfaceStretch();

        subscales.setTransport(uOld, meshVelocity);
        flow.assemble().setFieldSplits();

        Solver::KSP(flow).solve();
        uCur.setData(u.getSolution().getData());
        pCur.setData(p.getSolution().getData());

        // Variational Robin reaction of the new iterate and the solid datum
        // of the next solid solve.
        updateInterfaceTraction();
      }

      if (stepFailed)
        break;

      // Recovered gradient: WSS and recovered-traction diagnostics only.
      recoverGradient();
      fluidTraction.project(Region::Faces, tractionFSI, BoundaryFluid::FSI);

      // Nodal WSS: area-weighted (lumped) boundary average of the pointwise
      // wall shear tau_w(x) on the FSI surface.
      {
        PETSc::Variational::TestFunction wssTest(uh);
        const auto onesVec = VectorFunction(dim, [&](const Point&) {
          Math::SpatialVector<Real> o(dim);
          for (Index c = 0; c < static_cast<Index>(dim); ++c)
            o(c) = 1.0;
          return o;
        });
        LinearForm<VelocityFES, ::Vec> wssLoad(wssTest);
        wssLoad = BoundaryIntegral(wallShear, wssTest).over(BoundaryFluid::FSI);
        wssLoad.assemble();
        LinearForm<VelocityFES, ::Vec> wssArea(wssTest);
        wssArea = BoundaryIntegral(onesVec, wssTest).over(BoundaryFluid::FSI);
        wssArea.assemble();

        setNodalAverage(wssLoad, wssArea, shearWall);
      }

      dState = dIter;
      solidAcceleration = dState;
      solidAcceleration -= dPred;
      solidAcceleration *= 1.0 / (betaN * dt * dt);
      solidVelocity = vPred;
      tmp = solidAcceleration;
      tmp *= gammaN * dt;
      solidVelocity += tmp;

      flux = BoundaryIntegral(Dot(uCur, normalFluid), qFlux).over(BoundaryFluid::Inlet);
      flux.assemble();
      qIn = flux(one);
      qOutSum = 0.0;
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        flux = BoundaryIntegral(Dot(uCur, normalFluid), qFlux).over(outlet);
        flux.assemble();
        const Real qo = flux(one);
        qOut[outlet] = qo;
        qOutSum += qo;
      }

      // Splitting power of the exchanged traction,
      // E = int_{Gamma_0} T.(u_f - v_G) dS_0 (zero at the coupled fixed point).
      const auto slipVec = uCur - meshVelocity;
      flux = BoundaryIntegral(inverseStretchFn * Dot(tractionTransfer, slipVec), qFlux)
               .over(BoundaryFluid::FSI);
      flux.assemble();
      const Real eInterface = flux(one);
      // Normal splitting flux int_Gamma (u_f - v_G).n: volume exchanged
      // through the wall by the Robin splitting (zero at the fixed point).
      flux = BoundaryIntegral(Dot(slipVec, normalFluid), qFlux).over(BoundaryFluid::FSI);
      flux.assemble();
      const Real qInterfaceSlip = flux(one);

      Real slipRms = 0.0;
      {
        flux = BoundaryIntegral(Dot(slipVec, slipVec), qFlux).over(BoundaryFluid::FSI);
        flux.assemble();
        const Real slipSq = flux(one);
        flux = BoundaryIntegral(RealFunction(1.0), qFlux).over(BoundaryFluid::FSI);
        flux.assemble();
        const Real fsiArea = flux(one);
        slipRms =
          (fsiArea > 0.0) ? std::sqrt(std::max(Real(0.0), slipSq / fsiArea)) : 0.0;
      }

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

      xdmf_fluid.write(s.t).flush();
      xdmf_solid.write(s.t).flush();

      if (csv)
      {
        writeValues(csv, ventricle, qIn, qOutSum, qOut, wk);
        csv << ',' << eInterface << ',' << slipRms << ',' << qInterfaceSlip << ','
            << lastRel << '\n';
        csv.flush();
      }
    }

    xdmf_fluid.close();
    xdmf_solid.close();
    if (csv)
      csv.close();
    return EXIT_SUCCESS;
  });
}

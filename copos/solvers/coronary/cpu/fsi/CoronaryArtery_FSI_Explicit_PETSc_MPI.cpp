/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_PETSc_MPI.cpp
 * @brief Explicit (staggered) PETSc/MPI coronary ALE FSI.
 *
 * NOTE: the fluid<->solid interface coupling is not distributed;
 * run on a SINGLE MPI rank (see matchFaces).
 *
 * Physics: Carreau-Yasuda blood flow (ALE, conservative BDF1) in a coronary
 * tree, coupled to a hyperelastic arterial wall (total Lagrangian, Newmark)
 * by the Robin-Robin loose coupling of Burman, Durst, Fernandez, Guzman &
 * Ruz (2025), incl. the interface convective stabilization and the
 * alpha = gamma sqrt(rho_s E) scaling.  0D heart model (CCMLC2014) at the
 * inlet; RCR windkessels with implicit outlet impedance at the outlets.
 *
 * Startup: static follower-pressure prestress to par(0) (exact load
 * stiffness, quadratic Newton).  In the time loop the wall receives the
 * variational reaction of the fluid.  It starts as the load of the prestress
 * pressure, so the first dynamic residual of the wall vanishes: no ramps, no
 * startup transient.
 *
 * Step n -> n+1 (per coupling iterate; 1 = loose):
 *   solid (SNES) -> harmonic ALE lift + mesh move -> fluid (Oseen, KSP);
 *   commit, interface fluxes, RCR update.
 *
 * Attributes: 2 = FSI wall, inlet/outlet caps, 99 = clamped FSI ring band.
 */

#include "Rodin/Solid/Integrators/InternalVirtualWorkTangent.h"
#include "Rodin/Variational/BoundaryIntegral.h"
#include "Rodin/Variational/ForwardDecls.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <petscsys.h>
#include <petscvec.h>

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
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/Windkessel.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Math;
using namespace Rodin::Solver;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::readOption;
using namespace Rodin::Heart;

namespace
{
  using MeshType = DistributedMesh;

  constexpr int RootRank = 0;

  struct BoundaryFluid
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{7, 8, 9, 10, 14, 15}};
    // One-element-wide band of FSI faces touching the inlet/outlet caps. Promoted
    // at startup from FSI so the fluid velocity can be strongly pinned to zero on
    // the cap rings while the bulk FSI keeps its Robin transmission.
    static constexpr Attribute FSIRing = 99;
  };

  struct BoundarySolid
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 17;
    static constexpr std::array<Attribute, 6> Outlets{{18, 19, 20, 21, 22, 31}};
    static constexpr Attribute FSIRing = 99;
  };

  struct Config
  {
    std::string xdmfBasename = "CoronaryArtery_FSI_Explicit";
    std::string csvPath = "CoronaryArtery_FSI_Explicit.csv";
    Real meshScale = 1.0e-3;

    Real dt = 1.0e-3;
    size_t nsteps = 3 * static_cast<int>(0.85 / 1.0e-3);

    // Scale applied to the inlet->outlet pressure drop.  The 0D model produces a
    // transmural gradient of ~1000 Pa between the inlet (arterial) pressure and
    // the outlet (Windkessel) pressures; this compresses each outlet toward the
    // inlet so the driving gradient is pressureDropScale * original (0.5 -> ~500
    // Pa).  1.0 leaves the gradient untouched.
    Real pressureDropScale = 0.5;

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 1.0e-12;
    Real inletBackflowStabilization = 1.0;
    Real outletBackflowStabilization = 1.0;
    BloodRheology viscosity{.mu0 = 0.0186058,
      .muInf = 0.0042963,
      .lambda = 0.2435,
      .n = 0.2079,
      .yasuda = 1.5410,
      .gammaRegularization = 1.0e-3};

    // Two tubes after each outlet: radius Rp and length Lp of the proximal one,
    // radius Rd and length Ld of the distal one.
    std::map<Attribute, Windkessel> outlets{
      {7, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
    };

    Real inletImpedance = 1.e3;
    Real inletTangentialDamping = 1.e3;

    // Static follower-pressure prestress: ramp 0 -> par(0) in this many
    // increments (0 = disabled); the dynamic loop then starts from the
    // pressurized equilibrium with an exactly balanced first residual.
    size_t prestressSteps = 0;

    Real solidDensity = 1060.0;
    Real solidYoungModulus = 2.0e6;
    Real solidPoissonRatio = 0.4;
    // Dissipative Newmark (gamma > 1/2, beta = (gamma + 1/2)^2 / 4):
    // unconditionally stable and damps the high-frequency content of the
    // startup transient (prestress handoff mismatch absorbed in the first
    // steps) so the acceleration spike cannot blow up the predictor.
    // Classic non-dissipative trapezoidal pair: beta = 0.25, gamma = 0.5.
    // Mildly dissipative Newmark (gamma = 0.6, beta = (gamma + 1/2)^2 / 4).
    // The wall starts from the load of the prestress, so the handoff residual is
    // zero and only a LIGHT touch of dissipation is kept as a safety
    // margin for the loose coupling; (0.25, 0.5) is worth trying once a clean
    // start is confirmed, or with >= 2 coupling iterations.
    Real newmarkBeta = 0.3025;
    Real newmarkGamma = 0.6;

    size_t couplingIterations = 3;   // max sub-iterations (Aitken-accelerated)
    Real couplingRelaxation = 0.5;   // INITIAL Aitken omega (adapted at runtime)
    Real couplingTolerance = 1.0e-6; // relative interface-displacement tolerance
    // Robin transmission parameter (both sides of Gamma_FSI).  Optimal
    // scaling alpha = gamma*sqrt(rho_s E) (Burman et al. 2025, Sec. 4.1).
    //   robinAlpha <= 0 -> auto from robinGamma; > 0 -> explicit override.
    Real robinAlpha = 0.0;
    Real robinGamma = 1.0;
  };

  // --------------------------------------------------------------------------
  // FSI interface map between the fluid and solid meshes.
  // --------------------------------------------------------------------------
  struct InterfaceSegment
  {
    Index fluid;
    Index solid;
  };

  static Math::SpatialPoint centroid(const MeshType& mesh, const Polytope& polytope)
  {
    Math::SpatialPoint c(mesh.getSpaceDimension());
    c.setZero();

    const auto& vertices = polytope.getVertices();
    for (const auto& v : vertices)
      c += mesh.getVertexCoordinates(v);

    c /= static_cast<Real>(vertices.size());
    return c;
  }

  // Match each fluid FSI face to its geometric twin on the solid FSI surface by
  // centroid proximity.  The two meshes are assumed CONFORMING on the interface
  // (coincident faces); a tolerance absorbs floating-point / ASCII round-off.

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  static void readOptions(Config& cfg)
  {
    readOption("-coronary_dt", cfg.dt);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_relaxation", cfg.couplingRelaxation);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance);
    readOption("-coronary_prestress_steps", cfg.prestressSteps);
    readOption("-coronary_robin_alpha", cfg.robinAlpha);
    readOption("-coronary_robin_gamma", cfg.robinGamma);
  }

} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    // The transfer between the meshes only finds the faces of this process.
    Copos::Run::requireOneProcess();

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(env, world);
    const auto& comm = context.getCommunicator();

    Config cfg;
    readOptions(cfg);

    const Ventricle::Input modelInput =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // The faces of the wall that touch the caps get their own label in both meshes.
    // They are clamped and take no part in the coupling.
    const std::string fluidMesh =
      "../resources/examples/Heart/CoronaryArtery/FSIFluid.mesh";
    std::size_t fluidRingFaces = 0;
    MeshType meshFluid =
      loadMesh(context, fluidMesh, cfg.meshScale, [&](LocalMesh& mesh) {
        fluidRingFaces = tagRing(mesh, BoundaryFluid::FSI, BoundaryFluid::FSIRing,
          BoundaryFluid::Inlet, BoundaryFluid::Outlets);
      });
    const size_t dimFluid = meshFluid.getSpaceDimension();

    const std::string solidMesh =
      "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    std::size_t solidRingFaces = 0;
    MeshType meshSolid =
      loadMesh(context, solidMesh, cfg.meshScale, [&](LocalMesh& mesh) {
        solidRingFaces = tagRing(mesh, BoundarySolid::FSI, BoundarySolid::FSIRing,
          BoundarySolid::Inlet, BoundarySolid::Outlets);
      });
    const size_t dimSolid = meshSolid.getSpaceDimension();

    // Spatial dimension shared by both blocks (used by the coupling fields).
    const size_t dim = dimFluid;

    std::cout << "FSI ring band: fluid=" << fluidRingFaces
              << " face(s), solid=" << solidRingFaces << " face(s)\n";

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(meshFluid);

    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());

    // Fluid problem
    using VelocityFES = H1<2, Math::SpatialVector<Real>, MeshType>;
    using PressureFES = H1<1, Real, MeshType>;
    using DisplacementFES = H1<1, Math::SpatialVector<Real>, MeshType>;

    // Solid problem
    using DisplacementFluidFES = H1<1, Math::SpatialVector<Real>, MeshType>;

    VelocityFES uh(std::integral_constant<size_t, 2>{}, meshFluid, dimFluid);
    PressureFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    DisplacementFluidFES dfh(std::integral_constant<size_t, 1>{}, meshFluid, dimFluid);

    DisplacementFES dh(std::integral_constant<size_t, 1>{}, meshSolid, dimSolid);

    // Fluid trial/test (velocity-pressure).
    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);

    // Harmonic ALE trial/test functions are created fresh inside
    // solveHarmonicALE() on each call (see below), mirroring the reference.

    // Solid (displacement increment) trial/test.
    PETSc::Variational::TrialFunction d(dh);
    PETSc::Variational::TestFunction w(dh);

    u.setName("u");
    p.setName("p");
    d.setName("disp");

    // Fluid state (uOld/pOld hold the most recent fluid solution).
    PETSc::Variational::GridFunction uOld(uh);
    PETSc::Variational::GridFunction pOld(ph);
    PETSc::Variational::GridFunction one(ph);

    // ALE problem
    PETSc::Variational::GridFunction aleDisp(dfh); // full mesh displacement (this step)
    PETSc::Variational::GridFunction aleDispOld(
      dfh); // full mesh displacement (previous step)
    PETSc::Variational::GridFunction meshVelocity(dfh); // (aleDisp - aleDispOld) / dt

    // Solid / mesh-motion state.
    PETSc::Variational::GridFunction dState(dh); // total solid displacement (current)
    PETSc::Variational::GridFunction dOld(dh); // total solid displacement (previous step)
    PETSc::Variational::GridFunction dIter(dh); // relaxed coupling iterate
    PETSc::Variational::GridFunction aitkenResPrev(
      dh); // previous interface residual r_{k-1} (Aitken)
    PETSc::Variational::GridFunction etaState(
      dh); // solid displacement increment (SNES state)
    PETSc::Variational::GridFunction dPred(dh); // Newmark displacement predictor
    PETSc::Variational::GridFunction vPred(dh); // Newmark velocity predictor
    PETSc::Variational::GridFunction solidVelocity(dh);
    PETSc::Variational::GridFunction solidAcceleration(dh);
    PETSc::Variational::GridFunction solidVelocityOld(dh);
    PETSc::Variational::GridFunction solidAccelerationOld(dh);
    PETSc::Variational::GridFunction fluidTraction(dfh); // output only
    // Traction of the fluid on the wall per current area, lambda = -sigma_f n_f,
    // in the trace of the velocity space. Only its FSI entries are used.
    PETSc::Variational::GridFunction interfaceTraction(uh);
    PETSc::Variational::GridFunction interfaceTractionNew(uh);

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
    dIter = zero;
    aitkenResPrev = zero;
    etaState = zero;
    dPred = zero;
    vPred = zero;
    solidVelocity = zero;
    solidAcceleration = zero;
    solidVelocityOld = zero;
    solidAccelerationOld = zero;
    aleDisp = zero;
    aleDispOld = zero;
    meshVelocity = zero;
    fluidTraction = zero;
    interfaceTraction = zero;
    interfaceTractionNew = zero;

    uOld.setName("FluidVelocity");
    pOld.setName("FluidPressure");
    dState.setName("Displacement");
    solidVelocity.setName("SolidVelocity");
    meshVelocity.setName("ALEMeshVelocity");
    fluidTraction.setName("FluidTraction");
    aleDisp.setName("ALEDisp");

    IO::XDMF xdmf_fluid(comm, cfg.xdmfBasename + "fluid", RootRank);
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", fluidTraction);
    xdmf_fluid.add("ALEDisp", aleDisp);
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(comm, cfg.xdmfBasename + "solid", RootRank);
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", solidVelocity);
    xdmf_solid.write(0.0).flush();

    std::ofstream csv;
    csv.open(cfg.csvPath);
    csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
    for (const Attribute outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_out_" << outlet;
    csv << '\n';

    std::map<Attribute, Windkessel> wk = cfg.outlets;

    Real pinValue = model.getState().par;
    std::map<Attribute, Real> outletPressureValue;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      outletPressureValue[outlet] = wk.at(outlet).pout;

    auto pin = RealFunction([&](const Point&) { return pinValue; });
    const auto pout = RealFunction([&](const Point& x) {
      return outletPressureValue.at(*x.getPolytope().getAttribute());
    });

    // ----------------------------------------------------------------------
    // Constitutive and time-integration constants.
    // ----------------------------------------------------------------------
    const Real solidLambda = cfg.solidYoungModulus * cfg.solidPoissonRatio /
      ((1.0 + cfg.solidPoissonRatio) * (1.0 - 2.0 * cfg.solidPoissonRatio));
    const Real solidMu = cfg.solidYoungModulus / (2.0 * (1.0 + cfg.solidPoissonRatio));

    const Real dt = cfg.dt;
    const Real betaN = cfg.newmarkBeta;
    const Real gammaN = cfg.newmarkGamma;
    const Real solidMass = cfg.solidDensity / (betaN * dt * dt);

    // alpha = gamma * sqrt(rho_s * E) unless explicitly overridden (>0).
    const Real robinAlpha = (cfg.robinAlpha > 0.0)
      ? cfg.robinAlpha
      : cfg.robinGamma * std::sqrt(cfg.solidDensity * cfg.solidYoungModulus);
    Alert::Info() << "Robin parameter alpha = " << robinAlpha
                  << "  (gamma * sqrt(rho_s E), gamma = " << cfg.robinGamma << ")"
                  << Alert::Raise;
    // Both sides of the interface use the backward difference that moves the
    // fluid boundary.
    const Real robinVelocityCoeff = robinAlpha / dt;

    const auto& cy = cfg.viscosity;
    const Real gammaReg = cy.gammaRegularization;
    const Real deltaMu = cy.mu0 - cy.muInf;

    const auto normalFluid = BoundaryNormal(meshFluid);

    Solid::NeoHookean law(solidLambda, solidMu);
    Solid::InternalVirtualWorkTangent solidTangent(law, d, w, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, w, dState);

    // Current fluid solution (read back after each Oseen solve).
    PETSc::Variational::GridFunction uCur(uh);
    PETSc::Variational::GridFunction pCur(ph);
    uCur = zero;
    pCur = 0.0;

    // Area of the wall over its area at rest, at the last displacement. It refers the
    // data of the interface, given per current area, to the reference surface.
    const auto arealStretch =
      RealFunction([&](const Point& xs) { return getArealStretch(xs, dIter); });

    // ----------------------------------------------------------------------
    // Fluid Oseen / BDF1-ALE problem
    // ----------------------------------------------------------------------
    // Velocity of the wall seen by the fluid: the backward difference of the
    // solid displacement, which is the mesh velocity on the interface.
    const auto& interfaceSolidVelocity = meshVelocity;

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

    // Carreau-Yasuda law of the squared shear rate.
    const auto viscosity = [&](Real squaredShear) -> Real {
      const Real shear = std::sqrt(gammaReg * gammaReg + squaredShear);
      return cy.muInf +
        deltaMu *
        std::pow(1.0 + std::pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);
    };
    const GalerkinStep galerkinStep(uOld, meshVelocity, cfg.fluidDensity, dt, viscosity);

    // Robin and convective stabilization coefficient on the interface,
    //   alpha - (rho / 2) (u^n - w) . n,
    // which cancels the boundary flux of the convective term.
    const auto interfaceCoefficient =
      robinAlpha - 0.5 * cfg.fluidDensity * Dot(transport, normalFluid);

    // The reaction is cubic in the velocity through the transport flux.
    auto interfaceReaction = BoundaryIntegral(interfaceCoefficient * Dot(u, v));
    auto interfaceLoad =
      BoundaryIntegral(robinAlpha * interfaceSolidVelocity - interfaceTraction, v);
    interfaceReaction.over(BoundaryFluid::FSI).setOrder(6);
    interfaceLoad.over(BoundaryFluid::FSI).setOrder(4);

    // Inertia, convection and viscosity live in one pair of cell integrators;
    // see GalerkinStep.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(galerkinStep, u, v) -
      FlowLinearIntegrator(galerkinStep, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
      cfg.pressurePenalty * Integral(p, q) +
      BoundaryIntegral(inletBackflow * Dot(u, v)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(outletBackflow * Dot(u, v)).over(outletFaces) +
      BoundaryIntegral(pin * Dot(v, normalFluid)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(pout * Dot(v, normalFluid)).over(outletFaces) +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(Dot(u, normalFluid) * normalFluid, v))
          .over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(duTangential, v)).over(BoundaryFluid::Inlet)
      // Robin-Robin transmission (fluid side), Burman et al. (2025):
      //   sigma_f n + alpha u = alpha d_dot_s - lambda^{k-1},
      // where lambda^{k-1} is the traction of the previous correction, or of
      // the previous step at the first one. The coefficient includes their
      // interface convective stabilization, eq. (13).
      + interfaceReaction -
      interfaceLoad
      // Strong no-slip on the cap rings: the one-element FSI band touching
      // the inlet/outlet caps is pinned to zero, consistent with the solid
      // ring clamp.
      + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);

    // Traction update of the Robin condition. It is the variational reaction of
    // the fluid: it needs no velocity gradient and the solid receives exactly
    // the force that the fluid loses.
    const auto tractionUpdate =
      interfaceTraction + robinAlpha * (uCur - interfaceSolidVelocity);

    // ALE Dirichlet datum: solid displacement iterate sampled cross-mesh.
    auto interfaceSolidDisplacement = VectorFunction(dim, [&](const Point& xf) {
      const Point xs = movePointToTwin(xf, meshSolid, twins.fluidToSolid);

      Math::SpatialVector<Real> value(dim);
      value.setZero();

      const auto ds = dIter(xs);
      for (Index i = 0; i < static_cast<Index>(dim); ++i)
        value(i) = ds(i);

      if (!isFinite(value))
      {
        static bool reported = false;
        if (!reported)
        {
          reported = true;
          Alert::Warning() << "interfaceSolidDisplacement: non-finite cross-mesh sample; "
                           << "using zero there (warned once)." << Alert::Raise;
        }
        value.setZero();
      }

      return value;
    });

    // Harmonic ALE lift (reference config).  Must be RE-ASSEMBLED on every
    // coupling iterate: assemble() bakes the FSI Dirichlet values (dIter)
    // into the system; KSP::solve() alone does not re-evaluate BCs.
    PETSc::Variational::TrialFunction dMove(dfh);
    PETSc::Variational::TestFunction vMove(dfh);

    Problem ale(dMove, vMove);
    ale = Integral(Jacobian(dMove), Jacobian(vMove)) +
      DirichletBC(dMove, interfaceSolidDisplacement).on(BoundaryFluid::FSI) +
      DirichletBC(dMove, zero)
        .on(BoundaryFluid::Inlet, BoundaryFluid::Outlets[0], BoundaryFluid::Outlets[1],
          BoundaryFluid::Outlets[2], BoundaryFluid::Outlets[3], BoundaryFluid::Outlets[4],
          BoundaryFluid::Outlets[5], BoundaryFluid::FSIRing);

    // Lagged solid Robin data, per reference area:
    //   J_a [ alpha (d_dot - c d^{n+1}) - alpha u_f^{k-1} - lambda^{k-1} ],
    // sampled on the matching fluid face, where c d^{n+1} is the part of the
    // interface velocity that depends on the unknown. That part is integrated
    // with the same form as the tangent, so both use one quadrature.
    auto robinInterfaceData = VectorFunction(dim, [&](const Point& xs) {
      const Point xf = movePointToTwin(xs, meshFluid, twins.solidToFluid);
      const Real Ja = getArealStretch(xs, dIter);
      const auto velocity = uCur(xf);
      const auto traction = interfaceTraction(xf);

      Math::SpatialVector<Real> value(dim);
      const auto previous = dOld(xs);
      for (Index i = 0; i < static_cast<Index>(dim); ++i)
      {
        value(i) = -Ja *
          (robinVelocityCoeff * previous(i) + robinAlpha * velocity(i) + traction(i));
      }
      return value;
    });

    // Callables declare no polynomial degree. The automatic order would then
    // count the unknown in the tangent but not in the residual, and the tangent
    // would not be its derivative. J_a is constant on a face.
    auto robinTangent = BoundaryIntegral(arealStretch * Dot(d, w));
    auto robinResidual = BoundaryIntegral(arealStretch * Dot(dState, w));
    auto robinLoad = BoundaryIntegral(robinInterfaceData, w);
    robinTangent.over(BoundarySolid::FSI).setOrder(2);
    robinResidual.over(BoundarySolid::FSI).setOrder(2);
    robinLoad.over(BoundarySolid::FSI).setOrder(3);

    // ----------------------------------------------------------------------
    // Solid Newmark / NeoHookean problem (nonlinear: SNES on the increment
    // etaState, with dState = dOld + etaState).
    // ----------------------------------------------------------------------
    Problem solid(d, w);
    solid = solidMass * Integral(d, w) + solidTangent + solidMass * Integral(dState, w) -
      solidMass * Integral(dPred, w) + solidInternal +
      DirichletBC(d, zero).on(BoundarySolid::Inlet, BoundarySolid::Outlets[0],
        BoundarySolid::Outlets[1], BoundarySolid::Outlets[2], BoundarySolid::Outlets[3],
        BoundarySolid::Outlets[4], BoundarySolid::Outlets[5])
      // Clamp the solid FSI ring band too.  The band was promoted out of FSI
      // (so it no longer carries the Robin transmission); pinning it to zero
      // keeps the wall anchored at the cut ends and gives the fluid ring band
      // a zero, consistent wall velocity for its strong no-slip clamp.
      + DirichletBC(d, zero).on(BoundarySolid::FSIRing)
      // Robin-Robin transmission (solid side), per current area (J_a):
      //   sigma_s n_s + alpha d_dot = alpha u_f^{lag} + lambda^{lag}.
      + robinVelocityCoeff * robinTangent + robinVelocityCoeff * robinResidual +
      robinLoad;

    solid.assemble();
    Solver::KSP kspSolid(solid);
    Solver::SNES snes(kspSolid);
    snes.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    snes.setStateUpdate([&](const PETSc::Math::Vector& state) {
      etaState.setData(state, 0);
      dState = dOld;
      dState += etaState;
    });

    // The lift matrix belongs to the reference mesh and never changes: it is
    // factorized once and each lift only updates the boundary data.
    ale.assemble();
    Solver::KSP aleSolver(ale);

    // ----------------------------------------------------------------------
    // Quasi-static wall prestress (cfg.prestressSteps > 0): ramp a uniform
    // static NeoHookean increments.  Lumen pressure pushes the wall OUTWARD:
    // on the inner (FSI) surface the solid outward normal n_s points INTO the
    // lumen, so the traction is t = -p n_s, entering the residual as
    //   -int t.w = + int p (n_s . w).
    // Follower effects are neglected (load on the reference surface) --
    // consistent with the total-Lagrangian traction treatment above.
    // ----------------------------------------------------------------------
    if (cfg.prestressSteps > 0)
    {
      const Real p0 = model.getState().par;
      Real prestressPressure = 0.0;

      PETSc::Variational::TrialFunction dPre(dh);
      PETSc::Variational::TestFunction wPre(dh);
      Solid::InternalVirtualWorkTangent preTangent(law, dPre, wPre, dState);
      Solid::InternalVirtualWorkResidual preInternal(law, wPre, dState);

      // Follower pressure (exact deformed-surface load + consistent
      // tangent): full quadratic Newton up to total pressure.
      Solid::FollowerPressureForce preLoad(prestressPressure, wPre, dState);
      preLoad.over(BoundarySolid::FSI);
      Solid::FollowerPressureTangent preLoadK(prestressPressure, dPre, wPre, dState);
      preLoadK.over(BoundarySolid::FSI);

      Problem prestress(dPre, wPre);
      prestress = preTangent + preInternal + preLoadK + preLoad +
        DirichletBC(dPre, zero)
          .on(BoundarySolid::Inlet, BoundarySolid::Outlets[0], BoundarySolid::Outlets[1],
            BoundarySolid::Outlets[2], BoundarySolid::Outlets[3],
            BoundarySolid::Outlets[4], BoundarySolid::Outlets[5], BoundarySolid::FSIRing);

      prestress.assemble();
      Solver::KSP kspPre(prestress);
      Solver::SNES snesPre(kspPre);
      snesPre.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
      snesPre.setStateUpdate([&](const PETSc::Math::Vector& state) {
        etaState.setData(state, 0);
        dState = dOld; // dOld stays zero: etaState accumulates the full lift
        dState += etaState;
      });

      for (size_t k = 1; k <= cfg.prestressSteps; ++k)
      {
        prestressPressure =
          (static_cast<Real>(k) / static_cast<Real>(cfg.prestressSteps)) * p0;
        snesPre.solve();
        if (!snesPre.converged())
        {
          std::cerr << "Prestress SNES failed at increment " << k << " / "
                    << cfg.prestressSteps << "; continuing with the last "
                    << "converged (partial) prestress state.\n";
          break;
        }
      }
      Alert::Info() << "Prestressed wall to " << prestressPressure << " Pa in "
                    << cfg.prestressSteps << " increment(s)" << Alert::Raise;

      // Commit the prestressed state as the dynamic initial condition (zero
      // velocity / acceleration are already set) and lift the fluid mesh.
      dOld.setData(dState.getData());
      dIter.setData(dState.getData());
      setVertices(meshFluid, referenceVertices);
      ale.assemble(AssemblyTarget::RHS);
      aleSolver.solve();
      aleDisp.setData(dMove.getSolution().getData());
      aleDispOld.setData(aleDisp.getData());
      displaceVertices(meshFluid, referenceVertices, aleDisp);

      // Pressurized fluid start.
      pOld = model.getState().par;
      pCur = model.getState().par;
      // The solid receives exactly the load of the static equilibrium.
      Copos::Flow::setPressureTraction(
        interfaceTraction, p0, normalFluid, RealFunction(1.0), BoundaryFluid::FSI);
    }

    // Interface flux functional q_flux = \int_Gamma (u . n) for the RCR/0D
    // Windkessel coupling at the inlet and outlets.
    using FluxLinearForm = LinearForm<PressureFES, ::Vec>;
    PETSc::Variational::TestFunction qFlux(ph);
    FluxLinearForm flux(qFlux);

    // ======================================================================
    // Time loop: staggered Robin-Neumann FSI.  Per step:
    //   0D heart model advance -> inlet/outlet pressures; Newmark predictors.
    //   Coupling iteration k = 1 .. couplingIterations:
    //     (a) solid Newmark/NeoHookean SNES solve on the reference mesh;
    //     (b) under-relax + convergence test on the interface displacement;
    //     (c) harmonic ALE extension; mesh velocity; move the fluid mesh;
    //     (d) fluid Oseen solve on the moved mesh.
    //   Commit state, compute the interface flux, update the RCR, write output.
    //
    //   couplingIterations == 1 is loosely coupled; > 1 is strong coupling
    //   (needed when the added-mass effect destabilizes the loose scheme).
    // ======================================================================
    // Aitken relaxation factor, carried across time steps (Kuettler & Wall).
    Real aitkenOmega = std::min(Real(1.0), std::max(Real(0.05), cfg.couplingRelaxation));

    using FlowSolver = decltype(Solver::KSP(flow));
    Optional<FlowSolver> flowSolver;
    for (size_t step = 1; step <= cfg.nsteps; ++step)
    {
      const auto rep = model.step(dt);
      if (!rep.converged)
      {
        std::cerr << "0D model failed at step " << step << '\n';
        break;
      }

      const auto& s = model.getState();
      // Physiological pressures from step 1 (start from the prestressed
      // equilibrium; without prestress this case is NOT eased in).
      pinValue = s.par;
      for (const auto& [tag, bc] : wk)
      {
        // Full windkessel pressure pout = pc + Rp*Q (lagged), imposed as a
        // Neumann traction -- identical to CoupledLV0DCoronary3D, the proven
        // 0D-3D outlet treatment.  Stability requires a PHYSIOLOGICAL Rp (see
        // RCR::Rp); an over-stiff Rp makes pout hypersensitive to Q and the
        // outlet oscillates.
        outletPressureValue[tag] =
          pinValue - cfg.pressureDropScale * (pinValue - bc.pout);
      }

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

      // Initialize the coupling iterate with the predictor.
      dIter = dPred;

      Alert::Info() << "Coronary explicit ALE FSI step " << step << " / " << cfg.nsteps
                    << "  (coupling iterations: " << cfg.couplingIterations << ")"
                    << Alert::Raise;

      std::map<Attribute, Real> qOut;
      for (const Attribute outlet : BoundaryFluid::Outlets)
        qOut[outlet] = 0.0;
      Real qOutSum = 0.0;
      Real qIn = 0.0;
      bool stepFailed = false;

      {
        for (size_t couple = 1; couple <= cfg.couplingIterations; ++couple)
        {
          // Solid Newmark / NeoHookean solve on the reference mesh.
          snes.solve();
          if (!snes.converged())
          {
            std::cerr << "Solid SNES failed at step " << step << " (coupling iterate "
                      << couple << ") after " << snes.getIterationNumber()
                      << " iterations.\n";
            stepFailed = true;
            break;
          }

          // Under-relaxed interface displacement update + convergence test.
          // Aitken relaxation of the INTERFACE-DISPLACEMENT fixed point of
          // the kappa-correction Robin-Robin scheme (Burman et al. 2025).
          // Both Robin transmissions and their lagged data (lambda^{k-1},
          // u^{k-1}) are untouched -- this only accelerates the iterates:
          //   r_k = dState_k - dIter_{k-1},
          //   omega_k = -omega_{k-1} <r_{k-1}, r_k - r_{k-1}> / |r_k - r_{k-1}|^2
          // (k >= 2; at k = 1 omega carries over from the previous step),
          // clamped to [0.05, 1].
          auto delta = dState;
          delta -= dIter;
          PetscReal deltaNorm = 0.0;
          PetscReal stateNorm = 0.0;
          VecNorm(delta.getData(), NORM_2, &deltaNorm);
          if (couple > 1)
          {
            auto rdiff = delta;
            rdiff -= aitkenResPrev;
            PetscReal num = 0.0, den = 0.0;
            VecDot(aitkenResPrev.getData(), rdiff.getData(), &num);
            VecDot(rdiff.getData(), rdiff.getData(), &den);
            if (den > 0.0)
            {
              aitkenOmega = std::min(Real(1.0),
                std::max(Real(0.05),
                  -aitkenOmega * static_cast<Real>(num) / static_cast<Real>(den)));
            }
          }
          aitkenResPrev.setData(delta.getData());
          delta *= aitkenOmega;
          dIter += delta;
          VecNorm(dState.getData(), NORM_2, &stateNorm);
          const Real rel = (stateNorm > 0.0)
            ? (static_cast<Real>(deltaNorm) / static_cast<Real>(stateNorm))
            : static_cast<Real>(deltaNorm);

          // Newmark kinematics from the RELAXED iterate dIter (the same
          // displacement the ALE/mesh sees).
          solidAcceleration = dIter;
          solidAcceleration -= dPred;
          solidAcceleration *= 1.0 / (betaN * dt * dt);
          solidVelocity = vPred;
          tmp = solidAcceleration;
          tmp *= gammaN * dt;
          solidVelocity += tmp;

          Alert::Info() << "  coupling iterate " << couple << " / "
                        << cfg.couplingIterations
                        << "  relative interface change = " << rel
                        << "  |d - dPrev| = " << deltaNorm << "  omega = " << aitkenOmega
                        << Alert::Raise;

          // Converged within tolerance: skip the redundant ALE+fluid solve
          // (couple == 1 must always run the fluid).
          if (couple > 1 && rel < cfg.couplingTolerance)
            break;

          setVertices(meshFluid, referenceVertices);
          // Re-assemble on the reference mesh so the FSI DirichletBC picks up
          // the CURRENT solid displacement iterate 'dIter' (see note above).
          ale.assemble(AssemblyTarget::RHS);
          aleSolver.solve();
          aleDisp.setData(dMove.getSolution().getData());

          // ALE mesh velocity.
          meshVelocity = aleDisp;
          meshVelocity -= aleDispOld;
          meshVelocity *= 1.0 / dt;

          // Move the mesh to Omega^{n+1}, where every fluid term is assembled.
          displaceVertices(meshFluid, referenceVertices, aleDisp);

          flow.assemble().setFieldSplits();

          if (!flowSolver)
            flowSolver.emplace(flow);
          flowSolver->solve();
          uCur.setData(u.getSolution().getData());
          pCur.setData(p.getSolution().getData());

          // Lagged data of the next solid and fluid solves.
          interfaceTractionNew.project(Region::Faces, tractionUpdate, BoundaryFluid::FSI);
          interfaceTraction.setData(interfaceTractionNew.getData());
        }
      }

      if (stepFailed)
        break;

      // Converged interface displacement and consistent kinematics.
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

      // RCR / Windkessel update from the converged interface flux.
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        wk.at(outlet).advance(
          cfg.viscosity, s.pv, model.getHistory().nm1.pv, qOut[outlet], dt);
      }

      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);

      // Commit the step-(n+1) state.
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
        csv << s.t << ',' << s.y << ',' << s.v << ',' << s.pv << ',' << s.par << ','
            << s.pd << ',' << qIn << ',' << qOutSum;
        for (const Attribute outlet : BoundaryFluid::Outlets)
          csv << ',' << qOut[outlet] << ',' << wk[outlet].pout;
        csv << '\n';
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

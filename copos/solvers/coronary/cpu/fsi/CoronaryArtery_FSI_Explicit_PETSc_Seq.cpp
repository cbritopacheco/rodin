/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_PETSc_Seq.cpp
 * @brief Explicit (staggered) sequential PETSc coronary ALE FSI.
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
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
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
  using MeshType = LocalMesh;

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
    // All outputs go under resultsDir so the P2/P1 and P1/P1 runs can execute
    // concurrently (different cores) without clobbering each other's files.
    std::string resultsDir = "results_p2p1";
    std::string xdmfBasename = "results_p2p1/CoronaryArtery_FSI_Explicit_P2P1";
    std::string csvPath = "results_p2p1/CoronaryArtery_FSI_Explicit_P2P1.csv";
    Real meshScale = 1.0e-3;

    Real dt = 1.0e-3;
    size_t nsteps = 3 * static_cast<int>(0.85 / 1.0e-3);

    // Fraction of the RCR drop imposed at the 3D outlet faces:
    //   p_out_3D = par - pressureDropScale * (par - p_out_RCR).
    // The RCR capacitor pressure drains toward the venous/myocardial level
    // (pim ~ alpha*pv ~ a few hundred Pa), so imposing the FULL RCR pressure
    // (pressureDropScale = 1) pins the 3D outlets near venous, ~9 kPa BELOW the
    // inlet par -- the entire pressure drop then falls across the epicardial
    // artery, which is wrong (epicardial arteries are low-resistance conduits;
    // the big drop is DOWNSTREAM in the microcirculation, i.e. inside the 0D).
    // A small value references the 3D outlets to par minus a small epicardial
    // drop (~500-1000 Pa), so the artery stays near-isobaric at ~par and the
    // velocities (hence the divergence) drop too.  Tune with
    // -coronary_pressure_drop_scale; 1 = full RCR coupling at the face.
    Real pressureDropScale = 1.0;

    // Fixed epicardial forward pressure drop [Pa] subtracted from EVERY outlet:
    //   p_out_3D = par - pressureDropScale*(par - p_out_RCR) - epicardialDrop.
    // The RCR capacitor starts at ~par, so inlet and outlets sit at the same
    // level and any ripple makes p_out > p_in -> reverse flow -> instability.
    // This GUARANTEES a forward gradient (p_in - p_out >= epicardialDrop > 0)
    // from the very first step, which is also the physiological driver of
    // coronary flow.  Tune with -coronary_epicardial_drop (try 500-1500 Pa).
    // Default OFF (0): the proximal-resistance recalibration below keeps
    // p_out < par physically; re-enable this as a guaranteed fallback if the
    // outlet ever creeps above the inlet again.
    Real epicardialDrop = 0.0;

    // Automatic Murray-law outlet calibration.  When true, at startup each
    // outlet's RCR resistance is set from its ACTUAL area (Q ~ r^3, so larger
    // branches carry proportionally more flow regardless of the mesh attribute
    // numbering), the proximal:distal split is held at ~5:95, the total tree
    // flow is set to lcaTargetFlow, and each outlet gets its own compliance
    // C_i = rcrTau / R_d,i so the RCR time constant is UNIFORM across the tree.
    // This overrides the radii of Config::outlets.  Disable to use them.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 3.0e-6;     // m^3/s  (~180 mL/min; LCA ~150-250)
    Real rcrTau = 0.2;               // s  (coronary RCR time constant)
    Real proximalResistanceFraction = 0.05; // R_p / (R_p + R_d)

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 1.0e-9;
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
      {7, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.002, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.002, .Rd = 3e-4, .Ld = 0.0025}},
    };

    Real inletImpedance = 1.e3;
    Real inletTangentialDamping = 1.e3;

    // Implicit (semi-implicit) outlet resistance scale.  The explicit RCR
    // imposes p_out = p_c + R*Q with the LAGGED flux Q; for the high-resistance
    // small branches (R ~ mu L / r^4 is huge) p_out is hypersensitive to flux
    // ripple and oscillates.  We add a consistency-preserving IMPLICIT local
    // resistance in delta form,
    //    + Z_out int_outlet (u.n)(v.n)  -  Z_out int_outlet (u^n.n)(v.n),
    // with Z_out = outletResistanceScale * 8 mu0 L_p / R_p^2  (the local proximal
    // impedance, per outlet, units Pa s/m -- same as inletImpedance).  Because
    // it is the difference (u - u^n), it VANISHES at steady state, so it does NOT
    // change the converged RCR pressure (the full non-Newtonian p_out stays
    // explicit) -- it only damps the step-to-step flux oscillation implicitly.
    // 0 disables it.
    Real outletResistanceScale = 1.0;

    // Static follower-pressure prestress: ramp 0 -> par(0) in this many
    // increments (0 = disabled); the dynamic loop then starts from the
    // pressurized equilibrium with an exactly balanced first residual.
    size_t prestressSteps = 80;

    // No-prestress startup ramp ("rampage"): when prestressSteps == 0 there is
    // no pressurized equilibrium to hand off, so applying full par on step 1
    // slams the whole system from rest and diverges.  Instead the imposed loads
    // (inlet pin, outlet pout) are scaled by a factor that
    // climbs linearly 0 -> 1 over the first rampSteps steps.  Ignored (factor
    // == 1 from step 1) whenever prestressSteps > 0, so the residual-free
    // prestress handoff is never perturbed.  Set to 0 to disable the ramp.
    // Inflating a compliant vessel from rest is a violent transient, so ramp
    // SLOWLY (a few hundred steps).  Prefer the prestress when possible.
    size_t rampSteps = 0;

    // Hybrid prestress + small dynamic ramp.  Prestress the wall STATICALLY only
    // up to prestressFraction*par (e.g. 0.8 -> 80% of the arterial pressure), so
    // the bulk of the inflation is done in equilibrium with no transient.  The
    // dynamic loop then ramps the remaining (1 - prestressFraction) of the loads
    // (inlet pin, outlet pout) smoothly from prestressFraction -> 1 over the
    // first prestressRampSteps steps, easing the wall the last bit of the way
    // instead of slamming the full par on the handoff.  Set prestressFraction =
    // 1.0 to recover the previous full-prestress / no-dynamic-ramp behaviour.
    // Only active when prestressSteps > 0.
    Real prestressFraction = 0.975;
    size_t prestressRampSteps = 10;

    // Projected-VMS convective stabilization scale (lagged Oseen, ported from
    // the working CoupledLV0DCoronary3D fluid).  0 disables the VMS terms and
    // recovers the plain Temam-stabilized fluid; 1 is the nominal scaling.
    Real vmsScale = 1.0;

    // Grad-div (continuity / "div-u") stabilization scale.  Adds the consistent
    // term  int tau_C (div u)(div v)  with tau_C = gradDivScale * rho |u| h_K,
    // which improves mass conservation and damps the spurious pressure
    // component / open-boundary pressure layers on the inf-sup-stable P2/P1
    // pair.  Vanishes for divergence-free solutions, so it is consistency-safe.
    // This is NOT a pressure-gradient (PSPG/grad-p) term and is not needed for
    // inf-sup stability (P2/P1 already is stable).  0 disables it.
    // tau_C = gradDivScale * rho * tau_2,  tau_2 = (h/k^2)^2 / (c1 tau_1).
    Real gradDivScale = 1.0;

    // ALE mesh-motion (harmonic extension) stiffening.  The lift is
    //   int  w(x) grad d : grad v ,   w(x) = (aleRefSize / h_K)^aleStiffPower ,
    // i.e. Jacobian/element-size stiffening (Stein-Tezduyar-Benney): SMALL
    // elements (typically the boundary-layer band next to the moving wall) get a
    // LARGER weight and therefore move more RIGIDLY, while the distortion is
    // pushed out into the large far-field elements.  This protects the thin
    // near-wall layer from tangling/oscillating as the wall moves.  NOTE: with
    // pure Dirichlet data a CONSTANT weight changes nothing (the harmonic lift is
    // scale-invariant) -- only the SPATIAL VARIATION matters, which is why a
    // power of the local size is used.  aleStiffPower = 0 recovers the plain
    // harmonic extension.  "A bit" of stiffening ~ 0.5.  aleRefSize is only a
    // conditioning normalization (a representative element size, mesh units); it
    // does NOT change the computed mesh motion.  Tunable via
    // -coronary_ale_stiff_power / -coronary_ale_ref_size.
    Real aleStiffPower = 0.5;
    Real aleRefSize = 1.0e-3;

    // Kinematic interface velocity for the fluid no-slip / Robin data.  By the
    // geometric conservation law the ALE mesh boundary moves at the BDF1 rate
    //   w|FSI = (d^{n+1} - d^n)/dt = meshVelocity ,
    // so the FLUID at the wall must move with exactly that.  The STRUCTURAL
    // Newmark velocity  v = vPred + (gamma/(beta dt))(d - dPred)  is a DIFFERENT
    // discrete derivative: from rest it equals (gamma/beta) ~ 2 times the BDF1
    // rate.  Feeding the Newmark velocity therefore drives the fluid ~2x faster
    // than the mesh actually moves -> the reported fluid-mesh and solid
    // velocities "don't match", and the excess is injected as spurious fluid
    // velocity.  true (recommended): impose u_f = meshVelocity at the wall
    // (mesh-consistent, same fluid mesh, no cross-interpolation).  false: the
    // old cross-mesh Newmark sample.
    bool meshConsistentInterfaceVelocity = true;

    // The static prestress equilibrium does NOT include the 0D-heart band motion,
    // so if s.y != 0 at the handoff the band would be yanked to s.y in a SINGLE
    // step -- which Newmark turns into a  ~ (gamma/(beta dt)) * s.y  velocity
    // SPIKE (the "big solid velocity").  With this on, the displacement present
    // at the first dynamic step is taken as the band's reference (offset) and
    // only the 0D-motion INCREMENTS are imposed thereafter, so the band eases out
    // of the prestressed configuration smoothly.  (No effect if s.y(handoff)~0.)
    bool subtractHeartHandoffOffset = true;

    Real solidDensity = 1060.0;
    Real solidYoungModulus = 2.0e6;
    Real solidPoissonRatio = 0.4;

    // Solid viscous (Kelvin-Voigt strain-rate) damping, INDEPENDENT of Newmark:
    // adds the term  int  eta_s  grad(d_dot) : grad(w)  to the momentum balance,
    // i.e. a stress proportional to the STRAIN RATE (sigma_visc ~ eta_s grad d_dot).
    // It is dissipative (power = int eta_s |grad d_dot|^2 >= 0) and damps the
    // HIGH-frequency structural ringing (the loose-coupling oscillation) WITHOUT
    // changing gamma/beta -- it is a physical material contribution, assembled
    // with the same residual/Jacobian split as the mass term (uses the Newmark
    // d_dot, so it stays fully implicit and unconditionally stable).  Units Pa.s.
    // 0 disables it (no contribution).  A "small" value ~ beta_K * E with
    // beta_K ~ 1e-3..1e-2 s, i.e. eta_s ~ 1e3..1e4 here, is a good start; raise
    // until the ringing is gone, back off if the wall feels over-damped/sluggish.
    // Tunable via -coronary_solid_viscosity.
    Real solidViscosity = 0.0;
    // Dissipative Newmark (gamma > 1/2, beta = (gamma + 1/2)^2 / 4):
    // unconditionally stable and damps the high-frequency content of the
    // startup transient (prestress handoff mismatch absorbed in the first
    // steps) so the acceleration spike cannot blow up the predictor.
    // Classic non-dissipative trapezoidal pair: beta = 0.25, gamma = 0.5 -- but
    // that conserves energy EXACTLY (no numerical damping), so any perturbation
    // injected by the loose (lagged-traction) coupling RINGS forever and the
    // structure oscillates.  Default is therefore the mildly DISSIPATIVE Newmark
    //   gamma = 0.6 > 1/2  (adds high-frequency numerical damping),
    //   beta  = (gamma + 1/2)^2 / 4 = 0.3025  (unconditionally stable),
    // which damps the spurious structural ringing while barely touching the
    // resolved low-frequency motion.  Increase gamma toward 0.8-1.0 for MORE
    // damping if it still oscillates; drop back to (0.25, 0.5) only with a clean
    // handoff and >= 2 coupling iterations.  Tunable via -coronary_newmark_gamma
    // / -coronary_newmark_beta.
    Real newmarkBeta = 0.3025;
    Real newmarkGamma = 0.6;

    size_t couplingIterations = 1; // loose Robin-Robin (no Aitken)
    Real couplingTolerance = 1.0e-6; // relative interface-displacement tolerance
    // Robin transmission parameter (both sides of Gamma_FSI).  Optimal
    // scaling alpha = gamma*sqrt(rho_s E) (Burman et al. 2025, Sec. 4.1).
    //   robinAlpha <= 0 -> auto from robinGamma; > 0 -> explicit override.
    Real robinAlpha = 0.0;
    // Robin scaling gamma in alpha = gamma sqrt(rho_s E_eq).  Kept at 1
    // (gamma = 2 was tried to lift the Aitken omega off its 0.05 floor but did
    // NOT help -- a stiffer Robin can destabilize the loose scheme).  Tune via
    // -coronary_robin_gamma / -coronary_robin_alpha instead.
    Real robinGamma = 1.0;

    // 0D heart-motion penalty (as in CoronarySolid): the 0D LV model's radial
    // displacement s.y is imposed weakly as a NORMAL displacement on the basal /
    // myocardial-attachment surfaces (attributes 110..120) via
    //   k ( d.n - disp_0D )( w.n )  on Gamma_heart,
    // so those surfaces follow the beating heart.  k = heartDisplacementPenalty;
    // 0 disables it.  Tune with -coronary_heart_disp_penalty.
    Real heartDisplacementPenalty = 1.0e6;

    // Scale on the imposed 0D-heart radial displacement (disp0D = scale*(s.y -
    // offset)).  The 0D LV radial displacement s.y reaches ~6 mm at systole --
    // that is the LEFT-VENTRICLE scale (R0 ~ 23.6 mm), NOT the coronary scale.
    // Imposing a 6 mm NORMAL displacement on a sub-mm/few-mm vessel wall balloons
    // or collapses the lumen by several radii, which TANGLES the ALE fluid mesh
    // -> degenerate elements -> a SEGV at contraction onset.  Use this to dial
    // the imposed wall motion down to a physically sensible coronary amplitude
    // (start small, e.g. 0.05-0.2, and increase while watching mesh quality).
    // 1.0 = full s.y.  Tunable via -coronary_heart_disp_scale.
    Real heartDisplacementScale = 1.0;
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

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  static void readOptions(Config& cfg)
  {
    readOption("-coronary_dt", cfg.dt);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance);
    readOption("-coronary_prestress_steps", cfg.prestressSteps);
    readOption("-coronary_prestress_fraction", cfg.prestressFraction, 0.0, 1.0);
    readOption("-coronary_prestress_ramp_steps", cfg.prestressRampSteps);
    readOption("-coronary_ramp_steps", cfg.rampSteps);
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
    readOption(
      "-coronary_mesh_consistent_interface_vel", cfg.meshConsistentInterfaceVelocity);
    readOption("-coronary_solid_viscosity", cfg.solidViscosity, 0.0);
    readOption("-coronary_ale_stiff_power", cfg.aleStiffPower, 0.0);
    readOption("-coronary_ale_ref_size", cfg.aleRefSize, 1.0e-30);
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

} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    Config cfg;
    readOptions(cfg);

    // Create the per-case results directory (idempotent) so XDMF/CSV writes
    // land in their own folder.
    if (!cfg.resultsDir.empty())
    {
      std::error_code ec;
      std::filesystem::create_directories(cfg.resultsDir, ec);
      if (ec)
      {
        std::cerr << "Warning: could not create results directory '" << cfg.resultsDir
                  << "': " << ec.message() << '\n';
      }
    }

    const Ventricle::Input modelInput =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    const std::string fluidMesh =
      "../resources/examples/Heart/CoronaryArtery/FSIFluid.mesh";
    MeshType meshFluid = loadMesh(fluidMesh, cfg.meshScale);
    const size_t dimFluid = meshFluid.getSpaceDimension();

    const std::string solidMesh =
      "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    MeshType meshSolid = loadMesh(solidMesh, cfg.meshScale);
    const size_t dimSolid = meshSolid.getSpaceDimension();

    // Spatial dimension shared by both blocks (used by the coupling fields).
    const size_t dim = dimFluid;

    const std::size_t fluidRingFaces = tagRing(meshFluid, BoundaryFluid::FSI,
      BoundaryFluid::FSIRing, BoundaryFluid::Inlet, BoundaryFluid::Outlets);
    const std::size_t solidRingFaces = tagRing(meshSolid, BoundarySolid::FSI,
      BoundarySolid::FSIRing, BoundarySolid::Inlet, BoundarySolid::Outlets);
    std::cout << "FSI ring band: fluid=" << fluidRingFaces
              << " face(s), solid=" << solidRingFaces << " face(s)\n";

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(meshFluid);

    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    const FlatSet<Attribute> contactFaces(
      BoundarySolid::Contact.begin(), BoundarySolid::Contact.end());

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
    PETSc::Variational::GridFunction dIter(dh); // coupling iterate (= dState)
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

    IO::XDMF xdmf_fluid(cfg.xdmfBasename + "fluid");
    xdmf_fluid.setMesh(meshFluid);
    xdmf_fluid.add("FluidVelocity", uOld);
    xdmf_fluid.add("FluidPressure", pOld);
    xdmf_fluid.add("ALEMeshVelocity", meshVelocity);
    xdmf_fluid.add("FluidTraction", fluidTraction);
    xdmf_fluid.add("ALEDisp", aleDisp);
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(cfg.xdmfBasename + "solid");
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", solidVelocity);
    xdmf_solid.write(0.0).flush();

    std::ofstream csv;
    csv.open(cfg.csvPath);
    csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
    for (const Attribute outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_out_" << outlet;
    csv << ",e_interface,coupling_rel\n";

    std::map<Attribute, Windkessel> wk = cfg.outlets;

    // ---- Automatic Murray-law outlet calibration ------------------------
    // Set each outlet's RCR from its ACTUAL area: Q_i ~ r_i^3 (Murray), the
    // tree flow sums to lcaTargetFlow, R_p:R_d = proximalResistanceFraction,
    // and C_i = rcrTau / R_d,i (uniform RCR time constant).  This makes the
    // flow split follow the real branch sizes (so flow stops over-favouring
    // the small branches) independently of the radii of Config::outlets.
    if (cfg.autoCalibrateOutlets)
    {
      const Real mu0 = cfg.viscosity.mu0;
      const Real pim = 0.7 * model.getState().pv; // alpha * pv (distal level)
      const Real par0 = model.getState().par;
      const Real dP = std::max<Real>(par0 - pim, 1.0);
      const Real PI = std::numbers::pi_v<Real>;

      PETSc::Variational::TestFunction qCal(ph);
      LinearForm<PressureFES, ::Vec> calForm(qCal);

      std::map<Attribute, Real> rEq;
      Real sumR3 = 0.0;
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        calForm = BoundaryIntegral(one, qCal).over(tag);
        calForm.assemble();
        const Real area = std::max<Real>(calForm(one), 1e-12);
        rEq[tag] = std::sqrt(area / PI);
        sumR3 += rEq[tag] * rEq[tag] * rEq[tag];
      }

      const Real fp = std::clamp(cfg.proximalResistanceFraction, 0.0, 0.5);
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        const Real w = (rEq[tag] * rEq[tag] * rEq[tag]) / std::max(sumR3, 1e-30);
        const Real Qi = std::max<Real>(cfg.lcaTargetFlow * w, 1e-12);
        const Real Ri = dP / Qi; // total branch resistance
        const Real Rd = (1.0 - fp) * Ri; // distal (peripheral)
        const Real Rp = fp * Ri; // proximal (characteristic)
        // Back out the surrogate radii (keep Lp, Ld): r = (8 mu0 L/(pi R))^1/4.
        auto& g = wk.at(tag);
        g.Rd = std::pow(8.0 * mu0 * g.Ld / (PI * Rd), 0.25);
        g.Rp = std::pow(8.0 * mu0 * g.Lp / (PI * Rp), 0.25);
        g.C = cfg.rcrTau / Rd; // uniform tau = Rd*C
        Alert::Info() << "  [calib] outlet " << tag
                      << "  A=" << (rEq[tag] * rEq[tag] * PI) << " m^2"
                      << "  Q=" << (Qi * 6.0e7) << " mL/min" << "  Rd=" << Rd
                      << "  C=" << g.C << "  tau=" << (Rd * g.C) << " s" << Alert::Raise;
      }
    }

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
    const Real solidVelocityCoeff = gammaN / (betaN * dt);

    const Real yeohC1 = 70000.0;
    const Real yeohC2 = 200000.0;
    const Real yeohC3 = 19000000.0;
    const Real yeohKappa = 1400000.0;

    // Equivalent small-strain isotropic moduli of the Yeoh law:
    //   shear  mu_eq = 2 c1,
    //   Young  E_eq  = 9 kappa mu_eq / (3 kappa + mu_eq).
    // E_eq is the representative stiffness used by the optimal Robin scaling
    // alpha = gamma sqrt(rho_s E)  (Burman, Durst, Fernandez, Guzman & Ruz
    // 2025, Sec. 4.1).  For (c1, kappa) = (7e4, 1.4e6): mu_eq = 1.4e5,
    // E_eq ~ 4.06e5 Pa, so alpha ~ gamma sqrt(1060 * 4.06e5) ~ 2.08e4.
    const Real solidShearEquiv = 2.0 * yeohC1;
    const Real solidYoungEquiv =
      9.0 * yeohKappa * solidShearEquiv / (3.0 * yeohKappa + solidShearEquiv);

    // alpha = gamma * sqrt(rho_s * E_eq) unless explicitly overridden (>0).
    const Real robinAlpha = (cfg.robinAlpha > 0.0)
      ? cfg.robinAlpha
      : cfg.robinGamma * std::sqrt(cfg.solidDensity * solidYoungEquiv);
    Alert::Info() << "Robin parameter alpha = " << robinAlpha
                  << "  (gamma * sqrt(rho_s E_eq), gamma = " << cfg.robinGamma
                  << ", E_eq = " << solidYoungEquiv << " Pa)" << Alert::Raise;
    // Both sides of the interface use one velocity: the backward difference that
    // moves the fluid boundary, or the Newmark velocity on request.
    const Real robinVelocityCoeff =
      robinAlpha * (cfg.meshConsistentInterfaceVelocity ? 1.0 / dt : solidVelocityCoeff);

    const auto& cy = cfg.viscosity;
    const Real gammaReg = cy.gammaRegularization;
    const Real deltaMu = cy.mu0 - cy.muInf;

    const auto normalFluid = BoundaryNormal(meshFluid);

    Solid::Yeoh law(yeohC1, yeohC2, yeohC3, yeohKappa);
    Solid::InternalVirtualWorkTangent solidTangent(law, d, w, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, w, dState);

    // Current fluid solution (read back after each Oseen solve).
    PETSc::Variational::GridFunction uCur(uh);
    PETSc::Variational::GridFunction pCur(ph);
    uCur = zero;
    pCur = 0.0;

    // It refers the data of the interface, given per current area, to the
    // reference surface of the wall.
    const auto arealStretch =
      RealFunction([&](const Point& xs) { return getArealStretch(xs, dIter); });

    // ----------------------------------------------------------------------
    // Fluid Oseen / BDF1-ALE problem
    // ----------------------------------------------------------------------
    // Interface velocity entering the fluid Robin data alpha*u_s.  Two choices:
    //   meshConsistentInterfaceVelocity == true  (recommended):
    //     u_s = meshVelocity(xf) -- the ALE mesh velocity at the wall, i.e. the
    //     BDF1 rate (d^{n+1}-d^n)/dt that the fluid domain boundary ACTUALLY
    //     moves with (GCL).  Same fluid mesh, NO cross-interpolation, and it
    //     guarantees the fluid no-slip velocity equals the mesh velocity so the
    //     two "match".  meshVelocity is refreshed (ALE solve) before this fluid
    //     solve in every coupling iterate.
    //   false (legacy):
    //     u_s = solidVelocity sampled cross-mesh -- the structural NEWMARK
    //     velocity, which differs from the mesh (BDF1) velocity by ~gamma/beta.
    auto interfaceSolidVelocity = VectorFunction(dim, [&](const Point& xf) {
      Math::SpatialVector<Real> value(dim);
      value.setZero();

      if (cfg.meshConsistentInterfaceVelocity)
      {
        const auto w = meshVelocity(xf);
        for (Index i = 0; i < static_cast<Index>(dim); ++i)
          value(i) = w(i);
      }
      else
      {
        const Point xs = movePointToTwin(xf, meshSolid, twins.fluidToSolid);
        const auto us = solidVelocity(xs);
        for (Index i = 0; i < static_cast<Index>(dim); ++i)
          value(i) = us(i);
      }

      if (!isFinite(value))
      {
        static bool reported = false;
        if (!reported)
        {
          reported = true;
          Alert::Warning()
            << "interfaceSolidVelocity: non-finite interface velocity sample; "
            << "using zero there (warned once)." << Alert::Raise;
        }
        value.setZero();
      }

      return value;
    });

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
    // Carreau-Yasuda law of the squared shear rate.
    flowParameters.viscosity = [&](Real squaredShear) -> Real {
      const Real shear = std::sqrt(gammaReg * gammaReg + squaredShear);
      return cy.muInf +
        deltaMu *
        std::pow(1.0 + std::pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);
    };
    SplitSubscales<decltype(uOld), decltype(pOld), decltype(meshVelocity)> subscales(
      flowParameters, ph, dfh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);

    // Robin and convective stabilization coefficient on the interface,
    //   alpha - (rho / 2) (u^n - w) . n,
    // which cancels the boundary flux of the convective term.
    const auto interfaceCoefficient =
      robinAlpha - 0.5 * cfg.fluidDensity * Dot(transport, normalFluid);

    // Per-outlet implicit local resistance Z = scale * R_lag * A, where
    //   R_lag = LAGGED RCR proximal resistance slope (dp_out/dQ at the previous
    //           flux Q^n, from the RCR update below) -- so the implicit damping
    //           AUTOMATICALLY matches the actual (non-Newtonian) outlet
    //           resistance; no hand-tuned Z.
    //   A     = real outlet area.
    // It is re-evaluated each step (see the RCR update) and read by the flow
    // through the function outletImpedance, so the lagged value is picked up on every
    // re-assembly.  outletResistanceScale (default 1) is an optional safety
    // multiplier.  Initialised with the Poiseuille slope 8 mu0 Lp/(pi r^4).
    std::map<Attribute, Real> outletArea;
    std::map<Attribute, Real> outletZ;
    {
      PETSc::Variational::TestFunction qZ(ph);
      LinearForm<PressureFES, ::Vec> zArea(qZ);
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        zArea = BoundaryIntegral(one, qZ).over(tag);
        zArea.assemble();
        outletArea[tag] = std::max<Real>(zArea(one), 1e-12);
        const auto& g = wk.at(tag);
        const Real Rpois = 8.0 * cfg.viscosity.mu0 * g.Lp /
          (std::numbers::pi_v<Real> * std::pow(g.Rp, 4.0));
        outletZ[tag] = cfg.outletResistanceScale * Rpois * outletArea[tag];
      }
    }
    const auto outletImpedance = RealFunction(
      [&](const Point& x) { return outletZ.at(*x.getPolytope().getAttribute()); });

    // The reaction is cubic in the velocity through the transport flux.
    auto interfaceReaction = BoundaryIntegral(interfaceCoefficient * Dot(u, v));
    auto interfaceLoad =
      BoundaryIntegral(robinAlpha * interfaceSolidVelocity - interfaceTraction, v);
    interfaceReaction.over(BoundaryFluid::FSI).setOrder(6);
    interfaceLoad.over(BoundaryFluid::FSI).setOrder(4);

    // Inertia, convection, viscosity and velocity stabilization live in one pair
    // of cell integrators; see OseenStep.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) + cfg.pressurePenalty * Integral(p, q) +
      BoundaryIntegral(inletBackflow * Dot(u, v)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(outletBackflow * Dot(u, v)).over(outletFaces) +
      BoundaryIntegral(pin * Dot(v, normalFluid)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(pout * Dot(v, normalFluid)).over(outletFaces)
      // Implicit local outlet resistance (delta form, per outlet):
      //   + Z_out (u.n)(v.n)  -  Z_out (u^n.n)(v.n).
      // The implicit (u) part damps a step-to-step flux change; the lagged
      // (u^n) part cancels it at steady state (u = u^n), so the converged
      // RCR outlet pressure is unchanged -- only the oscillation is killed.
      + BoundaryIntegral(outletImpedance * Dot(Dot(u, normalFluid) * normalFluid, v))
          .over(outletFaces) -
      BoundaryIntegral(outletImpedance * Dot(Dot(uOld, normalFluid) * normalFluid, v))
        .over(outletFaces) +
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

    // Jacobian/element-size stiffening weight w(x) = (aleRefSize/h_K)^power:
    // small near-wall elements get a larger weight -> move more rigidly, so
    // the distortion is pushed into the large far-field elements (power == 0
    // recovers the plain harmonic extension).
    RealFunction aleStiffFn = [&](const Point& pp) -> Real {
      if (cfg.aleStiffPower <= 0.0)
        return 1.0;
      const Real hK =
        std::pow(pp.getPolytope().getMeasure(), 1.0 / pp.getPolytope().getDimension());
      return std::pow(cfg.aleRefSize / std::max(hK, 1.0e-30), cfg.aleStiffPower);
    };

    Problem ale(dMove, vMove);
    ale = Integral(aleStiffFn * Jacobian(dMove), Jacobian(vMove)) +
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
      if (cfg.meshConsistentInterfaceVelocity)
      {
        const auto previous = dOld(xs);
        for (Index i = 0; i < static_cast<Index>(dim); ++i)
          value(i) = -robinVelocityCoeff * previous(i);
      }
      else
      {
        const auto predictor = dPred(xs);
        const auto velocityPredictor = vPred(xs);
        for (Index i = 0; i < static_cast<Index>(dim); ++i)
        {
          value(i) =
            robinAlpha * velocityPredictor(i) - robinVelocityCoeff * predictor(i);
        }
      }
      for (Index i = 0; i < static_cast<Index>(dim); ++i)
        value(i) = Ja * (value(i) - robinAlpha * velocity(i) - traction(i));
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
    // 0D heart-motion penalty (CoronarySolid style): drive the NORMAL
    // displacement on the basal/myocardial-attachment surfaces (110..120)
    // toward the 0D LV radial displacement disp0D = s.y, so those faces follow
    // the beating heart.  disp0D is refreshed from the 0D model each step.
    const auto normalSolid = BoundaryNormal(meshSolid);
    Real disp0D = 0.0;
    Real disp0DOffset = 0.0; // 0D displacement at the dynamic handoff (step 1)
    auto disp0DFn = RealFunction([&](const Point&) { return disp0D; });
    const Real heartK = cfg.heartDisplacementPenalty;

    // Kelvin-Voigt viscous damping force  int eta_s grad(d_dot):grad(w), with
    // the Newmark velocity  d_dot = vPred + solidVelocityCoeff (dState - dPred).
    // Same residual/Jacobian split as the mass term: the trial-d part is the
    // Jacobian, the GridFunction (dState, dPred, vPred) parts are the residual.
    // eta_s == 0 contributes nothing.
    const Real solidViscImpl = cfg.solidViscosity * solidVelocityCoeff;

    Problem solid(d, w);
    solid = solidMass * Integral(d, w) + solidTangent + solidMass * Integral(dState, w) -
      solidMass * Integral(dPred, w) +
      solidInternal
      // viscous (strain-rate) damping, Newmark-consistent:
      + solidViscImpl * Integral(Jacobian(d), Jacobian(w)) +
      solidViscImpl * Integral(Jacobian(dState), Jacobian(w)) -
      solidViscImpl * Integral(Jacobian(dPred), Jacobian(w)) +
      cfg.solidViscosity * Integral(Jacobian(vPred), Jacobian(w)) +
      DirichletBC(d, zero).on(BoundarySolid::Inlet, BoundarySolid::Outlets[0],
        BoundarySolid::Outlets[1], BoundarySolid::Outlets[2], BoundarySolid::Outlets[3],
        BoundarySolid::Outlets[4], BoundarySolid::Outlets[5]) +
      DirichletBC(d, zero).on(BoundarySolid::FSIRing)
      // 0D heart motion: weakly impose d.n = disp_0D on attributes 110..120
      // (k (d.n)(w.n) [tangent] + k (dState.n)(w.n) - k disp_0D (w.n)
      //  [residual] = k (dState.n - disp_0D)(w.n)).
      + heartK *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid)).over(contactFaces) +
      heartK *
        BoundaryIntegral(Dot(dState, normalSolid), Dot(w, normalSolid))
          .over(contactFaces) -
      heartK * BoundaryIntegral(disp0DFn, Dot(w, normalSolid)).over(contactFaces)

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
    // ----------------------------------------------------------------------
    if (cfg.prestressSteps > 0)
    {
      // Prestress STATICALLY only to prestressFraction*par (e.g. 0.8*par): the
      // bulk of the inflation is done in equilibrium, and the dynamic loop then
      // ramps the remaining (1 - prestressFraction) of the loads gently over
      // prestressRampSteps (see loadRamp below).  The fluid is seeded at this
      // SAME partial level (pOld = pCur = prestressFraction*par) so the
      // transferred wall traction is in (approximate) balance with the partial
      // prestressed wall equilibrium at the handoff -> small first residual,
      // and the last 20% is eased in instead of slammed on step 1.  Set
      // prestressFraction = 1.0 for the previous full-prestress behaviour.
      const Real p0 = cfg.prestressFraction * model.getState().par;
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

      // Pressurized fluid start: seed the fluid pressure at the SAME partial
      // prestress level (prestressFraction*par) so the transferred wall
      // traction starts in (approximate) balance with the partial prestressed
      // wall equilibrium (no follower level any more).  The dynamic loadRamp
      // takes it from here up to the full par.
      pOld = p0;
      pCur = p0;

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

      // 0D heart radial displacement imposed (weakly) on attributes 110..120.
      // Optionally referenced to the handoff value so the band eases out of the
      // prestressed configuration instead of lurching to s.y in one step (which
      // Newmark amplifies into a velocity spike); see subtractHeartHandoffOffset.
      if (cfg.subtractHeartHandoffOffset)
      {
        if (step == 1)
          disp0DOffset = s.y;
        disp0D = cfg.heartDisplacementScale * (s.y - disp0DOffset);
      }
      else
      {
        disp0D = cfg.heartDisplacementScale * s.y;
      }

      // Startup load ramp ("rampage").  With the prestress the wall is already
      // in pressurized equilibrium, so the loads are imposed at full strength
      // from step 1 (loadRamp == 1).  WITHOUT the prestress (prestressSteps ==
      // 0) the lumen is inflated from the unloaded reference state by climbing
      // the imposed inlet/outlet pressures 0 -> 1 over rampSteps steps.
      //
      // A SMOOTHSTEP profile (C^1, zero slope at both ends) is used instead of
      // a linear ramp: it keeps d/dt of the load small, so the compliant wall
      // inflates quasi-statically and the fluid never builds the large inflow
      // velocity (-> Bernoulli suction / negative interior pressure) that a
      // fast ramp produces.  Inflating a compliant vessel from rest is an
      // intrinsically violent transient; ramp SLOWLY (rampSteps large) or,
      // better, use the prestress, which inflates the wall quasi-statically
      // BEFORE the dynamics so this transient never happens.
      Real loadRamp = 1.0;
      if (cfg.prestressSteps == 0 && cfg.rampSteps > 0)
      {
        const Real sRamp =
          std::min(Real(1.0), static_cast<Real>(step) / static_cast<Real>(cfg.rampSteps));
        loadRamp = sRamp * sRamp * (3.0 - 2.0 * sRamp); // smoothstep 0 -> 1
      }
      else if (cfg.prestressSteps > 0 && cfg.prestressFraction < 1.0 &&
        cfg.prestressRampSteps > 0)
      {
        // Hybrid handoff: the wall was prestressed STATICALLY only to
        // prestressFraction*par and the fluid seeded at that same level, so on
        // step 1 the loads start at prestressFraction (matched, ~zero residual)
        // and smoothstep up to the full par over prestressRampSteps, easing the
        // remaining (1 - prestressFraction) of the inflation in dynamically.
        // step is 1-based; offset by one so step 1 lands EXACTLY on
        // prestressFraction (matched seed -> ~zero handoff residual).
        const Real sRamp = std::min(Real(1.0),
          static_cast<Real>(step - 1) / static_cast<Real>(cfg.prestressRampSteps));
        const Real ss = sRamp * sRamp * (3.0 - 2.0 * sRamp); // smoothstep 0 -> 1
        loadRamp =
          cfg.prestressFraction + (1.0 - cfg.prestressFraction) * ss; // frac -> 1
      }

      // Physiological pressures (ramped on a no-prestress start).
      pinValue = loadRamp * s.par;
      for (const auto& [tag, bc] : wk)
      {
        // Full windkessel pressure pout = pc + Rp*Q (lagged), imposed as a
        // Neumann traction -- identical to CoupledLV0DCoronary3D, the proven
        // 0D-3D outlet treatment.  Stability requires a PHYSIOLOGICAL Rp (see
        // RCR::Rp); an over-stiff Rp makes pout hypersensitive to Q and the
        // outlet oscillates.  The same loadRamp scales the outlet level so the
        // inlet-to-outlet pressure gradient inflates consistently.
        outletPressureValue[tag] = loadRamp *
          (s.par - cfg.pressureDropScale * (s.par - bc.pout) - cfg.epicardialDrop);
      }
      // No direct wall load: the wall is driven purely by the fluid traction,
      // which itself follows the ramped inlet/outlet pressures, so the wall
      // still inflates gradually on a no-prestress start.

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
      // 0D heart-motion diagnostic: the radial displacement s.y from the 0D
      // LV model that is imposed (weakly, penalty heartK) as the normal
      // displacement on the basal/contact band (attributes 110..120).  If
      // this is ~0 the 0D model is not contracting, so NO penalty value will
      // move the band; if it is non-zero (~mm) but the band does not follow,
      // the penalty heartK is too weak relative to inertia/stiffness -- raise
      // -coronary_heart_disp_penalty.
      Alert::Info() << "  [0D-heart] s.y = " << s.y << " m"
                    << "   imposed disp0D = " << disp0D << " m"
                    << "   (radial vel s.v = " << s.v << " m/s,"
                    << "  penalty k = " << heartK << ")" << Alert::Raise;

      std::map<Attribute, Real> qOut;
      for (const Attribute outlet : BoundaryFluid::Outlets)
        qOut[outlet] = 0.0;
      Real qOutSum = 0.0;
      Real qIn = 0.0;
      bool stepFailed = false;
      Real lastRel = 0.0; // final relative interface change (coupling)
      size_t couplesDone = 0; // coupling iterates actually performed

      {
        for (size_t couple = 1; couple <= cfg.couplingIterations; ++couple)
        {
          // Solid Newmark solve on the reference mesh. The nonlinear solver
          // evaluates the residual with the latest interface data.
          snes.solve();
          if (!snes.converged())
          {
            std::cerr << "Solid SNES failed at step " << step << " (coupling iterate "
                      << couple << ") after " << snes.getIterationNumber()
                      << " iterations.\n";
            stepFailed = true;
            break;
          }

          // Full (un-relaxed) interface update: dIter <- dState.  NO Aitken
          // relaxation -- loose Robin-Robin coupling (couplingIterations == 1
          // by default; for > 1 this is a plain Picard fixed point).  rel is
          // kept purely as a per-step diagnostic.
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

          // Newmark kinematics from the updated iterate dIter (= dState).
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
                        << "  |d - dPrev| = " << deltaNorm << Alert::Raise;

          // Converged: skip the redundant ALE+fluid solve (iterate 1 must
          // always run the fluid).
          if (couple > 1 && rel < cfg.couplingTolerance)
            break;

          setVertices(meshFluid, referenceVertices);
          // Re-assemble on the reference mesh so the FSI DirichletBC picks up
          // the CURRENT solid displacement iterate 'dIter' (see note above).
          ale.assemble(AssemblyTarget::RHS);
          aleSolver.solve();
          aleDisp.setData(dMove.getSolution().getData());

          // Guard: if the ALE lift is non-finite (mesh about to tangle from too
          // large an interface displacement, e.g. an over-large imposed heart
          // motion at contraction onset), STOP the step cleanly instead of
          // moving the mesh with NaN/Inf vertices -> which would segfault in the
          // next assembly / cross-mesh sample.  This converts the SEGV into a
          // diagnosable failure.
          {
            PetscReal aleNorm = 0.0;
            VecNorm(aleDisp.getData(), NORM_INFINITY, &aleNorm);
            if (!std::isfinite(static_cast<Real>(aleNorm)))
            {
              std::cerr << "ALE lift non-finite at step " << step << " (coupling iterate "
                        << couple << "): the fluid mesh is tangling -- reduce the "
                        << "imposed interface displacement (e.g. "
                        << "-coronary_heart_disp_scale) or the time step.\n";
              stepFailed = true;
              break;
            }
          }

          // ALE mesh velocity.
          meshVelocity = aleDisp;
          meshVelocity -= aleDispOld;
          meshVelocity *= 1.0 / dt;

          displaceVertices(meshFluid, referenceVertices, aleDisp);

          subscales.setTransport(uOld, meshVelocity);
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

      // ---- Interface power (Robin-Robin energy consistency) -------------
      // E_Gamma = int_FSI (sigma_f n_f) . (u_f - d_dot_s), the rate of work done
      // against the kinematic mismatch. It vanishes when the coupling converges.
      flux =
        BoundaryIntegral(Dot(interfaceTraction, interfaceSolidVelocity - uCur), qFlux)
          .over(BoundaryFluid::FSI);
      flux.assemble();
      const Real eInterface = flux(one);

      // ---- Startup/stability diagnostics --------------------------------
      // p range: a strongly NEGATIVE interior pressure means the wall is
      // inflating faster than the inflow can fill -> Bernoulli/inertial
      // suction (ramp too fast, or use the prestress).
      // mass = qIn + qOutSum = -d|lumen|/dt (no-slip wall): < 0 while the wall
      // inflates, -> 0 once the lumen reaches equilibrium.  If |mass| does NOT
      // decay toward 0 as loadRamp -> 1, suspect a GCL / mass-conservation
      // problem rather than a physical transient.
      {
        PetscReal pMin = 0.0, pMax = 0.0;
        VecMin(pCur.getData(), PETSC_NULLPTR, &pMin);
        VecMax(pCur.getData(), PETSC_NULLPTR, &pMax);
        Alert::Info() << "  [diag] p in [" << pMin << ", " << pMax << "] Pa"
                      << "  mass(qIn+qOut) = " << (qIn + qOutSum)
                      << "  E_iface = " << eInterface << " W"
                      << "  | coupling: iters = " << couplesDone << "/"
                      << cfg.couplingIterations << "  interface change = " << lastRel
                      << Alert::Raise;
      }

      // RCR / Windkessel update from the converged interface flux.
      for (const Attribute outlet : BoundaryFluid::Outlets)
      {
        wk.at(outlet).advance(
          cfg.viscosity, s.pv, model.getHistory().nm1.pv, qOut[outlet], dt);
      }

      // Lagged implicit-resistance update: Z_i = scale * R_lag * A_i, with the
      // RCR proximal resistance evaluated at THIS step's flux (secant
      // dp_out/Q, Poiseuille fallback near zero flux).  Read by the flow's
      // outletImpedance on the next assembly -> automatic, non-Newtonian-consistent Z.
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        const Real Qi = qOut[tag];
        const auto& g = wk.at(tag);
        const Real dpP = g.pout - g.pc; // proximal drop
        const Real Rpois = 8.0 * cfg.viscosity.mu0 * g.Lp /
          (std::numbers::pi_v<Real> * std::pow(g.Rp, 4.0));
        const Real R = (std::abs(Qi) > 1e-10) ? std::abs(dpP / Qi) : Rpois;
        outletZ[tag] = cfg.outletResistanceScale * R * outletArea[tag];
      }

      // Advance the subscale and the projections on the mesh of this step.
      subscales.advance(uOld, uCur, pCur, meshVelocity);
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
        csv << ',' << eInterface << ',' << lastRel << '\n';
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

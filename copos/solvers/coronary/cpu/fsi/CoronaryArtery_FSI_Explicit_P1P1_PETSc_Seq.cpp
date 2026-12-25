/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq.cpp
 * @brief Explicit (staggered) sequential PETSc coronary ALE FSI, P1/P1
 * variant.
 *
 * Equal-order P1 velocity / P1 pressure fluid (NOT inf-sup stable) and P1
 * solid.  Because Taylor-Hood is lost, the pressure mode is stabilized with an
 * additional pressure-gradient (PSPG / grad-p) VMS term on top of the
 * convective and grad-div stabilizations.  Everything else matches the P2/P1
 * solver (CoronaryArtery_FSI_Explicit_PETSc_Seq.cpp).  k = 1 in the tau
 * formulas.  Outputs go to results_p1p1/.
 *
 * Physics: Carreau-Yasuda blood flow (ALE, conservative BDF1) in a coronary
 * tree, coupled to a hyperelastic arterial wall (total Lagrangian, Newmark)
 * by the Robin-Robin loose coupling of Burman, Durst, Fernandez, Guzman &
 * Ruz (2025), incl. the interface convective stabilization and the
 * alpha = gamma sqrt(rho_s E) scaling.  0D heart model (CCMLC2014) at the
 * inlet.  Outlets: the R-mu intramyocardial closure of CoupledLV0DCoronary3D
 * -- Starling resistor on the transmural pressure p_tm, universal WRMS
 * apparent-viscosity table (Carreau-Yasuda or Quemada), and the arteriolar
 * resistance R_a Phi_a assembled IMPLICITLY as R_a Phi_a A (u.n)(v.n) so the
 * 0D-3D coupling is unconditionally stable in dt.
 *
 * Stabilization parameters (tau_K, tau_C, tau_p) are evaluated POINTWISE from
 * the local lagged Carreau-Yasuda viscosity (Atrium pattern); only the
 * orthogonal-subscale projections Pi[(grad u)u], u' and pi~ are L2-projected.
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
 * Attributes: 1 = FSI wall; caps: fluid 27 (inlet) / 24,25,26,28,30,31
 * (outlets), solid 153 (inlet) / 150,151,152,154,155,156 (outlets);
 * 99 = clamped FSI ring band; 110..120 = solid heart-contact patches.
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
#include "Copos/Coronary/NodalAverage.h"
#include "Copos/Coronary/TubeViscosity.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/WallLayers.h"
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
    static constexpr Attribute FSI = 1;
    static constexpr Attribute Inlet = 150;
    static constexpr std::array<Attribute, 6> Outlets{{151, 152, 153, 154, 155, 156}};
    static constexpr Attribute FSIRing = 99;
    static constexpr std::array<Attribute, 1> Contact{{101}};

    /// Outer (adventitial) surface pieces; xi = 1 there for the transmural
    /// coordinate (xi = 0 on the FSI/luminal surface).
    static constexpr std::array<Attribute, 2> Outer{{2, 101}};
  };

  // --------------------------------------------------------------------------
  // R-mu coronary outlet (ported from CoupledLV0DCoronary3D): one state per
  // outlet, the microvascular transmural pressure p_tm = p_c - p_im.  The
  // compartment is intramyocardial, so p_im is the REFERENCE of the whole
  // compartment (not a source added to the balance); the venous limb is a
  // Starling resistor whose throat closes at p_im (Permutt-Riley; Downey &
  // Kirk 1975).  The arteriolar resistance R_a Phi_a is assembled IMPLICITLY
  // on the 3D outlet boundary as R_a Phi_a A (u.n)(v.n), so p_out carries only
  // p_c and the coupling is unconditionally stable in dt.  Phi = mu_ap/mu_N is
  // the rheological modulation read off the universal WRMS table.
  // See the RCR documentation in CoronaryArtery/CoupledLV0DCoronary3D.h.
  // --------------------------------------------------------------------------
  struct RCR
  {
    /// Microvascular transmural pressure p_tm = p_c - p_im.  THE state.
    Real ptm = 0.0;

    /// Diagnostic: microvascular pressure, p_c = p_tm + p_im.
    Real pc = 0.0;

    /// Outlet pressure applied to the 3D model (the p_c part; R_a Phi_a Q is
    /// assembled implicitly, see Ra below).
    Real pout = 0.0;

    /// Flow leaving the compartment towards the right atrium (Starling).
    Real qd = 0.0;

    /// Intramyocardial (tissue) pressure, p_im = alpha p_LV.
    Real pim = 0.0;

    /// Arteriolar lumped resistance at the reference viscosity (implicit).
    Real Ra = 0.0;

    /// Venular lumped resistance at the reference viscosity.
    Real Rv = 0.0;

    /// Microvascular compliance, C_tot weighted by the Murray split.
    Real C = 0.0;

    /// Measured outlet area; scales the implicit term R_a Phi_a A (u.n)(v.n).
    Real area = 0.0;

    /// Calibrated branch flow, reference point of the modulation Phi(q).
    Real q0 = 0.0;

    /// Derived resting wall shear rate of the arteriolar limb (1/s).
    Real gammaA = 0.0;

    /// Derived resting wall shear rate of the venular limb (1/s).
    Real gammaV = 0.0;

    /// Diagnostic: apparent-viscosity multiplier of the arteriolar limb.
    Real muA = 1.0;

    /// Diagnostic: apparent-viscosity multiplier of the venular limb.
    Real muV = 1.0;

    /// Diagnostic: stored microvascular volume, V = C p_tm.
    Real vol = 0.0;
  };

  struct Config
  {
    // All outputs go under resultsDir so the P2/P1 and P1/P1 runs can execute
    // concurrently (different cores) without clobbering each other's files.
    std::string resultsDir = "results_p1p1_laplacian";
    std::string xdmfBasename =
      "results_p1p1_laplacian/CoronaryArtery_FSI_Explicit_P1P1";
    std::string csvPath = "results_p1p1_laplacian/CoronaryArtery_FSI_Explicit_P1P1.csv";
    Real meshScale = 1.0e-3;

    Real dt = 1.0e-3;
    size_t nsteps = 4 * static_cast<int>(0.85 / 1.0e-3);

    Real pressureDropScale = 1.0;

    // Fixed epicardial forward pressure drop [Pa] subtracted from EVERY outlet:
    //   p_out_3D = par - pressureDropScale*(par - p_out_RCR) - epicardialDrop.
    Real epicardialDrop = 0.0;

    // Automatic anatomical outlet calibration (CoupledLV0DCoronary3D scheme):
    // outlet areas measured on the mesh, Murray split Q_i ~ r_i^3, and the three
    // lumped quantities that appear in the balance -- R_a, R_v, C -- built from
    // the resting pressure budget dP = par(0) - P_RA:
    //   R_v,i = f_v dP / Q_i,  R_a,i = (1 - f_v) dP / Q_i,  C_i = C_tot w_i.
    bool autoCalibrateOutlets = true;
    Real lcaTargetFlow = 1.5e-6;     // m^3/s  (~90 mL/min; LCA rest ~150-250)

    // Newtonian calibration viscosity mu_N: R_a and R_v are the NEWTONIAN
    // resistances of the budget, so a change of blood properties moves Phi and
    // therefore the flow (normalizing by the running rheology would absorb it).
    Real newtonianCalibrationViscosity = 0.0035;
    // Total microvascular compliance (m^3/Pa), split by the Murray weight.
    Real coronaryComplianceTotal = 4e-10;
    // Venular share of the microvascular pressure budget (head-loss split).
    Real venularPressureFraction = 0.13;
    // Fraction of LV pressure transmitted to the intramyocardial compartment,
    // p_im = intramyocardialFraction * p_LV (bed-averaged, 0.5-0.7).
    Real intramyocardialFraction = 0.7;
    // Right atrial (coronary sinus) drainage pressure.
    Real rightAtrialPressure = 1800.0;

    // Morphometric operating point (r, v) of each limb: intravital-microscopy
    // measurables from which gamma_0 = 4v/r, N, L and T are derived.
    Real arteriolarRadius = 25.0e-6;
    Real arteriolarVelocity = 5.0e-3;
    Real venularRadius = 30.0e-6;
    Real venularVelocity = 3.0e-3;
    // Reference mean transit time for the calibration consistency check (s).
    Real referenceTransitTime = 1.5;

    // Rheological model of the 0D outlet closure.

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 0.0;
    Real inletBackflowStabilization = 1.0;
    Real outletBackflowStabilization = 1.0;
    BloodRheology viscosity{.mu0 = 0.301,
      .muInf = 0.0055,
      .lambda = 16.15,
      .n = 0.21,
      .yasuda = 0.77,
      .gammaRegularization = 1.0e-3};

    Real inletImpedance = 1e3;
    Real inletTangentialDamping = 1e3;

    Real outletResistanceScale = 1.0;

    // Static follower-pressure prestress: ramp 0 -> par(0) in this many
    // increments (0 = disabled)
    size_t prestressSteps = 50;

    // Prestress STATICALLY to prestressFraction*par, then ramp the remaining
    // (1 - prestressFraction) of the loads smoothly from prestressFraction -> 1

    Real prestressFraction = 0.975;
    size_t prestressRampSteps = 10;

    // Projected-VMS convective stabilization scale (lagged Oseen, ported from
    // the working CoupledLV0DCoronary3D fluid).  0 disables the VMS terms and
    // recovers the plain Temam-stabilized fluid; 1 is the nominal scaling.
    Real vmsScale = 1.0;

    // Grad-div (continuity / "div-u") stabilization scale.
    Real gradDivScale = 1.0;

    // ALE mesh-motion (harmonic extension) stiffening.  The lift is
    //   int  w(x) grad d : grad v ,   w(x) = (aleRefSize / h_K)^aleStiffPower ,
    // i.e. Jacobian/element-size stiffening (Stein-Tezduyar-Benney)
    Real aleStiffPower = 0.75;
    Real aleRefSize = 5.0e-4;

    // Kinematic interface velocity for the fluid no-slip / Robin data.  By the
    // geometric conservation law the ALE mesh boundary moves at the BDF1 rate
    //   w|FSI = (d^{n+1} - d^n)/dt = meshVelocity ,
    // so the FLUID at the wall must move with exactly that.
    bool meshConsistentInterfaceVelocity = true;

    bool subtractHeartHandoffOffset = true;

    Real pgpScale = 1.0;

    Real solidDensity = 1060.0;

    Real solidViscosity = 4.e3;

    Real newmarkBeta = 0.25;
    Real newmarkGamma = 0.5;

    size_t couplingIterations = 1; // Picard passes; snes.solve() re-evaluates each pass
    Real couplingTolerance = 1.0e-6; // relative interface-displacement tolerance

    Real robinAlpha = 0.0;
    Real robinGamma = 1.0; // scales the Robin alpha = gamma*sqrt(rho_s E); raise
    // to enforce no-slip harder (smaller interface slip)

    Real heartDisplacementPenalty = 1.e7;
    Real heartDisplacementScale = 1.0;

    // Viscoelastic outlet tethering (spring/dashpot per unit area on the cap
    // annuli).  With the ring band now confined to the INLET, these springs are
    // the ONLY thing holding the outlet ends: 5e1 Pa/m left them essentially
    // free-flying, so the defaults are raised to a perivascular-tethering level
    // (1e4-1e6 Pa/m is the physiological ballpark).
    Real aViscCondition = 1.0e5;
    Real bViscCondition = 1.0e3;

    // Transmural grading of the wall constitutive law, applied as a spatial
    // multiplier m(xi) on the Yeoh energy (see GradedYeoh.h), where xi in [0,1]
    // is the harmonic through-thickness coordinate (0 = lumen/intima side,
    // 1 = adventitia).  Bands: xi < 1/3 intima, middle third media (reference),
    // xi > 2/3 adventitia, blended with smoothsteps.
    //
    // Defaults follow the classical healthy-artery picture (Holzapfel-Gasser-
    // Ogden 2000): a thin, mechanically insignificant intima (soft), the
    // load-bearing media as reference, and a stiffer collagenous adventitial
    // sleeve, normalized so the thickness-weighted mean is ~1 and the global
    // compliance of the tuned homogenized wall is preserved.  NOTE: for aged /
    // atherosclerotic coronaries Holzapfel et al. (2005) measured the OPPOSITE
    // low-strain ordering (ground-matrix mu: intima 27.9, media 1.27,
    // adventitia 7.56 kPa); to run that profile set roughly
    // (intima, media, adventitia) = (2.3, 0.10, 0.76).
    WallLayers layers;
  };

  /**
   * @brief Returns the data of the ventricle and of its circulation, in SI units.
   *
   * The contraction, the circulation and the blood have other values than the common
   * ones, and the waveforms are smooth.
   *
   * @return Input of the reduced model.
   */
  static Ventricle::Input makeModelInput()
  {
    Ventricle::Input in =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);

    in.sigma0 = 1.5e5;

    in.Cp = 8.e-9;
    in.Cd = 5.0e-10;

    in.mu_0 = 0.301;
    in.mu_Inf = 0.0055;
    in.lambda = 16.152;
    in.n = 0.21;
    in.yasuda = 0.77;
    in.proximalRadius = 0.0125;
    in.distalRadius = 0.00175;
    in.distalLength = 0.2;

    in.Kat = 2.0e-6;
    in.Kar = 2.0e-7;

    in.pAt = Rodin::Examples::Heart::atrialPressure;
    in.u = Rodin::Examples::Heart::periodicActivation;

    return in;
  }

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
    readOption("-coronary_vms_scale", cfg.vmsScale, 0.0);
    readOption("-coronary_graddiv_scale", cfg.gradDivScale, 0.0);
    readOption("-coronary_pgp_scale", cfg.pgpScale, 0.0);
    readOption("-coronary_inlet_impedance", cfg.inletImpedance, 0.0);
    readOption("-coronary_outlet_resistance_scale", cfg.outletResistanceScale, 0.0);
    readOption("-coronary_pressure_drop_scale", cfg.pressureDropScale, 0.0);
    readOption("-coronary_epicardial_drop", cfg.epicardialDrop, 0.0);
    readOption("-coronary_auto_calibrate", cfg.autoCalibrateOutlets);
    readOption("-coronary_lca_flow", cfg.lcaTargetFlow, 1.0e-12);
    readOption("-coronary_heart_disp_penalty", cfg.heartDisplacementPenalty, 0.0);
    readOption("-coronary_heart_disp_scale", cfg.heartDisplacementScale);
    readOption("-coronary_subtract_heart_offset", cfg.subtractHeartHandoffOffset);
    readOption(
      "-coronary_mesh_consistent_interface_vel", cfg.meshConsistentInterfaceVelocity);
    readOption("-coronary_solid_viscosity", cfg.solidViscosity, 0.0);
    readOption("-coronary_grade_intima", cfg.layers.intima, 0.0);
    readOption("-coronary_grade_media", cfg.layers.media, 0.0);
    readOption("-coronary_grade_adventitia", cfg.layers.adventitia, 0.0);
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

  // --------------------------------------------------------------------------
  // R-mu coronary outlet update (ported from
  // CoupledLV0DCoronary3D::updateOutlet0D):
  //
  //   3D --[R_a Phi_a, assembled implicitly]--> (p_c, C) --[R_v Phi_v]--> P_RA
  //                                                ^
  //                                             p_im(t)
  //
  // One state, p_tm = p_c - p_im:
  //   C d(p_tm)/dt = q_a - q_v,           q_a = Q  (the measured 3D flux)
  //   q_v = [p_c - max(p_im, P_RA)] / (R_v Phi_v)  if the lumen is open
  //   q_v = 0                                       if the throat is shut
  //   p_out = p_im + p_tm       (+ R_a Phi_a Q, assembled in the 3D form).
  //
  // The gate sits on the STATE of the lumen, not on the sign of the driving
  // pressure: with p_im <= P_RA nothing can collapse and q_v takes either
  // sign; with p_im > P_RA the throat is a check valve, shut once p_tm <= 0.
  // Implicit Euler + scalar Newton on p_tm; dq_v/dp_tm >= 0 everywhere, so
  // R' = C/dt + dq_v/dp_tm > 0 and the iteration converges globally.
  // --------------------------------------------------------------------------
  static void updateOutlet0D(const Config& cfg, const TubeViscosity& wrms,
    const Ventricle& model, RCR& bc, Real Q, Real dt)
  {
    const auto& s = model.getState();
    constexpr Real StepTolerance = 1.0e-9;
    constexpr int MaxIterations = 50;
    constexpr Real ZeroFlow = 1.0e-16;

    const Real pim = cfg.intramyocardialFraction * s.pv;
    const Real ptmOld = bc.ptm;

    // Drainage pressure of the Starling throat: right atrium outside the
    // myocardium, the collapse pressure p_im inside.
    const Real pDrain = std::max<Real>(pim, cfg.rightAtrialPressure);

    const bool waterfall = pim > cfg.rightAtrialPressure;

    auto venousLumenOpen = [&](Real p) { return !waterfall || p > 0.0; };

    const Real Rv = std::max<Real>(bc.Rv, 1e-300);
    const Real C = std::max<Real>(bc.C, 1e-300);
    const Real q0 = std::max<Real>(std::abs(bc.q0), 1e-300);

    // Rheological modulation: the universal WRMS curve at the nominal shear
    // rate of the limb, normalized by the FIXED Newtonian calibration
    // viscosity mu_N (never the running rheology).
    const Real muN = std::max<Real>(cfg.newtonianCalibrationViscosity, 1e-300);

    auto viscosityFactorV = [&](Real q) -> Real {
      const Real aq = std::abs(q);
      const Real g = (aq < ZeroFlow) ? ZeroFlow : bc.gammaV * aq / q0;
      return wrms(g) / muN;
    };

    // Phi_v depends on |q_v|, so it is held fixed inside each Newton step and
    // refreshed between steps, seeded from the previous drainage (at zero flow
    // the CY plateau gives mu_0, ~ 80x mu_inf).
    Real ptm = ptmOld;
    Real qv = bc.qd;
    Real phiV = viscosityFactorV(qv);
    bool converged = false;

    for (int it = 0; it < MaxIterations; ++it)
    {
      phiV = viscosityFactorV(qv);

      const Real drive = (ptm + pim) - pDrain;
      const Real Gv = 1.0 / (Rv * phiV);
      const bool open = venousLumenOpen(ptm);

      qv = open ? drive * Gv : 0.0;

      const Real R = C * (ptm - ptmOld) / dt - Q + qv;
      const Real J = C / dt + (open ? Gv : 0.0);

      const Real d = -R / J;
      ptm += d;

      if (std::abs(d) < StepTolerance * (1.0 + std::abs(ptm)))
      {
        converged = true;
        break;
      }
    }

    if (!converged || !std::isfinite(ptm))
    {
      std::cerr << "Warning: coronary outlet solve did not converge. "
                << "Keeping previous state.\n";
      ptm = ptmOld;
    }

    // Final consistent evaluation at the converged state.
    const Real pc = ptm + pim;
    const Real drive = pc - pDrain;

    phiV = viscosityFactorV(qv);
    qv = venousLumenOpen(ptm) ? drive / (Rv * phiV) : 0.0;

    bc.ptm = ptm;
    bc.pim = pim;
    bc.pc = pc;
    bc.qd = qv;
    bc.vol = C * std::max<Real>(ptm, 0.0);
    bc.muV = phiV;

    // Arteriolar modulation, exported here and consumed by the next 3D solve
    // through the implicit boundary term R_a Phi_a A (u.n)(v.n).
    const Real aQ = std::abs(Q);
    const Real gammaA = (aQ < ZeroFlow) ? ZeroFlow : bc.gammaA * aQ / q0;
    bc.muA = wrms(gammaA) / muN;

    // Pressure applied to the 3D outlet as a Neumann traction.  The resistive
    // part R_a Phi_a Q is NOT included here: assembling it implicitly is what
    // removes the one-step lag on the dominant resistance.
    bc.pout = pc;
  }

} // namespace

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    // Mass-matrix projections (VMS subscales, gradient recovery for the WSS)
    // are SPD: CG + Jacobi, never the global direct solver (Atrium pattern).
    Copos::Run::setDefaultOption("-coronary_mass_ksp_type", "cg");
    Copos::Run::setDefaultOption("-coronary_mass_pc_type", "jacobi");
    // One unknown serves several loads, and a solve starts from the last solution.
    // The test for divergence would keep it when the new load is far smaller.
    Copos::Run::setDefaultOption("-coronary_mass_ksp_divtol", "1e30");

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

    const Ventricle::Input modelInput = makeModelInput();
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    const std::string fluidMesh =
      "../resources/examples/Heart/CoronaryArtery/Stenosis80.mesh";
    MeshType meshFluid = loadMesh(fluidMesh, cfg.meshScale);
    const size_t dimFluid = meshFluid.getSpaceDimension();

    const std::string solidMesh =
      "../resources/examples/Heart/CoronaryArtery/Prismatic80.mesh";
    MeshType meshSolid = loadMesh(solidMesh, cfg.meshScale);
    const size_t dimSolid = meshSolid.getSpaceDimension();

    // Spatial dimension shared by both blocks (used by the coupling fields).
    const size_t dim = dimFluid;

    // Ring band ONLY around the INLET.  The outlets are held by the
    // viscoelastic boundary condition (a, b below): ringing them too would
    // clamp the one-element wall band next to every outlet cap and pin the
    // outlet ends rigidly no matter how soft the springs are (with a single
    // wedge layer every cap node is one edge away from the ring).
    const std::size_t fluidRingFaces = tagRing(
      meshFluid, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet);
    const std::size_t solidRingFaces = tagRing(
      meshSolid, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet);
    std::cout << "FSI ring band: fluid=" << fluidRingFaces
              << " face(s), solid=" << solidRingFaces << " face(s)\n";

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(meshFluid);

    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    const FlatSet<Attribute> solidOutletFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());

    // Fluid problem
    using VelocityFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using PressureFES = H1<1, Real, MeshType>;
    using DisplacementFluidFES = H1<1, Math::SpatialVector<Real>, MeshType>;

    // Solid problem
    using DisplacementFES = H1<1, Math::SpatialVector<Real>, MeshType>;

    // Laplacian
    using LaplacianFES = H1<1, Real, MeshType>;

    VelocityFES uh(std::integral_constant<size_t, 1>{}, meshFluid, dimFluid);
    PressureFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    DisplacementFluidFES dfh(std::integral_constant<size_t, 1>{}, meshFluid, dimFluid);

    DisplacementFES dh(std::integral_constant<size_t, 1>{}, meshSolid, dimSolid);

    LaplacianFES lh(std::integral_constant<size_t, 1>{}, meshSolid);

    // Fluid trial/test (velocity-pressure).
    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);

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
    PETSc::Variational::GridFunction shearWall(uh);
    PETSc::Variational::GridFunction gradRec0(uh);
    PETSc::Variational::GridFunction gradRec1(uh);
    PETSc::Variational::GridFunction gradRec2(uh);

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

    // Laplacian  trial/test.
    PETSc::Variational::TrialFunction l(lh);
    PETSc::Variational::TestFunction t(lh);

    // Through-thickness (transmural) coordinate xi: harmonic between the
    // luminal (FSI) surface, xi = 0, and the adventitial surface (Outer),
    // xi = 1.  Solved once at startup (below, next to the heart-weight
    // laplacian); works for ANY number of wedge layers.  Initialized to 0.5
    // (media) so a premature evaluation before the solve grades to 1.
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
    aleDisp = zero;
    aleDispOld = zero;
    meshVelocity = zero;
    fluidTraction = zero;
    interfaceTraction = zero;
    interfaceTractionNew = zero;

    uOld.setName("FluidVelocity");
    shearWall.setName("shearStress");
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
    xdmf_fluid.add("shearStress", shearWall);
    xdmf_fluid.write(0.0).flush();

    IO::XDMF xdmf_solid(cfg.xdmfBasename + "solid");
    xdmf_solid.setMesh(meshSolid);
    xdmf_solid.add("Displacement", dState);
    xdmf_solid.add("SolidVelocity", solidVelocity);
    xdmf_solid.write(0.0).flush();

    IO::XDMF xdmf_laplacian(cfg.xdmfBasename + "laplacian");
    xdmf_laplacian.setMesh(meshSolid);
    xdmf_laplacian.add("laplacian", l.getSolution());

    std::ofstream csv;
    csv.open(cfg.csvPath);
    csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
    for (const Attribute outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_out_" << outlet;
    // R-mu mechanism diagnostics (averaged/summed over the outlets): p_im,
    // mean p_tm, the two viscosity ratios and the stored volume V = C p_tm.
    csv << ",pim,ptm_mean,phi_a_mean,phi_v_mean,stored_volume";
    csv << ",e_interface,coupling_rel\n";

    std::map<Attribute, RCR> wk;
    for (const Attribute outlet : BoundaryFluid::Outlets)
      wk.emplace(outlet, RCR{});

    // Universal WRMS apparent-viscosity table: built once, shared by every
    // outlet and both limbs.
    const TubeViscosity wrms(cfg.viscosity);

    // ---- Anatomical outlet areas (needed by the implicit R_a Phi_a A term
    // regardless of the calibration path) --------------------------------
    const Real PI = std::numbers::pi_v<Real>;
    std::map<Attribute, Real> rEq;
    Real sumR3 = 0.0;
    {
      PETSc::Variational::TestFunction qCal(ph);
      LinearForm<PressureFES, ::Vec> calForm(qCal);
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        calForm = BoundaryIntegral(one, qCal).over(tag);
        calForm.assemble();
        const Real area = std::max<Real>(calForm(one), 1e-12);
        wk.at(tag).area = area;
        rEq[tag] = std::sqrt(area / PI);
        sumR3 += rEq[tag] * rEq[tag] * rEq[tag];
      }
    }

    // ---- Anatomical outlet calibration (CoupledLV0DCoronary3D scheme) ---
    //
    // Three divisions per outlet: exactly the three lumped quantities that
    // appear in the balance (R_a, R_v, C).  With dP = par(0) - P_RA the
    // resting budget and the Murray split w_i = r_i^3 / sum r_j^3:
    //   Q_i = Q_tot w_i,  C_i = C_tot w_i,
    //   R_v,i = f_v dP / Q_i,  R_a,i = (1 - f_v) dP / Q_i,
    //   p_tm,i(0) = P_RA + f_v dP Phi_v0 - alpha p_LV(0).
    if (cfg.autoCalibrateOutlets)
    {
      const Real par0 = model.getState().par;
      const Real dP = std::max<Real>(par0 - cfg.rightAtrialPressure, 1.0);

      const Real fv = cfg.venularPressureFraction;
      const Real dPv = std::max<Real>(fv * dP, 1.0);
      const Real dPa = std::max<Real>((1.0 - fv) * dP, 1.0);

      const Real pimRest = cfg.intramyocardialFraction * model.getState().pv;
      const Real muN = std::max<Real>(cfg.newtonianCalibrationViscosity, 1e-300);

      // Morphometric operating point (r, v) per limb; L and T are OUTPUTS:
      //   g_0 = 4 v / r,  N = Q_i/(pi r^2 v),  L = r dP_share/(2 mu_N g_0),
      //   T = L / v.
      const Real ra = std::max<Real>(cfg.arteriolarRadius, 1e-12);
      const Real va = std::max<Real>(cfg.arteriolarVelocity, 1e-12);
      const Real rv = std::max<Real>(cfg.venularRadius, 1e-12);
      const Real vv = std::max<Real>(cfg.venularVelocity, 1e-12);

      const Real gammaA0 = 4.0 * va / ra;
      const Real gammaV0 = 4.0 * vv / rv;

      const Real La = ra * dPa / (2.0 * muN * gammaA0);
      const Real Lv = rv * dPv / (2.0 * muN * gammaV0);

      const Real Ta = La / va;
      const Real Tv = Lv / vv;

      const Real phiA0 = wrms(gammaA0) / muN;
      const Real phiV0 = wrms(gammaV0) / muN;

      // Initial condition: steady state of the ACTUAL (non-Newtonian) network,
      // so the run does not open with a spurious transient.
      const Real ptmRest = cfg.rightAtrialPressure + dPv * phiV0 - pimRest;

      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        const Real w = (rEq[tag] * rEq[tag] * rEq[tag]) / std::max(sumR3, 1e-30);
        const Real Qi = std::max<Real>(cfg.lcaTargetFlow * w, 1e-12);

        auto& bc = wk.at(tag);

        bc.q0 = Qi;
        bc.Ra = dPa / Qi;
        bc.Rv = dPv / Qi;
        bc.C = std::max<Real>(cfg.coronaryComplianceTotal * w, 1e-300);

        bc.gammaA = gammaA0;
        bc.gammaV = gammaV0;

        // Steady state of the calibrated network as initial condition.
        bc.ptm = ptmRest;
        bc.pim = pimRest;
        bc.pc = ptmRest + pimRest;
        bc.pout = bc.pc;
        bc.qd = Qi;
        bc.vol = bc.C * std::max<Real>(ptmRest, 0.0);
        bc.muA = phiA0;
        bc.muV = phiV0;

        Alert::Info() << "  [calib] outlet " << tag << "  A=" << bc.area << " m^2"
                      << "  Q=" << (Qi * 6.0e7) << " mL/min" << "  Ra=" << bc.Ra
                      << "  Rv=" << bc.Rv << " Pa s/m^3" << "  C=" << bc.C << " m^3/Pa"
                      << "  tau=C*Rv=" << (bc.C * bc.Rv) << " s" << "  ptm0=" << ptmRest
                      << "  pc0/pout0=" << bc.pc << "/" << bc.pout << " Pa (par=" << par0
                      << ", pim=" << pimRest << ")" << Alert::Raise;
      }

      Alert::Info() << "  [calib] WRMS nodes=" << wrms.getSize()
                    << "  reologia=Carreau-Yasuda" << "  mu_ap(" << gammaA0
                    << ")=" << wrms(gammaA0) << "  mu_ap(" << gammaV0
                    << ")=" << wrms(gammaV0) << "  (mu_N=" << muN << ")"
                    << "  Phi_a0=" << phiA0 << "  Phi_v0=" << phiV0 << "  |  T_a=" << Ta
                    << " s  T_v=" << Tv << " s  (referencia " << cfg.referenceTransitTime
                    << " s)" << Alert::Raise;

      const Real Tref = cfg.referenceTransitTime;
      if (Ta < 0.5 * Tref || Ta > 2.0 * Tref || Tv < 0.5 * Tref || Tv > 2.0 * Tref)
      {
        Alert::Warning()
          << "  [calib] el tiempo de transito derivado se aparta mas de 2x "
          << "de la referencia: calibre, velocidad y reparto de presion no "
          << "son consistentes con un solo tramo efectivo por rama." << Alert::Raise;
      }
    }
    else
    {
      // Diagnostic path: neutral, non-degenerate constants so the outlet
      // still integrates without the calibration.
      for (const Attribute tag : BoundaryFluid::Outlets)
      {
        auto& bc = wk.at(tag);
        const Real Qi =
          cfg.lcaTargetFlow / static_cast<Real>(BoundaryFluid::Outlets.size());
        bc.q0 = Qi;
        bc.Ra = 4.5e9;
        bc.Rv = 6.8e8;
        bc.C =
          cfg.coronaryComplianceTotal / static_cast<Real>(BoundaryFluid::Outlets.size());
        bc.ptm = 1400.0;
        bc.pc = bc.ptm;
        bc.pout = bc.pc;
        bc.qd = Qi;
        bc.gammaA = 4.0 * cfg.arteriolarVelocity / cfg.arteriolarRadius;
        bc.gammaV = 4.0 * cfg.venularVelocity / cfg.venularRadius;
        bc.vol = bc.C * std::max<Real>(bc.ptm, 0.0);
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
    const Real dt = cfg.dt;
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

    // ------------------------------------------------------------------
    // Transmural (intima/media/adventitia) grading of the wall law.  The
    // multiplier m(xi) blends the three band values with smoothsteps at
    // xi = 1/3 and 2/3 (half-width layers.halfWidth); the Yeoh energy is
    // jointly linear in (c1, c2, c3, kappa), so GradedYeoh scales stress and
    // tangent by exactly the same factor -- the Newton tangent stays
    // consistent.  xi is evaluated through the P1 GridFunction solved below,
    // so the profile is sampled AT EACH QUADRATURE POINT.
    //
    // NOTE: with a single wedge layer through the thickness the profile is
    // under-resolved (each element spans all three bands); for a faithful
    // three-band wall rebuild the solid with >= 3 wedge layers -- this code
    // needs no change, xi is harmonic and mesh-agnostic.
    // ------------------------------------------------------------------
    const auto wallGrade = [&](const Point& p) { return cfg.layers(xi.getValue(p)); };

    Rodin::Examples::Heart::GradedYeoh law(
      Solid::Yeoh(yeohC1, yeohC2, yeohC3, yeohKappa), wallGrade);
    Solid::InternalVirtualWorkTangent solidTangent(law, d, w, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, w, dState);

    // Current fluid solution (read back after each Oseen solve).
    PETSc::Variational::GridFunction uCur(uh);
    PETSc::Variational::GridFunction pCur(ph);
    uCur = zero;
    pCur = 0.0;

    // Viscosity at the wall for the shear stress output.
    const auto gradUfsi = Jacobian(uCur);
    const auto strainRateFsi = gradUfsi + Transpose(gradUfsi);
    const auto symUfsi = 0.5 * strainRateFsi;
    const auto shearFsi = Sqrt(gammaReg * gammaReg + 2.0 * Dot(symUfsi, symUfsi));
    const auto muFsi = cy.muInf +
      deltaMu * Pow(1.0 + Pow(cy.lambda * shearFsi, cy.yasuda), (cy.n - 1.0) / cy.yasuda);

    // ------------------------------------------------------------------
    // Volume-recovered wall shear stress (fixes the surface-gradient bug).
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

    // Build the WSS from the recovered gradient rows using only vector ops
    // (Component scalars don't compose under +).  (grad u . n)_i = gradRec_i . n
    // is the wall-NORMAL directional derivative of u; at a no-slip wall the
    // transpose part (grad u^T . n) vanishes (u_n ~ 0 -> d u_n/dn ~ 0), so this
    // equals the full strain-rate traction in the TANGENTIAL direction.  The
    // LOCAL Carreau-Yasuda viscosity muFsi is used (same expression as the
    // momentum equation): a constant muInf decouples the WSS from the
    // rheology and under-predicts tau_w exactly in the low-shear
    // recirculation zones where mu departs from muInf (see
    // CoupledLV0DCoronary3D::computeWallShear).
    const auto gradUn0 = Dot(gradRec0, normalFluid);
    const auto gradUn1 = Dot(gradRec1, normalFluid);
    const auto gradUn2 = Dot(gradRec2, normalFluid);
    const auto tracRec =
      VectorFunction(muFsi * gradUn0, muFsi * gradUn1, muFsi * gradUn2);
    const auto wallStressRec = tracRec - Dot(tracRec, normalFluid) * normalFluid;

    // Area of the wall over its area at rest, at the last displacement. It refers the
    // data of the interface, given per current area, to the reference surface.
    const auto arealStretch =
      RealFunction([&](const Point& xs) { return getArealStretch(xs, dIter); });

    // ----------------------------------------------------------------------
    // Fluid Oseen / BDF1-ALE problem
    // ----------------------------------------------------------------------
    // Interface velocity entering the fluid Robin data alpha*u_s.  Two choices:
    //   meshConsistentInterfaceVelocity == true  (recommended):
    //     u_s = meshVelocity(xf) -- the ALE mesh velocity at the wall, i.e. the
    //     BDF1 rate (d^{n+1}-d^n)/dt that the fluid domain boundary ACTUALLY
    //     moves with (GCL).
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
    // The equal-order pair needs the pressure gradient term.
    flowParameters.pressureScale = cfg.pgpScale;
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

    // Mass-matrix solves are SPD and cheap with CG + Jacobi; never the global
    // direct (MUMPS LU) solver used for the coupled flow system.  The prefixed
    // defaults are set in main() and remain overridable on the command line.
    auto solveMass = [](auto& problem) {
      problem.assemble();
      Solver::KSP ksp(problem);
      ksp.setPrefix("coronary_mass_");
      ksp.solve();
    };

    // The Neumann traction at an outlet is
    // p_out = p_c + R_a Phi_a Q, and for a flat profile the resistive part is
    //   int_G R_a Phi_a Q (v.n) = R_a Phi_a A int_G (u.n)(v.n),
    // symmetric and positive semidefinite for any profile.  Assembling it here
    // instead of lagging it is what makes the 0D-3D coupling unconditionally
    // stable: the amplification factor goes from |1 - R dt / L_3D| to
    // 1/(1 + R dt / L_3D) < 1 for any dt and any R.  Phi_a is refreshed by
    // updateOutlet0D after each step and read here at reassembly (the flow
    // form is reassembled every coupling iterate because the mesh moves).
    const auto outletImpedance = RealFunction([&](const Point& x) {
      const auto& bc = wk.at(*x.getPolytope().getAttribute());
      return cfg.outletResistanceScale * bc.Ra * bc.muA * bc.area;
    });

    // The reaction is cubic in the velocity through the transport flux.
    auto interfaceReaction = BoundaryIntegral(interfaceCoefficient * Dot(u, v));
    auto interfaceLoad =
      BoundaryIntegral(robinAlpha * interfaceSolidVelocity - interfaceTraction, v);
    interfaceReaction.over(BoundaryFluid::FSI).setOrder(3);
    interfaceLoad.over(BoundaryFluid::FSI).setOrder(2);

    // Inertia, convection, viscosity and velocity stabilization live in one pair
    // of cell integrators; see OseenStep.
    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) + cfg.pressurePenalty * Integral(p, q) +
      BoundaryIntegral(inletBackflow * Dot(u, v)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(outletBackflow * Dot(u, v)).over(outletFaces) +
      BoundaryIntegral(pin * Dot(v, normalFluid)).over(BoundaryFluid::Inlet) +
      BoundaryIntegral(pout * Dot(v, normalFluid)).over(outletFaces)
      // Implicit outlet resistance R_a Phi_a A (u.n)(v.n), per outlet.  The
      // resistive part of p_out is NOT in the Neumann datum (pout = p_c), so
      // this term IS the arteriolar resistance, fully implicit -- no lagged
      // cancellation needed, unconditionally stable (CoupledLV0DCoronary3D).
      + BoundaryIntegral(outletImpedance * Dot(Dot(u, normalFluid) * normalFluid, v))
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
    addPressureStabilization(flow, subscales, p, q);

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

    // Harmonic ALE lift (reference config).
    PETSc::Variational::TrialFunction dMove(dfh);
    PETSc::Variational::TestFunction vMove(dfh);

    // Jacobian/element-size stiffening weight w(x) = (aleRefSize/h_K)^power:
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
    robinLoad.over(BoundarySolid::FSI).setOrder(2);

    // ----------------------------------------------------------------------
    // Solid Newmark / NeoHookean problem (nonlinear: SNES on the increment
    // etaState, with dState = dOld + etaState).
    // ----------------------------------------------------------------------
    // 0D heart-motion penalty (CoronarySolid style)
    const auto normalSolid = BoundaryNormal(meshSolid);
    Real disp0D = 0.0;
    Real disp0DOffset = 0.0; // 0D displacement at the dynamic handoff (step 1)
    auto disp0DFn = RealFunction([&](const Point&) { return -disp0D; });
    const Real heartK = cfg.heartDisplacementPenalty;

    // Kelvin-Voigt viscous damping force  int eta_s grad(d_dot):grad(w), with
    // the Newmark velocity  d_dot = vPred + solidVelocityCoeff (dState - dPred).
    const Real solidViscImpl = cfg.solidViscosity * solidVelocityCoeff;

    const Real a = cfg.aViscCondition;
    const Real b = cfg.bViscCondition;
    const Real aVel = b * gammaN / (betaN * dt);

    Problem solid(d, w);
    solid = solidMass * Integral(d, w) + solidTangent + solidMass * Integral(dState, w) -
      solidMass * Integral(dPred, w) +
      solidInternal
      // viscous (strain-rate) damping, Newmark-consistent:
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
      b * BoundaryIntegral(vPred, w).over(solidOutletFaces)
      // 0D heart motion: weakly impose d.n = disp_0D on attributes 110..120
      // (k (d.n)(w.n) [tangent] + k (dState.n)(w.n) - k disp_0D (w.n)
      //  [residual] = k (dState.n - disp_0D)(w.n)).
      + heartK *
        BoundaryIntegral(Dot(d, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0]) +
      heartK *
        BoundaryIntegral(Dot(dState, normalSolid), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0]) -
      heartK *
        BoundaryIntegral(disp0DFn * l.getSolution(), Dot(w, normalSolid))
          .over(BoundarySolid::Contact[0])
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
    {
      Alert::Info() << "  [solid-bdr] Outlet(" << BoundarySolid::Outlets[i]
                    << ") area=" << faceArea(BoundarySolid::Outlets[i]) << Alert::Raise;
    }

    laplacian.assemble();
    Solver::KSP(laplacian).solve();

    // Transmural coordinate: Delta xi = 0, xi = 0 on the luminal (FSI)
    // surface, xi = 1 on the adventitial surface (Outer).  Natural BC on the
    // caps gives the linear through-thickness profile.  Must be solved BEFORE
    // the prestress: the graded law reads xi at every quadrature point.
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

    // The lift matrix belongs to the reference mesh and never changes: it is
    // factorized once and each lift only updates the boundary data.
    ale.assemble();
    Solver::KSP aleSolver(ale);

    if (cfg.prestressSteps > 0)
    {
      // Prestress statically to prestressFraction*par; the dynamic loop ramps
      // the remaining (1 - prestressFraction) over prestressRampSteps.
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

      // The outlets are NOT clamped: they carry the same elastic tethering
      // spring a used by the dynamic problem (tangent on dPre + residual on
      // dState), so the prestressed state hands off to the dynamics without a
      // jump when the springs take over.  Only the inlet and its ring band
      // are pinned (the anchor of the tree).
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

      // Seed the fluid pressure at the prestress level (p0 = prestressFraction*par)
      // so the transferred wall traction balances the prestressed wall at the
      // handoff; the dynamic ramp then takes the loads up to full par.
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

      // Prestress-handoff ramp
      Real loadRamp = 1.0;
      if (cfg.prestressFraction < 1.0 && cfg.prestressRampSteps > 0)
      {
        const Real sRamp = std::min(Real(1.0),
          static_cast<Real>(step - 1) / static_cast<Real>(cfg.prestressRampSteps));
        const Real ss = sRamp * sRamp * (3.0 - 2.0 * sRamp); // smoothstep 0 -> 1
        loadRamp = cfg.prestressFraction + (1.0 - cfg.prestressFraction) * ss;
      }

      pinValue = loadRamp * s.par;
      for (const auto& [tag, bc] : wk)
      {
        outletPressureValue[tag] = loadRamp *
          (s.par - cfg.pressureDropScale * (s.par - bc.pout) - cfg.epicardialDrop);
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
          // Solve the solid.  snes.solve() re-evaluates the residual/Jacobian
          // (incl. the lagged robinInterfaceData updated by the
          // previous pass's fluid solve), so pass > 1 is a proper Picard
          // sub-iteration with NO re-assembly needed.
          snes.solve();
          if (!snes.converged())
          {
            std::cerr << "Solid SNES failed at step " << step << " (coupling iterate "
                      << couple << ") after " << snes.getIterationNumber()
                      << " iterations.\n";
            stepFailed = true;
            break;
          }

          // Full (un-relaxed) interface update: dIter <- dState.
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
          ale.assemble(AssemblyTarget::RHS);
          aleSolver.solve();
          aleDisp.setData(dMove.getSolution().getData());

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

      // ------------------------------------------------------------------
      // Wall shear stress -- an OUTPUT diagnostic, computed ONCE per step
      // from the converged fluid state (not once per coupling iterate).
      // The gradient recovery stays an L2 projection: a P1 gradient is
      // elementwise-constant and multivalued at the nodes, and evaluating
      // Jacobian(u) on a boundary face keeps only the TANGENTIAL (surface)
      // derivatives -- exactly the bug the volume recovery fixes -- so this
      // is NOT a candidate for pointwise evaluation (same conclusion as
      // Atrium::computeWallShear and CoupledLV0DCoronary3D).
      // ------------------------------------------------------------------
      {
        solveMass(gradRecProj0);
        gradRec0.setData(gradRecTrial.getSolution().getData());
        solveMass(gradRecProj1);
        gradRec1.setData(gradRecTrial.getSolution().getData());
        solveMass(gradRecProj2);
        gradRec2.setData(gradRecTrial.getSolution().getData());

        PETSc::Variational::TestFunction wssTest(uh);
        const auto onesVec = VectorFunction(dim, [&](const Point&) {
          Math::SpatialVector<Real> o(dim);
          for (Index c = 0; c < static_cast<Index>(dim); ++c)
            o(c) = 1.0;
          return o;
        });
        LinearForm<VelocityFES, ::Vec> wssLoad(wssTest);
        wssLoad = BoundaryIntegral(wallStressRec, wssTest).over(BoundaryFluid::FSI);
        wssLoad.assemble();
        LinearForm<VelocityFES, ::Vec> wssArea(wssTest);
        wssArea = BoundaryIntegral(onesVec, wssTest).over(BoundaryFluid::FSI);
        wssArea.assemble();

        setNodalAverage(wssLoad, wssArea, shearWall);
      }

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

      // ---- Interface slip diagnostic ------------------------------------
      // RMS of |u_f - u_s| on the FSI wall.
      Real slipRms = 0.0;
      {
        const auto slipVec = uCur - interfaceSolidVelocity;
        flux = BoundaryIntegral(Dot(slipVec, slipVec), qFlux).over(BoundaryFluid::FSI);
        flux.assemble();
        const Real slipSq = flux(one);
        flux = BoundaryIntegral(RealFunction(1.0), qFlux).over(BoundaryFluid::FSI);
        flux.assemble();
        const Real fsiArea = flux(one);
        slipRms =
          (fsiArea > 0.0) ? std::sqrt(std::max(Real(0.0), slipSq / fsiArea)) : 0.0;
      }

      // ---- Startup/stability diagnostics --------------------------------
      {
        PetscReal pMin = 0.0, pMax = 0.0;
        VecMin(pCur.getData(), PETSC_NULLPTR, &pMin);
        VecMax(pCur.getData(), PETSC_NULLPTR, &pMax);
        Alert::Info() << "  [diag] p in [" << pMin << ", " << pMax << "] Pa"
                      << "  mass(qIn+qOut) = " << (qIn + qOutSum)
                      << "  E_iface = " << eInterface << " W"
                      << "  slip(RMS|u_f-u_s|) = " << slipRms << " m/s"
                      << "  | coupling: iters = " << couplesDone << "/"
                      << cfg.couplingIterations << "  interface change = " << lastRel
                      << Alert::Raise;
      }

      // R-mu outlet update from the converged interface flux: advances p_tm
      // (implicit Euler + scalar Newton), exports pout = p_c and the
      // rheological factors Phi_a / Phi_v for the next 3D assembly.
      for (const Attribute outlet : BoundaryFluid::Outlets)
        updateOutlet0D(cfg, wrms, model, wk[outlet], qOut[outlet], dt);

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
        // R-mu mechanism diagnostics.  p_tm must stay positive over the
        // whole cycle: it is the model's own check that the Starling throat
        // is doing its job.
        {
          Real pimNow = 0.0, ptmSum = 0.0, muASum = 0.0, muVSum = 0.0;
          Real volSum = 0.0;
          for (const auto& [tag, bc] : wk)
          {
            pimNow = bc.pim;
            ptmSum += bc.ptm;
            muASum += bc.muA;
            muVSum += bc.muV;
            volSum += bc.vol;
          }
          const Real nOut = static_cast<Real>(wk.size());
          csv << ',' << pimNow << ',' << (ptmSum / nOut) << ',' << (muASum / nOut) << ','
              << (muVSum / nOut) << ',' << volSum;
        }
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

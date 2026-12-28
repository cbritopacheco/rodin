/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArterialLesion3D_viscous_logarithmic_implicit.h
 * @brief Pulsatile sPTT/Oldroyd-B flow through an idealised stenosis or
 *        fusiform aneurysm in a 3D pipe; the formulation of
 *        ArterialLesion2D_viscous_logarithmic_implicit, term by term.
 *
 * Formulation. T = 2 eta_s eps(u) + sigma, sigma = (eta_p/lambda0)(exp(psi)
 * - I), (u, p, psi) solved by Newton, P1 spaces, BDF1 or BDF2
 * (-al_time_order; variable-step, with step rejection and control,
 * StepControl). Momentum and continuity carry the term-by-term
 * (split) OSS with dynamic subscales: u1 for convection, u2 for the pressure
 * gradient, u3 for div sigma, and the algebraic pressure subscale (grad-div).
 * Three discretisations of the constitutive equation (Config::formulation):
 *
 *  - "psi_rb" (default): the psi equation (Fattal and Kupferman 2004)
 *      R_psi = d_t psi + (u.grad) psi + N(psi, L) = 0,
 *      N = -Dexp^{-1}[L E + E L^T - c eps(u)] + (f/lambda)(I - exp(-psi)),
 *    BDF on psi, with the OSS of its full residual: a log-conformation
 *    subscale psi~, (d_t + 1/tau) psi~ = -P^perp[R_psi - d_t psi_h] (the BDF
 *    derivative of psi_h is in the FE space; Config::subscaleTimeResidual), tau = (lambda/(2
 *    eta_p)) alpha3, entering as <psi~, -(u^n.grad) chi> (optionally + JN^*[chi],
 *    JN = dN/dpsi; Config::adjointReaction) and, through sigma~ =
 *    (eta_p/lambda0) Dexp[psi~], as <sigma~, eps(v)> in the momentum (the u-psi
 *    compatibility). Both are consistent and vanish where R_psi is resolved.
 *    The psi equation keeps every eigenvalue of psi at the scale O(1): in the exp form below the
 *    equation for an eigenvalue l of psi is scaled by e^l, so at the
 *    Weissenberg numbers of blood (lambda gd ~ 10^3) the small eigenvalues
 *    are not determined (psi_min ran to -20 and Newton stalled in the S75
 *    test at t = 0.05 s; psi_rb kept psi_min > -6.6 and ran on to
 *    t = 0.115 s without a rejected step).
 *  - "exp" (Moreno, Codina, Baiges, Castillo, CMAME 354, 2019;
 *    Moreno, Codina, Baiges, CMAME 367, 2020). With E = exp(psi), f the PTT
 *    factor and L = grad u (L_ij = d u_i/d x_j),
 *
 *      R = f (E - I)/(2 lambda0) - eps(u)
 *          + (lambda/(2 lambda0)) [d_t E + (u.grad) E - (L E + E L^T) + 2 eps(u)] = 0,
 *
 *    the sigma equation over 2 eta_p, tested with chi; BDF on E. The
 *    constitutive equation carries the OSS of its full residual,
 *    sum_K <s~, A(chi) + eps(v)>,
 *      A(chi) = f chi/(2 eta_p) - (lambda/(2 eta_p))((u.grad) chi + chi L + L^T chi),
 *      (lambda/(2 eta_p)) d_t s~ + s~/alpha3 = -P^perp[R],
 *    because its terms are large where they balance (stress layers) while R
 *    is small: projecting each term separately fails there (Moreno et al.
 *    2020, Table 1) and adds dissipation where the equation is satisfied.
 *    The subscales live at the quadrature points; P^perp[R] = R - Pi[R^n].
 *  - "psi": the psi equation with a term-by-term (split) OSS (S1 dynamic
 *    convection, pressure and div sigma; S2 grad-div; S3 u-psi compatibility
 *    Pi[eps(u)] and psi advection). S3 acts on eps(u) - Pi[eps(u)] with a
 *    weight ~eta_p/2 whether or not the equation is resolved: an artificial
 *    viscosity of several eta_s for blood.
 *
 * The only changes from the planar driver are those of the dimension:
 *
 *  - psi is a symmetric 3x3 tensor, six unknowns per node. Rodin's vector H1
 *    space holds at most three components (Math::SpatialVector), so psi is
 *    carried by two P1 vector fields, the diagonal block psi_D = (xx, yy, zz)
 *    and the off-diagonal block psi_O = (xy, xz, yz):
 *
 *      psi = sum_k psi_D,k E_k + sum_k psi_O,k E_{3+k},
 *      E_0..2 = e_i e_i,  E_3 = e_x e_y + e_y e_x,  E_4 = e_x e_z + e_z e_x,
 *      E_5 = e_y e_z + e_z e_y,
 *
 *    the 2D Voigt basis extended to 3D. Every pairing with the test tensor
 *    chi = (chi_D, chi_O) is therefore split into its D and O blocks; the
 *    mass and advection operators are block-diagonal (E_i : E_{3+k} = 0),
 *    the Newton Jacobian JN and the velocity map are not.
 *  - The PTT factor is f = 1 + epsilon (lambda/lambda0)(tr exp(psi) - 3).
 *  - Daleckii-Krein on 3x3 eigenproblems.
 *
 * Domain. A pipe of diameter D whose radius follows
 *
 *   r(x)/R = 1 + a f(x),  f(x) = (1 + cos(pi x/ell))/2 for |x| <= ell,
 *
 * with a = sqrt(1 - S) - 1 (stenosis, S the AREA reduction at the throat) or
 * a = Gam - 1 (aneurysm), axis along x. The meshes are written in units of D
 * by make_lesion_mesh_3d.py and scaled by D here.
 *
 * Inlet. u = U(r, t) e_x, r = sqrt(y^2 + z^2), the fully developed pulsatile
 * pipe flow of the same fluid at the imposed flow rate Q(t) = Ubar (pi D^2/4)
 * q(t). Mode 0 is Poiseuille, 2 (1 - r^2/R^2); mode n >= 1 is the Womersley
 * pipe profile with the complex viscosity eta*(n omega) = eta_s + eta_p/(1 +
 * i n omega lambda). As in 2D, the shear stress of unidirectional flow obeys
 * the linear Maxwell equation, so the profile is exact for Oldroyd-B and the
 * linear-viscoelastic limit for sPTT. psi = 0 is imposed on the inlet, unless
 * Config::inletDevelopedConformation or Config::inletPulsatileConformation says
 * otherwise.
 *
 * Outlet. Traction p_out n plus the directional do-nothing (backflow) term.
 *
 * Fluids (BloodModel), as in the axisymmetric driver:
 *  - "sptt"  constant solvent viscosity eta_s (Newtonian: Wi -> 0);
 *  - "gsptt" one sPTT mode plus the shear-thinning solvent eta_s(gd) =
 *            eta_CY(gd) - eta_p/f(gd), whose steady shear viscosity is exactly
 *            the Carreau-Yasuda eta_CY; eta_s at u^n (u* with BDF2);
 *  - "cy"    Carreau-Yasuda, sigma = 0: (u, p) only, with one linear solve per
 *            step (Config::twoField);
 *  - "newtonian" constant viscosity eta_ref, solved as "cy";
 *  - "owens" the aggregating blood of Owens (2006), Owens in BloodModel.h.
 * For "cy", "gsptt" and "owens" the inlet mean mode is the developed steady
 * Carreau-Yasuda profile. Re and Wo use eta_ref: by default eta_s + eta_p for
 * "sptt" and eta_inf for the others.
 *
 * Dimensionless groups, with eta_0 = eta_s + eta_p:
 *   Re = rho Ubar D/eta_0,  Wo = (D/2) sqrt(omega rho/eta_0),
 *   Wi = lambda Ubar/D,     De = lambda/T.
 *
 * Where to read. setupFlow() and the add...() functions of the .cpp are the weak form,
 * solveFlow() is Newton and run() the time loop. The other headers of this folder hold
 *   Fields.h             the spaces, and a symmetric tensor as two vector fields,
 *   LogLaw.h             the coefficients of the psi equation at a point,
 *   Subscales.h          the dynamic subscales at the points,
 *   BloodModel.h         the fluids in steady shear and their developed profile,
 *   TimeStepping.h       BDF, the size of the step and what saves iterations,
 *   WallShear.h, ScalarTransport.h, FlowJacobianCheck.h.
 */
#ifndef EXAMPLES_VISCOELASTICFLUIDS_ARTERIALLESION3D_VISCOUS_LOGARITHMIC_IMPLICIT_H
#define EXAMPLES_VISCOELASTICFLUIDS_ARTERIALLESION3D_VISCOUS_LOGARITHMIC_IMPLICIT_H

#include <array>
#include <fstream>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Rodin/IO/XDMF.h>
#include <Rodin/Solver.h>

#include "Copos/Flow/ConvectiveSubscale.h"
#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Flow/PulsatileInflow.h"

#include "BloodModel.h"
#include "Fields.h"
#include "FlowJacobianCheck.h"
#include "LogLaw.h"
#include "ScalarTransport.h"
#include "Subscales.h"
#include "TimeStepping.h"
#include "WallShear.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /**
   * @brief Boundary labels written by make_lesion_mesh_3d.py.
   *
   * @details 1 inlet disk (x = -Lu D), 2 outlet disk (x = Ld D), 3
   *          parent-vessel wall, 5 lesion wall (|x| <= ell).
   */
  struct Labels
  {
    Attribute inlet = 1;
    Attribute outlet = 2;
    std::array<Attribute, 2> wall{{3, 5}};
    Attribute lesion = 5;
  };

  /// @brief Parameters of the driver, each one an option (main).
  struct Config
  {
    /// @brief Discretisation of the constitutive equation and of its
    ///        stabilisation (file header). In all three, momentum and
    ///        continuity carry the split OSS with dynamic subscales.
    ///  - "psi_rb": the psi equation with the OSS of its full residual,
    ///    a log-conformation subscale psi~ seen by the psi equation
    ///    (streamline) and by the momentum (sigma~ = s Dexp[psi~]).
    ///  - "exp": Moreno, Codina, Baiges, Castillo (CMAME 2019) and Moreno,
    ///    Codina, Baiges (CMAME 2020). The constitutive equation is the
    ///    sigma equation over 2 eta_p written in E = exp(psi) and tested
    ///    with a stress-like chi; momentum and continuity carry the
    ///    term-by-term (split) OSS, with dynamic subscales u1
    ///    (convection), u2 (pressure gradient), u3 (div sigma) and the
    ///    algebraic pressure subscale; the constitutive equation carries
    ///    the OSS of its full residual, tested with the adjoint operator
    ///    A(chi, v), with a dynamic stress subscale. Newton is exact in
    ///    (u, p, psi): Dexp and D2exp by Daleckii-Krein.
    ///  - "psi": the psi equation d_t psi + u.grad psi
    ///    - Dexp^{-1}[L T + T L^T] + (f/lambda)(I - exp(-psi)) = 0 with the
    ///    term-by-term OSS of eps(u) and (u.grad) psi.
    std::string formulation = "psi_rb";

    /// @brief Stabilisation constants of "psi_rb" and "exp" (tau_psi =
    ///        (lambda/(2 eta_p)) alpha3), linear elements (Moreno et al.
    ///        2019): alpha1 = [c1 eta_0/h1^2 + c2 rho |u|/h2]^-1,
    ///        alpha2 = h1^2/(c1 alpha1), alpha3 = [c3 f/(2
    ///        eta_p) + c4 (lambda |u|/(2 eta_p h2) + lambda |grad u|/eta_p)]^-1,
    ///        h1 = |K|^(1/3), h2 the length of K along u.
    Real c1 = 4.0;
    Real c2 = 2.0;
    Real c3 = 4.0;
    Real c4 = 0.25;

      /**
     * @brief Dynamic subscales, with BDF1 in their own equations.
       *
     * alpha1 becomes (rho/dt + 1/alpha1)^-1 and alpha3 becomes
     * (lambda/(2 eta_p dt) + 1/alpha3)^-1, and the memory terms enter. Off:
     * quasi-static subscales ("psi_rb" and "exp"), for comparison. Their
     * lagged projections are weighted with the parameters of the new step:
     * nothing bounds their energy.
       */
    bool dynamicSubscales = true;

    /// @brief "psi_rb": test the log-conformation subscale with the full
    ///        adjoint of the linearised psi operator, -(u^n.grad) chi +
    ///        JN^*[chi] (the reaction part JN^* = (dN/dpsi)^* at step n,
    ///        as in the stress adjoint of Moreno et al.); off (default):
    ///        the convective part only. JN carries the deformation terms
    ///        of N, of size |grad u| and of either sign, and tau |JN| =
    ///        O(1) in the throat of a stenosis: with it, Newton fails at
    ///        t = 0.046 s in the S75 test; without it no step is rejected
    ///        up to t = 0.115 s. In the sPTT pipe both give the same
    ///        errors.
    bool adjointReaction = false;

      /**
     * @brief "psi_rb" and "exp": the residual that drives the stress
     *        subscale keeps d_t of the FE field (BDF).
     *
     * Off, it leaves it out, as the term-by-term form of Castillo, Moreno,
     * Baiges and Codina, where P^perp[d_t psi_h] = 0. On, psi~^{n+1} holds
     * -(tau'/dtM) psi_h^{n+1}, tau' = (1/dt + 1/tau)^-1, and the stress of the
     * momentum, s Dexp[psi_h + psi~], answers to psi_h^{n+1} with the factor
     * 1 - tau'/dtM: -1/2 for BDF2 (dtM = 2 dt/3) where tau >> dt. In "exp"
     * the same factor multiplies s E^{n+1}. In the S75 test (Re 600, 200 steps
     * per cycle) no step of the ramp cycle is rejected with it; without it dt
     * falls to 2e-5 s and max|sigma| reaches 2.5e4 Pa from t = 0.157 s.
       */
    bool subscaleTimeResidual = true;

    /// @brief The fluid (file header). "newtonian": constant viscosity eta_ref
    ///        (default eta_inf of the Carreau-Yasuda law), so that Re and
    ///        Wo, hence Ubar and T, are those of "cy" and "gsptt".
    BloodModel blood;

    /// @brief "cy" and "newtonian" solve (u, p) only (isTwoField()): the
    ///        same momentum, continuity and split OSS as the three-field
    ///        system with sigma = 0, without the psi unknowns, their
    ///        equation and their projections. Off: the "gsptt"
    ///        system with a passive polymer, at its cost.
    bool twoField = true;

    /// @brief Eulerian residence time (age) of the blood, solved after
    ///        each accepted step: d_t a + u.grad a = 1, a = 0 on the
    ///        inlet, upwind on the outlet backflow, SUPG; written as
    ///        "residenceTime" and its volume and sac means in the CSV.
    bool residenceTime = true;

    /// @brief Finite-difference check of the Newton Jacobian at this
    ///        step (>= 1; 0 is off): F(x) = A(x) x - b(x) at x^k and at
    ///        x^k + e d, d the first Newton increment, against A(x^k) d,
    ///        for e = 1e-1 ... 1e-7; the run stops after the check, with
    ///        the verdict as its exit code (run()).
    int jacobianCheck = 0;

    /// @brief Amplitude a of the pseudo-random state and direction of
    ///        jacobianCheck: psi is perturbed by a, u by a U and p by a
    ///        rho U^2, off the Dirichlet unknowns. The Newton increment
    ///        (a = 0) of a smooth step is too small to excite the
    ///        nonlinear terms, and the check then passes whatever they
    ///        are ("VACUOUS").
    Real jacobianPerturbation = 0.0;

    /// @brief Viscosity defining Re and Wo (Pa s); 0 means eta_s + eta_p
    ///        for "sptt" and eta_inf for the other fluids.
    Real etaRef = 0.0;

    /// @brief Impose on the inlet the steady simple-shear conformation of
    ///        the developed mean profile instead of psi = 0 (requires
    ///        lambda0 = lambda).
    bool inletDevelopedConformation = false;

    /// @brief Impose on the inlet the conformation of the developed pulsatile flow, that
    ///        of the inlet velocity once it is periodic, instead of psi = 0. It is exact
    ///        for Oldroyd-B and only written for it: "sptt" with ptt_epsilon 0 and
    ///        lambda0 = lambda.
    bool inletPulsatileConformation = false;

    /// @brief Start from the flow of the inlet in the whole pipe instead of from rest;
    ///        only with rampCycles = 0. In a straight pipe with the exact conformation
    ///        on the inlet it is the exact flow at t = 0, and there is no transient to
    ///        wait for. The pressure and the subscales start at zero.
    bool startsDeveloped = false;

    /// @brief Scale that inlet log-conformation by the inflow ramp,
    ///        psi_in(t) = ramp(t) psi_dev, as the inlet velocity. The flow
    ///        starts from rest (psi = 0): without it psi jumps by psi_dev
    ///        across the first cell layer at t = 0, and in the "exp"
    ///        formulation the first Newton solve diverges at every dt.
    bool inletConformationRamp = true;

    /// @brief Tetrahedral MEDIT "Dimension 3" mesh in units of D.
    std::string meshPath =
      "../resources/examples/viscoelastic_fluids/S75_pipe_xcoarse.mesh";

    /// @brief Output paths; missing directories are created.
    std::string xdmfBasename = "results/ArterialLesion3D_viscous_logarithmic_implicit";
    std::string csvPath = "results/ArterialLesion3D_viscous_logarithmic_implicit.csv";

    Labels labels;

    /// @brief Parent-vessel diameter D (m); the mesh is scaled by it.
    Real diameter = 4.0e-3;

    Real rho = 1060.0;

    /// @brief Pressure penalty of the equal-order pair.
    Real pressurePenalty = 1.0e-12;

    /// @brief Re = rho Ubar D/eta_0; sets the mean inlet velocity.
    Real reynolds = 300.0;

    /// @brief Wo = (D/2) sqrt(omega rho/eta_0); sets the period.
    Real womersley = 4.0;

    /// @brief q(t) = 1 + A sin(omega t); A = 0 is steady inflow.
    Real amplitude = 0.5;

    /// @brief Optional flow-rate shape (t, Q); replaces the sinusoid.
    std::string flowWaveformPath;

    /// @brief Fourier modes kept from the file.
    int harmonics = 10;

    /// @brief Wi = lambda Ubar/D. If > 0, it sets lambda.
    Real weissenberg = 0.0;

    /// @brief De = lambda/T. If > 0, it sets lambda (and wins over Wi).
    Real deborah = 0.0;

    /// @brief Inflow ramp over this many cycles, r(t) = (1 - cos(pi
    ///        t/T_r))/2. 0 disables it.
    Real rampCycles = 1.0;

    /// @brief Outlet traction level (Pa). Does not affect u.
    Real outletPressure = 0.0;

    int stepsPerCycle = 400;

    /// @brief Time step (s). If > 0, it sets stepsPerCycle = round(T/dt),
    ///        so that a cycle holds a whole number of steps, and the run
    ///        uses dt = T/stepsPerCycle.
    Real timeStep = 0.0;
    int cycles = 5;

    /// @brief The run stops after this many accepted steps (0: no
    ///        limit), and logs the timing of every one: short benchmarks
    ///        (verification/run_protocol.sh).
    int maxSteps = 0;

    /// @brief Time integrator: 1 = BDF1 (backward Euler), 2 = BDF2.
    ///        BDF2 discretises d/dt by (3 x^{n+1} - 4 x^n + x^{n-1})/(2 dt)
    ///        in the momentum and psi equations, the Galerkin convection
    ///        advects with u* = 2 u^n - u^{n-1}, and Newton starts from
    ///        (u*, p*, psi*). The orthogonal projections of the split-OSS
    ///        stabilisation are explicit; see bdf2Extrapolate. The
    ///        stabilisation parameters, the streamline directions,
    ///        Pi[(grad u) u] and the dynamic subscale stay at step n. The
    ///        first step takes x^{-1} = x^0, exact for a start from rest
    ///        with the (1 - cos) ramp.
    int timeOrder = 1;

    /// @brief BDF2 with "psi": the projections taken at the extrapolation
    ///        (u*, p*, psi*) instead of step n, as a bit mask: Pi[div u] 1,
    ///        Pi[grad p] 2, Pi[div sigma] 4, Pi[eps(u)] 8,
    ///        Pi[(u^n . grad) psi] 16. A projection lagged at step n leaves
    ///        an O(dt) error times its weight. The default 8 extrapolates
    ///        Pi[eps(u)], whose weight alpha3 ~ eta_p/2 does not vanish with
    ///        h. Extrapolating the others diverges: Pi[grad p], Pi[div u]
    ///        and Pi[div sigma] (masks 2, 3, 6) in the axisymmetric
    ///        pulsatile Oldroyd-B test after 2 to 3 periods, and the psi
    ///        advection projection (16) with the "gsptt" blood model within
    ///        the first period. Lagged, Pi[grad p] and Pi[div sigma]
    ///        (weights O(h^2)) leave an O(h^2 dt) error.
    int bdf2Extrapolate = 8;

    /// @brief XDMF output period, in steps; cycle boundaries always.
    int outputEvery = 20;

    /// @brief Per-term stabilisation scales, as in the 2D driver.
    Real vmsScale = 1.0; ///< S1, dynamic convection
    Real gradDivScale = 1.0; ///< S2, alpha2
    Real pressureScale = 1.0; ///< S1, alpha1 <P^perp[grad p], grad q>
    Real stressDivScale = 1.0; ///< S1, alpha1 <P^perp[div sigma], div chi>
    Real stressScale = 1.0; ///< S3, alpha3
    bool useVMS = true;

    /// @brief Newton on the coupled system.
    int conformationIterations = 6;
    Real conformationTolerance = 1.0e-6;
    Real newtonMaxStep = 2.0;

    /// @brief Impose psi on the inlet: 0 (relaxed fluid), or that of
    ///        inletDevelopedConformation.
    bool inletConformation = true;

    /// @brief Print the Newton history at every step, not only the first three.
    bool traceNewton = false;

    /// @brief Keep the D2exp parts of the linearisation, of the S1 div
    ///        sigma term and of the subscale stress Dexp_psi[psi~] of
    ///        "psi_rb" (quadratic Newton). Without them the converged
    ///        solution is the same, Newton converges linearly, and each
    ///        iteration costs less (four bilinear and two linear integrals
    ///        fewer).
    bool newtonD2 = true;

    /// @brief Quadrature degree of the integrals that read the pointwise
    ///        log-conformation data (tetrahedra: 2 -> 4 points, 4 -> 11).
    size_t psiQuadratureOrder = 4;

    /// @brief Seed for non-axisymmetric instabilities: the inlet profile
    ///        is multiplied by 1 + delta y/R during the first
    ///        perturbationCycles cycles (the flow rate is unchanged, since
    ///        the integral of y over the inlet disk vanishes), then the
    ///        flow evolves freely. delta = 0 disables it.
    Real inletPerturbation = 0.0;
    Real perturbationCycles = 1.0;

    /// @brief Divergence guard: max|u| above this multiple of Ubar
    ///        rejects the step (stops the run without step control).
    Real maxVelocityFactor = 20.0;

    /// @brief Diagnostics: XDMF output at every accepted step with
    ///        max|sigma| > dumpStress (Pa; 0 off), at most dumpMax times;
    ///        the last accepted state is also written when the run aborts.
    Real dumpStress = 0.0;
    int dumpMax = 12;

    /// @brief No-slip kinematics in the psi equation. At a no-slip wall
    ///        grad u = a n^T with a . n = 0 (pure shear), but a P1 velocity
    ///        on a faceted curved wall gives the first element layer a
    ///        spurious normal extension n n^T. It stretches psi along the
    ///        wall normal at the wall nodes, where u = 0 and nothing advects
    ///        it away: psi ~ 12, |sigma| ~ 2e4 Pa on the distal flank of
    ///        S75, within 3 to 7 degrees of the normal. With this option
    ///        the gradient read by the psi equation (and its residual) is
    ///        L' = (1 - w) L + w (I - n n^T) L n n^T, w the P1 interpolant
    ///        of the wall-node indicator (1 on the wall, 0 from the first
    ///        interior node), n the area-weighted nodal wall normal. L' is
    ///        linear in L, so Newton stays exact; the momentum is untouched.
    bool wallKinematics = true;

    StepControl::Settings stepControl;
    NewtonPrediction::Settings prediction;
    LaggedPreconditioner::Settings preconditioner;

    /// @brief Weak inflow condition of the psi equation on the outlet:
    ///        where u*.n < 0 the term |u*.n|_- (psi - psi^n) : chi makes
    ///        the entering fluid carry the conformation found there at
    ///        step n. The psi equation is hyperbolic, and without it a
    ///        backflow on the outlet enters with no data.
    bool outletConformationInflow = true;

    /// @brief "psi": skew-symmetric advection, + (1/2)(div u*) psi : chi: the
    ///        discrete div u is not zero for P1/P1, and this restores the
    ///        L2 stability of the advection of psi (Temam's term of the
    ///        momentum equation, applied to psi). Weakly consistent.
    bool psiSkewAdvection = false;
  };

  /**
   * @brief The solver. The time loop is run(); the equations are in setupFlow().
   */
  class ArterialLesion3DViscousLogImplicit
  {
    public:
      ArterialLesion3DViscousLogImplicit(const Context::MPI& context, const Config& cfg);

      ArterialLesion3DViscousLogImplicit(
        const ArterialLesion3DViscousLogImplicit&) = delete;
      ArterialLesion3DViscousLogImplicit& operator=(
        const ArterialLesion3DViscousLogImplicit&) = delete;

      /**
       * @brief Runs the cycles, or the steps until the Jacobian check. It throws
       *        if the flow diverges.
       * @return Exit code: JacobianCheckFailed if the check was asked for and
       *         its verdict is not CONSISTENT.
       */
      int run();

      /// @brief Exit code of a Jacobian check without the verdict CONSISTENT.
      static constexpr int JacobianCheckFailed = 2;

    private:
      using VectorTrial = PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
      using ScalarTrial = PETSc::Variational::TrialFunction<ScalarField, ScalarSpace>;
      using VectorTest = PETSc::Variational::TestFunction<VectorSpace>;
      using ScalarTest = PETSc::Variational::TestFunction<ScalarSpace>;
      using VectorProjection = Heart::OrthogonalProjection<VectorSpace>;
      using ScalarProjection = Heart::OrthogonalProjection<ScalarSpace>;

      /// @brief A coupled problem and its solver.
      template <class... Functions>
      struct System
      {
        explicit System(Functions&... functions)
          : problem(functions...),
            solver(problem)
        {}

        Problem<PETSc::Math::LinearSystem, Functions...> problem;
        Rodin::Solver::KSP solver;
        bool hasFieldSplits = false;
      };

      // ---- Parameters -------------------------------------------------------
      bool isRoot() const;

      /// @brief (u, p) only: generalised Newtonian fluids (Config::twoField).
      bool isTwoField() const;

      /// @brief An option that the chosen equations do not read is an error.
      void checkOptions();

      /// @brief Ubar, T and lambda from (Re, Wo, Wi or De), dt = T/steps, and the inflow.
      void setScales();

      void reportParameters() const;
      void reportMesh() const;
      void reportRun(const StepControl& control) const;

      Real getModulus() const; ///< eta_p/lambda0, of sigma = s (exp(psi) - I).

      // ---- Inflow -----------------------------------------------------------
      /// @brief r(t) = (1 - cos(pi t/T_r))/2 for t < T_r, then 1.
      Real getRamp() const;

      /// @brief Shear rate of the developed mean profile at an inlet point.
      Real getInletShearRate(Real r) const;

      /// @brief The ramped pulsatile profile at an inlet point, with its seed
      ///        (Config::inletPerturbation).
      Eigen::Vector3d getInletVelocity(const Point& p) const;

      /// @brief log c at the inlet: zero, getMeanLogConformation() or
      ///        getPulsatileLogConformation(), turned to the plane of the axis and p.
      Eigen::Matrix3d getInletLogConformation(const Point& p) const;

      /// @brief log c of the steady simple shear of the developed mean profile, in the
      ///        plane (x, r).
      Eigen::Matrix2d getMeanLogConformation(Real r) const;

      /// @brief The same for the developed pulsatile flow at the time m_t
      ///        (Config::inletPulsatileConformation).
      Eigen::Matrix2d getPulsatileLogConformation(Real r) const;

      /// @brief Owens: n_st at the shear rate of the developed mean profile.
      Real getInletAggregateSize(const Point& p) const;

      // ---- Coefficients at a point ------------------------------------------
      /// @brief gd = sqrt(2 eps:eps) of a velocity.
      static Real getShearRate(const VectorField& u, const Point& p);

      /// @brief eta_s at the shear rate of u^n (BDF1) or u* (BDF2).
      Real getSolventViscosity(const Point& p) const;

      /// @brief eta_s for the forms, of degree 0 where it is constant.
      auto getSolventField() const
      {
        return Copos::Flow::Planar::PointwiseScalar(
          [this](const Point& p) { return getSolventViscosity(p); },
          m_cfg.blood.hasConstantSolvent() ? 0 : PointwiseOrder);
      }

      /// @brief The PTT factor f(psi^n).
      Real getPTTFactor(const Point& p) const;

      LogModel getLogModel() const;

      // ---- The equations of the flow ----------------------------------------
      // Each function adds its terms to the problem. A sum of two integrals with the same
      // unknown and test function depends on their order in the last digit.

      /// @brief Assigns the forms. They hold dt and the mass step as constants, and read
      ///        the rest when they are assembled.
      void setupFlow();

      /// @brief rho (d_t u + (u* . grad) u), with the Temam term. It goes first: it
      ///        assigns the problem, so the terms of an earlier step size are gone.
      template <class Flow>
      void addInertia(Flow& flow);

      /// @brief (p, div v), (div u, q) and the penalty of the pressure.
      template <class Flow>
      void addIncompressibility(Flow& flow);

      /// @brief The split OSS of the convection, of grad p and of div u.
      template <class Flow>
      void addFlowSubscales(Flow& flow);

      /// @brief Traction and backflow on the outlet, velocity on the inlet and the wall.
      template <class Flow>
      void addBoundaryConditions(Flow& flow);

      void addTwoFieldStress(); ///< cy and newtonian: 2 eta eps(u).
      void addPsiTerms(); ///< "psi": stress, equation of psi and split OSS.
      void addPsiRBTerms(); ///< "psi_rb": the same with the OSS of the residual.
      void addPsiRBStress(); ///< "psi_rb": 2 eta_s eps(u) + sigma + sigma~.
      void addExpTerms(); ///< "exp": stress and sigma equation with its OSS.

      /// @brief sigma at the iterate, s (exp(psi) - I), but for its derivative.
      void addKnownStress();

      /**
       * @brief The rows of a block of the psi equation against a test function.
       *
       * Newton about (psi^k, u^k), with JN = dN/dpsi and G[u] = dN/dL[grad u]:
       *   psi/dtM + JN[psi] + u^k.grad psi + u.grad psi^k + G[u]
       *     = psi_hist/dtM - N + JN[psi^k] + G[u^k] + u^k.grad psi^k.
       */
      template <class Test>
      void addLogEquation(Block row, const Test& test);

      /// @brief - <(psi - psi_hist)/dtM, test> for a block: without
      ///        Config::subscaleTimeResidual, takes back that part of addLogEquation.
      template <class Test>
      void removeTimeResidual(Block row, const Test& test);

      /// @brief k <alpha D[psi], div chi>, the subscale of div sigma, with D[psi] the
      ///        trial part of each block of psi.
      template <class Trial>
      void addStressDivergence(Real k, const CellField& alpha, const Trial& trial);

      /// @brief What the second derivative of exp leaves in the load of that subscale.
      void addKnownStressDivergence(Real k, const CellField& alpha);

      /// @brief "psi_rb" and "exp": the subscale of div sigma, with its memory.
      void addDynamicStressDivergence();

      /// @brief The psi that enters by the outlet (Config::outletConformationInflow).
      void addOutletConformation();

      void addInletConformation();

      /// @brief An integral with the rule of the values kept at the points.
      ///
      /// All the integrals that read them need the same one: at the fixed point of Newton
      /// the known part cancels the trial part only at the same points. A callable has no
      /// degree, and its load would take one point.
      template <class Integral>
      Integral atPoints(Integral integral) const;

      // ---- Stabilisation ----------------------------------------------------
      /**
       * @brief The terms of the split subscales that lag one step, as the bits of
       * Config::bdf2Extrapolate.
       */
      enum SplitTerm : unsigned
      {
        SplitDivergence = 1u, ///< div u
        SplitPressure = 2u, ///< grad p
        SplitStress = 4u, ///< div sigma
        SplitStrain = 8u, ///< eps(u)
        SplitAdvection = 16u ///< (u^n . grad) psi
      };

      /// @brief The parameters and the projections of a step, all at step n.
      void updateStabilization();
      void updateResidualStabilization(); ///< Those of "psi_rb" and "exp".

      /**
       * @brief Projects split terms b, Pi_h[sqrt(alpha) b], at the iterates.
       *
       * The parameter goes inside the projection. The step receives
       * dt/2 |Pi_h[sqrt(alpha^n) b^n]|^2, and the step that gave b^n left
       * dt/2 |sqrt(alpha^n) b^n|^2. With alpha^{n+1} Pi_h[b^n] in the form the first can
       * be larger than the second, and the energy grows without work.
       *
       * @param[in] terms Bits of SplitTerm to project. The others are kept.
       */
      void projectSplitTerms(unsigned terms);

      /**
       * @brief Prepares what the next step receives from an accepted one, with the
       *        parameters, the projections and the u^n that the step used.
       *
       * A rejected attempt does not reach it: the next attempt receives again the terms
       * of the last accepted step.
       */
      void advanceSubscales();

      /// @brief "psi_rb" and "exp": the subscales of step n+1 at the points.
      void advanceDynamicSubscales();

      /// @brief The residual R of the constitutive equation at the iterate, as it enters
      ///        its subscale.
      Eigen::Matrix3d getResidual(const Point& p) const;

      // ---- Time loop --------------------------------------------------------
      void initialize();

      /// @brief Takes the flow of the inlet as the initial state (Config::startsDeveloped).
      void setDevelopedFlow();

      /// @brief Takes a step, with as many attempts as it needs.
      /// @param[in] control Size of the step.
      /// @param[in] remaining Time to the end of the cycle.
      void takeStep(const StepControl& control, Real remaining);

      /// @brief Fixes the step to try, its history and its forms.
      void prepareStep(Real dt);

      /**
       * @brief Newton on (u, p, psi) for a step.
       * @return Why the step is rejected, empty if it is accepted.
       */
      std::string solveFlow();

      /// @brief The iterate of Newton at the start of a step.
      void startNewton();

      /// @brief Copies the iterate to the unknowns, the guess of the linear solver.
      void setUnknowns();

      /// @brief Assembles and solves the system at the iterate.
      LaggedPreconditioner::Result solveLinearSystem(bool isFirst);

      /// @brief Calls a function with the system of this fluid.
      template <class Function>
      void withFlow(const Function& f);

      /// @brief After an accepted step, x^{n+1} in the iterates.
      void advanceFields();

      void setupAggregates(); ///< Owens: the equation of the aggregate size.
      void advanceAggregates(); ///< n^{n+1}, and lambda for the next step.
      void updateRelaxationTime();
      void setupAge(); ///< The equation of the residence time.
      void advanceAge();

      // ---- Output -----------------------------------------------------------
      /// @brief An integral with the test function m_one.
      template <class Form>
      Real integrate(const Form& integral);

      void computeFluxes();
      bool isOutputDue(Real nominal);
      std::vector<std::pair<const char*, Real>> getColumns(int cycle) const;
      void writeCSVRow(int cycle);
      void reportStep(int cycle, Real elapsed) const;

      Config m_cfg;
      Copos::Flow::PulsatilePipeInflow m_inflow;
      std::optional<DevelopedFlow> m_developed; ///< Of the shear-thinning fluids.
      Real m_meanVelocity = 0.0; ///< Ubar (m/s).
      Real m_period = 0.0; ///< T (s).

      Mesh<Context::MPI> m_mesh;
      IO::XDMF m_xdmf;
      AttributeSet m_wall{m_cfg.labels.wall.begin(), m_cfg.labels.wall.end()};
      VectorSpace m_vh{std::integral_constant<size_t, 1>{}, m_mesh, 3};
      ScalarSpace m_sh{std::integral_constant<size_t, 1>{}, m_mesh};
      CellSpace m_ch{m_mesh};

      // ---- Unknowns and test functions --------------------------------------
      VectorTrial m_u{m_vh};
      ScalarTrial m_p{m_sh};
      SymmetricTensor<VectorTrial> m_psi{m_vh}; ///< log(tau)
      VectorTest m_v{m_vh};
      ScalarTest m_q{m_sh};
      SymmetricTensor<VectorTest> m_chi{m_vh};

      System<VectorTrial, ScalarTrial, VectorTrial, VectorTrial, VectorTest, ScalarTest,
        VectorTest, VectorTest>
        m_flow{m_u, m_p, m_psi[Block::D], m_psi[Block::O], m_v, m_q, m_chi[Block::D],
          m_chi[Block::O]};
      System<VectorTrial, ScalarTrial, VectorTest, ScalarTest> m_twoFieldFlow{
        m_u, m_p, m_v, m_q};

      // ---- Fields -----------------------------------------------------------
      FieldHistory<VectorField> m_uSteps{m_vh};
      FieldHistory<ScalarField> m_pSteps{m_sh};
      FieldHistory<SymmetricTensor<VectorField>> m_psiSteps{m_vh};
      VectorField m_uAdv{m_vh}; ///< Velocity of the convection, u^n or u*.
      VectorField m_uIt{m_vh}; ///< u^k of Newton.
      SymmetricTensor<VectorField> m_psiIt{m_vh}; ///< psi^k of Newton.
      SymmetricTensor<VectorField> m_sigma{m_vh}; ///< Stress of the polymer.

      WallKinematics m_wallKinematics{m_sh};
      LogLaw m_law{m_psiIt, m_uIt}; ///< At the iterate.
      LogLaw m_oldLaw{m_psiSteps.now, m_uSteps.now}; ///< At step n.

      // ---- Stabilisation ----------------------------------------------------
      CellField m_tauK{m_ch}; ///< Of the convection, dynamic.
      CellField m_alphaP{m_ch}; ///< Of grad p, 1/(rho/dt + rho/tau_1).
      CellField m_alpha1{m_ch}; ///< tau_1/rho
      CellField m_alpha2{m_ch}; ///< rho h^2/(4 tau_1)
      CellField m_alpha3{m_ch}; ///< Of eps(u) and of the advection of psi.
      CellField m_alpha3Dyn{m_ch}; ///< alpha3 with the inertia of the subscale.
      CellField m_pttFactor{m_ch}; ///< f(psi^n)

      // "psi": the projections hold the square root of the parameter of their term, see
      // projectSplitTerms. "psi_rb" and "exp" keep the subscales of grad p and div sigma,
      // so there these two are plain projections.
      VectorProjection m_piConv{m_vh, "al_proj_"}; ///< (grad u^n) u^n
      ScalarProjection m_piDiv{m_sh, "al_proj_"}; ///< div u
      VectorProjection m_piGradP{m_vh, "al_proj_"}; ///< grad p
      VectorProjection m_piDivSigma{m_vh, "al_proj_"};
      SymmetricTensor<VectorProjection> m_piStrain{m_vh, "al_proj_"};
      SymmetricTensor<VectorProjection> m_piAdvPsi{m_vh, "al_proj_"}; ///< (u.grad) psi
      SymmetricTensor<VectorProjection> m_piResidual{m_vh, "al_proj_"};
      Copos::Flow::ConvectiveSubscale m_subscale{m_mesh}; ///< "psi": u' of each cell.
      SubscaleStore m_subscales{m_sh}; ///< "psi_rb" and "exp".

      // ---- What the flow carries --------------------------------------------
      std::optional<ScalarTransport> m_aggregates; ///< Owens: the aggregate size n.
      CellField m_lambda{m_ch}; ///< Owens: lambda(n^n, gd(u^n)).
      std::optional<ScalarTransport> m_age;

      // ---- Time -------------------------------------------------------------
      Real m_t = 0.0;
      Real m_dt = 0.0;
      Real m_lastStep = 0.0; ///< dt of the last accepted step.
      int m_steps = 0; ///< Accepted steps.
      TimeScheme m_scheme;
      NewtonPrediction m_prediction{m_cfg.prediction};
      LaggedPreconditioner m_preconditioner{m_cfg.preconditioner};
      std::optional<bool> m_isJacobianConsistent; ///< Verdict of FlowJacobianCheck.

      // ---- Results of a step ------------------------------------------------
      ScalarTest m_test{m_sh};
      ScalarField m_one{m_sh};
      LinearForm<ScalarSpace, ::Vec> m_functional{m_test};
      Real m_inletArea = 0.0;
      Real m_outletArea = 0.0;
      Real m_volume = 0.0;
      Real m_sacVolume = 0.0; ///< Outside the parent cylinder r > D/2.
      WallShear m_wallShear{m_vh, m_sh, m_wall, AttributeSet{m_cfg.labels.lesion}};

      struct Results
      {
        Real qIn = 0.0;
        Real qOut = 0.0;
        Real inletPressure = 0.0;
        Real outletPressure = 0.0;

        /// @brief Volume means of u_y and u_z over Ubar: zero for any axisymmetric
        ///        flow, so they measure the mode m = 1 (tilted or deflected jet).
        Real uy = 0.0;
        Real uz = 0.0;

        Real speed = 0.0; ///< max |u|
        Real stress = 0.0; ///< max |sigma_ij| (Pa)
        Real smallestAggregate = 1.0;
        Real largestAggregate = 1.0;
        Real largestLambda = 0.0;
        Real age = 0.0;
        Real sacAge = 0.0;
      } m_results;

      /// @brief How Newton ended.
      struct Newton
      {
        int iterations = 0;
        int undamped = 0; ///< The measure of the difficulty of a step.
        Real increment = 0.0;
        bool isPredicted = false; ///< Accepted by NewtonPrediction.
      } m_newton;

      /// @brief Wall-clock cost of each phase of one step.
      struct Timing
      {
        Real vms = 0.0; ///< Parameters, projections, subscales and stress.
        Real assembly = 0.0;
        Real solve = 0.0;
        Real shear = 0.0;
        Real fluxes = 0.0;
        Real output = 0.0;
        Real total = 0.0;
        int retries = 0;
        int builds = 0; ///< Of the preconditioner, in all the attempts.
        int iterations = 0; ///< Of the linear solver, in all the attempts.
      } m_timing;

      Real m_nextOutput = 0.0;
      int m_dumps = 0;
      std::ofstream m_csv;
  };
}

#endif

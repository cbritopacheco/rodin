/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file AtriumThrombosis.cpp
 * @brief Coagulation (PTAGX-c) carried by the flow of blood in the left atrium,
 *        Newtonian, Carreau-Yasuda, viscoelastic and thixotropic-viscoelastic
 *        (Owens), assembled and solved on the device.
 *
 * AtriumRheology.cpp with the species of the reduced coagulation model on top:
 * the same fluid, the same openings, the same lumped ventricle. The file header
 * of the fluid follows; the coagulation is described after it, under SPECIES.
 *
 * The four fluids of examples/Heart/Atrium/Viscoelastic (model/Atrium) with
 * the openings, the lumped ventricle and the time loop of AtriumFlow.cpp. The
 * three non-Newtonian fluids share the steady shear viscosity eta_CY(gd):
 *
 *  - N    constant viscosity mu;
 *  - CY   Carreau-Yasuda, the constants of Atrium/Fluid;
 *  - VE   Owens with the aggregate size at equilibrium, n = n_st(gd): the
 *         relaxation time lambda = (eta_CY(gd) - eta_plasma)/G follows the
 *         local shear rate, elasticity without structural memory;
 *  - TVE  Owens (JNNFM 140, 2006): n is transported and relaxes,
 *           D n/Dt = -(1/2) b (n - n_st)(n + n_st - 1),
 *           lambda(n, gd) = n lambda_H / (1 + (b n (n - 1)/2 + a) lambda_H),
 *         with a(gd), b(gd), n_st(gd), G = (eta_inf - eta_plasma)/lambda_H as
 *         in the CPU driver, so that G lambda(n_st) = eta_CY - eta_plasma.
 *
 * Momentum and continuity: P1/P1, BDF2 (order=1: backward Euler), convection
 * by u* = 2 u^n - u^{n-1} in skew-symmetric form, stabilised by the algebraic
 * subgrid scale method with quasi-static subscales (stab=asgs: SUPG and PSPG
 * with the residual of the momentum equation without its time derivative),
 *   tau (rho u*.grad u + grad p - div E, rho u*.grad v + grad q)/rho,
 *   tau = [(2|u*|/h)^2 + (4 nu/h^2)^2]^(-1/2) by cell,
 * or by its two diagonal terms alone (stab=split: three matrices less, not
 * consistent). tau has no (2/dt)^2 term: with it the stabilised problem
 * changes with the time step and the time discretisation does not converge
 * on a mesh that needs the stabilisation (Bochev, Gunzburger & Shadid, CMAME
 * 193, 2004). For CY, eta = eta_CY(gd*) and the transposed part of 2 eta D is
 * explicit, E = eta (L*^T - tr(L*) I) with L* the gradient of u* at the
 * vertices.
 *
 * Elastic stress (VE, TVE). tau_p = G (c - I), and psi = log c is stored at
 * the vertices (Fattal & Kupferman, JNNFM 123, 2004), so c stays positive
 * definite. Each step, from u^{n-1}, u^n, psi^n, n^n:
 *
 *  1. L^n, the gradient of u^n at the vertices: the volume-weighted mean of
 *     the cell gradients, made trace free, because the divergence of a
 *     stabilised P1 velocity is not zero and would pump the isotropic part
 *     of c. At a vertex of the wall it is reduced to (du/dn) n^T with du/dn
 *     tangent, which is what the gradient is on a no-slip wall: a simple
 *     shear, for which c is bounded. The mean of the cells of a wall vertex
 *     has an extensional part, and that vertex is not transported: c would
 *     grow there without bound.
 *  2. Advection: psi and n are taken at the foot of the characteristic of
 *     every vertex, X = x - dt u^{n+1/2}, found by walking through the cells
 *     and interpolated linearly there (Lee & Xu, CMAME 195, 2006). The new
 *     value is a convex combination of old ones: no over- or undershoot of
 *     psi to be exponentiated, the vertices of the wall (u = 0) are not
 *     transported, and there is no linear system. A foot beyond an opening
 *     takes the inflow value there: on the veins developed blood, the steady
 *     conformation and aggregate size of the shear of the axial velocity
 *     across the section (inlet=relaxed: psi = 0, n = n_in); on the mitral
 *     plane the value found there. A foot beyond the wall takes the value on
 *     the wall. First order in space, as upwinding.
 *  3. Prediction with L^n, at every vertex: n by the exact solution of its
 *     Riccati equation with b and n_st frozen, c by the exact solution of
 *       dc/dt = L c + c L^T - (c - I)/lambda
 *     over dt (matrix exponential of L, Simpson for the source), psi = log c:
 *     no bound on dt/lambda or dt |L|.
 *  4. Momentum and continuity for (u^{n+1}, p^{n+1}), with the predicted
 *     stress in weak form and two terms that vanish for a resolved steady
 *     flow:
 *       ... + (eta_plasma grad u + tau_pred, grad v)
 *           + (eta_a (grad u - L^n), grad v) + (eta_d (grad u - grad u^n), grad v).
 *     eta_a = alpha G lambda, with L^n the vertex gradient of step 1, is
 *     DEVSS-G (Guenette & Fortin, JNNFM 60, 1995; Liu, Bornside, Armstrong &
 *     Brown, JNNFM 77, 1998; the both-sides diffusion of finite volumes). A
 *     stress built at the vertices from mean gradients does not see the
 *     velocity modes whose mean gradient is zero, which only the plasma
 *     viscosity would resist; the term gives them the polymer viscosity. At
 *     low Weissenberg number tau_pred - eta_a L^n = G lambda L^T, and the
 *     discrete problem is that of CY. alpha is the key devss (1).
 *     eta_d = beta G dt_e lambda_max(c_pred), dt_e = lambda (1 - exp(-dt/lambda)),
 *     with the cell gradient of u^n, is the response of the stress to the
 *     change of velocity within the step, taken implicitly (D'Avino & Hulsen,
 *     JNNFM 165, 2010): G dt_e (L c + c L^T) is the change of the stress for
 *     a change L of the gradient, and eta_d bounds it. Without it the
 *     stress is explicit, and stable only while G lambda_max(c) (pi dt/h)^2
 *     /rho < 1: tr(c) < 30 for cells of 0.45 mm at dt = 1 ms, and not even
 *     c = I for cells of 0.06 mm (Coarse.mesh has both). beta is the key
 *     implicit (2).
 *  5. Correction: step 3 again from the advected state, with the gradient of
 *     (u^n + u^{n+1})/2.
 *
 * The elastic part is first order in time (the splitting of steps 2 and 3)
 * and in space (step 2); it is not the monolithic Newton solve with
 * orthogonal subscales of the CPU driver. Owens' dumbbells are Hookean: at a
 * stagnation point where lambda times the extension rate exceeds 1/2 their
 * stress grows without bound (tr(c)_max in the log); ptt > 0 divides lambda
 * by 1 + ptt (tr c - 3) (linear Phan-Thien-Tanner), which bounds it and is
 * not part of Owens' model.
 *
 * The CSV column timeDissipation is the kinetic energy that the time scheme
 * removes per unit time, rho/(4 dt) |u^{n+1} - 2 u^n + u^{n-1}|^2 (order=1:
 * rho/(2 dt) |u^{n+1} - u^n|^2), to be set against the viscous and polymer
 * dissipation.
 *
 * Tracers (tracers=1): three scalars carried by the blood, advected as psi and
 * n (step 2, with u^{n+1/2}) and updated at the end of the step,
 *   age            D a/Dt = 1                       (residence time),
 *   accumulation   D A/Dt = tau_s                   (stress accumulation),
 *   maximum        M = max(M at the foot, tau_s)    (peak stress on the path),
 * with tau_s = (tau':tau'/2)^(1/2), tau' the deviatoric part of the stress of
 * the fluid (2 mu D, 2 eta_CY D, or 2 eta_plasma D + tau_p; not the DEVSS
 * terms), so that tau_s is the shear stress in a simple shear. Blood from the
 * veins enters with zero; a backflow on the mitral plane carries the values
 * found there. The vertices of the wall are not transported (u = 0): left
 * alone they would accumulate for the whole run (and the corners of the
 * openings, where the stress is singular, without bound) and leak into the
 * flow through the interpolation at the feet. Instead each takes, after every
 * step, the mean of its neighbours off the wall (a zero normal derivative).
 * The means and the maximum of the CSV are over the vertices off the wall.
 * The tracers go into the checkpoint and come back on restart. With
 * region=x,y,z,r (mm, coordinates of the mesh file) the CSV also gives the
 * means in that sphere (e.g. the appendage) and the fraction of its volume
 * older than age_threshold (3 periods); outflow* are the means weighted by the
 * flow through the mitral plane, while it flows out.
 *
 * Openings, lumped ventricle and mesh: as AtriumFlow.cpp. The vertex kernels
 * (steps 1-3, 5 and the stresses) are Kokkos kernels of this file; the flow
 * problem is a PETSc matrix of the Kokkos type solved by PETSc.
 *
 * SPECIES (species=1, the default).
 *
 * Why two stages. The flow costs one linear solve of 4 n unknowns per step of
 * 1 ms; the species need minutes of blood time. So the run has two stages:
 *
 *   1. flow: cycles cardiac cycles as AtriumRheology, and during the LAST one
 *      the velocity of every replay_every-th step is stored on the device and
 *      |tau_w| is averaged at the vertices of the wall (TAWSS);
 *   2. species: species_time seconds with the time step species_dt, the stored
 *      cycle replayed. No linear system at all: every kernel is a vertex
 *      kernel, so a minute of blood costs seconds of GPU.
 *
 * The replay buffer is 3 n (steps/replay_every) reals (85 snapshots of a mesh
 * of 2e5 vertices: 408 MB).
 *
 * The model. PTAGX-c of examples/Heart/Thrombosis/LeftAtrium2DPTAGX, in its
 * final form. Five species are carried by the blood,
 *   P prothrombin, T thrombin, G fibrinogen, X factor Xa,
 * antithrombin is closed algebraically, A = A_0 - P_0 + P + T (exact: P, T and
 * A have the same diffusivity and the inhibition takes T and A one for one, so
 * P + T - A is transported with no source), and fibrin F is a gel that does not
 * move. The reactions at a vertex, over dt:
 *   R    = (k_a T^2/(K_A + T) + kappa theta_X(T) X) P/P_ref,
 *          theta_X(T) = eps + (1 - eps) T/(K_A + T)   [the Va cofactor]
 *   R_I  = k_on A T,      R_TM = (k_TM/delta) q T,     R_F = k_F T G/(K_G + G)
 *   dX/dt = s_X - k_dX X
 * solved by the modified Patankar-Euler step of the 2D driver, positive for any
 * dt (the quadratic for R_I is solved exactly).
 *
 * The wall. E at the vertices of the wall from TAWSS, with NO factor of OSI:
 * the stasis of fibrillation is slow but one-way, so its OSI is low and the
 * factor would take the activation away from the appendage. By default a Hill
 * law,
 *   E = 1/(1 + (TAWSS/tau_a)^n),   n = 3,
 * which is exactly 1 in total stasis and falls as (tau_a/TAWSS)^n on a healthy
 * wall (e_law=sigmoid: the logistic 1/(1 + exp((TAWSS - tau_a)/w_a)) of
 * before). tau_a is not the 0.4 Pa of the arterial literature, which is above
 * every TAWSS of the atrium: it is tau_a_rel times the area MEDIAN of TAWSS
 * over the wall OUTSIDE the appendage (region=...), measured in the run itself
 * (tau_ref=mean: the mean, which the venous jets drag up). The threshold is
 * absolute afterwards: a fibrillation run takes the threshold of a sinus
 * rhythm run with tau_a=<value> if its contrast is to be read. The log gives
 * the share of the dose j_X int E dA that the appendage emits: if the body
 * emits most of it, the contrast has to come from the appendage alone.
 *
 * The film. The real wall layer and the range of Xa are both below the first
 * cell of these meshes. Each vertex i of the wall carries a film of physical
 * thickness
 *   delta_c = min((1/0.538)(D_P xi/gamma_w)^(1/3), sqrt(D_P/k_dX)),
 * the Leveque film (0.538 is Leveque's coefficient) or the range of Xa where
 * the flow is slow, with gamma_w the time mean of the wall shear rate of the
 * stored cycle and xi = film_xi (5 mm, the size of the appendage). The film has
 * its own P, T, G, X and fibrin and exchanges with c_int, the volume mean of
 * the neighbours of i off the wall:
 *   delta dc_w/dt = J + delta R(c_w) - k_TM (1 - E) T_w - (2 D/delta)(c_w - c_int),
 * with J_X = j_X E and the same kinetics R as the volume. The 2 comes from the
 * film theory that gives delta_c: the profile across the film is linear and
 * c_w is its mean. What the film gives is added to the neighbours, the same
 * increment to each; what it takes is taken from each in proportion to what
 * it holds, so that a neighbour emptied by a reaction is never driven below
 * zero. Either way sum_k V_k dc_k = A_i delta (c_w^n - c_w*): the exchange is
 * exactly conservative. The film concentration does not
 * scale with the mesh, and exchanging with c_int rather than with the vertex
 * of the wall is what avoids counting the film twice when h ~ delta_c (bench:
 * PTAGXBench -pg_wall_layer_int, within 30 % of the resolved solution with
 * cells of 30 and 100 um). The film is used where delta_c < h_w, the mean
 * height of the neighbours above the wall; where the mesh resolves it (and
 * with film=0) the dose and the protection of the vertex are lumped into its
 * neighbours as before. A vertex of a crevice whose cells have no vertex off
 * the wall reaches the fluid further in, by levels. The vertices of the wall
 * themselves do not react (u = 0, their characteristic does not move); they
 * take the mean of their neighbours off the wall. Times are still not
 * predictions (j_X is not measured in the atrium): contrasts at a fixed dose
 * are.
 *
 * Diffusion (diffusion=1) is an explicit vertex Laplacian, stable up to
 * dt < h^2/(6 D) = 700 s at D = 4.6e-11 m^2/s. It is OFF by default because at
 * Pe_cell = u h/D ~ 1e5 it moves nothing that the scheme does not already move.
 *
 * Transport. The same semi-Lagrangian step as psi and n, with the trajectory
 * integrated back over species_dt in sub-steps of one stored snapshot and ONE
 * interpolation at the end. That is why a step of 0.1 s is not only stable but
 * better than ten of 0.01 s: each interpolation smears, and this way there is
 * one instead of ten. A foot beyond a vein takes plasma (P_0, 0, G_0, 0); one
 * beyond the mitral plane takes the value found there (a backflow carries what
 * is in the atrium); one beyond the wall takes the value on the wall.
 *
 * How long to run. The question the no-seed protocol asks is a threshold, not a
 * wait. In a well mixed volume the thrombin obeys dT/dt = f(T) with
 * f(T) = k_a T^2/(K_A + T) - k_on A_0 T, which is bistable with the threshold
 *   T_th = k_on A_0 K_A/(k_a - k_on A_0) ~ 13 nM,
 * and at a low thrombin the Xa gives T -> kappa eps X/(k_on A_0). If that is
 * below T_th nothing will ignite however long the run; if it is above, it
 * ignites. The slow times are 1/k_on A_0 = 50 s, 1/k_dX = 100 s and the
 * residence time of the appendage (a few cycles), so the answer is decided
 * about 3 x 100 s after the species start: species_time = 300 s is the coherent
 * window, and the CSV column dTdt says whether it was enough (it goes to zero).
 * Running for hours only follows a front of 27 um/min that needs three hours to
 * cross a millimetre, which is not what a 60 s mesh can resolve anyway.
 *
 * Species keys: species (1), species_time (600 s), species_dt (0.1 s),
 * replay_every (10 flow steps), j_x (4e-13 mol m^-2 s^-1, the density of
 * Kastrup 2006), tau_a_rel (0.5), tau_w_rel (0.25), tau_a (-1: from tau_a_rel),
 * tau_w (-1), k_tm (1e-5 m/s), kappa_x (10 1/s), eps_x (0.1), k_dx (1e-2 1/s),
 * k_a (0.035 1/s), k_on (7.1), k_a_half (1e-5), k_f (42), k_g (3.6e-3),
 * p0 (1.4e-3), a0 (2.8e-3), g0 (7.35e-3 mol/m^3; 11.76e-3 for 4 g/L),
 * k_xi (0: the lumped FXI loop, off), diffusion (0), d_p (4.6e-11),
 * film (1; 0: the lumped layer), film_xi (5e-3 m), e_law (hill; sigmoid),
 * hill_n (3; 2 in version 2.2), tau_ref (median; mean), v21 (0),
 * k_tm_half (1e-5), beta (1), f_xi (-1: off), apc (1),
 * d_x (D_P), c_iia (0), c_xa (0), hep_iia (0), hep_xa (0), warfarin (0),
 * k_tau (-1: off), tau_max (600 s), tau_spin (20000 s), tau_tol (1e-3),
 * tau_freeze (1), residence (0),
 * seed (none; x,y,z,r,T in mesh units and mol/m^3), species_every (100 steps
 * between rows of the CSV and fields of the XDMF).
 *
 * Version 2.1 (v21=1). Thrombomodulin stops being the linear sink R_TM and
 * becomes the saturable reversible partition chi(T_w) = f_TM(E) K_TM/(K_TM +
 * T_w) of eq. (21), entering only through T_w,free = (1 - chi) T_w,d; the mass
 * stays in the film, so the closure A = A_0 - P_0 + P + T is exact there. The
 * activated protein C brake phi_APC(T_w) of eq. (22) multiplies k_a, theta_X
 * and k_XI in the film, with a floor of 1/(1 + (1 - w) f_TM). The free-enzyme
 * pharmacology of eqs. (13)-(15) enters through c_iia, c_xa, hep_iia, hep_xa
 * and warfarin, and the Xa carries its own D_X.
 *
 * Version 2.2 adds the basal thrombomodulin floor of eq. (20),
 *     f_TM(E) = 1 - beta E,   beta in [0.6, 0.8],
 * in place of the 1 - E that both wall modules used. A fibrillating
 * endocardium downregulates thrombomodulin but does not shed it, so beta < 1
 * keeps 1 - beta of basal protection even where E = 1. This matters more than
 * it looks: with beta = 1 and E saturated at 1 over the whole appendage, chi
 * and phi_APC both vanish exactly there, so the two modules of version 2.1
 * could only act in the thin band where E was intermediate -- that is, only
 * where j_X E had already made the dose small. beta = 1 reproduces version
 * 2.1 bit for bit and is the default, so the floor is opt-in.
 *
 * f_xi puts the iso-dynamic axis of section 6 on the command line: it holds
 * k_a + g(1 - eps) at whatever k_a was given, with g = kappa k_XI/k_dX, and
 * moves the share f of it onto the Xa route. f = 0 is version 1, f = 1 is the
 * k_a = 0 of version 2.1, and version 2.2 takes a value in between. k_tm is
 * unused under v21 and
 * film=0 is refused, since v2.1 puts thrombomodulin in the film. With v21=0
 * the reaction step is the one of version 1, bit for bit (test_chem checks it).
 *
 * Residence time (k_tau > 0, or residence=1 for the field alone). A scalar
 * carried with the blood,
 *     d tau_R/dt + u . grad tau_R = 1,   tau_R = 0 on what enters by a vein,
 * capped at tau_max, by the same semi-Lagrangian step as the species. At a
 * vertex of the wall the characteristic does not move, so tau_R there is taken
 * from the neighbours off the wall, the same c_int construction as the film.
 * With k_tau > 0 the endocardial activation that the film sees becomes the
 * composite law of eq. (18), which version 2.2 writes with n = 2,
 *     E = 1/(1 + (TAWSS/tau_a)^n) . tau_R/(k_tau + tau_R),
 * so that a patch of wall needs both a low shear and old blood: a vortex that
 * sits on the free wall but is flushed every cycle no longer emits. With
 * k_tau <= 0 the second factor is not evaluated and E is unchanged, bit for
 * bit. residence=1 transports tau_R and writes it out without touching E,
 * which is the way to filter a risk map without changing the dynamics.
 *
 * Two things about Phi worth knowing before reading a run. It multiplies the
 * WHOLE of E, not j_X alone, so a wall washed by fresh blood is not activated
 * and therefore keeps its thrombomodulin as well: E is one phenotype
 * indicator, and damping the dose while leaving the wall stripped of its
 * protection would be incoherent. And it is applied in the film, which is
 * where the wall lives when film=1; at the handful of vertices where the mesh
 * resolves the layer instead (delta_c >= h_w, one vertex out of 48207 on the
 * atrial mesh) the lumped layer of version 1 still emits without Phi. The two
 * paths are mutually exclusive, so there is no double counting, but the layer
 * is outside the module.
 *
 * tau_R is spun up to a cyclic steady state before the chemistry starts and
 * then held fixed (tau_freeze). The criterion is the drift rate
 * d<tau_R>/dt, dimensionless because both are times: it is exactly 1 at the
 * start, since with no exchange every parcel ages a second per second, and
 * falls to zero at the steady state. Iteration stops below tau_tol or after
 * tau_spin seconds of blood, and the log says which. A field that is still
 * drifting is not a measurement of the flow, and if it drifts through the
 * species phase it also moves the denominator of I_dist and the E(tau_R) of
 * the wall law while the chemistry runs, which is how a numerical artefact
 * gets read as a migrating front.
 *
 * Species output: <output>_species.csv, one row per species step, with the
 * maxima and the volume integrals of the whole atrium and of the region, and
 * <output>.xdmf, which gets thrombin, fibrin, prothrombin, factor_xa, the
 * activation of the endocardium, film_thrombin (mol/m^3), film_fibrin
 * (delta F, mol/m^2) and, when it is solved, residence (tau_R, s). maxThrombin and the fibrin columns of the CSV include the
 * film; the last four columns give the film alone.
 *
 * Usage:
 *   KokkosAtriumThrombosisPETSc mesh.mesh [key=value ...] [PETSc options]
 * Keys: fluid (TVE; N, CY, VE, TVE), stab (asgs; split), order (2; 1), cycles
 * (2), steps (850, per cycle), t_end (stop at that time), period (0.85), rho
 * (1060), mu (0.0049, fluid N), p_in (1200), p_in_amplitude (200), ramp
 * (0.25, cycles), z_in (1000), lv (1), p_out (0), inlet (developed; relaxed),
 * n_in (1.5, with inlet=relaxed), n_init (-1: n_st(0)), devss (1), implicit
 * (2), ptt (0), eta_plasma (0.0012), lambda_h (0.005), output (AtriumThrombosis),
 * output_every (17), tolerance (1e-8), max_iterations (5000), pc_lag (1:
 * steps between two set-ups of the preconditioner), restart (none),
 * checkpoint_every (steps per cycle), tracers (0), region (none),
 * age_threshold (3 periods).
 *
 * Checkpoints: every checkpoint_every steps (by default, at the end of every
 * cycle) and at its last step, the run writes <output>.restart
 * (u^n, u^{n-1}, psi, n, the state of the ventricle and the step). A run with
 * restart=<file> on the same mesh and time step continues from it: time, cycle
 * numbers and the ventricle go on, and cycles / t_end count from there. psi and
 * n are taken from the file only if it was written by the same fluid; otherwise
 * they start from c = I and n_init, so that every fluid can start from one
 * developed flow (e.g. a Newtonian spin-up).
 * PETSc options: the flow solver has no prefix; BiCGStab(4) with Jacobi by
 * default, and a step whose solve fails is solved again with GMRES(100)
 * before the run stops. The unknowns are split in u and p for -pc_type
 * fieldsplit; with a preconditioner that costs to set up (an algebraic
 * multigrid on the pressure Schur complement), pc_lag keeps it for that
 * number of steps.
 * Output: <output>.xdmf and <output>.csv, one row per step.
 */
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <cstdint>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Kokkos.h>
#include <Rodin/Kokkos/PETSc.h>
#include <Rodin/Kokkos/Solver.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#if defined(KOKKOS_ENABLE_CUDA)
using Backend = Rodin::Context::CUDA;
#elif defined(KOKKOS_ENABLE_HIP)
using Backend = Rodin::Context::HIP;
#elif defined(KOKKOS_ENABLE_SYCL)
using Backend = Rodin::Context::SYCL;
#else
using Backend = ::Kokkos::DefaultHostExecutionSpace;
#endif

// A global using directive on Rodin would make Kokkos ambiguous in the Kokkos headers.
using DeviceContext = Rodin::Context::Kokkos<Rodin::Context::Local, Backend>;
using Ventricle = Rodin::Heart::CCMLC2014T<>;

namespace
{
  using Real = Rodin::Real;
  using Exec = ::Kokkos::DefaultExecutionSpace;
  using Memory = Exec::memory_space;
  using RealView = ::Kokkos::View<Real*, Memory>;
  using IntView = ::Kokkos::View<int*, Memory>;

  /// @brief Fluid model.
  enum class Fluid
  {
    Newtonian,
    CarreauYasuda,
    Viscoelastic,
    Thixotropic
  };

  /// @brief Run parameters, set by key=value arguments.
  struct Parameters
  {
      Fluid fluid = Fluid::Thixotropic;
      std::string fluidName = "TVE";
      bool residual = true; ///< stab=asgs
      int order = 2;
      Real scale = 1e-3;
      Real period = 0.85;
      size_t cycles = 2;
      size_t steps = 850;
      Real endTime = -1;
      Real rho = 1060;
      Real mu = 0.0049;
      Real inletPressureMean = 1200;
      Real inletPressureAmplitude = 200;
      Real rampCycles = 0.25;
      Real inletImpedance = 1000;
      bool ventricle = true;
      Real outletPressure = 0;
      bool developedInlet = true;
      Real inletSize = 1.5;
      Real initialSize = -1;
      Real devss = 1;
      Real implicit = 2;
      Real ptt = 0;
      Real etaPlasma = 1.2e-3;
      Real lambdaH = 0.005;
      std::string output = "AtriumThrombosis";
      std::string restart;
      size_t checkpointEvery = 0; ///< Steps between checkpoints; 0: one cycle.
      size_t outputEvery = 17;
      Real tolerance = 1e-8;
      size_t maxIterations = 5000;
      size_t preconditionerLag = 1;
      bool tracers = false;
      std::array<Real, 4> region{0, 0, 0, -1}; ///< Centre and radius, mesh units.
      Real ageThreshold = -1;                  ///< -1: three periods.

      // Coagulation. See SPECIES in the file header.
      bool species = true;
      Real speciesTime = 600;   ///< Seconds of blood after the flow stage.
      Real speciesStep = 0.1;   ///< dt of the species (s).
      size_t replayEvery = 10;  ///< Flow steps between two stored snapshots.
      size_t speciesEvery = 100;///< Species steps between two rows of the CSV.
      Real xaFlux = 4.0e-13;    ///< j_X (mol m^-2 s^-1), Kastrup 2006.
      Real thresholdRelative = 0.5;   ///< tau_a = this x mean TAWSS off the region.
      Real widthRelative = 0.25;
      Real threshold = -1;      ///< tau_a (Pa); < 0: from thresholdRelative.
      Real width = -1;          ///< w_a (Pa).
      bool diffusion = false;
      std::array<Real, 5> seed{0, 0, 0, -1, 0}; ///< Centre, radius, thrombin.
      // Kinetics; the defaults are those of Chemistry (LeftAtrium2DPTAGX).
      Real thrombomodulin = 1e-5;   ///< k_TM (m/s)
      Real xaRate = 10.0;           ///< kappa (1/s)
      Real xaFloor = 0.1;           ///< eps
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s)
      Real amplification = 0.035;   ///< k_a (1/s)
      Real amplificationHalf = 1e-5;///< K_A (mol/m^3)
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real prothrombin0 = 1.4e-3;   ///< P_0 (mol/m^3)
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0
      Real diffusivity = 4.6e-11;   ///< D_P (m^2/s)
      // Version 2.1 of the formulation; see Chemistry.
      bool v21 = false;             ///< chi(T_w), phi_APC, free enzyme, D_X.
      Real thrombomodulinHalf = 1e-5; ///< K_TM (mol/m^3)
      Real thrombomodulinFloor = 1;   ///< beta of eq. (20); 1 is version 2.1
      Real xaShare = -1;            ///< f of the iso-dynamic axis; < 0 off
      bool proteinC = true;         ///< phi_APC on
      Real diffusivityXa = -1;      ///< D_X (m^2/s); < 0 takes D_P
      Real occupancyIIa = 0;        ///< c_IIa/Ki_IIa
      Real occupancyXa = 0;         ///< c_Xa/Ki_Xa
      Real heparinIIa = 0;          ///< alpha_H^IIa
      Real heparinXa = 0;           ///< alpha_H^Xa
      Real warfarin = 0;            ///< w
      // Residence time. See "Residence time" in the file header.
      Real residenceHalf = -1;      ///< K_tau (s); <= 0 leaves E untouched.
      Real residenceMax = 600;      ///< Ceiling of tau_R (s).
      Real residenceSpin = 20000;   ///< Most seconds of blood of the tau_R spin-up.
      Real residenceTol = 1e-3;     ///< Drift rate d<tau_R>/dt that ends it.
      bool residenceFreeze = true;  ///< Hold tau_R fixed through the chemistry.
      bool residence = false;       ///< Transport tau_R (implied by K_tau > 0).
      // Wall. See "The wall" and "The film" in the file header.
      bool film = true;             ///< Wall film; 0: the lumped layer of before.
      Real filmLength = 5e-3;       ///< xi of the Leveque thickness (m).
      bool hill = true;             ///< E by Hill; 0: the sigmoid of before.
      Real hillExponent = 3;        ///< n of Hill.
      bool median = true;           ///< tau_a from the median; 0: from the mean.
  };

  /**
   * @brief Constants of PTAGX-c and its reaction step, usable in device
   *        kernels. The values are those of LeftAtrium2DPTAGX.
   */
  struct Chemistry
  {
      Real prothrombin0 = 1.4e-3;   ///< P_0 (mol/m^3)
      Real antithrombin0 = 2.8e-3;  ///< A_0
      Real fibrinogen0 = 7.35e-3;   ///< G_0 (2.5 g/L; 4 g/L = 11.76e-3)
      Real prothrombinRef = 1.4e-3; ///< P_ref
      Real amplification = 0.035;   ///< k_a (1/s), fitted on Thrombodynamics
      Real amplificationHalf = 1e-5;///< K_T (mol/m^3) = 10 nM; K_A of version 1
      Real inhibition = 7.1;        ///< k_on (m^3 mol^-1 s^-1)
      Real conversion = 42.0;       ///< k_F (1/s)
      Real conversionHalf = 3.6e-3; ///< K_G (mol/m^3)
      Real xaRate = 10.0;           ///< kappa (1/s), assembled prothrombinase
      Real xaFloor = 0.1;           ///< eps of theta_X, fitted on the thrombogram
      Real xaDecay = 1e-2;          ///< k_dX (1/s)
      Real xiRate = 0.0;            ///< k_XI (1/s) of the lumped FXI loop
      Real diffusivity = 4.6e-11;   ///< D_P (m^2/s)
      Real burst = 1e-4;            ///< 100 nM: "it has ignited"

      // ---- Version 2.1 of the formulation. --------------------------------
      // Every member below is inert at its default, and with @p v21 false the
      // reaction step reproduces version 1 bit for bit: the factors that carry
      // the new physics are exactly 1 or exactly 0 there, and multiplying or
      // dividing by exactly 1 is exact in IEEE 754. test_chem checks it.

      /// @brief Thrombomodulin as the saturable reversible partition chi(T_w)
      ///        of eq. (20) instead of the linear sink R_TM of version 1, the
      ///        activated protein C brake of eq. (21), the free-enzyme
      ///        pharmacology of eqs. (13)-(15) and D_X on the Xa.
      bool v21 = false;
      Real thrombinOccupancy = 0.0;   ///< c_IIa/Ki_IIa (dabigatran).
      Real xaOccupancy = 0.0;         ///< c_Xa/Ki_Xa (apixaban, rivaroxaban).
      Real heparinIIa = 0.0;          ///< alpha_H^IIa, multiplies k_on.
      Real heparinXa = 0.0;           ///< alpha_H^Xa, multiplies k_dX.
      Real warfarin = 0.0;            ///< w in [0, 1).
      Real thrombomodulinHalf = 1e-5; ///< K_TM (mol/m^3): governs chi and phi_APC.
      Real thrombomodulinFloor = 1.0; ///< beta of eq. (20); 1 is version 2.1.
      bool proteinC = true;           ///< phi_APC; false freezes phi_APC = 1.
      Real diffusivityXa = -1.0;      ///< D_X (m^2/s); < 0 takes D_P.

      /// @return D_X: the diffusivity of the Xa, in the reach of eq. (19) and
      ///         in the film exchange. Exactly D_P when it is not given, so
      ///         that the expression is unchanged in version 1.
      KOKKOS_INLINE_FUNCTION Real xaDiffusivity() const
      {
        return diffusivityXa > 0 ? diffusivityXa : diffusivity;
      }

      /**
       * @brief f_TM(E) = 1 - beta E of eq. (20): how much thrombomodulin the
       *        surface still carries. A fibrillating endocardium downregulates
       *        it but does not shed it, so beta < 1 leaves 1 - beta of basal
       *        protection even where E = 1.
       * @details beta = 1 gives the 1 - E of version 2.1, which is what a
       *        surface with no endothelium at all would have, and is why the
       *        appendage used to behave like bare acrylic: with E saturated at
       *        1 over the whole pouch, chi and phi_APC both vanished there and
       *        the two wall modules could only act in the thin band where E
       *        was intermediate. The floor is what makes them act where the
       *        dose is.
       */
      KOKKOS_INLINE_FUNCTION Real available(Real E) const
      {
        const Real f = 1 - thrombomodulinFloor * E;
        return f > 0 ? f : Real(0);
      }

      /**
       * @brief chi(T_w) of eq. (21): the fraction of the wall thrombin whose
       *        exosite I thrombomodulin has taken, so that it no longer
       *        recognises fibrinogen or FV/FVIII. It is a partition, not a
       *        sink: the mass stays, only the activity goes, which is what
       *        makes the closure A = A_0 - P_0 + P + T exact in the film.
       * @param E Activation of the vertex. @param Tw Wall thrombin.
       * @return chi in (0, f_TM]; zero off the wall and zero in version 1.
       */
      KOKKOS_INLINE_FUNCTION Real sequestered(Real E, Real Tw) const
      {
        if (!v21)
          return 0;
        const Real T = Tw > 0 ? Tw : Real(0);
        return available(E) * thrombomodulinHalf / (thrombomodulinHalf + T);
      }

      /**
       * @brief phi_APC(T_w) of eq. (22). Activated protein C is made only
       *        through the thrombin-thrombomodulin complex, so the brake is
       *        tied to the same K_TM and saturates with it, at
       *        1/(1 + (1 - w) f_TM).
       * @return One off the wall, in version 1, and with proteinC false.
       */
      KOKKOS_INLINE_FUNCTION Real proteinCBrake(Real E, Real Tw) const
      {
        if (!v21 || !proteinC)
          return 1;
        const Real T = Tw > 0 ? Tw : Real(0);
        return 1 / (1 + (1 - warfarin) * available(E) * T / (thrombomodulinHalf + T));
      }

      /// @return Threshold of the bistable volume loop, T_th (mol/m^3), or a
      ///         negative number when the loop is subcritical (no ignition).
      Real ignitionThreshold() const
      {
        const Real lambda = inhibition * antithrombin0;
        if (amplification <= lambda)
          return -1;
        return lambda * amplificationHalf / (amplification - lambda);
      }

      /**
       * @brief One reaction step at a vertex, modified Patankar-Euler: positive
       *        for any dt, and exactly conservative for G + F.
       * @param c Concentrations P, T, G, X on input, updated on output.
       * @param fibrin Fibrin, updated. @param dt Time step.
       * @param source s_X of the layer (mol m^-3 s^-1).
       * @param sink (k_TM/delta) q of the layer (1/s). Version 1 only: in
       *        version 2.1 thrombomodulin is @p chi and this is zero.
       * @param chi Fraction of T sequestered by thrombomodulin, eq. (20).
       * @param phiAPC Protein C brake on k_a, theta_X and k_XI, eq. (22).
       * @param xaDone c[3] is already the Xa of the end of the step (the film
       *        solves it together with its exchange).
       */
      KOKKOS_INLINE_FUNCTION void react(
        Real c[4], Real& fibrin, Real dt, Real source, Real sink,
        Real chi = 0, Real phiAPC = 1, bool xaDone = false) const
      {
        const Real P = c[0] > 0 ? c[0] : Real(0);
        const Real T = c[1] > 0 ? c[1] : Real(0);
        const Real G = c[2] > 0 ? c[2] : Real(0);
        const Real X = c[3] > 0 ? c[3] : Real(0);
        const Real F = fibrin > 0 ? fibrin : Real(0);
        // A by the closure; >= A_0 - P_0 >= 0.
        const Real A0 = antithrombin0 - prothrombin0 + P + T;
        const Real A = A0 > 0 ? A0 : Real(0);
        // Free enzyme, eqs. (13)-(15). T_d is what antithrombin still sees;
        // T_libre is what the procoagulant reactions see.
        const Real Td = T / (1 + thrombinOccupancy);
        const Real Tf = (1 - chi) * Td;
        const Real decayX = xaDecay * (1 + heparinXa);
        const Real kxi = xiRate * phiAPC * (1 - warfarin);
        // Xa: the layer emits, the plasma inhibits, the FXI loop feeds back.
        const Real Xn = xaDone ? X : (X + dt * (source + kxi * Tf)) / (1 + dt * decayX);
        const Real Xf = Xn / (1 + xaOccupancy);
        // Prothrombin: the two routes, with the Va cofactor on the Xa route.
        const Real thetaX = (xaFloor + (1 - xaFloor) * Tf / (amplificationHalf + Tf)) * phiAPC;
        const Real rate =
          amplification * phiAPC * Tf * Tf / ((amplificationHalf + Tf) * prothrombinRef) +
          xaRate * Xf * thetaX / prothrombinRef;
        const Real Pn = P / (1 + dt * rate);
        const Real dP = P - Pn;
        // Antithrombin attacks the free active site: the quadratic of
        // k_on (1 + alpha_H) A T_d solved exactly.
        const Real a = dt * inhibition * (1 + heparinIIa) / (1 + thrombinOccupancy);
        const Real b = 1 + a * (A + T + dP);
        const Real q = a * A * (T + dP);
        const Real disc = b * b - 4 * a * q;
        const Real dI = 2 * q / (b + ::Kokkos::sqrt(disc > 0 ? disc : Real(0)));
        Real Tn = T + dP - dI;
        // Thrombomodulin of version 1: a sink on T alone. Zero in v2.1.
        if (sink > 0)
          Tn /= (1 + dt * sink);
        // Fibrin is cleaved by the free thrombin, eq. (12).
        const Real Tnf = (1 - chi) * Tn / (1 + thrombinOccupancy);
        const Real Gn = G / (1 + dt * conversion * Tnf / (conversionHalf + G));
        c[0] = Pn;
        c[1] = Tn > 0 ? Tn : Real(0);
        c[2] = Gn;
        c[3] = Xn;
        fibrin = F + (G - Gn);
      }

      /**
       * @brief One step of the wall film at a vertex of the wall, eq. (23),
       *          delta dc_w/dt = J + delta R(c_w) - (2 D_c/delta)(c_w - c_int),
       *        with version 1 keeping its - k_TM (1 - E) T_w.
       *        The exchange first, implicit in c_w against c_int (the fluid
       *        is lagged), then the reaction step of the volume with the dose
       *        j_X E/delta. What the exchange takes from the film is exactly
       *        what @p out gives to the fluid.
       * @param f P, T, G, X and F of the film, updated.
       * @param cInt P, T, G, X of the fluid off the wall (volume mean).
       * @param delta Thickness of the film (m). @param E Activation.
       * @param flux j_X. @param tm k_TM (version 1 only).
       * @param out Moles per unit area of the wall that went into the fluid,
       *        for P, T, G, X (negative: taken from it).
       */
      KOKKOS_INLINE_FUNCTION void film(Real f[5], const Real cInt[4], Real dt,
        Real delta, Real E, Real flux, Real tm, Real out[4]) const
      {
        const Real r = 2 * diffusivity * dt / (delta * delta);
        const Real rX = 2 * xaDiffusivity() * dt / (delta * delta);
        Real c[4];
        for (int k = 0; k < 3; ++k)
        {
          c[k] = (f[k] + r * cInt[k]) / (1 + r);
          out[k] = delta * (f[k] - c[k]);
        }
        // Xa is linear: its dose, decay and exchange in one implicit step, so
        // that the steady film does not depend on dt. It carries D_X.
        const Real T = f[1] > 0 ? f[1] : Real(0);
        const Real X = f[3] > 0 ? f[3] : Real(0);
        // Thrombomodulin and protein C are read from the wall thrombin at the
        // start of the step, so that the film stays a single implicit solve.
        const Real chi = sequestered(E, T);
        const Real phi = proteinCBrake(E, T);
        const Real kxi = xiRate * phi * (1 - warfarin);
        const Real Tf = (1 - chi) * T / (1 + thrombinOccupancy);
        c[3] = (X + rX * cInt[3] + dt * (flux * E / delta + kxi * Tf)) /
          (1 + rX + dt * xaDecay * (1 + heparinXa));
        out[3] = delta * rX * (c[3] - cInt[3]);
        Real F = f[4];
        react(c, F, dt, 0, v21 ? Real(0) : tm * (1 - E) / delta, chi, phi, true);
        for (int k = 0; k < 4; ++k)
          f[k] = c[k];
        f[4] = F;
      }
  };

  /**
   * @brief Constants and material functions of the fluids, usable in device
   *        kernels. Carreau-Yasuda of Atrium/Fluid; Owens as in
   *        examples/Heart/Atrium/Viscoelastic (Config::Owens).
   */
  struct Rheology
  {
      Real etaZero = 0.0720;
      Real etaInf = 0.0049;
      Real cyLambda = 6.1529;
      Real cyN = 0.2081;
      Real cyA = 1.4173;
      Real lambdaH = 0.005;
      Real etaPlasma = 1.2e-3;
      Real a0 = 1.0;
      Real aCrit = 2.0;
      Real gdCrit = 5.78;
      Real gdMax = 900.0;
      Real bPeak = 0;      ///< Floor of b above gdPeak, where b(gd) peaks.
      Real gdPeak = 1e300;
      Real etaPolymer = 0; ///< eta_inf - eta_plasma
      Real modulus = 0;    ///< G = etaPolymer/lambdaH

    /// @param gd Shear rate. @return Carreau-Yasuda viscosity.
      KOKKOS_INLINE_FUNCTION Real viscosity(Real gd) const
      {
        return etaInf +
          (etaZero - etaInf) *
          ::Kokkos::pow(1 + ::Kokkos::pow(cyLambda * gd, cyA), (cyN - 1) / cyA);
      }

    /// @param gd Shear rate. @return Aggregation rate a N0 (1/s).
      KOKKOS_INLINE_FUNCTION Real aggregation(Real gd) const
      {
        if (gd <= gdCrit)
        {
          const Real s = gd / gdCrit;
          return a0 + (aCrit - a0) * s * s * (3 - 2 * s);
        }
        if (gd <= gdMax)
        {
          const Real s = (gd - gdCrit) / (gdMax - gdCrit);
          return aCrit * (1 - s * s * (3 - 2 * s));
        }
        return 0;
      }

    /// @param gd Shear rate. @return Steady aggregate size n_st.
      KOKKOS_INLINE_FUNCTION Real steadySize(Real gd) const
      {
        Real r = (viscosity(gd) - etaPlasma) / etaPolymer;
        if (r < 1)
          r = 1;
        return r * (1 + 1.5 * aggregation(gd) * lambdaH);
      }

    /// @param gd Shear rate. @return Fragmentation rate b, without its floor.
      KOKKOS_INLINE_FUNCTION Real fragmentationRaw(Real gd) const
      {
        const Real a = aggregation(gd);
        const Real n = steadySize(gd);
        return (a > 0 && n > 1) ? a / (n * (n - 1)) : Real(0);
      }

    /// @param gd Shear rate. @return Fragmentation rate b (1/s).
      KOKKOS_INLINE_FUNCTION Real fragmentation(Real gd) const
      {
        const Real b = fragmentationRaw(gd);
        return (gd >= gdPeak && b < bPeak) ? bPeak : b;
      }

    /// @param n Aggregate size. @param gd Shear rate. @return Relaxation time.
      KOKKOS_INLINE_FUNCTION Real relaxation(Real n, Real gd) const
      {
        if (n < 1)
          n = 1;
        const Real gn = 0.5 * fragmentation(gd) * n * (n - 1) + aggregation(gd);
        return n * lambdaH / (1 + gn * lambdaH);
      }

    /// @param gd Shear rate. @return Relaxation time at n = n_st(gd).
      KOKKOS_INLINE_FUNCTION Real steadyRelaxation(Real gd) const
      {
        Real e = viscosity(gd) - etaPlasma;
        if (e < 1e-12 * etaPolymer)
          e = 1e-12 * etaPolymer;
        return e / modulus;
      }
  };

  /// @brief Three by three matrix of a device kernel.
  struct Tensor
  {
      Real a[3][3];
  };

  /// @return Identity.
  KOKKOS_INLINE_FUNCTION Tensor identity()
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = i == j ? Real(1) : Real(0);
    }
    return r;
  }

  /// @param x Left factor. @param y Right factor. @return x y.
  KOKKOS_INLINE_FUNCTION Tensor multiply(const Tensor& x, const Tensor& y)
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = x.a[i][0] * y.a[0][j] + x.a[i][1] * y.a[1][j] + x.a[i][2] * y.a[2][j];
    }
    return r;
  }

  /// @param x Left factor. @param y Right factor. @return x y^T.
  KOKKOS_INLINE_FUNCTION Tensor multiplyTranspose(const Tensor& x, const Tensor& y)
  {
    Tensor r;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        r.a[i][j] = x.a[i][0] * y.a[j][0] + x.a[i][1] * y.a[j][1] + x.a[i][2] * y.a[j][2];
    }
    return r;
  }

  /// @param m Matrix of norm below one. @return exp(m), Taylor series of order 10.
  KOKKOS_INLINE_FUNCTION Tensor exponential(const Tensor& m)
  {
    Tensor p = identity();
    for (int k = 10; k >= 1; --k)
    {
      const Tensor mp = multiply(m, p);
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
          p.a[i][j] = (i == j ? Real(1) : Real(0)) + mp.a[i][j] / k;
      }
    }
    return p;
  }

  /**
   * @brief Eigenvalues and eigenvectors of a symmetric matrix, cyclic Jacobi.
   * @param[in] s Symmetric matrix.
   * @param[out] w Eigenvalues.
   * @param[out] r Eigenvectors by column: s = r diag(w) r^T.
   */
  KOKKOS_INLINE_FUNCTION void eigen(const Tensor& s, Real w[3], Tensor& r)
  {
    Tensor a = s;
    r = identity();
    for (int sweep = 0; sweep < 16; ++sweep)
    {
      const Real off =
        a.a[0][1] * a.a[0][1] + a.a[0][2] * a.a[0][2] + a.a[1][2] * a.a[1][2];
      const Real diag =
        a.a[0][0] * a.a[0][0] + a.a[1][1] * a.a[1][1] + a.a[2][2] * a.a[2][2];
      if (off <= 1e-30 * diag || off < 1e-290)
        break;
      for (int p = 0; p < 2; ++p)
      {
        for (int q = p + 1; q < 3; ++q)
        {
          const Real apq = a.a[p][q];
          if (::Kokkos::fabs(apq) < 1e-300)
            continue;
          const Real theta = (a.a[q][q] - a.a[p][p]) / (2 * apq);
          const Real t = (theta >= 0 ? Real(1) : Real(-1)) /
            (::Kokkos::fabs(theta) + ::Kokkos::sqrt(theta * theta + 1));
          const Real c = 1 / ::Kokkos::sqrt(t * t + 1);
          const Real sn = t * c;
          for (int k = 0; k < 3; ++k)
          {
            const Real akp = a.a[k][p], akq = a.a[k][q];
            a.a[k][p] = c * akp - sn * akq;
            a.a[k][q] = sn * akp + c * akq;
          }
          for (int k = 0; k < 3; ++k)
          {
            const Real apk = a.a[p][k], aqk = a.a[q][k];
            a.a[p][k] = c * apk - sn * aqk;
            a.a[q][k] = sn * apk + c * aqk;
          }
          for (int k = 0; k < 3; ++k)
          {
            const Real rkp = r.a[k][p], rkq = r.a[k][q];
            r.a[k][p] = c * rkp - sn * rkq;
            r.a[k][q] = sn * rkp + c * rkq;
          }
        }
      }
    }
    for (int k = 0; k < 3; ++k)
      w[k] = a.a[k][k];
  }

  /// @param w Eigenvalues. @param r Eigenvectors by column. @return r diag(w) r^T.
  KOKKOS_INLINE_FUNCTION Tensor spectral(const Real w[3], const Tensor& r)
  {
    Tensor s;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        s.a[i][j] = r.a[i][0] * w[0] * r.a[j][0] + r.a[i][1] * w[1] * r.a[j][1] +
          r.a[i][2] * w[2] * r.a[j][2];
      }
    }
    return s;
  }

  /// @param psi Components xx, yy, zz, xy, xz, yz. @param largest Largest
  /// eigenvalue of exp(psi). @return exp(psi).
  KOKKOS_INLINE_FUNCTION Tensor conformation(const Real psi[6], Real& largest)
  {
    Tensor s;
    s.a[0][0] = psi[0];
    s.a[1][1] = psi[1];
    s.a[2][2] = psi[2];
    s.a[0][1] = s.a[1][0] = psi[3];
    s.a[0][2] = s.a[2][0] = psi[4];
    s.a[1][2] = s.a[2][1] = psi[5];
    Real w[3];
    Tensor r;
    eigen(s, w, r);
    for (int k = 0; k < 3; ++k)
      w[k] = ::Kokkos::exp(w[k]);
    largest = w[0] > w[1] ? (w[0] > w[2] ? w[0] : w[2]) : (w[1] > w[2] ? w[1] : w[2]);
    return spectral(w, r);
  }

  /// @param psi Components xx, yy, zz, xy, xz, yz. @return exp(psi).
  KOKKOS_INLINE_FUNCTION Tensor conformation(const Real psi[6])
  {
    Real largest;
    return conformation(psi, largest);
  }

  /**
   * @brief Advances psi = log c over dt by the exact solution of
   *        dc/dt = L c + c L^T - (c - I)/lambda with L and lambda frozen.
   *
   * With P = exp(L h/2), E = P P and d = exp(-h/(2 lambda)), a substep h is
   *   c <- d^2 E c E^T + h/(6 lambda) (I + 4 d P P^T + d^2 E E^T),
   * Simpson's rule for the source. dt is cut so that |L| h and h/lambda stay
   * below 1/2.
   *
   * @param[in,out] psi Components xx, yy, zz, xy, xz, yz.
   * @param[in] L Velocity gradient, L_ij = d u_i/d x_j.
   * @param[in] lambda Relaxation time.
   * @param[in] dt Time step.
   * @param[in] epsilon Linear PTT factor: lambda/(1 + epsilon (tr c - 3)) with
   *            the trace at the start of the step; 0 for Hookean dumbbells.
   */
  KOKKOS_INLINE_FUNCTION void advance(
    Real psi[6], const Tensor& L, Real lambda, Real dt, Real epsilon)
  {
    Tensor c = conformation(psi);
    const Real stretch = c.a[0][0] + c.a[1][1] + c.a[2][2] - 3;
    if (epsilon > 0 && stretch > 0)
      lambda /= 1 + epsilon * stretch;
    Real norm = 0;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        norm += L.a[i][j] * L.a[i][j];
    }
    norm = ::Kokkos::sqrt(norm);
    const Real load = 2 * dt * (norm > 1 / lambda ? norm : 1 / lambda);
    const int substeps = load < 1 ? 1 : (load > 64 ? 64 : static_cast<int>(load) + 1);
    const Real h = dt / substeps;
    Tensor half;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        half.a[i][j] = 0.5 * h * L.a[i][j];
    }
    const Tensor P = exponential(half);
    const Tensor E = multiply(P, P);
    const Tensor PPt = multiplyTranspose(P, P);
    const Tensor EEt = multiplyTranspose(E, E);
    const Real d1 = ::Kokkos::exp(-h / (2 * lambda));
    const Real d2 = d1 * d1;
    const Real weight = h / (6 * lambda);
    for (int s = 0; s < substeps; ++s)
    {
      const Tensor EcEt = multiplyTranspose(multiply(E, c), E);
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
        {
          c.a[i][j] = d2 * EcEt.a[i][j] +
            weight *
              ((i == j ? Real(1) : Real(0)) + 4 * d1 * PPt.a[i][j] + d2 * EEt.a[i][j]);
        }
      }
    }
    Tensor sym;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        sym.a[i][j] = 0.5 * (c.a[i][j] + c.a[j][i]);
    }
    Real w[3];
    Tensor r;
    eigen(sym, w, r);
    for (int k = 0; k < 3; ++k)
      w[k] = ::Kokkos::log(w[k] > 1e-300 ? w[k] : Real(1e-300));
    const Tensor l = spectral(w, r);
    psi[0] = l.a[0][0];
    psi[1] = l.a[1][1];
    psi[2] = l.a[2][2];
    psi[3] = l.a[0][1];
    psi[4] = l.a[0][2];
    psi[5] = l.a[1][2];
  }

  /**
   * @brief Vertex and cell data of the rheology, in device memory. Vector
   *        fields are stored as the P1 spaces of Rodin, component r of vertex
   *        i at i + r nodes.
   */
  struct Nodal
  {
      int nodes = 0;
      int cells = 0;
      IntView cellVertices;   ///< Four vertices per cell.
      IntView cellNeighbours; ///< Cell across the face opposite to each vertex;
                              ///< -1 beyond the wall, -2 beyond an opening.
      RealView coordinates;
      IntView nodeOffsets; ///< Cells of a vertex, compressed rows.
      IntView nodeCells;
      RealView volume;     ///< Lumped volume of a vertex.
      RealView wallNormal; ///< Unit normal at the vertices of the wall, zero elsewhere.
      RealView veinNormal; ///< Unit normal at the vertices of the veins, zero elsewhere.
      RealView cellGradient; ///< By cell, L_ij at 3 i + j and the volume at 9.
      RealView velocity; ///< Velocity read by recoverGradient() and advect().
      RealView gradient; ///< By vertex, L_ij at 3 i + j.
      RealView shearRate;
      RealView viscosity; ///< Implicit viscosity of the momentum equation.
      RealView increment; ///< eta_d, the part of it that acts on u^{n+1} - u^n.
      RealView relaxation;
      RealView size; ///< Aggregate size n.
      RealView psi; ///< Components xx, yy, zz, xy, xz, yz.
      RealView sizeAdvected; ///< n and psi at the feet of the characteristics.
      RealView psiAdvected;
      RealView sizePredicted; ///< n and psi predicted with the gradient of u^n.
      RealView psiPredicted;
      RealView sizeIn; ///< Values taken by a foot beyond an opening.
      RealView psiIn;
      RealView trace;
      RealView stress; ///< Frobenius norm of tau_p.
      RealView extra0, extra1, extra2; ///< Rows of the explicit stress E.
      RealView density; ///< Four diagnostic densities per vertex.
      RealView tracer; ///< Age, accumulation, maximum at i + k nodes.
      RealView tracerAdvected;
      RealView scalarStress; ///< tau_s.

      // Coagulation.
      RealView tawss;      ///< Time mean of |tau_w| at the vertices of the wall.
      RealView wallShear;  ///< Time mean of the shear rate there (1/s).
      RealView film;       ///< P, T, G, X, F of the wall film at i + k nodes.
      RealView filmDelta;  ///< delta_c of the film; 0 where there is none.
      RealView filmArea;   ///< Lumped area A_i of the wall vertex.
      RealView filmWeight; ///< W_i, the volume of its neighbours off the wall.
      RealView filmOut;    ///< Gift (4 n) and draw fraction (4 n) of each film.
      IntView filmOffsets; ///< Neighbours off the wall, compressed rows.
      IntView filmNeighbours;
      RealView activation; ///< E at the vertices of the wall, zero elsewhere.
      RealView residence;  ///< tau_R (s) at every vertex; 0 where not solved.
      RealView residenceAdvected;
      RealView source;     ///< s_X/j_X of the layer (1/m), by vertex.
      RealView sink;       ///< (k_TM/delta) q of the layer, per k_TM (1/m).
      RealView species;    ///< P, T, G, X at i + k nodes.
      RealView speciesAdvected;
      RealView fibrin;
      IntView region;      ///< 1 in the region of the appendage.
      IntView interior;    ///< 1 off the wall.
  };

  /// @brief Volume integrals and maxima of the vertex fields.
  struct Diagnostics
  {
      Real solventDissipation = 0;
      Real polymerPower = 0;
      Real elasticEnergy = 0;
      Real meanSize = 0;
      Real maxWeissenberg = 0;
      Real maxTrace = 0;
  };

  /// @brief Uploads host values. @return Device copy.
  template <class T>
  ::Kokkos::View<T*, Memory> upload(const std::string& name, const T* data, size_t n)
  {
    ::Kokkos::View<T*, Memory> device(
      ::Kokkos::view_alloc(name, ::Kokkos::WithoutInitializing), n);
    ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      data, n);
    ::Kokkos::deep_copy(device, host);
    return device;
  }

  /// @brief Copies host values to a device view of the same size.
  void toDevice(const Real* data, const RealView& device)
  {
    ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      data, device.extent(0));
    ::Kokkos::deep_copy(device, host);
  }

  /// @brief Copies a device view to the host. @return Host copy.
  Rodin::Math::Vector<Real> toHost(const RealView& device)
  {
    Rodin::Math::Vector<Real> res(device.extent(0));
    ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      res.data(), res.size());
    ::Kokkos::deep_copy(host, device);
    return res;
  }

  /**
   * @brief Step 1: velocity gradient at the vertices, from Nodal::velocity.
   *
   * The volume-weighted mean of the cell gradients, made trace free; at the
   * vertices of the wall, (du/dn) n^T with du/dn tangent.
   *
   * @param d Vertex data; cellGradient, gradient and shearRate are written.
   */
  void recoverGradient(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto u = d.velocity;
    const auto cg = d.cellGradient;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::cellGradient", ::Kokkos::RangePolicy<Exec>(0, d.cells),
      KOKKOS_LAMBDA(const int c) {
        Real X[4][3], U[4][3];
        for (int a = 0; a < 4; ++a)
        {
          const int i = cv(4 * c + a);
          for (int k = 0; k < 3; ++k)
          {
            X[a][k] = x(i + k * nodes);
            U[a][k] = u(i + k * nodes);
          }
        }
        // Columns of J are the edges from vertex 0; rows of its inverse are
        // the gradients of the barycentric coordinates 1, 2, 3.
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int a = 1; a < 4; ++a)
            J[k][a - 1] = X[a][k] - X[0][k];
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        Real g[4][3];
        g[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
        g[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
        g[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
        g[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
        g[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
        g[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
        g[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
        g[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
        g[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
        for (int k = 0; k < 3; ++k)
          g[0][k] = -(g[1][k] + g[2][k] + g[3][k]);
        for (int i = 0; i < 3; ++i)
        {
          for (int j = 0; j < 3; ++j)
          {
            cg(10 * c + 3 * i + j) = U[0][i] * g[0][j] + U[1][i] * g[1][j] +
              U[2][i] * g[2][j] + U[3][i] * g[3][j];
          }
        }
        cg(10 * c + 9) = ::Kokkos::fabs(det) / 6;
      });
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto wallNormal = d.wallNormal;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::vertexGradient", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real L[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        Real weight = 0;
        for (int k = offsets(i); k < offsets(i + 1); ++k)
        {
          const int c = incident(k);
          const Real volume = cg(10 * c + 9);
          for (int m = 0; m < 9; ++m)
            L[m] += volume * cg(10 * c + m);
          weight += volume;
        }
        for (int m = 0; m < 9; ++m)
          L[m] /= weight;
        const Real n[3] = {
          wallNormal(i), wallNormal(i + nodes), wallNormal(i + 2 * nodes)};
        if (n[0] * n[0] + n[1] * n[1] + n[2] * n[2] > 0.5)
        {
          // No-slip wall: grad u = (du/dn) n^T with du/dn tangent to the wall.
          Real a[3];
          Real an = 0;
          for (int r = 0; r < 3; ++r)
          {
            a[r] = L[3 * r] * n[0] + L[3 * r + 1] * n[1] + L[3 * r + 2] * n[2];
            an += a[r] * n[r];
          }
          for (int r = 0; r < 3; ++r)
          {
            for (int c = 0; c < 3; ++c)
              L[3 * r + c] = (a[r] - an * n[r]) * n[c];
          }
        }
        else
        {
          // div u = 0.
          const Real third = (L[0] + L[4] + L[8]) / 3;
          L[0] -= third;
          L[4] -= third;
          L[8] -= third;
        }
        for (int m = 0; m < 9; ++m)
          gradient(9 * i + m) = L[m];
        Real s2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real e = 0.5 * (L[3 * a + b] + L[3 * b + a]);
            s2 += e * e;
          }
        }
        shearRate(i) = ::Kokkos::sqrt(2 * s2);
      });
  }

  /**
   * @brief Exact solution of dn/dt = -(b/2)(n - n_st)(n + n_st - 1) with b and
   *        n_st frozen: (n - n_st)/(n + n_st - 1) decays as
   *        exp(-(b/2)(2 n_st - 1) t).
   * @param n Aggregate size at the start, >= 1. @param nst Steady size, >= 1.
   * @param b Fragmentation rate. @param t Time. @return Aggregate size at t.
   */
  KOKKOS_INLINE_FUNCTION Real aggregateSize(Real n, Real nst, Real b, Real t)
  {
    const Real q =
      (n - nst) / (n + nst - 1) * ::Kokkos::exp(-0.5 * b * (2 * nst - 1) * t);
    return (nst + q * (nst - 1)) / (1 - q);
  }

  /**
   * @brief Aggregate size and psi of every vertex over dt from the advected
   *        state, with the velocity gradient of recoverGradient() frozen.
   * @param d Vertex data; psiAdvected and sizeAdvected are read, relaxation
   *        is written.
   * @param psiTo Receives psi. @param sizeTo Receives the aggregate size.
   * @param model Fluid constants.
   * @param thixotropic Whether n is transported (TVE) or n = n_st (VE).
   * @param dt Time step.
   * @param epsilon Linear PTT factor of advance().
   */
  void advanceStructure(const Nodal& d, const RealView& psiTo, const RealView& sizeTo,
    const Rheology& model, bool thixotropic, Real dt, Real epsilon)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto relaxation = d.relaxation;
    const auto psiFrom = d.psiAdvected;
    const auto sizeFrom = d.sizeAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advanceStructure", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real gd = shearRate(i);
        Real lambda;
        if (thixotropic)
        {
          const Real nst = model.steadySize(gd);
          const Real b = model.fragmentation(gd);
          const Real n0 = sizeFrom(i) < 1 ? Real(1) : sizeFrom(i);
          lambda = model.relaxation(aggregateSize(n0, nst, b, 0.5 * dt), gd);
          const Real n = aggregateSize(n0, nst, b, dt);
          sizeTo(i) = n < 1 ? Real(1) : n;
        }
        else
        {
          sizeTo(i) = model.steadySize(gd);
          lambda = model.steadyRelaxation(gd);
        }
        relaxation(i) = lambda;
        Tensor L;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            L.a[a][b] = gradient(9 * i + 3 * a + b);
        }
        Real s[6];
        for (int k = 0; k < 6; ++k)
          s[k] = psiFrom(i + k * nodes);
        advance(s, L, lambda, dt, epsilon);
        for (int k = 0; k < 6; ++k)
          psiTo(i + k * nodes) = s[k];
      });
  }

  /**
   * @brief Values taken by the characteristics that come from beyond an
   *        opening: developed blood on the veins.
   *
   * At a vertex of a vein with unit normal n, the shear of the axial velocity
   * across the section, S = n g^T with g = (I - n n^T) L^T n, has the shear
   * rate |g|, and for it the steady conformation of the model is
   * c = I + lambda (S + S^T) + 2 lambda^2 S S^T, with lambda and the aggregate
   * size n_st at that shear rate. Relaxed blood entering at the ring where a
   * vein meets the wall is sheared at once by the wall, a stress that blood
   * coming from a vein has built over centimetres. At the other vertices the
   * values are the current ones, so that a backflow on the mitral plane
   * carries the psi found there (as the CPU driver does).
   *
   * @param d Vertex data, with the gradient of recoverGradient(); psiIn and
   *        sizeIn are written.
   * @param model Fluid constants.
   * @param thixotropic Whether lambda is that of n_st (TVE) or of eta_CY (VE).
   * @param developed Whether the veins carry developed blood; otherwise
   *        psi = 0 and the aggregate size @p relaxedSize.
   * @param relaxedSize Aggregate size on the veins without @p developed.
   */
  void inflowValues(const Nodal& d, const Rheology& model, bool thixotropic,
    bool developed, Real relaxedSize)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto normal = d.veinNormal;
    const auto psi = d.psi;
    const auto size = d.size;
    const auto psiIn = d.psiIn;
    const auto sizeIn = d.sizeIn;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::inflowValues", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real n[3] = {normal(i), normal(i + nodes), normal(i + 2 * nodes)};
        if (n[0] * n[0] + n[1] * n[1] + n[2] * n[2] < 0.5)
        {
          for (int k = 0; k < 6; ++k)
            psiIn(i + k * nodes) = psi(i + k * nodes);
          sizeIn(i) = size(i);
          return;
        }
        if (!developed)
        {
          for (int k = 0; k < 6; ++k)
            psiIn(i + k * nodes) = 0;
          sizeIn(i) = thixotropic ? relaxedSize : size(i);
          return;
        }
        Real q[3], qn = 0;
        for (int j = 0; j < 3; ++j)
        {
          q[j] = n[0] * gradient(9 * i + j) + n[1] * gradient(9 * i + 3 + j) +
            n[2] * gradient(9 * i + 6 + j);
          qn += q[j] * n[j];
        }
        Real g[3], gd2 = 0;
        for (int j = 0; j < 3; ++j)
        {
          g[j] = q[j] - qn * n[j];
          gd2 += g[j] * g[j];
        }
        const Real gd = ::Kokkos::sqrt(gd2);
        const Real nst = model.steadySize(gd);
        const Real lambda =
          thixotropic ? model.relaxation(nst, gd) : model.steadyRelaxation(gd);
        Tensor c;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            c.a[a][b] = (a == b ? Real(1) : Real(0)) +
              lambda * (n[a] * g[b] + g[a] * n[b]) +
              2 * lambda * lambda * gd2 * n[a] * n[b];
          }
        }
        Real w[3];
        Tensor r;
        eigen(c, w, r);
        for (int k = 0; k < 3; ++k)
          w[k] = ::Kokkos::log(w[k] > 1e-300 ? w[k] : Real(1e-300));
        const Tensor l = spectral(w, r);
        psiIn(i) = l.a[0][0];
        psiIn(i + nodes) = l.a[1][1];
        psiIn(i + 2 * nodes) = l.a[2][2];
        psiIn(i + 3 * nodes) = l.a[0][1];
        psiIn(i + 4 * nodes) = l.a[0][2];
        psiIn(i + 5 * nodes) = l.a[1][2];
        sizeIn(i) = thixotropic ? nst : size(i);
      });
  }

  /**
   * @brief Locates the foot X of a characteristic by walking from the cell c
   *        across the face of the most negative barycentric coordinate. When
   *        the walk meets the boundary the foot is brought back to that face.
   * @param[in,out] c Starting cell; the cell of the foot.
   * @param[out] b Barycentric coordinates of the foot in c.
   * @return Whether the walk left through an opening.
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION bool locateFoot(const Real X[3], int& c, Real b[4],
    const Ints& cv, const Ints& neighbours, const Reals& x, int nodes)
  {
    bool opening = false;
    for (int walk = 0; walk < 512; ++walk)
    {
      // Barycentric coordinates of X in the cell c.
      Real P[4][3];
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = x(cv(4 * c + a) + k * nodes);
      }
      Real J[3][3], r[3];
      for (int k = 0; k < 3; ++k)
      {
        for (int a = 1; a < 4; ++a)
          J[k][a - 1] = P[a][k] - P[0][k];
        r[k] = X[k] - P[0][k];
      }
      const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
        J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
        J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
      b[1] = (r[0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
               J[0][1] * (r[1] * J[2][2] - J[1][2] * r[2]) +
               J[0][2] * (r[1] * J[2][1] - J[1][1] * r[2])) /
        det;
      b[2] = (J[0][0] * (r[1] * J[2][2] - J[1][2] * r[2]) -
               r[0] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
               J[0][2] * (J[1][0] * r[2] - r[1] * J[2][0])) /
        det;
      b[3] = (J[0][0] * (J[1][1] * r[2] - r[1] * J[2][1]) -
               J[0][1] * (J[1][0] * r[2] - r[1] * J[2][0]) +
               r[0] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) /
        det;
      b[0] = 1 - b[1] - b[2] - b[3];
      int out = 0;
      for (int a = 1; a < 4; ++a)
      {
        if (b[a] < b[out])
          out = a;
      }
      if (b[out] >= -1e-12)
        break;
      const int next = neighbours(4 * c + out);
      if (next >= 0 && walk < 511)
      {
        c = next;
        continue;
      }
      // Beyond the boundary (or a walk that does not end): back to the cell.
      opening = next == -2;
      Real sum = 0;
      for (int a = 0; a < 4; ++a)
      {
        if (b[a] < 0)
          b[a] = 0;
        sum += b[a];
      }
      for (int a = 0; a < 4; ++a)
        b[a] /= sum;
      break;
    }
    return opening;
  }

  /**
   * @brief Step 2: psi and n at the feet of the characteristics.
   *
   * For every vertex the foot X = x - dt u, u the velocity of Nodal::velocity
   * at the vertex, is located by walking from a cell of the vertex across the
   * face of the most negative barycentric coordinate. Inside the mesh the
   * values of the four vertices of the cell are interpolated; when the walk
   * meets the boundary the foot is brought back to that face, and the values
   * are those of the inflow (an opening) or the current ones (the wall).
   *
   * @param d Vertex data; psi, size, psiIn, sizeIn are read, psiAdvected and
   *        sizeAdvected are written.
   * @param dt Time step.
   */
  void advect(const Nodal& d, Real dt)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto u = d.velocity;
    const auto psi = d.psi;
    const auto size = d.size;
    const auto psiIn = d.psiIn;
    const auto sizeIn = d.sizeIn;
    const auto psiTo = d.psiAdvected;
    const auto sizeTo = d.sizeAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advect", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3], move2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real step = dt * u(i + k * nodes);
          X[k] = x(i + k * nodes) - step;
          move2 += step * step;
        }
        if (move2 == 0)
        {
          for (int k = 0; k < 6; ++k)
            psiTo(i + k * nodes) = psi(i + k * nodes);
          sizeTo(i) = size(i);
          return;
        }
        int c = incident(offsets(i));
        Real b[4];
        const bool opening = locateFoot(X, c, b, cv, neighbours, x, nodes);
        int v[4];
        for (int a = 0; a < 4; ++a)
          v[a] = cv(4 * c + a);
        for (int k = 0; k < 6; ++k)
        {
          Real value = 0;
          for (int a = 0; a < 4; ++a)
          {
            value += b[a] * (opening ? psiIn(v[a] + k * nodes) : psi(v[a] + k * nodes));
          }
          psiTo(i + k * nodes) = value;
        }
        Real value = 0;
        for (int a = 0; a < 4; ++a)
          value += b[a] * (opening ? sizeIn(v[a]) : size(v[a]));
        sizeTo(i) = value;
      });
  }

  /**
   * @brief Tracers at the feet of the characteristics, as advect(): zero for
   *        a foot beyond a vein, the current values beyond the mitral plane
   *        or the wall.
   * @param d Vertex data; tracer is read, tracerAdvected is written.
   * @param dt Time step.
   */
  void advectTracers(const Nodal& d, Real dt)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto u = d.velocity;
    const auto vein = d.veinNormal;
    const auto from = d.tracer;
    const auto to = d.tracerAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectTracers", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3], move2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real step = dt * u(i + k * nodes);
          X[k] = x(i + k * nodes) - step;
          move2 += step * step;
        }
        if (move2 == 0)
        {
          for (int k = 0; k < 3; ++k)
            to(i + k * nodes) = from(i + k * nodes);
          return;
        }
        int c = incident(offsets(i));
        Real b[4];
        const bool opening = locateFoot(X, c, b, cv, neighbours, x, nodes);
        Real value[3] = {0, 0, 0};
        for (int a = 0; a < 4; ++a)
        {
          const int v = cv(4 * c + a);
          const bool fromVein = opening &&
            vein(v) * vein(v) + vein(v + nodes) * vein(v + nodes) +
                vein(v + 2 * nodes) * vein(v + 2 * nodes) >=
              0.5;
          if (fromVein)
            continue;
          for (int k = 0; k < 3; ++k)
            value[k] += b[a] * from(v + k * nodes);
        }
        for (int k = 0; k < 3; ++k)
          to(i + k * nodes) = value[k];
      });
  }

  /**
   * @brief tau_s and the tracers at the end of the step, from the advected
   *        tracers, the vertex gradient of recoverGradient() and, for the
   *        elastic fluids, psi.
   * @param d Vertex data; tracer and scalarStress are written.
   * @param model Fluid constants.
   * @param fluid Fluid model.
   * @param mu Viscosity of the Newtonian fluid.
   * @param dt Time step.
   */
  void updateTracers(const Nodal& d, const Rheology& model, Fluid fluid, Real mu, Real dt,
    bool withTracers = true)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto viscosity = d.viscosity;
    const auto psi = d.psi;
    const auto from = d.tracerAdvected;
    const auto to = d.tracer;
    const auto scalar = d.scalarStress;
    const bool elastic = fluid == Fluid::Viscoelastic || fluid == Fluid::Thixotropic;
    const bool newtonian = fluid == Fluid::Newtonian;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::updateTracers", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real eta = elastic ? model.etaPlasma : (newtonian ? mu : viscosity(i));
        Real t[3][3];
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            t[a][b] = eta * (gradient(9 * i + 3 * a + b) + gradient(9 * i + 3 * b + a));
        }
        if (elastic)
        {
          Real s[6];
          for (int k = 0; k < 6; ++k)
            s[k] = psi(i + k * nodes);
          const Tensor c = conformation(s);
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              t[a][b] += model.modulus * (c.a[a][b] - (a == b ? Real(1) : Real(0)));
          }
        }
        const Real third = (t[0][0] + t[1][1] + t[2][2]) / 3;
        Real j2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real dev = t[a][b] - (a == b ? third : Real(0));
            j2 += dev * dev;
          }
        }
        const Real ts = ::Kokkos::sqrt(0.5 * j2);
        scalar(i) = ts;
        if (!withTracers)
          return;
        to(i) = from(i) + dt;
        to(i + nodes) = from(i + nodes) + dt * ts;
        to(i + 2 * nodes) = from(i + 2 * nodes) > ts ? from(i + 2 * nodes) : ts;
      });
  }

  /**
   * @brief Adds |tau_w| dt to the mean at the vertices of the wall. tau_s of
   *        updateTracers() is exactly |tau_w| there, because the gradient that
   *        recoverGradient() leaves on a no-slip wall is a simple shear.
   * @param d Vertex data; scalarStress is read, tawss is accumulated.
   * @param weight dt/period.
   */
  void accumulateTawss(const Nodal& d, Real weight)
  {
    const int nodes = d.nodes;
    const auto wall = d.wallNormal;
    const auto scalar = d.scalarStress;
    const auto tawss = d.tawss;
    const auto shear = d.shearRate;
    const auto wallShear = d.wallShear;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::tawss", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const bool onTheWall = wall(i) != 0 || wall(i + nodes) != 0 ||
          wall(i + 2 * nodes) != 0;
        if (onTheWall)
        {
          tawss(i) += weight * scalar(i);
          // The shear rate of the film (Leveque), not tau_w/eta: with an
          // elastic stress the two differ.
          wallShear(i) += weight * shear(i);
        }
      });
  }

  /**
   * @brief Species at the feet of the characteristics over @p dt, the stored
   *        cycle walked backwards in @p substeps sub-steps of one snapshot
   *        each, with ONE interpolation at the foot.
   *
   * The trajectory is integrated with the velocity of the snapshots, so a step
   * of 0.1 s still follows the E wave; the interpolation that smears the field
   * happens once per step and not once per sub-step.
   *
   * @param d Vertex data; species is read, speciesAdvected is written.
   * @param replay Stored cycle, snapshot k at 3 k nodes.
   * @param snapshots Number of snapshots in the cycle.
   * @param first Snapshot of the end of the step; the walk goes backwards.
   * @param substeps Sub-steps of the trajectory. @param dtSub Their length.
   * @param inletP, inletT, inletG, inletX Plasma that enters through the veins.
   */
  void advectSpecies(const Nodal& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, Real inletP, Real inletT, Real inletG, Real inletX)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto vein = d.veinNormal;
    const auto from = d.species;
    const auto to = d.speciesAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectSpecies", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3];
        for (int k = 0; k < 3; ++k)
          X[k] = x(i + k * nodes);
        int c = incident(offsets(i));
        Real b[4] = {1, 0, 0, 0};
        bool opening = false;
        for (int j = 0; j < substeps; ++j)
        {
          const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
          const long base = 3L * snapshot * nodes;
          // Velocity at the current point: the first sub-step is at the vertex.
          Real u[3] = {0, 0, 0};
          if (j == 0)
          {
            for (int k = 0; k < 3; ++k)
              u[k] = replay(base + i + k * nodes);
          }
          else
          {
            for (int a = 0; a < 4; ++a)
            {
              const int v = cv(4 * c + a);
              for (int k = 0; k < 3; ++k)
                u[k] += b[a] * replay(base + v + k * nodes);
            }
          }
          Real move2 = 0;
          for (int k = 0; k < 3; ++k)
          {
            const Real step = dtSub * u[k];
            X[k] -= step;
            move2 += step * step;
          }
          if (move2 == 0 && j == 0)
          {
            // u = 0 at the vertex (the wall): the foot does not move.
            for (int k = 0; k < 4; ++k)
              to(i + k * nodes) = from(i + k * nodes);
            return;
          }
          if (locateFoot(X, c, b, cv, neighbours, x, nodes))
          {
            opening = true;
            break;
          }
        }
        Real value[4] = {0, 0, 0, 0};
        for (int a = 0; a < 4; ++a)
        {
          const int v = cv(4 * c + a);
          // Beyond a vein: plasma. Beyond the mitral plane or the wall: the
          // value found there, so that a backflow carries what is inside.
          const bool fromVein = opening &&
            (vein(v) != 0 || vein(v + nodes) != 0 || vein(v + 2 * nodes) != 0);
          if (fromVein)
          {
            value[0] += b[a] * inletP;
            value[1] += b[a] * inletT;
            value[2] += b[a] * inletG;
            value[3] += b[a] * inletX;
          }
          else
          {
            for (int k = 0; k < 4; ++k)
              value[k] += b[a] * from(v + k * nodes);
          }
        }
        for (int k = 0; k < 4; ++k)
          to(i + k * nodes) = value[k];
      });
  }

  /**
   * @brief Reaction of PTAGX-c at every vertex off the wall, from the advected
   *        species and the layer of the wall.
   * @param d Vertex data; speciesAdvected is read, species and fibrin written.
   * @param chem Constants. @param dt Time step.
   * @param flux j_X. @param tm k_TM.
   */
  void reactSpecies(const Nodal& d, const Chemistry& chem, Real dt, Real flux, Real tm)
  {
    const int nodes = d.nodes;
    const auto from = d.speciesAdvected;
    const auto to = d.species;
    const auto fibrin = d.fibrin;
    const auto source = d.source;
    const auto sink = d.sink;
    const auto interior = d.interior;
    const Chemistry kin = chem;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::reactSpecies", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (!interior(i))
          return;
        Real c[4];
        for (int k = 0; k < 4; ++k)
          c[k] = from(i + k * nodes);
        Real f = fibrin(i);
        kin.react(c, f, dt, flux * source(i), kin.v21 ? Real(0) : tm * sink(i));
        for (int k = 0; k < 4; ++k)
          to(i + k * nodes) = c[k];
        fibrin(i) = f;
      });
  }

  /**
   * @brief The wall film: one step at every vertex of the wall that has one,
   *        then what left the films goes to their neighbours off the wall.
   *
   * What a film gives is shared as the same increment to each neighbour;
   * what it takes is taken from each neighbour in proportion to what it
   * holds (the fraction q = m A_i/(W_i c_int) of its content, |q| <= A_i
   * delta/W_i << 1). Either way sum_k V_k dc_k = m A_i: the exchange is
   * exactly conservative, and the second way cannot drive a neighbour that a
   * reaction has emptied below zero (a uniform draw did: the clip of the next
   * reaction then made matter).
   * @param d Vertex data; species (after reactSpecies) and film updated;
   *        speciesAdvected is used as scratch.
   */
  void filmSpecies(const Nodal& d, const Chemistry& chem, Real dt, Real flux, Real tm,
    Real residenceHalf)
  {
    const int nodes = d.nodes;
    const auto species = d.species;
    const auto film = d.film;
    const auto delta = d.filmDelta;
    const auto area = d.filmArea;
    const auto out = d.filmOut;
    const auto offsets = d.filmOffsets;
    const auto neighbours = d.filmNeighbours;
    const auto volume = d.volume;
    const auto activation = d.activation;
    const auto residence = d.residence;
    // Phi(tau_R) of the residence module. With K_tau <= 0 the branch is not
    // taken and E is exactly activation(i), bit for bit.
    const Real kTau = residenceHalf;
    const Chemistry kin = chem;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::film", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real di = delta(i);
        if (!(di > 0))
          return;
        Real cInt[4] = {0, 0, 0, 0};
        Real w = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int v = neighbours(j);
          const Real vol = volume(v);
          for (int k = 0; k < 4; ++k)
            cInt[k] += vol * species(v + k * nodes);
          w += vol;
        }
        if (!(w > 0))
          return;
        for (int k = 0; k < 4; ++k)
          cInt[k] /= w;
        Real f[5];
        for (int k = 0; k < 5; ++k)
          f[k] = film(i + k * nodes);
        Real moles[4];
        Real E = activation(i);
        if (kTau > 0)
        {
          const Real tr = residence(i) > 0 ? residence(i) : Real(0);
          E *= tr / (kTau + tr);
        }
        kin.film(f, cInt, dt, di, E, flux, tm, moles);
        for (int k = 0; k < 5; ++k)
          film(i + k * nodes) = f[k];
        for (int k = 0; k < 4; ++k)
        {
          // out(i + k n): increment to each neighbour (a gift);
          // out(i + (4 + k) n): fraction of each neighbour's content (a draw).
          const Real gift = moles[k] > 0 ? moles[k] * area(i) / w : Real(0);
          const Real held = w * cInt[k];
          const Real draw = moles[k] < 0 && held > 0 ? moles[k] * area(i) / held : Real(0);
          out(i + k * nodes) = gift;
          out(i + (4 + k) * nodes) = draw > -1 ? draw : Real(-1);
        }
      });
    // The draws are fractions of the content before any of them.
    const auto before = d.speciesAdvected;
    ::Kokkos::deep_copy(before, species);
    ::Kokkos::parallel_for(
      "AtriumThrombosis::filmScatter", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (!(delta(i) > 0))
          return;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int v = neighbours(j);
          for (int k = 0; k < 4; ++k)
          {
            const Real dc = out(i + k * nodes) + out(i + (4 + k) * nodes) * before(v + k * nodes);
            ::Kokkos::atomic_add(&species(v + k * nodes), dc);
          }
        }
      });
  }

  /**
   * @brief Residence time of the blood by the same semi-Lagrangian step as
   *        the species,
   *            d tau_R/dt + u . grad tau_R = 1,   tau_R = 0 entering a vein,
   *        so that tau_R is the time the parcel at the vertex has spent inside
   *        the atrium. Written to residenceAdvected; wallResidence() closes
   *        the step.
   *
   * @details The field is capped at @p cap. In a pocket that never empties
   *        tau_R grows without bound, which is physically right and
   *        numerically useless: the modulator that reads it saturates far
   *        below, so the ceiling costs nothing and keeps the output finite.
   *
   * @param dt Step of the species (s). @param cap Ceiling of tau_R (s).
   */
  void advectResidence(const Nodal& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, Real dt, Real cap)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto vein = d.veinNormal;
    const auto from = d.residence;
    const auto to = d.residenceAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3];
        for (int k = 0; k < 3; ++k)
          X[k] = x(i + k * nodes);
        int c = incident(offsets(i));
        Real b[4] = {1, 0, 0, 0};
        bool opening = false;
        for (int j = 0; j < substeps; ++j)
        {
          const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
          const long base = 3L * snapshot * nodes;
          Real u[3] = {0, 0, 0};
          if (j == 0)
          {
            for (int k = 0; k < 3; ++k)
              u[k] = replay(base + i + k * nodes);
          }
          else
          {
            for (int a = 0; a < 4; ++a)
            {
              const int v = cv(4 * c + a);
              for (int k = 0; k < 3; ++k)
                u[k] += b[a] * replay(base + v + k * nodes);
            }
          }
          Real move2 = 0;
          for (int k = 0; k < 3; ++k)
          {
            const Real step = dtSub * u[k];
            X[k] -= step;
            move2 += step * step;
          }
          if (move2 == 0 && j == 0)
          {
            // u = 0 at the vertex (the wall): the foot does not move. The
            // value is replaced afterwards by that of the fluid above it.
            const Real held = from(i) + dt;
            to(i) = held < cap ? held : cap;
            return;
          }
          if (locateFoot(X, c, b, cv, neighbours, x, nodes))
          {
            opening = true;
            break;
          }
        }
        Real value = 0;
        for (int a = 0; a < 4; ++a)
        {
          const int v = cv(4 * c + a);
          // Beyond a vein the blood is fresh. Beyond the mitral plane or the
          // wall it carries what is inside, as the species do.
          const bool fromVein = opening &&
            (vein(v) != 0 || vein(v + nodes) != 0 || vein(v + 2 * nodes) != 0);
          if (!fromVein)
            value += b[a] * from(v);
        }
        value += dt;
        to(i) = value < cap ? value : cap;
      });
  }

  /**
   * @brief tau_R at the vertices of the wall: the volume-weighted mean of the
   *        neighbours off the wall, the same construction as c_int of the
   *        film. At a no-slip vertex the characteristic does not move, so the
   *        transported value there only counts the steps and carries no
   *        information; what the film sees is the blood just above it.
   * @param d Vertex data; residenceAdvected is read, residence written.
   */
  void wallResidence(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto interior = d.interior;
    const auto volume = d.volume;
    const auto residence = d.residence;
    const auto before = d.residenceAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::wallResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (interior(i))
        {
          residence(i) = before(i);
          return;
        }
        Real sum = 0, weight = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (!interior(v))
              continue;
            const Real w = volume(v);
            sum += w * before(v);
            weight += w;
          }
        }
        residence(i) = weight > 0 ? sum / weight : before(i);
      });
  }

  /**
   * @brief Species and fibrin at the vertices of the wall: the volume-weighted
   *        mean of the neighbours off the wall (zero flux, the wall flux having
   *        become the source of the layer).
   * @param d Vertex data; species and fibrin are read off the wall, written on it.
   */
  void wallSpecies(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto interior = d.interior;
    const auto volume = d.volume;
    const auto species = d.species;
    const auto fibrin = d.fibrin;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::wallSpecies", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (interior(i))
          return;
        Real sum[5] = {0, 0, 0, 0, 0};
        Real weight = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (!interior(v))
              continue;
            const Real w = volume(v);
            for (int k = 0; k < 4; ++k)
              sum[k] += w * species(v + k * nodes);
            sum[4] += w * fibrin(v);
            weight += w;
          }
        }
        if (weight <= 0)
          return;
        for (int k = 0; k < 4; ++k)
          species(i + k * nodes) = sum[k] / weight;
        fibrin(i) = sum[4] / weight;
      });
  }

  /**
   * @brief Explicit vertex Laplacian of the four species, lumped mass:
   *        c_i += dt D (sum_c sum_a V_c (grad phi_a . grad phi_i) c_a)/V_i.
   *
   * Stable for dt < h^2/(6 D); at D = 4.6e-11 m^2/s that is 700 s, so it never
   * binds. Zero flux everywhere, which is the condition left once the wall flux
   * is a source.
   *
   * @param d Vertex data; species is read and written. @param dt Time step.
   * @param diffusivity D.
   */
  void diffuseSpecies(const Nodal& d, Real dt, Real diffusivity)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto volume = d.volume;
    const auto from = d.speciesAdvected;
    const auto to = d.species;
    ::Kokkos::deep_copy(from, to);
    ::Kokkos::parallel_for(
      "AtriumThrombosis::diffuseSpecies", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real laplacian[4] = {0, 0, 0, 0};
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int c = incident(j);
          Real P[4][3];
          int v[4], self = 0;
          for (int a = 0; a < 4; ++a)
          {
            v[a] = cv(4 * c + a);
            if (v[a] == i)
              self = a;
            for (int k = 0; k < 3; ++k)
              P[a][k] = x(v[a] + k * nodes);
          }
          Real J[3][3];
          for (int k = 0; k < 3; ++k)
          {
            for (int a = 1; a < 4; ++a)
              J[k][a - 1] = P[a][k] - P[0][k];
          }
          const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
            J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
            J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
          Real g[4][3];
          g[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
          g[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
          g[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
          g[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
          g[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
          g[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
          g[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
          g[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
          g[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
          for (int k = 0; k < 3; ++k)
            g[0][k] = -(g[1][k] + g[2][k] + g[3][k]);
          const Real cellVolume = ::Kokkos::fabs(det) / 6;
          for (int a = 0; a < 4; ++a)
          {
            Real dot = 0;
            for (int k = 0; k < 3; ++k)
              dot += g[a][k] * g[self][k];
            const Real w = cellVolume * dot;
            for (int k = 0; k < 4; ++k)
              laplacian[k] -= w * from(v[a] + k * nodes);
          }
        }
        const Real factor = dt * diffusivity / volume(i);
        for (int k = 0; k < 4; ++k)
        {
          const Real value = from(i + k * nodes) + factor * laplacian[k];
          to(i + k * nodes) = value > 0 ? value : Real(0);
        }
      });
  }

  /// @brief Maxima and volume integrals of the species.
  struct Coagulation
  {
      Real maxThrombin = 0;
      Real maxThrombinRegion = 0;
      Real maxFibrin = 0;
      Real thrombinVolume = 0;  ///< Volume with T above the burst.
      Real fibrin = 0;          ///< Total fibrin (mol).
      Real fibrinRegion = 0;
      Real prothrombin = 0;     ///< int P + T, which the inflow renews.
      Real fibrinogen = 0;      ///< int G + F, exactly conserved by the reaction.
  };

  /**
   * @brief Maxima and integrals of the species over the vertices off the wall.
   * @param d Vertex data. @param burst Thrombin that counts as ignited.
   */
  Coagulation measure(const Nodal& d, Real burst)
  {
    const int nodes = d.nodes;
    const auto species = d.species;
    const auto fibrin = d.fibrin;
    const auto volume = d.volume;
    const auto region = d.region;
    const auto interior = d.interior;
    Coagulation res;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxThrombin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real T = interior(i) ? species(i + nodes) : Real(0);
        if (T > m)
          m = T;
      },
      ::Kokkos::Max<Real>(res.maxThrombin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxThrombinRegion", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real T = interior(i) && region(i) ? species(i + nodes) : Real(0);
        if (T > m)
          m = T;
      },
      ::Kokkos::Max<Real>(res.maxThrombinRegion));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxFibrin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real F = interior(i) ? fibrin(i) : Real(0);
        if (F > m)
          m = F;
      },
      ::Kokkos::Max<Real>(res.maxFibrin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::integrals", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& hot, Real& total, Real& inside, Real& pt,
        Real& gf) {
        if (!interior(i))
          return;
        const Real w = volume(i);
        const Real T = species(i + nodes);
        const Real F = fibrin(i);
        if (T >= burst)
          hot += w;
        total += w * F;
        if (region(i))
          inside += w * F;
        pt += w * (species(i) + T);
        gf += w * (species(i + 2 * nodes) + F);
      },
      res.thrombinVolume, res.fibrin, res.fibrinRegion, res.prothrombin,
      res.fibrinogen);
    return res;
  }

  /// @brief Maxima and amounts of the wall film.
  struct FilmMeasure
  {
      Real maxThrombin = 0;
      Real maxThrombinRegion = 0;
      Real fibrin = 0;          ///< sum A_i delta_i F_i (mol).
      Real fibrinRegion = 0;
      Real residenceFibrin = 0; ///< <tau_R>_F of eq. (29) (s).
      Real residenceRegion = 0; ///< <tau_R>_LAA of eq. (29) (s).
      Real distalIndex = 0;     ///< I_dist of eq. (29); zero when not solved.
      Real minProthrombinRegion = 0; ///< min_LAA P over the film (mol/m^3).
  };

  FilmMeasure measureFilm(const Nodal& d)
  {
    FilmMeasure res;
    if (d.filmDelta.extent(0) == 0)
      return res;
    const int nodes = d.nodes;
    const auto film = d.film;
    const auto delta = d.filmDelta;
    const auto area = d.filmArea;
    const auto region = d.region;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMax", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real T = delta(i) > 0 ? film(i + nodes) : Real(0);
        if (T > m)
          m = T;
      },
      ::Kokkos::Max<Real>(res.maxThrombin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMaxRegion", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real T = delta(i) > 0 && region(i) ? film(i + nodes) : Real(0);
        if (T > m)
          m = T;
      },
      ::Kokkos::Max<Real>(res.maxThrombinRegion));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmFibrin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& total, Real& inside) {
        if (!(delta(i) > 0))
          return;
        const Real m = area(i) * delta(i) * film(i + 4 * nodes);
        total += m;
        if (region(i))
          inside += m;
      },
      res.fibrin, res.fibrinRegion);
    // min_LAA P over the film: the apex running out of substrate is what the
    // protocol of section 7 reads alongside I_dist.
    Real lowest = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMinP", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real P = delta(i) > 0 && region(i) ? film(i) : Real(1e30);
        if (P < m)
          m = P;
      },
      ::Kokkos::Min<Real>(lowest));
    res.minProthrombinRegion = lowest < 1e29 ? lowest : Real(0);
    // I_dist of eq. (29): the fibrin-weighted mean of tau_R over the wall of
    // the appendage, over its area-weighted mean. tau_R grows monotonically
    // towards the apex, so this says where the fibrin sits without needing a
    // geometric partition: above one is distal, below one is proximal.
    if (d.residence.extent(0) == 0)
      return res;
    const auto residence = d.residence;
    Real weighted = 0, mass = 0, spread = 0, surface = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmDistal", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& wf, Real& f, Real& wa, Real& a) {
        if (!(delta(i) > 0) || !region(i))
          return;
        const Real dA = area(i);
        const Real F = delta(i) * film(i + 4 * nodes);
        const Real t = residence(i);
        wf += dA * F * t;
        f += dA * F;
        wa += dA * t;
        a += dA;
      },
      weighted, mass, spread, surface);
    res.residenceFibrin = mass > 0 ? weighted / mass : Real(0);
    res.residenceRegion = surface > 0 ? spread / surface : Real(0);
    res.distalIndex = res.residenceRegion > 0 && mass > 0
      ? res.residenceFibrin / res.residenceRegion : Real(0);
    return res;
  }

  // FILM_SETUP_BEGIN
  /// @brief delta_c = min((1/0.538)(D xi/gamma_w)^(1/3), sqrt(D/k_dX)): the
  ///        Leveque film, or the range of Xa where the flow is slower.
  inline Real filmThickness(Real D, Real decay, Real xi, Real shear)
  {
    const Real reach = decay > 0 ? std::sqrt(D / decay) : std::numeric_limits<Real>::infinity();
    if (!(shear > 0))
      return reach;
    const Real leveque = std::cbrt(D * xi / shear) / 0.538;
    return leveque < reach ? leveque : reach;
  }

  /// @brief Neighbours off the wall of every vertex of the wall, and its film.
  struct FilmSetup
  {
      std::vector<int> offsets;    ///< nodes + 1
      std::vector<int> neighbours;
      std::vector<Real> delta;     ///< 0: no film (resolved, or film=0).
      std::vector<Real> weight;    ///< W_i = sum of the neighbour volumes.
      std::vector<Real> height;    ///< h_w = mean distance of the neighbours to the wall.
      size_t wall = 0, active = 0, isolated = 0, deep = 0;
  };

  /**
   * @brief Builds the neighbourhoods of the vertices of the wall and decides
   *        where the film goes.
   *
   * The neighbours of a vertex of the wall are the vertices off the wall of
   * its cells. A vertex of a crevice can have none; its neighbourhood then
   * grows by levels until it meets the fluid. h_w is the mean distance of the
   * neighbours to the tangent plane, the height of the fluid that the vertex
   * exchanges with; the film goes where delta_c < h_w, i.e. where the mesh
   * does not resolve it.
   */
  inline FilmSetup buildFilm(size_t nodes, const std::vector<int>& offsets,
    const std::vector<int>& incident, const std::vector<int>& cv,
    const std::vector<char>& interior, const std::vector<Real>& area,
    const std::vector<Real>& volume, const std::vector<Real>& x,
    const std::vector<Real>& normal, const std::vector<Real>& shear, Real D, Real decay,
    Real xi, bool enabled, int maxLevels = 6)
  {
    FilmSetup s;
    s.offsets.assign(nodes + 1, 0);
    s.delta.assign(nodes, 0);
    s.weight.assign(nodes, 0);
    s.height.assign(nodes, 0);
    std::vector<int> stamp(nodes, -1), frontier, next, hood;
    for (size_t i = 0; i < nodes; ++i)
    {
      s.offsets[i + 1] = s.offsets[i];
      if (interior[i] || !(area[i] > 0))
        continue;
      ++s.wall;
      hood.clear();
      frontier.assign(1, static_cast<int>(i));
      stamp[i] = static_cast<int>(i);
      int level = 0;
      while (hood.empty() && level < maxLevels && !frontier.empty())
      {
        next.clear();
        for (int f : frontier)
        {
          for (int j = offsets[f]; j < offsets[f + 1]; ++j)
          {
            for (int a = 0; a < 4; ++a)
            {
              const int v = cv[4 * incident[j] + a];
              if (stamp[v] == static_cast<int>(i))
                continue;
              stamp[v] = static_cast<int>(i);
              if (interior[v])
                hood.push_back(v);
              else
                next.push_back(v);
            }
          }
        }
        frontier.swap(next);
        ++level;
      }
      Real w = 0, hsum = 0;
      for (int v : hood)
      {
        w += volume[v];
        Real dn = 0, d2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real dx = x[v + k * nodes] - x[i + k * nodes];
          dn += dx * normal[i + k * nodes];
          d2 += dx * dx;
        }
        // Without a normal (an edge of the wall), the distance itself.
        Real nn = 0;
        for (int k = 0; k < 3; ++k)
          nn += normal[i + k * nodes] * normal[i + k * nodes];
        hsum += nn > 0 ? std::fabs(dn) : std::sqrt(d2);
      }
      if (hood.empty() || !(w > 0))
      {
        ++s.isolated;
        continue;
      }
      if (level > 1)
        ++s.deep;
      s.neighbours.insert(s.neighbours.end(), hood.begin(), hood.end());
      s.offsets[i + 1] = static_cast<int>(s.neighbours.size());
      s.weight[i] = w;
      s.height[i] = hsum / static_cast<Real>(hood.size());
      const Real d = filmThickness(D, decay, xi, shear[i]);
      if (enabled && d < s.height[i])
      {
        s.delta[i] = d;
        ++s.active;
      }
    }
    return s;
  }
  // FILM_SETUP_END

  /// Whether the vertex v has a wall normal.
  template <class Reals>
  KOKKOS_INLINE_FUNCTION bool onWall(const Reals& wall, int v, int nodes)
  {
    return wall(v) != 0 || wall(v + nodes) != 0 || wall(v + 2 * nodes) != 0;
  }

  /**
   * @brief Tracers on the wall: the mean of the neighbours off the wall, after
   *        updateTracers().
   * @param d Vertex data; tracer is read off the wall and written on it.
   */
  void wallTracers(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto wall = d.wallNormal;
    const auto tracer = d.tracer;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::wallTracers", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (!onWall(wall, i, nodes))
          return;
        Real sum[3] = {0, 0, 0};
        int count = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (onWall(wall, v, nodes))
              continue;
            for (int k = 0; k < 3; ++k)
              sum[k] += tracer(v + k * nodes);
            ++count;
          }
        }
        if (count > 0)
        {
          for (int k = 0; k < 3; ++k)
            tracer(i + k * nodes) = sum[k] / count;
        }
      });
  }

  /**
   * @brief Viscosity and explicit stress E of the momentum equation, from
   *        the gradient of recoverGradient() and psi.
   *
   * N: the viscosity mu. CY: eta_CY(gd) and E = eta (L^T - tr(L) I). VE and
   * TVE: E = G (c - I) - eta_a L and the viscosity eta_plasma + eta_a + eta_d,
   * with eta_a = alpha G lambda and eta_d = beta G dt_e lambda_max(c),
   * dt_e = lambda (1 - exp(-dt/lambda)).
   *
   * @param d Vertex data; viscosity, increment, extra0..2 are written.
   * @param psi psi of the stress (elastic fluids).
   * @param model Fluid constants.
   * @param fluid Fluid model.
   * @param mu Viscosity of the Newtonian fluid.
   * @param dt Time step.
   * @param alpha Factor of eta_a.
   * @param beta Factor of eta_d.
   */
  void momentumStress(const Nodal& d, const RealView& psi, const Rheology& model,
    Fluid fluid, Real mu, Real dt, Real alpha, Real beta)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto viscosity = d.viscosity;
    const auto increment = d.increment;
    const auto relaxation = d.relaxation;
    const auto e0 = d.extra0;
    const auto e1 = d.extra1;
    const auto e2 = d.extra2;
    const bool elastic = fluid == Fluid::Viscoelastic || fluid == Fluid::Thixotropic;
    const bool shearThinning = fluid == Fluid::CarreauYasuda;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::momentumStress", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real E[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        Real eta = mu, etaD = 0;
        if (shearThinning)
        {
          Real L[3][3];
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              L[a][b] = gradient(9 * i + 3 * a + b);
          }
          eta = model.viscosity(shearRate(i));
          const Real divergence = L[0][0] + L[1][1] + L[2][2];
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              E[a][b] = eta * (L[b][a] - (a == b ? divergence : Real(0)));
          }
        }
        else if (elastic)
        {
          Real s[6];
          for (int k = 0; k < 6; ++k)
            s[k] = psi(i + k * nodes);
          Real largest;
          const Tensor c = conformation(s, largest);
          const Real lambda = relaxation(i);
          const Real etaA = alpha * model.modulus * lambda;
          etaD =
            beta * model.modulus * lambda * (1 - ::Kokkos::exp(-dt / lambda)) * largest;
          eta = model.etaPlasma + etaA + etaD;
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
            {
              E[a][b] = model.modulus * (c.a[a][b] - (a == b ? Real(1) : Real(0))) -
                etaA * gradient(9 * i + 3 * a + b);
            }
          }
        }
        viscosity(i) = eta;
        increment(i) = etaD;
        for (int b = 0; b < 3; ++b)
        {
          e0(i + b * nodes) = E[0][b];
          e1(i + b * nodes) = E[1][b];
          e2(i + b * nodes) = E[2][b];
        }
      });
  }

  /**
   * @brief Volume integrals and maxima of the vertex fields, with the
   *        gradient of recoverGradient().
   * @param d Vertex data; trace, stress are written.
   * @param model Fluid constants.
   * @param elastic Whether the fluid has an elastic stress (psi, relaxation).
   * @return Volume integrals and maxima.
   */
  Diagnostics diagnose(const Nodal& d, const Rheology& model, bool elastic)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto viscosity = d.viscosity;
    const auto relaxation = d.relaxation;
    const auto size = d.size;
    const auto psi = d.psi;
    const auto trace = d.trace;
    const auto stress = d.stress;
    const auto density = d.density;
    const auto volume = d.volume;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::diagnose", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real gd = shearRate(i);
        Real power = 0, energy = 0, tr = 3, norm = 0;
        if (elastic)
        {
          Real s[6];
          for (int k = 0; k < 6; ++k)
            s[k] = psi(i + k * nodes);
          const Tensor c = conformation(s);
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
            {
              const Real t = model.modulus * (c.a[a][b] - (a == b ? Real(1) : Real(0)));
              power +=
                t * 0.5 * (gradient(9 * i + 3 * a + b) + gradient(9 * i + 3 * b + a));
              norm += t * t;
            }
          }
          tr = c.a[0][0] + c.a[1][1] + c.a[2][2];
          energy = 0.5 * model.modulus * (tr - 3 - (s[0] + s[1] + s[2]));
        }
        trace(i) = tr;
        stress(i) = ::Kokkos::sqrt(norm);
        // 2 eta D:D, eta the viscosity of the solvent for the elastic fluids.
        density(4 * i) = (elastic ? model.etaPlasma : viscosity(i)) * gd * gd;
        density(4 * i + 1) = power;
        density(4 * i + 2) = energy;
        density(4 * i + 3) = size(i);
      });
    Diagnostics res;
    Real sums[4] = {0, 0, 0, 0};
    for (int k = 0; k < 4; ++k)
    {
      ::Kokkos::parallel_reduce(
        "AtriumThrombosis::integrate", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& sum) { sum += volume(i) * density(4 * i + k); },
        sums[k]);
    }
    Real total = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::volume", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& sum) { sum += volume(i); }, total);
    res.solventDissipation = sums[0];
    res.polymerPower = sums[1];
    res.elasticEnergy = sums[2];
    res.meanSize = sums[3] / total;
    if (elastic)
    {
      ::Kokkos::parallel_reduce(
        "AtriumThrombosis::maxWeissenberg", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& m) {
          const Real wi = relaxation(i) * shearRate(i);
          if (wi > m)
            m = wi;
        },
        ::Kokkos::Max<Real>(res.maxWeissenberg));
      ::Kokkos::parallel_reduce(
        "AtriumThrombosis::maxTrace", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& m) {
          if (trace(i) > m)
            m = trace(i);
        },
        ::Kokkos::Max<Real>(res.maxTrace));
    }
    return res;
  }

  /// @brief Smooth step on [0, 1].
  Real smooth(Real s)
  {
    s = s < 0 ? 0 : (s > 1 ? 1 : s);
    return s * s * (3 - 2 * s);
  }

  /// @brief Ventricular activation of Atrium/Fluid, periodic.
  Real activation(Real period, Real t)
  {
    constexpr Real rampStart = 0.15, rampEnd = 0.21, plateauEnd = 0.36, relaxEnd = 0.45,
                   negativeEnd = 0.6, positive = 35, negative = -20;
    const Real tau = t - period * std::floor(t / period);
    if (tau < rampStart)
      return 0;
    if (tau < rampEnd)
      return positive * smooth((tau - rampStart) / (rampEnd - rampStart));
    if (tau < plateauEnd)
      return positive;
    if (tau < relaxEnd)
    {
      return positive +
        (negative - positive) * smooth((tau - plateauEnd) / (relaxEnd - plateauEnd));
    }
    if (tau < negativeEnd)
      return negative;
    return negative * (1 - smooth((tau - negativeEnd) / (period - negativeEnd)));
  }

  /**
   * @brief Lumped ventricle of Atrium/Fluid, its parameters unchanged.
   * @param period Cardiac period.
   * @param atrialPressure Mean pressure of the mitral plane, read at every step.
   */
  Ventricle::Input ventricleInput(Real period, const Real* atrialPressure)
  {
    Ventricle::Input input;
    input.rho = 1.0e3;
    input.R0 = 2.45e-2;
    input.d0 = 1.4e-2;
    input.Es = 3.0e6;
    input.mu = 70.0;
    input.eta = 70.0;
    input.alpha = 1.5;
    input.alphaR = 0.12;
    input.k0 = 1.0e5;
    input.sigma0 = 1.2e5;
    input.Rp = 5.0e7;
    input.Cp = 5.0e-9;
    input.Rd = 1.0e8;
    input.Cd = 5.0e-10;
    input.proximalRadius = 0.0125;
    input.proximalLength = 0.4;
    input.distalRadius = 0.00175;
    input.distalLength = 0.2;
    input.mu_0 = 0.301;
    input.mu_Inf = 0.0055;
    input.lambda = 16.152;
    input.n = 0.21;
    input.yasuda = 0.77;
    input.Kat = 1.0e-6;
    input.Kp = 5.0e-10;
    input.Kar = 2.0e-7;
    input.cavityCapacity = 5.0e-12;
    input.localTolerance = 1.0e-12;
    input.localMaxIterations = 50;
    input.localDamping = 1.0;
    input.absRegularization = 1.0e-14;
    input.pSv = [](Real) { return Real(1.0e3); };
    input.pAt = [atrialPressure](Real) { return *atrialPressure; };
    input.u = [period](Real t) { return activation(period, t); };
    input.m0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec >= highEc)
        return high;
      if (ec <= lowEc)
        return low;
      const Real s = (ec - lowEc) / (highEc - lowEc);
      return (1 - s) * low + s * high;
    };
    input.dm0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec <= lowEc || ec >= highEc)
        return Real(0);
      return (high - low) / (highEc - lowEc);
    };
    using PassiveEnergy = std::decay_t<decltype(input.passiveEnergy)>;
    typename PassiveEnergy::Parameters hp;
    hp.C0 = 1.9e3;
    hp.C1 = 1.1e-1;
    hp.C2 = 1.9e3;
    hp.C3 = 1.1e-1;
    input.passiveEnergy = PassiveEnergy(hp);
    return input;
  }

  /// @brief Reads key=value arguments into the parameters.
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    std::map<std::string, std::string> kv;
    for (int i = 2; i < argc; ++i)
    {
      const std::string a = argv[i];
      const auto eq = a.find('=');
      if (a.rfind("-", 0) == 0 || eq == std::string::npos)
        continue; // Kokkos and PETSc arguments.
      kv[a.substr(0, eq)] = a.substr(eq + 1);
    }
    const auto real = [&](const char* key, Real& out) {
      if (kv.count(key))
        out = std::stod(kv[key]);
    };
    const auto count = [&](const char* key, size_t& out) {
      if (kv.count(key))
        out = std::stoul(kv[key]);
    };
    const auto choice = [&](const char* key, const char* yes, const char* no, bool& out) {
      if (!kv.count(key))
        return;
      if (kv[key] != yes && kv[key] != no)
      {
        throw std::invalid_argument(std::string(key) + " is " + yes + " or " + no + ".");
      }
      out = kv[key] == yes;
    };
    real("scale", P.scale);
    real("period", P.period);
    count("cycles", P.cycles);
    count("steps", P.steps);
    real("t_end", P.endTime);
    real("rho", P.rho);
    real("mu", P.mu);
    real("p_in", P.inletPressureMean);
    real("p_in_amplitude", P.inletPressureAmplitude);
    real("ramp", P.rampCycles);
    real("z_in", P.inletImpedance);
    real("p_out", P.outletPressure);
    real("n_in", P.inletSize);
    real("n_init", P.initialSize);
    real("devss", P.devss);
    real("implicit", P.implicit);
    real("ptt", P.ptt);
    real("eta_plasma", P.etaPlasma);
    real("lambda_h", P.lambdaH);
    real("tolerance", P.tolerance);
    count("max_iterations", P.maxIterations);
    count("pc_lag", P.preconditionerLag);
    count("checkpoint_every", P.checkpointEvery);
    count("output_every", P.outputEvery);
    real("age_threshold", P.ageThreshold);
    real("species_time", P.speciesTime);
    real("species_dt", P.speciesStep);
    real("j_x", P.xaFlux);
    real("tau_a_rel", P.thresholdRelative);
    real("tau_w_rel", P.widthRelative);
    real("tau_a", P.threshold);
    real("tau_w", P.width);
    real("k_tm", P.thrombomodulin);
    real("kappa_x", P.xaRate);
    real("eps_x", P.xaFloor);
    real("k_dx", P.xaDecay);
    real("k_xi", P.xiRate);
    real("k_a", P.amplification);
    real("k_a_half", P.amplificationHalf);
    real("k_on", P.inhibition);
    real("k_f", P.conversion);
    real("k_g", P.conversionHalf);
    real("p0", P.prothrombin0);
    real("a0", P.antithrombin0);
    real("g0", P.fibrinogen0);
    real("d_p", P.diffusivity);
    real("k_tm_half", P.thrombomodulinHalf);
    real("beta", P.thrombomodulinFloor);
    real("f_xi", P.xaShare);
    real("d_x", P.diffusivityXa);
    real("c_iia", P.occupancyIIa);
    real("c_xa", P.occupancyXa);
    real("hep_iia", P.heparinIIa);
    real("hep_xa", P.heparinXa);
    real("warfarin", P.warfarin);
    real("k_tau", P.residenceHalf);
    real("tau_max", P.residenceMax);
    real("tau_spin", P.residenceSpin);
    real("tau_tol", P.residenceTol);
    if (kv.count("tau_freeze"))
      P.residenceFreeze = kv["tau_freeze"] != "0";
    if (kv.count("v21"))
      P.v21 = kv["v21"] != "0";
    if (kv.count("apc"))
      P.proteinC = kv["apc"] != "0";
    if (kv.count("residence"))
      P.residence = kv["residence"] != "0";
    count("replay_every", P.replayEvery);
    count("species_every", P.speciesEvery);
    real("film_xi", P.filmLength);
    real("hill_n", P.hillExponent);
    if (kv.count("film"))
      P.film = kv["film"] != "0";
    if (kv.count("e_law"))
    {
      if (kv["e_law"] != "hill" && kv["e_law"] != "sigmoid")
        throw std::invalid_argument("e_law is hill or sigmoid.");
      P.hill = kv["e_law"] == "hill";
    }
    if (kv.count("tau_ref"))
    {
      if (kv["tau_ref"] != "median" && kv["tau_ref"] != "mean")
        throw std::invalid_argument("tau_ref is median or mean.");
      P.median = kv["tau_ref"] == "median";
    }
    if (kv.count("species"))
      P.species = kv["species"] != "0";
    if (kv.count("diffusion"))
      P.diffusion = kv["diffusion"] != "0";
    if (kv.count("seed"))
    {
      std::string r = kv["seed"];
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      for (auto& v : P.seed)
      {
        if (!(in >> v))
          throw std::invalid_argument("seed is x,y,z,r,T.");
      }
    }
    if (kv.count("tracers"))
      P.tracers = kv["tracers"] != "0";
    if (kv.count("region"))
    {
      std::string r = kv["region"];
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      for (auto& v : P.region)
      {
        if (!(in >> v))
          throw std::invalid_argument("region is x,y,z,r.");
      }
    }
    choice("stab", "asgs", "split", P.residual);
    choice("inlet", "developed", "relaxed", P.developedInlet);
    if (kv.count("lv"))
      P.ventricle = kv["lv"] != "0";
    if (kv.count("output"))
      P.output = kv["output"];
    if (kv.count("restart"))
      P.restart = kv["restart"];
    if (kv.count("order"))
    {
      P.order = std::stoi(kv["order"]);
      if (P.order != 1 && P.order != 2)
        throw std::invalid_argument("order is 1 or 2.");
    }
    if (kv.count("fluid"))
    {
      std::string f = kv["fluid"];
      std::transform(f.begin(), f.end(), f.begin(),
        [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
      if (f == "N")
        P.fluid = Fluid::Newtonian;
      else if (f == "CY")
        P.fluid = Fluid::CarreauYasuda;
      else if (f == "VE")
        P.fluid = Fluid::Viscoelastic;
      else if (f == "TVE")
        P.fluid = Fluid::Thixotropic;
      else
        throw std::invalid_argument("fluid is N, CY, VE or TVE.");
      P.fluidName = f;
    }
    return P;
  }

  /**
   * @brief Copies a sequential PETSc vector into a host vector.
   * @param[in] x PETSc vector.
   * @return Host copy of @p x.
   */
  Rodin::Math::Vector<Real> toHost(::Vec x)
  {
    PetscInt n;
    PetscCallAbort(PETSC_COMM_SELF, VecGetLocalSize(x, &n));
    const PetscScalar* data;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayRead(x, &data));
    Rodin::Math::Vector<Real> res = Eigen::Map<const Rodin::Math::Vector<Real>>(data, n);
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayRead(x, &data));
    return res;
  }

  /**
   * @brief Steps 1 and 2 of the species stage: the activation E of the wall
   *        from the TAWSS of the stored cycle, and the wall itself (the film
   *        where the mesh does not resolve it, the lumped layer elsewhere).
   *        Uploads activation, source and sink, and the film if there is one.
   * @param interior 1 off the wall. @param region 1 in the appendage.
   * @param area Lumped area of the wall at each vertex. @param volume Lumped
   *        volume. @param offsets, incident, cv Vertex-to-cell incidence and
   *        cell vertices (host copies).
   * @param wallActivation E, written (zero off the wall).
   * @return false if the mesh has no wall.
   */
  bool setupWall(Nodal& nodal, const Parameters& P, const Chemistry& chem, size_t nodes,
    const std::vector<char>& interior, const std::vector<char>& region,
    const std::vector<Real>& area, const std::vector<Real>& volume,
    const std::vector<int>& offsets, const std::vector<int>& incident,
    const std::vector<int>& cv, Rodin::Math::Vector<Real>& wallActivation)
  {
    using Vector = Rodin::Math::Vector<Real>;
    // 1. Endocardial activation from the TAWSS of the stored cycle. The
    //    threshold is a fraction of the median (or the mean) of the wall
    //    OUTSIDE the region, so that it is set by the flow of this run and not
    //    by the 0.4 Pa of the arterial literature, which no atrial wall
    //    reaches.
    const Vector tawss = toHost(nodal.tawss);
    Real wallArea = 0, bodyArea = 0, bodyMean = 0;
    std::vector<std::pair<Real, Real>> bodyTawss; // (TAWSS, area), for the median
    for (size_t i = 0; i < nodes; ++i)
    {
      if (interior[i])
        continue;
      const Real a = area[i];
      wallArea += a;
      if (!region[i])
      {
        bodyArea += a;
        bodyMean += a * tawss(i);
        bodyTawss.emplace_back(tawss(i), a);
      }
    }
    if (!(wallArea > 0))
    {
      std::cerr << "No wall area: the species have nothing to start from." << std::endl;
      return false;
    }
    // The reference of the threshold: the area median of TAWSS off the
    // region (robust to the jets and to the points of stagnation), or its
    // mean.
    Real reference = bodyArea > 0 ? bodyMean / bodyArea : Real(0);
    if (P.median && !bodyTawss.empty())
    {
      std::sort(bodyTawss.begin(), bodyTawss.end());
      Real cumulative = 0;
      for (const auto& [value, a] : bodyTawss)
      {
        cumulative += a;
        if (cumulative >= 0.5 * bodyArea)
        {
          reference = value;
          break;
        }
      }
    }
    const Real tauA = P.threshold >= 0 ? P.threshold : P.thresholdRelative * reference;
    const Real widthA = P.width > 0
      ? P.width
      : (P.widthRelative * reference > 0 ? P.widthRelative * reference : Real(1e-6));
    wallActivation = Vector::Zero(nodes);
    Real activeArea = 0, regionArea = 0, regionActive = 0, bodyActive = 0;
    for (size_t i = 0; i < nodes; ++i)
    {
      if (interior[i])
        continue;
      // Hill: E = 1 at TAWSS = 0 exactly, 1/2 at tau_a, (tau_a/TAWSS)^n above.
      const Real e = P.hill
        ? 1 / (1 + std::pow(tawss(i) / (tauA > 0 ? tauA : Real(1e-30)), P.hillExponent))
        : 1 / (1 + std::exp((tawss(i) - tauA) / widthA));
      wallActivation(i) = e;
      const Real a = area[i];
      activeArea += a * e;
      if (region[i])
      {
        regionArea += a;
        regionActive += a * e;
      }
      else
        bodyActive += a * e;
    }
    std::cout << "[species] TAWSS of the wall off the region: "
              << (P.median ? "median" : "mean") << " = " << reference
              << " Pa -> tau_a = " << tauA << " Pa, "
              << (P.hill ? "Hill n = " + std::to_string(P.hillExponent)
                         : "sigmoid w_a = " + std::to_string(widthA) + " Pa")
              << std::endl;
    std::cout << "[species] mean E: whole wall " << activeArea / wallArea;
    if (regionArea > 0)
    {
      std::cout << ", region " << regionActive / regionArea << ", body "
                << bodyActive / (wallArea - regionArea);
    }
    std::cout << std::endl;
    if (regionArea > 0 && activeArea > 0)
    {
      // The dose is j_X int E dA: if the body emits most of it, the contrast
      // between rhythms has to come from the appendage alone.
      std::cout << "[species] share of the dose emitted by the region: "
                << 100 * regionActive / activeArea << " % (its share of the area: "
                << 100 * regionArea / wallArea << " %)";
      if (P.residenceHalf > 0)
        std::cout << " -- before Phi(tau_R), which lowers it further off the region";
      std::cout << std::endl;
    }

    // 2. The wall. Where the mesh does not resolve the film (delta_c < h_w)
    //    the vertex carries a film that exchanges with the mean of its
    //    neighbours off the wall; elsewhere (and with film=0) the dose and
    //    the protection of the vertex are lumped into those neighbours in
    //    proportion to their volume, so that sum_k V_k s_X,k = j_X E_i A_i.
    Vector layerSource = Vector::Zero(nodes), layerSink = Vector::Zero(nodes);
    FilmSetup filmSetup;
    {
      const Vector xH = toHost(nodal.coordinates);
      const Vector nH = toHost(nodal.wallNormal);
      const Vector gH = toHost(nodal.wallShear);
      std::vector<Real> xV(xH.data(), xH.data() + 3 * nodes);
      std::vector<Real> nV(nH.data(), nH.data() + 3 * nodes);
      std::vector<Real> gV(gH.data(), gH.data() + nodes);
      filmSetup = buildFilm(nodes, offsets, incident, cv,
        interior, area, volume, xV, nV, gV, chem.diffusivity, chem.xaDecay,
        P.filmLength, P.film);
      const auto& fs = filmSetup;
      Real filmDose = 0, filmArea = 0, dMin = 1e300, dMax = 0, hMean = 0;
      size_t counted = 0;
      for (size_t i = 0; i < nodes; ++i)
      {
        if (fs.offsets[i + 1] == fs.offsets[i])
          continue;
        hMean += fs.height[i];
        ++counted;
        if (fs.delta[i] > 0)
        {
          filmDose += wallActivation(i) * area[i];
          filmArea += area[i];
          dMin = std::min(dMin, fs.delta[i]);
          dMax = std::max(dMax, fs.delta[i]);
          continue;
        }
        const Real dose = wallActivation(i) * area[i] / fs.weight[i];
        const Real protection = (1 - wallActivation(i)) * area[i] / fs.weight[i];
        for (int j = fs.offsets[i]; j < fs.offsets[i + 1]; ++j)
        {
          layerSource(fs.neighbours[j]) += dose;
          layerSink(fs.neighbours[j]) += protection;
        }
      }
      if (fs.deep > 0)
      {
        std::cout << "[species] " << fs.deep
                  << " wall vertices had no fluid neighbour and reached it further in"
                  << std::endl;
      }
      if (fs.isolated > 0)
      {
        std::cout << "[species] " << fs.isolated
                  << " wall vertices never reach the fluid; their dose is lost"
                  << std::endl;
      }
      if (P.film)
      {
        std::cout << "[species] film on " << fs.active << " of " << fs.wall
                  << " wall vertices (" << 100 * filmArea / wallArea
                  << " % of the area), delta_c " << 1e6 * (fs.active ? dMin : 0) << "-"
                  << 1e6 * dMax << " um, mean h_w " << 1e6 * hMean / std::max<size_t>(counted, 1)
                  << " um, xi = " << 1e3 * P.filmLength << " mm, Xa range "
                  << 1e6 * std::sqrt(chem.diffusivity / chem.xaDecay) << " um" << std::endl;
      }
      Real dosed = 0;
      for (size_t i = 0; i < nodes; ++i)
        dosed += volume[i] * layerSource(i);
      std::cout << "[species] dose: (int s_X dV + int_film E dA) / int E dA = "
                << (activeArea > 0 ? (dosed + filmDose) / activeArea : Real(0))
                << " (1 = exact), j_X = " << P.xaFlux << " mol m^-2 s^-1 = "
                << P.xaFlux / 4e-13 << " x Kastrup" << std::endl;
      if (P.film && fs.active > 0)
      {
        std::vector<Real> delta(fs.delta), areaF(nodes, 0), weightF(fs.weight);
        for (size_t i = 0; i < nodes; ++i)
          areaF[i] = fs.delta[i] > 0 ? area[i] : Real(0);
        nodal.filmDelta = upload("AtriumThrombosis::filmDelta", delta.data(), nodes);
        nodal.filmArea = upload("AtriumThrombosis::filmArea", areaF.data(), nodes);
        nodal.filmWeight = upload("AtriumThrombosis::filmWeight", weightF.data(), nodes);
        nodal.filmOffsets =
          upload("AtriumThrombosis::filmOffsets", fs.offsets.data(), fs.offsets.size());
        nodal.filmNeighbours = upload("AtriumThrombosis::filmNeighbours",
          fs.neighbours.data(), std::max<size_t>(fs.neighbours.size(), 1));
        nodal.filmOut = RealView("AtriumThrombosis::filmOut", 8 * nodes);
        Vector f0 = Vector::Zero(5 * nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          f0(i) = chem.prothrombin0;
          f0(i + 2 * nodes) = chem.fibrinogen0;
        }
        nodal.film = RealView("AtriumThrombosis::film", 5 * nodes);
        toDevice(f0.data(), nodal.film);
      }
    }
    toDevice(wallActivation.data(), nodal.activation);
    toDevice(layerSource.data(), nodal.source);
    toDevice(layerSink.data(), nodal.sink);
    return true;
  }

  /**
   * @brief One step of the species: transport along the stored cycle,
   *        reaction in the volume, the film, diffusion (if on) and the values
   *        on the wall.
   * @param phase Snapshot of the end of the step. @param substeps Snapshots
   *        per step. @param replayDt Time between two snapshots.
   */
  void speciesStep(const Nodal& nodal, const RealView& replay, int snapshots, int phase,
    int substeps, Real replayDt, Real dt, const Chemistry& chem, const Parameters& P)
  {
    advectSpecies(nodal, replay, snapshots, phase, substeps, replayDt,
      chem.prothrombin0, Real(0), chem.fibrinogen0, Real(0));
    // tau_R is frozen at its cyclic steady state by default: it is a property
    // of the flow, which the species phase replays unchanged, so re-advecting
    // it can only add drift to a field that is supposed to be stationary --
    // and that drift moves the denominator of I_dist and the E(tau_R) of the
    // wall law while the chemistry is running. tau_freeze=0 keeps advecting
    // it, which is the way to see whether the spin-up really converged.
    if (nodal.residence.extent(0) > 0 && !P.residenceFreeze)
    {
      advectResidence(nodal, replay, snapshots, phase, substeps, replayDt, dt,
        P.residenceMax);
      wallResidence(nodal);
    }
    reactSpecies(nodal, chem, dt, P.xaFlux, P.thrombomodulin);
    if (nodal.filmDelta.extent(0) > 0)
      filmSpecies(nodal, chem, dt, P.xaFlux, P.thrombomodulin, P.residenceHalf);
    if (P.diffusion)
      diffuseSpecies(nodal, dt, chem.diffusivity);
    wallSpecies(nodal);
  }

  /// @brief Mean tau_R over the wall of the region and over the rest of the
  ///        wall (s). The contrast between the two is what the module is for.
  void measureResidence(const Nodal& d, Real& inRegion, Real& offRegion)
  {
    const int nodes = d.nodes;
    const auto residence = d.residence;
    const auto interior = d.interior;
    const auto region = d.region;
    const auto area = d.filmArea;
    const bool weighted = area.extent(0) > 0;
    Real sr = 0, wr = 0, sb = 0, wb = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::measureResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& ar, Real& br, Real& ab, Real& bb) {
        if (interior(i))
          return;
        const Real w = weighted ? area(i) : Real(1);
        if (!(w > 0))
          return;
        if (region(i))
        {
          ar += w * residence(i);
          br += w;
        }
        else
        {
          ab += w * residence(i);
          bb += w;
        }
      },
      sr, wr, sb, wb);
    inRegion = wr > 0 ? sr / wr : Real(0);
    offRegion = wb > 0 ? sb / wb : Real(0);
  }

  /**
   * @brief min_LAA P over the VOLUME of the appendage (mol/m^3), the companion
   *        of the film minimum: the film burns first, the volume behind it is
   *        the reservoir that either refills it or does not. The protocol of
   *        section 7 reads this against I_dist to tell a sub-threshold regime
   *        (P stays at P_0) from a substrate-limited one (P collapses).
   */
  Real volumeProthrombinFloor(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto species = d.species;
    const auto region = d.region;
    Real lowest = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::minProthrombin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real P = region(i) ? species(i) : Real(1e30);
        if (P < m)
          m = P;
      },
      ::Kokkos::Min<Real>(lowest));
    return lowest < 1e29 ? lowest : Real(0);
  }

  /// @brief measure() with the film: maxima over both, fibrin of both.
  Coagulation measureAll(const Nodal& nodal, Real burst, FilmMeasure& film)
  {
    Coagulation m = measure(nodal, burst);
    film = measureFilm(nodal);
    m.maxThrombin = std::max(m.maxThrombin, film.maxThrombin);
    m.maxThrombinRegion = std::max(m.maxThrombinRegion, film.maxThrombinRegion);
    m.fibrin += film.fibrin;
    m.fibrinRegion += film.fibrinRegion;
    return m;
  }
}

/**
   * @brief Entry (i, k) of E - eta_d grad u^n at a point: E from the vertex
   *        values of its row i, grad u^n that of the cell.
   */
template <class VectorField, class ScalarField>
struct StressEntry
{
    VectorField row; ///< Row i of E.
    ScalarField etaD; ///< eta_d.
    VectorField old; ///< u^n.
    ::Rodin::Index i, k;

    KOKKOS_INLINE_FUNCTION Real operator()(
      const ::Rodin::Kokkos::View<::Rodin::Geometry::Point>& point) const
    {
      return row.getValue(point)(k) -
        etaD.getValue(point) * old.u.interpolateJacobian(point)(i, k);
    }
};

/// @brief Writes and reads the checkpoint of a run (see the file header).
struct Checkpoint
{
    static constexpr char magic[8] = {'A', 'T', 'R', 'C', 'K', 'P', 'T', '1'};

    template <class T>
    static void put(std::ofstream& f, const T& x)
    {
      static_assert(std::is_trivially_copyable_v<T>);
      f.write(reinterpret_cast<const char*>(&x), sizeof(T));
    }

    template <class T>
    static void get(std::ifstream& f, T& x)
    {
      static_assert(std::is_trivially_copyable_v<T>);
      f.read(reinterpret_cast<char*>(&x), sizeof(T));
    }

    static void putVector(std::ofstream& f, const Real* x, std::uint64_t n)
    {
      put(f, n);
      f.write(
        reinterpret_cast<const char*>(x), static_cast<std::streamsize>(n * sizeof(Real)));
    }

    static bool getVector(std::ifstream& f, Real* x, std::uint64_t n)
    {
      std::uint64_t m = 0;
      get(f, m);
      if (m != n)
        return false;
      f.read(reinterpret_cast<char*>(x), static_cast<std::streamsize>(n * sizeof(Real)));
      return static_cast<bool>(f);
    }
};

int main(int argc, char** argv)
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using PointView = ::Rodin::Kokkos::View<::Rodin::Geometry::Point>;

  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumThrombosisPETSc mesh.mesh [key=value ...]"
              << std::endl;
    return EXIT_FAILURE;
  }
  ::Kokkos::ScopeGuard runtime(argc, argv);
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  {
    const Parameters P = parse(argc, argv);
    const Fluid fluid = P.fluid;
    const bool elastic = fluid == Fluid::Viscoelastic || fluid == Fluid::Thixotropic;
    const bool thixotropic = fluid == Fluid::Thixotropic;

    Rheology model;
    model.lambdaH = P.lambdaH;
    model.etaPlasma = P.etaPlasma;
    model.etaPolymer = model.etaInf - model.etaPlasma;
    model.modulus = model.etaPolymer / model.lambdaH;
    // b(gd) falls to zero with a(gd) near gd_max, which would freeze n in the
    // jets: b keeps its maximum above the shear rate where it peaks.
    {
      Real peak = 0, at = 1e300;
      for (Real gd = 1e-2; gd <= model.gdMax; gd *= 1.02)
      {
        const Real b = model.fragmentationRaw(gd);
        if (b > peak)
        {
          peak = b;
          at = gd;
        }
      }
      model.bPeak = peak;
      model.gdPeak = at;
    }
    const Real inletSize = P.inletSize > 0 ? P.inletSize : model.steadySize(0);
    const Real initialSize = P.initialSize < 0
      ? model.steadySize(0)
      : (P.initialSize > 0 ? P.initialSize : inletSize);
    std::cout << "[fluid] " << P.fluidName << "  stabilisation "
              << (P.residual ? "asgs" : "split");
    if (fluid == Fluid::Newtonian)
      std::cout << "  mu = " << P.mu << " Pa s";
    else
    {
      std::cout << "  eta_CY(0) = " << model.viscosity(0)
                << "  eta_CY(inf) = " << model.etaInf << " Pa s";
    }
    if (elastic)
    {
      std::cout << "  G = " << model.modulus
                << " Pa  lambda(0) = " << model.steadyRelaxation(0)
                << " s  lambda_H = " << model.lambdaH
                << " s  n_st(0) = " << model.steadySize(0);
    }
    if (thixotropic)
    {
      std::cout << "  n_in = " << inletSize << "  n_init = " << initialSize
                << "  b floor = " << model.bPeak << " 1/s above " << model.gdPeak
                << " 1/s";
    }
    std::cout << std::endl;

    // Labels of the Atrium meshes.
    constexpr Attribute wall = 4;
    constexpr Attribute mitral = 6;
    constexpr std::array<Attribute, 4> veins{1, 2, 3, 5};

    Mesh host;
    host.load(argv[1], IO::FileFormat::MEDIT);
    if (host.getDimension() != 3 || host.getCellCount() == 0 ||
      host.getPolytopeCount(Polytope::Type::Tetrahedron) != host.getCellCount())
    {
      std::cerr << argv[1]
                << " is not a tetrahedral mesh of the fluid (a Git LFS pointer, "
                << "or a combined fluid-solid mesh?)." << std::endl;
      return EXIT_FAILURE;
    }
    host.scale(P.scale);
    // Face to cell incidence for the boundary; the remaining incidences for the
    // host space of the XDMF output.
    for (size_t d = 1; d <= 3; ++d)
    {
      for (size_t e = 0; e < d; ++e)
      {
        host.getConnectivity().compute(d, e);
        host.getConnectivity().compute(e, d);
      }
    }
    const Mesh<DeviceContext> mesh(DeviceContext{}, host);

    H1 vh(std::integral_constant<size_t, 1>{}, mesh, 3);
    H1 qh(std::integral_constant<size_t, 1>{}, mesh);
    PETSc::Variational::TrialFunction u(vh);
    PETSc::Variational::TrialFunction p(qh);
    PETSc::Variational::TestFunction v(vh);
    PETSc::Variational::TestFunction q(qh);
    u.setName("u");
    p.setName("p");
    // Device test functions of the diagnostic forms, kept on the host.
    TestFunction vk(vh);
    TestFunction qk(qh);

    const size_t nodes = host.getVertexCount();
    const size_t cells = host.getCellCount();
    if (vh.getSize() != 3 * nodes || qh.getSize() != nodes)
    {
      std::cerr << "The P1 spaces are not numbered by vertex." << std::endl;
      return EXIT_FAILURE;
    }
    using HostVector = Math::Vector<Real>;
    GridFunction velocity(vh);
    GridFunction pressure(qh);
    GridFunction viscosity(qh);
    GridFunction shearRate(qh);
    GridFunction relaxation(qh);
    GridFunction aggregate(qh);
    GridFunction trace(qh);
    GridFunction stress(qh);
    GridFunction increment(qh);
    GridFunction extra0(vh);
    GridFunction extra1(vh);
    GridFunction extra2(vh);
    GridFunction psiDiagonal(vh);
    GridFunction psiOffDiagonal(vh);
    // Convecting velocity u* and history of the time derivative.
    GridFunction advecting(vh);
    GridFunction past(vh);
    velocity = Zero(3);
    pressure = 0.0;
    increment.setData(HostVector(HostVector::Zero(nodes)));
    viscosity.setData(HostVector(HostVector::Constant(
      nodes, fluid == Fluid::Newtonian ? P.mu : model.viscosity(0))));
    shearRate.setData(HostVector(HostVector::Zero(nodes)));
    relaxation.setData(
      HostVector(HostVector::Constant(nodes, model.steadyRelaxation(0))));
    aggregate.setData(HostVector(HostVector::Constant(nodes, initialSize)));
    trace.setData(HostVector(HostVector::Constant(nodes, 3)));
    stress.setData(HostVector(HostVector::Zero(nodes)));
    extra0.setData(HostVector(HostVector::Zero(3 * nodes)));
    extra1.setData(HostVector(HostVector::Zero(3 * nodes)));
    extra2.setData(HostVector(HostVector::Zero(3 * nodes)));
    psiDiagonal.setData(HostVector(HostVector::Zero(3 * nodes)));
    psiOffDiagonal.setData(HostVector(HostVector::Zero(3 * nodes)));
    std::cout << "[mesh] " << argv[1] << "  cells=" << cells << " vertices=" << nodes
              << " unknowns=" << (vh.getSize() + qh.getSize()) << std::endl;

    // Vertex data of the rheology kernels, indexed as the data of the grid
    // functions: by the degree of freedom of the vertex in the scalar space,
    // which is numbered by cell and is not the index of the vertex.
    Nodal nodal;
    HostVector lumpedVolume = HostVector::Zero(nodes);
    std::vector<char> interiorMask(nodes, 1), regionMask(nodes, 0);
    // Kept for the layer of the species, built once after the flow stage.
    std::vector<int> hostOffsets, hostIncident, hostCellVertices;
    {
      std::vector<int> dof(nodes);
      {
        std::vector<char> taken(nodes, 0);
        for (size_t i = 0; i < nodes; ++i)
        {
          const auto& scalar = qh.getDOFs(0, i);
          const auto& vector = vh.getDOFs(0, i);
          const size_t d = static_cast<size_t>(scalar(0));
          bool valid = scalar.size() == 1 && vector.size() == 3 && d < nodes && !taken[d];
          for (size_t r = 0; valid && r < 3; ++r)
            valid = static_cast<size_t>(vector(r)) == d + r * nodes;
          if (!valid)
          {
            std::cerr << "Unexpected numbering of the P1 spaces at vertex " << i
                      << std::endl;
            return EXIT_FAILURE;
          }
          taken[d] = 1;
          dof[i] = static_cast<int>(d);
        }
      }
      std::vector<int> cv(4 * cells);
      std::vector<Real> x(3 * nodes);
      std::vector<int> offsets(nodes + 1, 0);
      for (size_t c = 0; c < cells; ++c)
      {
        const auto& key = host.getConnectivity().getPolytope(3, c);
        for (std::uint8_t a = 0; a < 4; ++a)
        {
          cv[4 * c + a] = dof[key(a)];
          ++offsets[dof[key(a)] + 1];
        }
      }
      for (size_t i = 0; i < nodes; ++i)
      {
        const auto X = host.getVertexCoordinates(i);
        for (size_t k = 0; k < 3; ++k)
          x[dof[i] + k * nodes] = X(k);
        offsets[i + 1] += offsets[i];
      }
      std::vector<int> incident(4 * cells);
      std::vector<int> next(offsets.begin(), offsets.end() - 1);
      for (size_t c = 0; c < cells; ++c)
      {
        Real e[3][3];
        for (int a = 1; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
            e[a - 1][k] = x[cv[4 * c + a] + k * nodes] - x[cv[4 * c] + k * nodes];
        }
        const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
          e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
          e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
        for (int a = 0; a < 4; ++a)
        {
          incident[next[cv[4 * c + a]]++] = static_cast<int>(c);
          lumpedVolume(cv[4 * c + a]) += std::abs(det) / 24;
        }
      }
      nodal.nodes = static_cast<int>(nodes);
      nodal.cells = static_cast<int>(cells);
      nodal.cellVertices = upload("AtriumThrombosis::cellVertices", cv.data(), cv.size());
      nodal.coordinates = upload("AtriumThrombosis::coordinates", x.data(), x.size());
      nodal.nodeOffsets =
        upload("AtriumThrombosis::nodeOffsets", offsets.data(), offsets.size());
      nodal.nodeCells =
        upload("AtriumThrombosis::nodeCells", incident.data(), incident.size());
      nodal.volume = upload("AtriumThrombosis::volume", lumpedVolume.data(), nodes);
      hostOffsets = offsets;
      hostIncident = incident;
      hostCellVertices = cv;
      // Cell across each face, for the walk of advect(): faces are matched by
      // their sorted vertices; the unmatched ones are on the boundary.
      if (nodes >= (size_t(1) << 21))
      {
        std::cerr << "More than 2^21 vertices." << std::endl;
        return EXIT_FAILURE;
      }
      const auto faceKey = [](std::uint64_t a, std::uint64_t b, std::uint64_t c) {
        if (a > b)
          std::swap(a, b);
        if (b > c)
          std::swap(b, c);
        if (a > b)
          std::swap(a, b);
        return (a << 42) | (b << 21) | c;
      };
      std::vector<int> neighbours(4 * cells, -1);
      {
        std::unordered_map<std::uint64_t, int> open;
        open.reserve(2 * cells);
        for (size_t c = 0; c < cells; ++c)
        {
          for (int a = 0; a < 4; ++a)
          {
            const std::uint64_t key = faceKey(
              cv[4 * c + (a + 1) % 4], cv[4 * c + (a + 2) % 4], cv[4 * c + (a + 3) % 4]);
            const auto found = open.find(key);
            if (found == open.end())
              open.emplace(key, static_cast<int>(4 * c + a));
            else
            {
              neighbours[4 * c + a] = found->second / 4;
              neighbours[found->second] = static_cast<int>(c);
              open.erase(found);
            }
          }
        }
        for (Index f = 0; f < host.getFaceCount(); ++f)
        {
          if (!host.isBoundary(f))
            continue;
          const auto attribute = host.getAttribute(2, f);
          if (!attribute || *attribute == wall)
            continue;
          const auto& key = host.getConnectivity().getPolytope(2, f);
          const auto found = open.find(faceKey(dof[key(0)], dof[key(1)], dof[key(2)]));
          if (found != open.end())
            neighbours[found->second] = -2;
        }
      }
      nodal.cellNeighbours =
        upload("AtriumThrombosis::cellNeighbours", neighbours.data(), neighbours.size());
      // Normal of a boundary at its vertices: the dominant direction of the
      // sum of |f| n n^T over its faces at the vertex, which needs no
      // orientation of the faces.
      const auto vertexNormals = [&](auto&& selected, size_t& count) {
        std::vector<Real> spread(6 * nodes, 0);
        for (Index f = 0; f < host.getFaceCount(); ++f)
        {
          if (!host.isBoundary(f))
            continue;
          const auto attribute = host.getAttribute(2, f);
          if (!attribute || !selected(*attribute))
            continue;
          const auto& key = host.getConnectivity().getPolytope(2, f);
          Real a[3], b[3];
          for (int k = 0; k < 3; ++k)
          {
            a[k] = x[dof[key(1)] + k * nodes] - x[dof[key(0)] + k * nodes];
            b[k] = x[dof[key(2)] + k * nodes] - x[dof[key(0)] + k * nodes];
          }
          const Real n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]};
          const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
          if (!(twice > 0))
            continue;
          for (std::uint8_t c = 0; c < 3; ++c)
          {
            Real* t = &spread[6 * dof[key(c)]];
            t[0] += n[0] * n[0] / twice;
            t[1] += n[1] * n[1] / twice;
            t[2] += n[2] * n[2] / twice;
            t[3] += n[0] * n[1] / twice;
            t[4] += n[0] * n[2] / twice;
            t[5] += n[1] * n[2] / twice;
          }
        }
        std::vector<Real> normals(3 * nodes, 0);
        count = 0;
        for (size_t i = 0; i < nodes; ++i)
        {
          const Real* t = &spread[6 * i];
          if (!(t[0] + t[1] + t[2] > 0))
            continue;
          Tensor m, vectors;
          m.a[0][0] = t[0];
          m.a[1][1] = t[1];
          m.a[2][2] = t[2];
          m.a[0][1] = m.a[1][0] = t[3];
          m.a[0][2] = m.a[2][0] = t[4];
          m.a[1][2] = m.a[2][1] = t[5];
          Real values[3];
          eigen(m, values, vectors);
          const int k = values[0] >= values[1] && values[0] >= values[2]
            ? 0
            : (values[1] >= values[2] ? 1 : 2);
          for (int c = 0; c < 3; ++c)
            normals[i + c * nodes] = vectors.a[c][k];
          ++count;
        }
        return normals;
      };
      size_t wallNodes = 0, veinNodes = 0;
      const auto wallNormal =
        vertexNormals([&](Attribute attribute) { return attribute == wall; }, wallNodes);
      const auto veinNormal = vertexNormals(
        [&](Attribute attribute) {
          return std::find(veins.begin(), veins.end(), attribute) != veins.end();
        },
        veinNodes);
      nodal.wallNormal =
        upload("AtriumThrombosis::wallNormal", wallNormal.data(), wallNormal.size());
      for (size_t i = 0; i < nodes; ++i)
      {
        interiorMask[i] = wallNormal[i] == 0 && wallNormal[i + nodes] == 0 &&
          wallNormal[i + 2 * nodes] == 0;
        Real r2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real dx = x[i + k * nodes] - P.scale * P.region[k];
          r2 += dx * dx;
        }
        regionMask[i] = P.region[3] > 0 && r2 < P.scale * P.scale * P.region[3] * P.region[3];
      }
      nodal.veinNormal =
        upload("AtriumThrombosis::veinNormal", veinNormal.data(), veinNormal.size());
      nodal.psiIn = RealView("AtriumThrombosis::psiIn", 6 * nodes);
      nodal.sizeIn = RealView("AtriumThrombosis::sizeIn", nodes);
      if (P.tracers && P.region[3] > 0)
      {
        size_t inside = 0;
        for (size_t i = 0; i < nodes; ++i)
          inside += regionMask[i] ? 1 : 0;
        std::cout << "[tracers] region: " << inside << " vertices" << std::endl;
      }
      if (P.tracers)
      {
        std::cout << "[tracers] wall vertices take the mean of their neighbours off the wall"
                  << std::endl;
      }
      std::cout << "[mesh] wall vertices = " << wallNodes
                << "  vein vertices = " << veinNodes << std::endl;
      nodal.cellGradient = RealView("AtriumThrombosis::cellGradient", 10 * cells);
      nodal.velocity = RealView("AtriumThrombosis::velocity", 3 * nodes);
      nodal.gradient = RealView("AtriumThrombosis::gradient", 9 * nodes);
      nodal.shearRate = RealView("AtriumThrombosis::shearRate", nodes);
      nodal.viscosity = RealView("AtriumThrombosis::viscosity", nodes);
      nodal.increment = RealView("AtriumThrombosis::increment", nodes);
      nodal.sizeAdvected = RealView("AtriumThrombosis::sizeAdvected", nodes);
      nodal.psiAdvected = RealView("AtriumThrombosis::psiAdvected", 6 * nodes);
      nodal.sizePredicted = RealView("AtriumThrombosis::sizePredicted", nodes);
      nodal.psiPredicted = RealView("AtriumThrombosis::psiPredicted", 6 * nodes);
      nodal.relaxation = RealView("AtriumThrombosis::relaxation", nodes);
      nodal.size = RealView("AtriumThrombosis::size", nodes);
      nodal.psi = RealView("AtriumThrombosis::psi", 6 * nodes);
      nodal.trace = RealView("AtriumThrombosis::trace", nodes);
      nodal.stress = RealView("AtriumThrombosis::stress", nodes);
      nodal.extra0 = RealView("AtriumThrombosis::extra0", 3 * nodes);
      nodal.extra1 = RealView("AtriumThrombosis::extra1", 3 * nodes);
      nodal.extra2 = RealView("AtriumThrombosis::extra2", 3 * nodes);
      nodal.density = RealView("AtriumThrombosis::density", 4 * nodes);
      if (P.tracers)
      {
        nodal.tracer = RealView("AtriumThrombosis::tracer", 3 * nodes);
        nodal.tracerAdvected = RealView("AtriumThrombosis::tracerAdvected", 3 * nodes);
      }
      if (P.tracers || P.species)
        nodal.scalarStress = RealView("AtriumThrombosis::scalarStress", nodes);
      if (P.species)
      {
        nodal.tawss = RealView("AtriumThrombosis::tawss", nodes);
        nodal.wallShear = RealView("AtriumThrombosis::wallShear", nodes);
        nodal.activation = RealView("AtriumThrombosis::activation", nodes);
        nodal.source = RealView("AtriumThrombosis::source", nodes);
        nodal.sink = RealView("AtriumThrombosis::sink", nodes);
        nodal.species = RealView("AtriumThrombosis::species", 4 * nodes);
        nodal.speciesAdvected = RealView("AtriumThrombosis::speciesAdvected", 4 * nodes);
        nodal.fibrin = RealView("AtriumThrombosis::fibrin", nodes);
        if (P.residence || P.residenceHalf > 0)
        {
          nodal.residence = RealView("AtriumThrombosis::residence", nodes);
          nodal.residenceAdvected =
            RealView("AtriumThrombosis::residenceAdvected", nodes);
        }
        std::vector<int> inside(nodes), off(nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          inside[i] = regionMask[i] ? 1 : 0;
          off[i] = interiorMask[i] ? 1 : 0;
        }
        nodal.region = upload("AtriumThrombosis::region", inside.data(), nodes);
        nodal.interior = upload("AtriumThrombosis::interior", off.data(), nodes);
      }
      ::Kokkos::deep_copy(nodal.size, initialSize);
      ::Kokkos::deep_copy(nodal.relaxation, model.steadyRelaxation(0));
    }

    // Areas of the openings, and the functionals that give the flow rates and
    // the mean pressure of the mitral plane: int_G phi n and int_G psi, assembled
    // once on the device and kept on the host.
    const BoundaryNormal normal(mesh);
    LinearForm veinFlux(vk);
    LinearForm mitralFlux(vk);
    LinearForm veinMean(qk);
    LinearForm mitralMean(qk);
    veinFlux = BoundaryIntegral(normal, vk).over(veins[0], veins[1], veins[2], veins[3]);
    mitralFlux = BoundaryIntegral(normal, vk).over(mitral);
    veinMean =
      BoundaryIntegral(RealFunction(1), qk).over(veins[0], veins[1], veins[2], veins[3]);
    mitralMean = BoundaryIntegral(RealFunction(1), qk).over(mitral);
    veinFlux.assemble();
    mitralFlux.assemble();
    veinMean.assemble();
    mitralMean.assemble();
    const auto veinFluxHost = veinFlux.getVector().toHost();
    const auto mitralFluxHost = mitralFlux.getVector().toHost();
    const auto veinMeanHost = veinMean.getVector().toHost();
    // Lumped area of a vertex of the wall, for the dose of the layer.
    LinearForm wallMean(qk);
    wallMean = BoundaryIntegral(RealFunction(1), qk).over(wall);
    wallMean.assemble();
    const auto wallAreaHost = wallMean.getVector().toHost();
    const auto mitralMeanHost = mitralMean.getVector().toHost();
    const Real veinArea = veinMeanHost.sum();
    const Real mitralArea = mitralMeanHost.sum();
    const Real volume = host.getVolume();
    const Real h = std::cbrt(volume / static_cast<Real>(cells));
    std::cout << "[boundary] venous area = " << veinArea
              << " m^2  mitral area = " << mitralArea << " m^2  volume = " << 1e6 * volume
              << " mL  mean cell size = " << 1e3 * h << " mm" << std::endl;
    if (!(veinArea > 0) || !(mitralArea > 0))
    {
      std::cerr << "No venous or mitral faces: labels 1, 2, 3, 5 and 6 are expected."
                << std::endl;
      return EXIT_FAILURE;
    }

    // Lumped ventricle, on the host. It reads the mean pressure of the mitral
    // plane at the last step as its atrial pressure.
    Real atrialPressure = P.rampCycles > 0 ? Real(0) : P.inletPressureMean;
    Ventricle::Input input = ventricleInput(P.period, &atrialPressure);
    Ventricle ventricle(input);
    {
      Ventricle::State s0;
      s0.t = 0.0;
      s0.y = 0.0;
      s0.v = 0.0;
      s0.pv = atrialPressure - 100.0;
      s0.par = 11000.0;
      s0.pd = 10000.0;
      s0.w = input.m0(s0.ec);
      ventricle.setMaxIterations(200)
        .setAbsoluteTolerance(1.0e-8)
        .setRelativeTolerance(1.0e-8)
        .setStepTolerance(1.0e-10)
        .setDampingFactor(1.0);
      ventricle.initialize(s0);
    }

    // Restart: flow, history, ventricle and, for the same fluid, psi and n.
    const Real dt = P.period / static_cast<Real>(P.steps);
    size_t stepOffset = 0;
    HostVector previousVelocity = HostVector::Zero(3 * nodes); // u^{n-1}
    if (!P.restart.empty())
    {
      std::ifstream f(P.restart, std::ios::binary);
      char magic[8] = {};
      f.read(magic, 8);
      std::uint64_t savedNodes = 0, savedStep = 0;
      std::int32_t savedFluid = -1;
      Real savedDt = 0, savedPressure = 0;
      Checkpoint::get(f, savedNodes);
      Checkpoint::get(f, savedStep);
      Checkpoint::get(f, savedFluid);
      Checkpoint::get(f, savedDt);
      Checkpoint::get(f, savedPressure);
      if (!f || std::string(magic, 8) != std::string(Checkpoint::magic, 8))
      {
        std::cerr << "Cannot read the checkpoint " << P.restart << std::endl;
        return EXIT_FAILURE;
      }
      if (savedNodes != nodes || std::abs(savedDt - dt) > 1e-12 * dt)
      {
        std::cerr << "The checkpoint " << P.restart
                  << " is of another mesh or time step (" << savedNodes
                  << " vertices, dt = " << savedDt << " s)" << std::endl;
        return EXIT_FAILURE;
      }
      HostVector un(3 * nodes), psi(6 * nodes), size(nodes);
      bool ok = Checkpoint::getVector(f, un.data(), 3 * nodes) &&
        Checkpoint::getVector(f, previousVelocity.data(), 3 * nodes) &&
        Checkpoint::getVector(f, psi.data(), 6 * nodes) &&
        Checkpoint::getVector(f, size.data(), nodes);
      Ventricle::State state;
      Ventricle::History history;
      std::uint8_t hasOlder = 0;
      Checkpoint::get(f, state);
      Checkpoint::get(f, history.n);
      Checkpoint::get(f, history.nm1);
      Checkpoint::get(f, hasOlder);
      if (hasOlder)
      {
        Ventricle::State older;
        Checkpoint::get(f, older);
        history.nm2 = older;
      }
      std::uint64_t unknowns = 0;
      Checkpoint::get(f, unknowns);
      Ventricle::DenseVector x(static_cast<Eigen::Index>(unknowns));
      f.read(reinterpret_cast<char*>(x.data()),
        static_cast<std::streamsize>(unknowns * sizeof(Real)));
      if (!ok || !f)
      {
        std::cerr << "The checkpoint " << P.restart << " is incomplete" << std::endl;
        return EXIT_FAILURE;
      }
      // Tracers, appended to the checkpoints of runs with tracers=1.
      bool tracersRead = false;
      {
        char tag[4] = {};
        f.read(tag, 4);
        if (f && std::string(tag, 4) == "TRC1")
        {
          HostVector tr(3 * nodes);
          if (!Checkpoint::getVector(f, tr.data(), 3 * nodes))
          {
            std::cerr << "The tracers of the checkpoint " << P.restart
                      << " are incomplete" << std::endl;
            return EXIT_FAILURE;
          }
          if (P.tracers)
          {
            toDevice(tr.data(), nodal.tracer);
            tracersRead = true;
          }
        }
      }
      if (P.tracers)
      {
        std::cout << "[restart] tracers "
                  << (tracersRead ? "from the file" : "start at zero") << std::endl;
      }
      velocity.setData(un);
      ventricle.restore(state, history, x, ventricle.getReport());
      atrialPressure = savedPressure;
      stepOffset = savedStep;
      const bool sameFluid = savedFluid == static_cast<std::int32_t>(fluid);
      if (elastic && sameFluid)
      {
        toDevice(psi.data(), nodal.psi);
        toDevice(size.data(), nodal.size);
        aggregate.setData(size);
      }
      std::cout << "[restart] " << P.restart << ": step " << savedStep
                << ", t = " << savedStep * dt << " s"
                << (elastic ? (sameFluid ? ", psi and n from the file"
                                         : ", psi = 0 and n = n_init (other fluid)")
                            : "")
                << std::endl;
    }
    const auto writeCheckpoint = [&](size_t step, const HostVector& un) {
      const std::string name = P.output + ".restart";
      {
        std::ofstream f(name + ".tmp", std::ios::binary);
        f.write(Checkpoint::magic, 8);
        Checkpoint::put(f, static_cast<std::uint64_t>(nodes));
        Checkpoint::put(f, static_cast<std::uint64_t>(step));
        Checkpoint::put(f, static_cast<std::int32_t>(fluid));
        Checkpoint::put(f, dt);
        Checkpoint::put(f, atrialPressure);
        const HostVector psi = toHost(nodal.psi), size = toHost(nodal.size);
        Checkpoint::putVector(f, un.data(), 3 * nodes);
        Checkpoint::putVector(f, previousVelocity.data(), 3 * nodes);
        Checkpoint::putVector(f, psi.data(), 6 * nodes);
        Checkpoint::putVector(f, size.data(), nodes);
        const auto& history = ventricle.getHistory();
        Checkpoint::put(f, ventricle.getState());
        Checkpoint::put(f, history.n);
        Checkpoint::put(f, history.nm1);
        const std::uint8_t hasOlder = history.nm2.has_value() ? 1 : 0;
        Checkpoint::put(f, hasOlder);
        if (hasOlder)
          Checkpoint::put(f, *history.nm2);
        const auto& x = ventricle.getUnknowns();
        Checkpoint::put(f, static_cast<std::uint64_t>(x.size()));
        f.write(reinterpret_cast<const char*>(x.data()),
          static_cast<std::streamsize>(x.size() * sizeof(Real)));
        if (P.tracers)
        {
          const HostVector tr = toHost(nodal.tracer);
          f.write("TRC1", 4);
          Checkpoint::putVector(f, tr.data(), 3 * nodes);
        }
      }
      std::rename((name + ".tmp").c_str(), name.c_str());
    };

    GridFunction age(qh);
    GridFunction accumulation(qh);
    GridFunction peakStress(qh);
    GridFunction scalarStress(qh);
    if (P.tracers)
    {
      const auto zero = HostVector(HostVector::Zero(nodes));
      age.setData(zero);
      accumulation.setData(zero);
      peakStress.setData(zero);
      scalarStress.setData(zero);
    }
    const Real ageThreshold = P.ageThreshold > 0 ? P.ageThreshold : 3 * P.period;
    GridFunction thrombinField(qh);
    GridFunction fibrinField(qh);
    GridFunction prothrombinField(qh);
    GridFunction factorXaField(qh);
    GridFunction activationField(qh);
    GridFunction filmThrombinField(qh); ///< T of the film (mol/m^3), 0 off it.
    GridFunction filmFibrinField(qh);   ///< delta F of the film (mol/m^2).
    GridFunction residenceField(qh);    ///< tau_R (s).
    Chemistry chem;
    chem.xaFloor = P.xaFloor;
    chem.xaRate = P.xaRate;
    chem.xaDecay = P.xaDecay;
    chem.xiRate = P.xiRate;
    chem.amplification = P.amplification;
    chem.amplificationHalf = P.amplificationHalf;
    chem.inhibition = P.inhibition;
    chem.conversion = P.conversion;
    chem.conversionHalf = P.conversionHalf;
    chem.prothrombin0 = P.prothrombin0;
    chem.antithrombin0 = P.antithrombin0;
    chem.fibrinogen0 = P.fibrinogen0;
    chem.prothrombinRef = P.prothrombin0;
    chem.diffusivity = P.diffusivity;
    chem.v21 = P.v21;
    chem.thrombomodulinHalf = P.thrombomodulinHalf;
    chem.thrombomodulinFloor = P.thrombomodulinFloor;
    chem.proteinC = P.proteinC;
    chem.diffusivityXa = P.diffusivityXa;
    chem.thrombinOccupancy = P.occupancyIIa;
    chem.xaOccupancy = P.occupancyXa;
    chem.heparinIIa = P.heparinIIa;
    chem.heparinXa = P.heparinXa;
    chem.warfarin = P.warfarin;
    if (P.xaShare >= 0)
    {
      // The iso-dynamic axis of section 6: hold k_a + g(1 - eps) at what k_a
      // alone was calibrated to, and move the share f of it onto the Xa route,
      // with g = kappa k_XI/k_dX. f = 0 is pure k_a (version 1), f = 1 is the
      // k_a = 0 that version 2.1 used and that version 2.2 abandons. The total
      // is whatever k_a was given.
      const Real total = chem.amplification;
      chem.amplification = (1 - P.xaShare) * total;
      chem.xiRate = P.xaShare * total * chem.xaDecay /
        ((1 - chem.xaFloor) * chem.xaRate);
      std::cout << "[species] iso-dynamic axis f = " << P.xaShare << ": k_a = "
                << chem.amplification << " 1/s, k_XI = " << chem.xiRate
                << " 1/s, with k_a + g(1 - eps) = " << total << " 1/s"
                << std::endl;
    }
    if (P.species && P.v21 && !P.film)
    {
      std::cerr << "v21 puts thrombomodulin in the film (chi of eq. 20); "
                   "it cannot run with film=0." << std::endl;
      return EXIT_FAILURE;
    }
    if (P.species)
    {
      const auto zero = HostVector(HostVector::Zero(nodes));
      thrombinField.setData(zero);
      fibrinField.setData(zero);
      factorXaField.setData(zero);
      activationField.setData(zero);
      filmThrombinField.setData(zero);
      filmFibrinField.setData(zero);
      residenceField.setData(zero);
      prothrombinField.setData(HostVector(HostVector::Constant(nodes, chem.prothrombin0)));
      if (chem.antithrombin0 < chem.prothrombin0)
      {
        std::cerr << "The closure of the antithrombin needs a0 >= p0." << std::endl;
        return EXIT_FAILURE;
      }
    }
    IO::XDMF xdmf(P.output);
    {
      auto grid = xdmf.grid();
      grid.setMesh(mesh).add("velocity", velocity).add("pressure", pressure);
      grid.add("shear_rate", shearRate).add("viscosity", viscosity);
      if (elastic)
      {
        grid.add("relaxation_time", relaxation)
          .add("aggregate_size", aggregate)
          .add("trace_conformation", trace)
          .add("elastic_stress", stress)
          .add("psi_diagonal", psiDiagonal)
          .add("psi_off_diagonal", psiOffDiagonal);
      }
      if (P.tracers)
      {
        grid.add("age", age)
          .add("stress_accumulation", accumulation)
          .add("max_stress", peakStress)
          .add("scalar_stress", scalarStress);
      }
      if (P.species)
      {
        grid.add("thrombin", thrombinField)
          .add("fibrin", fibrinField)
          .add("prothrombin", prothrombinField)
          .add("factor_xa", factorXaField)
          .add("activation", activationField)
          .add("film_thrombin", filmThrombinField)
          .add("film_fibrin", filmFibrinField);
        if (P.residence || P.residenceHalf > 0)
          grid.add("residence", residenceField);
      }
    }
    xdmf.write(stepOffset * dt).flush();
    std::ofstream csv(P.output + ".csv");
    csv << "t,cycle,pVenous,pOut,valveOpen,qIn,qOut,pInletMean,pOutletMean,"
           "maxSpeedComponent,kineticEnergy,timeDissipation,viscousDissipation,"
           "polymerPower,"
           "elasticEnergy,maxWeissenberg,maxTraceConformation,meanAggregateSize,"
           "rheology,assembly,solve,iterations";
    if (P.tracers)
    {
      csv << ",meanAge,regionMeanAge,regionAgeAbove,meanAccumulation,"
             "regionMeanAccumulation,meanMaxStress,regionMeanMaxStress,"
             "meanScalarStress,maxScalarStress,outflowAge,outflowAccumulation,"
             "outflowMaxStress";
    }
    csv << '\n';

    // Flow problem and solver; the sparsity pattern is the same at every step.
    Problem flow(u, p, v, q);
    PETSc::Solver::KSP solver(flow);
    solver.setType(KSPBCGSL);
    // No divergence tolerance: PETSc tests the intermediate residuals of the
    // BiCG part of BiCGStab(l), which spike by many orders of magnitude in
    // solves that converge.
    solver.setTolerances(
      P.tolerance, Real(1e-50), Real(1e30), static_cast<PetscInt>(P.maxIterations));
    {
      ::PC pc;
      // BiCGStab(4) unless the options choose a method or its degree.
      char type[64] = "";
      PetscBool typed = PETSC_FALSE, given = PETSC_FALSE;
      PetscCallAbort(PETSC_COMM_SELF,
        PetscOptionsGetString(
          PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_type", type, sizeof(type), &typed));
      PetscCallAbort(PETSC_COMM_SELF,
        PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_bcgsl_ell", &given));
      if (!given && (!typed || std::string(type) == KSPBCGSL))
      {
        PetscCallAbort(
          PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_bcgsl_ell", "4"));
      }
      PetscCallAbort(PETSC_COMM_SELF, KSPGetPC(solver.getHandle(), &pc));
      PetscCallAbort(PETSC_COMM_SELF, PCSetType(pc, PCJACOBI));
      // Each step starts from the solution of the previous one.
      PetscCallAbort(
        PETSC_COMM_SELF, KSPSetInitialGuessNonzero(solver.getHandle(), PETSC_TRUE));
    }
    bool fieldSplits = false;
    size_t fallbacks = 0;

    const Real rho = P.rho;
    const Real pi = Math::Constants::pi();
    size_t total = P.cycles * P.steps;
    if (P.endTime > 0)
      total = std::min<size_t>(total, static_cast<size_t>(std::llround(P.endTime / dt)));
    const bool second = P.order == 2;
    const Real dtEff = second ? 2 * dt / 3 : dt; // BDF2: (3/2)(u - past)/dt
    const VectorFunction axis0{Real(1), Real(0), Real(0)};
    const VectorFunction axis1{Real(0), Real(1), Real(0)};
    const VectorFunction axis2{Real(0), Real(0), Real(1)};
    const size_t last = stepOffset + total;
    const size_t checkpointEvery = P.checkpointEvery > 0 ? P.checkpointEvery : P.steps;
    std::chrono::duration<double> rheologyTime{0}, assembly{0}, solve{0};
    bool valveWasOpen = true;
    // One stored cycle for the species: the velocity every replay_every steps
    // of the LAST cycle, and the TAWSS averaged over it.
    const size_t replayEvery = P.replayEvery > 0 ? P.replayEvery : 1;
    const size_t snapshots = P.steps / replayEvery;
    RealView replay;
    size_t recordFrom = 0;
    if (P.species)
    {
      if (snapshots < 4 || P.steps % replayEvery != 0)
      {
        std::cerr << "replay_every must divide steps and leave at least 4 snapshots."
                  << std::endl;
        return EXIT_FAILURE;
      }
      if (total < P.steps)
      {
        std::cerr << "The flow stage must run at least one full cycle to be replayed."
                  << std::endl;
        return EXIT_FAILURE;
      }
      replay = RealView("AtriumThrombosis::replay", 3 * nodes * snapshots);
      recordFrom = last - P.steps; // local step l = step - recordFrom in 1..steps
      const double bytes = 3.0 * nodes * snapshots * sizeof(Real);
      std::cout << "[species] replay: " << snapshots << " snapshots of the last cycle, "
                << 1e-6 * bytes << " MB on the device" << std::endl;
    }
    for (size_t step = stepOffset + 1; step <= last; ++step)
    {
      const Real time = step * dt;
      const Real rampTime = P.rampCycles * P.period;
      const Real ramp = rampTime > 0 && time < rampTime
        ? 0.5 * (1 - std::cos(pi * time / rampTime))
        : Real(1);
      const Real pIn = ramp *
        (P.inletPressureMean +
          P.inletPressureAmplitude * std::sin(2 * pi * time / P.period));

      // Mitral plane: ventricular pressure and valve law, or a prescribed pressure.
      Real pOut = ramp * P.outletPressure;
      Real mitralImpedance = 0;
      bool valveOpen = true;
      if (P.ventricle)
      {
        if (!ventricle.step(dt).converged)
        {
          std::cerr << "The lumped ventricle did not converge at t = " << time
                    << std::endl;
          return EXIT_FAILURE;
        }
        pOut = ventricle.getState().pv;
        valveOpen = atrialPressure > pOut;
        mitralImpedance = mitralArea / (valveOpen ? input.Kat : input.Kp);
      }

      // Time levels of the velocity: u* = 2 u^n - u^{n-1} convects,
      // u^{n+1/2} = (3 u^n - u^{n-1})/2 carries psi and n, (4 u^n - u^{n-1})/3
      // is the history of BDF2; all u^n for order 1.
      const HostVector un = velocity.getData().toHost();
      const HostVector uStar = second ? HostVector(2 * un - previousVelocity) : un;
      advecting.setData(uStar);
      past.setData(second ? HostVector((4 * un - previousVelocity) / 3) : un);

      const auto r0 = std::chrono::steady_clock::now();
      Diagnostics diagnostics;
      if (elastic)
      {
        // Steps 1 to 3: gradient of u^n, advection, prediction.
        toDevice(un.data(), nodal.velocity);
        recoverGradient(nodal);
        inflowValues(nodal, model, thixotropic, P.developedInlet, inletSize);
        if (second)
        {
          const HostVector uHalf = 1.5 * un - 0.5 * previousVelocity;
          toDevice(uHalf.data(), nodal.velocity);
        }
        advect(nodal, dt);
        advanceStructure(
          nodal, nodal.psiPredicted, nodal.sizePredicted, model, thixotropic, dt, P.ptt);
        momentumStress(
          nodal, nodal.psiPredicted, model, fluid, P.mu, dt, P.devss, P.implicit);
      }
      else
      {
        // The viscosity and the stress of CY, from u*.
        toDevice(uStar.data(), nodal.velocity);
        recoverGradient(nodal);
        momentumStress(nodal, nodal.psi, model, fluid, P.mu, dt, P.devss, P.implicit);
        diagnostics = diagnose(nodal, model, false);
      }
      if (P.tracers)
      {
        // Tracers at the feet, with u^{n+1/2} as psi and n.
        if (!elastic)
        {
          const HostVector uHalf = second ? HostVector(1.5 * un - 0.5 * previousVelocity) : un;
          toDevice(uHalf.data(), nodal.velocity);
        }
        advectTracers(nodal, dt);
      }
      viscosity.setData(toHost(nodal.viscosity));
      increment.setData(toHost(nodal.increment));
      extra0.setData(toHost(nodal.extra0));
      extra1.setData(toHost(nodal.extra1));
      extra2.setData(toHost(nodal.extra2));
      const auto r1 = std::chrono::steady_clock::now();

      // Step 4. tau by cell, from u*, the viscosity and the cell volume
      // |det J|/6 of a tetrahedron.
      using VectorView =
        ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(velocity)>>;
      using ScalarView =
        ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(viscosity)>>;
      const VectorView w(advecting);
      const VectorView old(velocity);
      const VectorView row0(extra0);
      const VectorView row1(extra1);
      const VectorView row2(extra2);
      const ScalarView eta(viscosity);
      const ScalarView etaD(increment);
      RealFunction tau(KOKKOS_LAMBDA(const PointView& point)->Real {
        const auto wp = w.getValue(point);
        Real speed2 = 0;
        for (Index i = 0; i < 3; ++i)
          speed2 += wp(i) * wp(i);
        const Real hk = ::Kokkos::cbrt(point.getDistortion() / 6);
        const Real b2 = 4 * speed2 / (hk * hk);
        const Real c = 4 * eta.getValue(point) / (rho * hk * hk);
        return 1 / ::Kokkos::sqrt(b2 + c * c);
      });
      RealFunction pressureTau(KOKKOS_LAMBDA(const PointView& point)->Real {
        const auto wp = w.getValue(point);
        Real speed2 = 0;
        for (Index i = 0; i < 3; ++i)
          speed2 += wp(i) * wp(i);
        const Real hk = ::Kokkos::cbrt(point.getDistortion() / 6);
        const Real b2 = 4 * speed2 / (hk * hk);
        const Real c = 4 * eta.getValue(point) / (rho * hk * hk);
        return 1 / (rho * ::Kokkos::sqrt(b2 + c * c));
      });
      // div E, constant by cell: the force of the residual of the subscales.
      VectorFunction force(
        KOKKOS_LAMBDA(const PointView& point)->Real {
          return row0.u.interpolateDivergence(point);
        },
        KOKKOS_LAMBDA(const PointView& point)->Real {
          return row1.u.interpolateDivergence(point);
        },
        KOKKOS_LAMBDA(const PointView& point)->Real {
          return row2.u.interpolateDivergence(point);
        });
      // Column k of E - eta_d grad u^n, with the cell gradient of u^n.
      using Entry = StressEntry<VectorView, ScalarView>;
      VectorFunction column0(Entry{row0, etaD, old, 0, 0}, Entry{row1, etaD, old, 1, 0},
        Entry{row2, etaD, old, 2, 0});
      VectorFunction column1(Entry{row0, etaD, old, 0, 1}, Entry{row1, etaD, old, 1, 1},
        Entry{row2, etaD, old, 2, 1});
      VectorFunction column2(Entry{row0, etaD, old, 0, 2}, Entry{row1, etaD, old, 1, 2},
        Entry{row2, etaD, old, 2, 2});

      // Galerkin terms, openings and history; then the two diagonal terms of
      // the stabilisation and the two that complete the residual; then the
      // terms of the explicit stress, which each fluid assembles or not.
      const auto galerkin = (rho / dtEff) * Integral(u, v) +
        (0.5 * rho) * Integral(Dot(Mult(Jacobian(u), advecting), v)) -
        (0.5 * rho) * Integral(Dot(u, Mult(Jacobian(v), advecting))) +
        Integral(Mult(viscosity, Jacobian(u)), Jacobian(v)) - Integral(p, Div(v)) +
        Integral(Div(u), q) +
        pIn * BoundaryIntegral(normal, v).over(veins[0], veins[1], veins[2], veins[3]) +
        pOut * BoundaryIntegral(normal, v).over(mitral) +
        P.inletImpedance *
          BoundaryIntegral(u, v).over(veins[0], veins[1], veins[2], veins[3]) +
        mitralImpedance * BoundaryIntegral(Dot(normal, u), Dot(normal, v)).over(mitral) -
        (rho / dtEff) * Integral(past, v);
      const auto diagonal = rho *
          Integral(
            Dot(Mult(tau, Mult(Jacobian(u), advecting)), Mult(Jacobian(v), advecting))) +
        Integral(Dot(Mult(pressureTau, Grad(p)), Grad(q)));
      const auto cross = Integral(Dot(Mult(tau, Grad(p)), Mult(Jacobian(v), advecting))) +
        Integral(Dot(Mult(tau, Mult(Jacobian(u), advecting)), Grad(q)));
      const auto stressResidual =
        Integral(Dot(Mult(tau, force), Mult(Jacobian(v), advecting))) +
        Integral(Dot(Mult(pressureTau, force), Grad(q)));
      const auto stressWeak = Integral(Dot(column0, Mult(Jacobian(v), axis0))) +
        Integral(Dot(column1, Mult(Jacobian(v), axis1))) +
        Integral(Dot(column2, Mult(Jacobian(v), axis2)));
      const auto noSlip = DirichletBC(u, Zero(3)).on(wall);
      if (fluid == Fluid::Newtonian)
      {
        if (P.residual)
          flow = galerkin + diagonal + cross + noSlip;
        else
          flow = galerkin + diagonal + noSlip;
      }
      else if (elastic)
      {
        // E enters as int E : grad v, the adjoint of the vertex gradient.
        if (P.residual)
          flow = galerkin + diagonal + cross + stressWeak - stressResidual + noSlip;
        else
          flow = galerkin + diagonal + stressWeak + noSlip;
      }
      else
      {
        // CY: E enters as int div E . v.
        if (P.residual)
          flow =
            galerkin + diagonal + cross - Integral(force, v) - stressResidual + noSlip;
        else
          flow = galerkin + diagonal - Integral(force, v) + noSlip;
      }

      const auto t0 = std::chrono::steady_clock::now();
      flow.assemble();
      if (!fieldSplits)
      {
        // Named splits u and p for -pc_type fieldsplit; harmless otherwise.
        flow.setFieldSplits();
        fieldSplits = true;
      }
      const auto t1 = std::chrono::steady_clock::now();
      if (P.preconditionerLag > 1)
      {
        // Kept between two set-ups, except when the valve changes the matrix.
        const bool keep =
          (step - 1) % P.preconditionerLag != 0 && valveOpen == valveWasOpen;
        PetscCallAbort(PETSC_COMM_SELF,
          KSPSetReusePreconditioner(solver.getHandle(), keep ? PETSC_TRUE : PETSC_FALSE));
        valveWasOpen = valveOpen;
      }
      flow.solve(solver);
      PetscInt iterations = 0;
      KSPConvergedReason reason;
      PetscCallAbort(PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
      if (reason < 0)
      {
        // BiCGStab(l) can break down: one more attempt, GMRES from a zero guess.
        char type[64] = "";
        PetscBool given = PETSC_FALSE;
        PetscCallAbort(PETSC_COMM_SELF,
          PetscOptionsGetString(
            PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_type", type, sizeof(type), &given));
        std::cerr << "Step " << step << ": " << KSPConvergedReasons[reason]
                  << ", solving again with GMRES" << std::endl;
        PetscCallAbort(
          PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", KSPGMRES));
        PetscBool restart = PETSC_FALSE;
        PetscCallAbort(PETSC_COMM_SELF,
          PetscOptionsHasName(
            PETSC_NULLPTR, PETSC_NULLPTR, "-ksp_gmres_restart", &restart));
        if (!restart)
        {
          PetscCallAbort(PETSC_COMM_SELF,
            PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_gmres_restart", "100"));
        }
        PetscCallAbort(PETSC_COMM_SELF, VecSet(flow.getLinearSystem().getSolution(), 0));
        solver.setType(KSPGMRES);
        flow.solve(solver);
        solver.setType(KSPBCGSL);
        if (given)
        {
          PetscCallAbort(
            PETSC_COMM_SELF, PetscOptionsSetValue(PETSC_NULLPTR, "-ksp_type", type));
        }
        else
        {
          PetscCallAbort(
            PETSC_COMM_SELF, PetscOptionsClearValue(PETSC_NULLPTR, "-ksp_type"));
        }
        PetscCallAbort(
          PETSC_COMM_SELF, KSPGetConvergedReason(solver.getHandle(), &reason));
        ++fallbacks;
      }
      const auto t2 = std::chrono::steady_clock::now();
      PetscCallAbort(
        PETSC_COMM_SELF, KSPGetIterationNumber(solver.getHandle(), &iterations));
      if (reason < 0)
      {
        std::cerr << "The linear solver failed at step " << step << ": "
                  << KSPConvergedReasons[reason] << " after " << iterations
                  << " iterations" << std::endl;
        return EXIT_FAILURE;
      }
      velocity.setData(toHost(u.getSolution().getData()));
      pressure.setData(toHost(p.getSolution().getData()));
      const HostVector uh = velocity.getData().toHost();
      const auto ph = pressure.getData().toHost();

      // Step 5: correction of psi and n with the gradient of the midpoint.
      const auto r2 = std::chrono::steady_clock::now();
      if (elastic)
      {
        const HostVector uMid = second ? HostVector(0.5 * (un + uh)) : uh;
        toDevice(uMid.data(), nodal.velocity);
        recoverGradient(nodal);
        advanceStructure(nodal, nodal.psi, nodal.size, model, thixotropic, dt, P.ptt);
        diagnostics = diagnose(nodal, model, true);
      }
      const bool recording = P.species && step > recordFrom;
      if (P.tracers || recording)
      {
        updateTracers(nodal, model, fluid, P.mu, dt, P.tracers);
        if (P.tracers)
          wallTracers(nodal);
      }
      if (recording)
      {
        // tau_s at a vertex of the wall is |tau_w|: recoverGradient() leaves a
        // simple shear there.
        accumulateTawss(nodal, dt / P.period);
        const size_t local = step - recordFrom;
        if (local % replayEvery == 0)
        {
          const size_t slot = (local / replayEvery) % snapshots;
          ::Kokkos::View<Real*, Memory, ::Kokkos::MemoryUnmanaged> target(
            replay.data() + 3 * slot * nodes, 3 * nodes);
          ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>
            source(uh.data(), 3 * nodes);
          ::Kokkos::deep_copy(target, source);
        }
      }
      const auto r3 = std::chrono::steady_clock::now();
      const double rheologySeconds =
        std::chrono::duration<double>((r1 - r0) + (r3 - r2)).count();
      const double assemblySeconds = std::chrono::duration<double>(t1 - t0).count();
      const double solveSeconds = std::chrono::duration<double>(t2 - t1).count();
      rheologyTime += (r1 - r0) + (r3 - r2);
      assembly += t1 - t0;
      solve += t2 - t1;

      // Diagnostics on the host copies of the solution. n is outward: the
      // venous flux is negated to read as the inflow.
      const Real qIn = -veinFluxHost.dot(uh);
      const Real qOut = mitralFluxHost.dot(uh);
      const Real pVein = veinMeanHost.dot(ph) / veinArea;
      const Real planePressure = mitralMeanHost.dot(ph) / mitralArea;
      // With the skew-symmetric convection, the natural condition of the mitral
      // plane balances p + rho (u.n)^2/2, not p, against p_out + Z u.n. The
      // ventricle reads the mean of that balance, p_out + Q/K: its inflow
      // K (p_at - p_v) is then the flow rate of the plane, and the valve
      // closes when the flow reverses rather than when the jet lowers p.
      atrialPressure =
        P.ventricle ? pOut + mitralImpedance * qOut / mitralArea : planePressure;
      const Real speed = uh.cwiseAbs().maxCoeff();
      if (!std::isfinite(speed) || speed > 50)
      {
        std::cerr << "Diverged at step " << step << ": max |u_i| = " << speed << " m/s"
                  << std::endl;
        return EXIT_FAILURE;
      }
      // Kinetic energy, and the energy removed by the time scheme per unit
      // time: rho/(2 dt) |u^{n+1} - u^n|^2 for backward Euler, rho/(4 dt)
      // |u^{n+1} - 2 u^n + u^{n-1}|^2 for BDF2 (lumped mass).
      Real kinetic = 0, timeDissipation = 0;
      for (size_t i = 0; i < nodes; ++i)
      {
        for (size_t c = 0; c < 3; ++c)
        {
          const size_t k = i + c * nodes;
          const Real jump =
            second ? uh(k) - 2 * un(k) + previousVelocity(k) : uh(k) - un(k);
          kinetic += 0.5 * rho * lumpedVolume(i) * uh(k) * uh(k);
          timeDissipation += lumpedVolume(i) * jump * jump;
        }
      }
      timeDissipation *= rho / ((second ? 4 : 2) * dt);
      previousVelocity = un;
      const size_t cycle = (step - 1) / P.steps + 1;

      csv << time << ',' << cycle << ',' << pIn << ',' << pOut << ','
          << (valveOpen ? 1 : 0) << ',' << qIn << ',' << qOut << ',' << pVein << ','
          << planePressure << ',' << speed << ',' << kinetic << ',' << timeDissipation
          << ',' << diagnostics.solventDissipation << ',' << diagnostics.polymerPower
          << ',' << diagnostics.elasticEnergy << ',' << diagnostics.maxWeissenberg << ','
          << diagnostics.maxTrace << ',' << diagnostics.meanSize << ',' << rheologySeconds
          << ',' << assemblySeconds << ',' << solveSeconds << ',' << iterations;
      if (P.tracers)
      {
        const HostVector tr = toHost(nodal.tracer);
        const HostVector ts = toHost(nodal.scalarStress);
        Real v = 0, vr = 0, above = 0, flow = 0, maxTs = 0;
        Real m[4] = {0, 0, 0, 0}, mr[3] = {0, 0, 0}, out[3] = {0, 0, 0};
        for (size_t i = 0; i < nodes; ++i)
        {
          Real f = 0;
          for (size_t c = 0; c < 3; ++c)
            f += mitralFluxHost(i + c * nodes) * uh(i + c * nodes);
          if (f != 0)
          {
            flow += f;
            for (int k = 0; k < 3; ++k)
              out[k] += f * tr(i + k * nodes);
          }
          if (!interiorMask[i])
            continue;
          const Real w = lumpedVolume(i);
          v += w;
          for (int k = 0; k < 3; ++k)
            m[k] += w * tr(i + k * nodes);
          m[3] += w * ts(i);
          maxTs = std::max(maxTs, ts(i));
          if (regionMask[i])
          {
            vr += w;
            for (int k = 0; k < 3; ++k)
              mr[k] += w * tr(i + k * nodes);
            if (tr(i) > ageThreshold)
              above += w;
          }
        }
        const Real nan = std::numeric_limits<Real>::quiet_NaN();
        const auto ratio = [&](Real a, Real b) { return b > 0 ? a / b : nan; };
        const bool outflow = flow > 1e-7; // 0.1 mL/s
        csv << ',' << ratio(m[0], v) << ',' << ratio(mr[0], vr) << ',' << ratio(above, vr)
            << ',' << ratio(m[1], v) << ',' << ratio(mr[1], vr) << ',' << ratio(m[2], v)
            << ',' << ratio(mr[2], vr) << ',' << ratio(m[3], v) << ',' << maxTs << ','
            << (outflow ? out[0] / flow : nan) << ',' << (outflow ? out[1] / flow : nan)
            << ',' << (outflow ? out[2] / flow : nan);
      }
      csv << '\n';
      if (step % checkpointEvery == 0 || step == last)
        writeCheckpoint(step, uh);
      if (step % P.outputEvery == 0 || step == last)
      {
        shearRate.setData(toHost(nodal.shearRate));
        if (elastic)
        {
          relaxation.setData(toHost(nodal.relaxation));
          aggregate.setData(toHost(nodal.size));
          trace.setData(toHost(nodal.trace));
          stress.setData(toHost(nodal.stress));
          const HostVector psi = toHost(nodal.psi);
          psiDiagonal.setData(HostVector(psi.head(3 * nodes)));
          psiOffDiagonal.setData(HostVector(psi.tail(3 * nodes)));
        }
        if (P.tracers)
        {
          const HostVector tr = toHost(nodal.tracer);
          age.setData(HostVector(tr.head(nodes)));
          accumulation.setData(HostVector(tr.segment(nodes, nodes)));
          peakStress.setData(HostVector(tr.tail(nodes)));
          scalarStress.setData(toHost(nodal.scalarStress));
        }
        xdmf.write(time).flush();
        csv.flush();
        std::cout << "Step " << step << " / " << last << "  t=" << time
                  << " s  p_pv=" << pIn << "  p_out=" << pOut << " Pa  valve "
                  << (valveOpen ? "open" : "closed") << "  qIn=" << qIn
                  << "  qOut=" << qOut << " m^3/s  max|u_i|=" << speed << " m/s";
        if (elastic)
        {
          std::cout << "  Wi_max=" << diagnostics.maxWeissenberg
                    << "  tr(c)_max=" << diagnostics.maxTrace
                    << "  n_mean=" << diagnostics.meanSize;
        }
        std::cout << "  rheology " << rheologySeconds << " s  assembly "
                  << assemblySeconds << " s  solve " << solveSeconds
                  << " s  its=" << iterations << std::endl;
      }
    }
    std::cout << "Rheology " << rheologyTime.count() << " s, assembly "
              << assembly.count() << " s, solve " << solve.count() << " s in " << total
              << " steps, " << fallbacks << " solved again with GMRES" << std::endl;

    // ----------------------------------------------------------- SPECIES ---
    if (P.species)
    {
      const Real endOfFlow = last * dt;
      // 1-2. Activation and wall.
      HostVector wallActivation;
      {
        std::vector<Real> area(nodes), volumeV(nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          area[i] = wallAreaHost(i);
          volumeV[i] = lumpedVolume(i);
        }
        if (!setupWall(nodal, P, chem, nodes, interiorMask, regionMask, area, volumeV,
              hostOffsets, hostIncident, hostCellVertices, wallActivation))
          return EXIT_FAILURE;
      }
      const bool filmOn = nodal.filmDelta.extent(0) > 0;

      // 3. Plasma everywhere, and the seed if there is one.
      {
        HostVector c = HostVector::Zero(4 * nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          c(i) = chem.prothrombin0;
          c(i + 2 * nodes) = chem.fibrinogen0;
        }
        if (P.seed[3] > 0)
        {
          size_t seeded = 0;
          const HostVector coordinates = toHost(nodal.coordinates);
          for (size_t i = 0; i < nodes; ++i)
          {
            Real r2 = 0;
            for (int k = 0; k < 3; ++k)
            {
              const Real dx = coordinates(i + k * nodes) - P.scale * P.seed[k];
              r2 += dx * dx;
            }
            if (r2 < P.scale * P.scale * P.seed[3] * P.seed[3])
            {
              c(i + nodes) = P.seed[4];
              ++seeded;
            }
          }
          std::cout << "[species] seed: " << seeded << " vertices at "
                    << 1e6 * P.seed[4] << " nM of thrombin" << std::endl;
        }
        toDevice(c.data(), nodal.species);
        ::Kokkos::deep_copy(nodal.fibrin, Real(0));
      }

      // 4. Time step: a whole number of stored snapshots, so that the phase of
      //    the cycle is exact.
      const Real replayDt = P.period / static_cast<Real>(snapshots);
      long substeps = std::lround(P.speciesStep / replayDt);
      if (substeps < 1)
        substeps = 1;
      const Real dtChem = substeps * replayDt;
      const size_t speciesSteps =
        static_cast<size_t>(std::llround(P.speciesTime / dtChem));
      const size_t every = P.speciesEvery > 0 ? P.speciesEvery : 1;
      const Real threshold = chem.ignitionThreshold();
      std::cout << "[species] dt = " << dtChem << " s (" << substeps
                << " sub-steps of " << replayDt << " s), " << speciesSteps
                << " steps = " << speciesSteps * dtChem << " s of blood"
                << std::endl;
      std::cout << "[species] volume loop: k_a/(k_on A_0) = "
                << chem.amplification / (chem.inhibition * chem.antithrombin0)
                << ", T_th = "
                << (threshold > 0 ? 1e6 * threshold : Real(-1)) << " nM"
                << (threshold > 0 ? "" : " (subcritical: the volume alone cannot ignite)")
                << std::endl;
      if (P.diffusion)
      {
        const Real hMin = std::cbrt(volume / static_cast<Real>(cells));
        std::cout << "[species] diffusion on: D = " << chem.diffusivity
                  << " m^2/s, explicit limit dt < " << hMin * hMin / (6 * chem.diffusivity)
                  << " s, Pe_cell ~ " << 1e-2 * hMin / chem.diffusivity << std::endl;
      }

      if (nodal.residence.extent(0) > 0)
      {
        // tau_R starts at zero, as section 5.1(b) says. From either end the
        // field needs the same several exchange times to settle, but the two
        // fail differently when it is cut short: from zero a pocket reads too
        // YOUNG, so E comes out too small and the run under-predicts; from the
        // ceiling it reads too old and over-predicts. Under-predicting is the
        // safe way to be wrong. In a pocket the exchange time is minutes, so
        // the spin-up
        // runs to a CYCLIC STEADY STATE and not for a fixed few periods: it
        // iterates until the two wall means stop moving, checking once per
        // period, and gives up at tau_spin seconds of blood. It is advection
        // only -- two kernels per step, no chemistry, no film, no diffusion --
        // so even a thousand seconds of it is cheap next to one species step.
        //
        // Getting this wrong is silent and expensive. Spinning for three
        // periods (2.55 s of blood against an exchange time of minutes)
        // leaves the pocket at 8 % of its value, and the number that comes
        // out is the initial condition, not the flow. The log below therefore
        // says whether it converged, and warns when the ceiling binds.
        ::Kokkos::deep_copy(nodal.residence, Real(0));
        const size_t perPeriod =
          std::max<size_t>(1, static_cast<size_t>(std::llround(P.period / dtChem)));
        const size_t most =
          std::max<size_t>(perPeriod,
            static_cast<size_t>(std::llround(P.residenceSpin / dtChem)));
        // The criterion is the DRIFT RATE d<tau_R>/dt, which is dimensionless
        // because both are times: it starts at exactly 1 (with no exchange
        // every parcel ages one second per second) and falls to zero at the
        // cyclic steady state, so tol = 1e-3 means the mean is still moving a
        // thousand times slower than the clock.
        //
        // What this replaces was dimensionally wrong and it cost a run. The
        // first version compared the RELATIVE CHANGE PER PERIOD, which shrinks
        // with the window and can therefore be satisfied by making the window
        // short enough: with a period of 0.85 s, a mean of 242 s and a drift
        // of 0.26 s/s it comes to 0.097 %, just under a tolerance of 0.1 %. It
        // declared convergence on a field that was still climbing, which then
        // kept climbing through the species phase -- 359 to 409 s over 190 s
        // of blood -- moving the denominator of I_dist under the metric and
        // changing E(tau_R) in the middle of the simulation.
        Real tauRegion = 0, tauBody = 0, wasRegion = 0, wasBody = 0;
        Real drift = 1;
        size_t k = 0, checked = 0;
        bool settled = false;
        while (k < most && !settled)
        {
          ++k;
          const long phase = static_cast<long>(std::llround(k * dtChem / replayDt)) %
            static_cast<long>(snapshots);
          advectResidence(nodal, replay, static_cast<int>(snapshots),
            static_cast<int>(phase), static_cast<int>(substeps), replayDt, dtChem,
            P.residenceMax);
          wallResidence(nodal);
          if (k % perPeriod)
            continue;
          measureResidence(nodal, tauRegion, tauBody);
          const Real elapsed = (k - checked) * dtChem;
          drift = std::max(std::fabs(tauRegion - wasRegion),
                           std::fabs(tauBody - wasBody)) / elapsed;
          settled = checked > 0 && drift < P.residenceTol;
          wasRegion = tauRegion;
          wasBody = tauBody;
          checked = k;
        }
        measureResidence(nodal, tauRegion, tauBody);
        std::cout << "[species] tau_R " << (settled ? "converged" : "DID NOT CONVERGE")
                  << " after " << k * dtChem << " s of blood (" << k << " steps), cap "
                  << P.residenceMax << " s: " << tauRegion
                  << " s on the wall of the region, " << tauBody << " s off it, ratio "
                  << (tauBody > 0 ? tauRegion / tauBody : Real(0))
                  << ", drift " << drift << " s/s" << std::endl;
        if (!settled)
          std::cout << "[species] tau_R: STILL DRIFTING at " << drift
                    << " s/s; raise tau_spin (now " << P.residenceSpin
                    << " s). Both the denominator of I_dist and E(tau_R) would "
                       "move under the run." << std::endl;
        if (tauRegion > 0.95 * P.residenceMax)
          std::cout << "[species] tau_R: the region is pinned at the ceiling, so its "
                       "true residence is longer; raise tau_max to measure it"
                    << std::endl;
        if (P.residenceHalf > 0)
          std::cout << "[species] E is multiplied by tau_R/(" << P.residenceHalf
                    << " + tau_R): by " << tauRegion / (P.residenceHalf + tauRegion)
                    << " in the region and " << tauBody / (P.residenceHalf + tauBody)
                    << " off it" << std::endl;
      }

      std::ofstream scsv(P.output + "_species.csv");
      // maxThrombin and the fibrin columns include the film; the last four
      // columns give the film alone.
      scsv << "t,tBlood,cycle,maxThrombin,maxThrombinRegion,dTdt,hotVolume,fibrin,"
              "fibrinRegion,fibrinFraction,maxFibrin,intProthrombin,intFibrinogen,"
              "seconds,maxThrombinFilm,maxThrombinFilmRegion,fibrinFilm,fibrinFilmRegion,"
              // Section 7: the time series the distal-localisation protocol reads.
              "distalIndex,tauFibrinMean,tauRegionMean,minProthrombinFilmRegion,"
              "minProthrombinRegion\n";
      Real previousMax = 0, previousTime = 0, ignition = -1;
      const auto speciesStart = std::chrono::steady_clock::now();
      for (size_t k = 1; k <= speciesSteps; ++k)
      {
        const Real tBlood = k * dtChem;
        const long phase =
          static_cast<long>(std::llround(tBlood / replayDt)) % static_cast<long>(snapshots);
        speciesStep(nodal, replay, static_cast<int>(snapshots), static_cast<int>(phase),
          static_cast<int>(substeps), replayDt, dtChem, chem, P);
        if (k % every == 0 || k == speciesSteps || k == 1)
        {
          FilmMeasure fm;
          const Coagulation m = measureAll(nodal, chem.burst, fm);
          const Real elapsed = tBlood - previousTime;
          const Real rate = elapsed > 0 ? (m.maxThrombin - previousMax) / elapsed : Real(0);
          previousMax = m.maxThrombin;
          previousTime = tBlood;
          if (ignition < 0 && m.maxThrombin >= chem.burst)
            ignition = tBlood;
          const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - speciesStart)
              .count();
          scsv << endOfFlow + tBlood << ',' << tBlood << ','
               << 1 + static_cast<size_t>(tBlood / P.period) << ',' << m.maxThrombin << ','
               << m.maxThrombinRegion << ',' << rate << ',' << m.thrombinVolume << ','
               << m.fibrin << ',' << m.fibrinRegion << ','
               << (m.fibrin > 0 ? m.fibrinRegion / m.fibrin : Real(0)) << ','
               << m.maxFibrin << ',' << m.prothrombin << ',' << m.fibrinogen << ','
               << seconds << ',' << fm.maxThrombin << ',' << fm.maxThrombinRegion << ','
               << fm.fibrin << ',' << fm.fibrinRegion << ','
               << fm.distalIndex << ',' << fm.residenceFibrin << ','
               << fm.residenceRegion << ',' << fm.minProthrombinRegion << ','
               << volumeProthrombinFloor(nodal) << '\n';
          scsv.flush();
          if (k % (every * 10) == 0 || k == speciesSteps || k == 1)
          {
            const HostVector c = toHost(nodal.species);
            thrombinField.setData(HostVector(c.segment(nodes, nodes)));
            prothrombinField.setData(HostVector(c.head(nodes)));
            factorXaField.setData(HostVector(c.tail(nodes)));
            fibrinField.setData(toHost(nodal.fibrin));
            activationField.setData(wallActivation);
            if (filmOn)
            {
              const HostVector f = toHost(nodal.film);
              const HostVector dl = toHost(nodal.filmDelta);
              HostVector ft = HostVector::Zero(nodes), ff = HostVector::Zero(nodes);
              for (size_t i = 0; i < nodes; ++i)
              {
                if (dl(i) > 0)
                {
                  ft(i) = f(i + nodes);
                  ff(i) = dl(i) * f(i + 4 * nodes);
                }
              }
              filmThrombinField.setData(ft);
              filmFibrinField.setData(ff);
            }
            if (nodal.residence.extent(0) > 0)
              residenceField.setData(toHost(nodal.residence));
            xdmf.write(endOfFlow + tBlood).flush();
            std::cout << "[species] t=" << tBlood << " s  max T = " << 1e6 * m.maxThrombin
                      << " nM (region " << 1e6 * m.maxThrombinRegion << ", film "
                      << 1e6 * fm.maxThrombin << ")  dT/dt = "
                      << 1e6 * rate << " nM/s  fibrin = " << m.fibrin << " mol ("
                      << 100 * (m.fibrin > 0 ? m.fibrinRegion / m.fibrin : Real(0))
                      << " % in the region)  " << seconds << " s" << std::endl;
            if (nodal.residence.extent(0) > 0)
            {
              Real tauRegion = 0, tauBody = 0;
              measureResidence(nodal, tauRegion, tauBody);
              std::cout << "[species] tau_R on the wall: " << tauRegion
                        << " s in the region, " << tauBody << " s off it (ratio "
                        << (tauBody > 0 ? tauRegion / tauBody : Real(0)) << ")"
                        << std::endl;
            }
          }
        }
      }
      const double speciesSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - speciesStart)
          .count();
      FilmMeasure summaryFilm;
      const Coagulation summary = measureAll(nodal, chem.burst, summaryFilm);
      std::cout << "[species] " << speciesSteps * dtChem << " s of blood in "
                << speciesSeconds << " s of GPU" << std::endl;
      if (ignition >= 0)
      {
        std::cout << "[species] ignited at t = " << ignition
                  << " s of blood (max T above 100 nM)" << std::endl;
      }
      else
      {
        std::cout << "[species] did not ignite: max T = " << 1e6 * summary.maxThrombin
                  << " nM after " << speciesSteps * dtChem
                  << " s. Read dTdt of the CSV: if it has reached zero, no window "
                     "would ignite at this dose." << std::endl;
      }
    }
  }
  PetscFinalize();
  return 0;
}

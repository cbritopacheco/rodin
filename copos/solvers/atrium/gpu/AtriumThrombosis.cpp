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
 * Openings, lumped ventricle and mesh: as AtriumFlow.cpp. The fluids and the
 * exact local updates are in rheology/owens.inc (checked by test_owens.cpp),
 * the vertex kernels (steps 1-3, 5, the stresses, the tracers and the
 * diagnostics) in rheology/flow.inc, the problem of step 4 and its solver in
 * rheology/problem.inc. From the second step on, that problem is assembled
 * by one kernel per cell straight into the PETSc matrix (rheology/fused.inc).
 * The fields of a step stay on the device: the host
 * reads back only the sums of the CSV, checkpoints and output. The solver
 * starts from u* and p^n. The flow problem is a PETSc matrix of the Kokkos
 * type solved by PETSc.
 *
 * SPECIES (species=1, the default): PTAGX-c, version 2.4 of the formulation
 * (PTAGX_final.md: the model, and what of the v2.4 proposal was kept).
 *
 * Two stages. The flow costs one linear solve of 4 n unknowns per step of
 * 1 ms; the species need minutes of blood. So:
 *
 *   1. flow: cycles cardiac cycles as AtriumRheology; during the LAST one the
 *      velocity of every replay_every-th step is stored on the device and
 *      |tau_w| and the wall shear rate are averaged at the wall (TAWSS);
 *   2. species: species_time seconds with the step species_dt, the stored
 *      cycle replayed. Only vertex kernels, no linear system.
 *
 * The replay buffer is 3 n (steps/replay_every) reals (85 snapshots of a mesh
 * of 2e5 vertices: 408 MB).
 *
 * The model. P, T, G, X and the soluble precursor M (in fibrinogen
 * equivalents) are carried by the blood; the deposit F and the conversion C
 * do not move; antithrombin is closed algebraically, A = A_0 - P_0 + P + T
 * (exact because D_P = D_T = D_A). The kinetics, eqs. (6)-(11), with the
 * thrombin not bound to the anti-IIa d = q_T T (finite one-to-one binding of
 * I_T at K_d,T, section 06), z = (1 - chi) d and q_X = 1/(1 + C_X/K_app,X):
 *   R   = phi q_X [k_a z^2/(K_T + z) + kappa theta(z) X] P/P_ref   (M1),
 *   theta(z) = eps + (1 - eps) z/(K_T + z),
 *   R_I = k_on (1 + alpha_II) A d,   R_X = k_XI phi z - k_dX (1 + alpha_X) X,
 *   R_F = k_F z G/(K_G + G),   R_p = k_p M^2,
 *   dG/dt = -R_F,  dM/dt = R_F - R_p,  dF/dt = R_p,  dC/dt = R_F,
 * with P_ref = 1.4 uM fixed and warfarin scaling P_0, k_XI and r_C by 1 - w.
 * k_a = (1 - f) a and k_XI = (1 - w) f a k_dX/((1 - eps) kappa) (eq. 7).
 * Each step is backward Euler with the coefficients frozen at its start:
 * positive for any dt, exact for G + M + F. precursor=0 deposits at once
 * (F = C, version 2.3).
 *
 * The wall. The activation of section 04,
 *   E = 1/(1 + (TAWSS/tau_a)^n) . tau_R/(tau_R + K_tau),   n = 2,
 * with tau_a an absolute threshold (by default 0.035 Pa, the low edge of
 * Taylor's band) and tau_R the residence time, d tau_R/dt + u . grad tau_R = 1
 * with tau_R = 0 entering by a vein, advected like the species from zero to a
 * cyclic steady state (the drift rate d<tau_R>/dt below tau_tol) and then
 * frozen. At a vertex of the wall tau_R is the mean of the fluid above it.
 *
 * The film. The wall layer and the reach of Xa are below the first cell of
 * these meshes, so each vertex of the wall carries a film of thickness
 *   1/delta = c_L (gamma_w/(D_X xi))^(1/3) + sqrt(k_dX/D_X),
 * c_L = Gamma(2/3)/9^(1/3) = 0.651 (Leveque with a prescribed wall flux),
 * gamma_w the cycle mean of the wall shear rate, xi = film_xi, and its own
 * P, T, G, X, M, F and C (eq. 4):
 *   delta dc_w/dt = J + delta S(c_w) - (2 D_c/delta)(c_w - c_int),   J_X = j_X E,
 * where the wall thrombin is partitioned by thrombomodulin,
 * chi = b K_TM/(K_TM + T_w) with b = 1 - beta E, and the protein C brake
 * phi = (1 + (1 - w) chi d_w/K_TM)^-1 multiplies R and k_XI. c_int
 * is the volume mean of the neighbours of the vertex off the wall, and what
 * the film exchanges goes to them conservatively (eqs. 26-27): the same
 * increment to each when it gives, a share of what each holds when it takes.
 * The film is used where delta_c < h_w, the mean height of those neighbours;
 * where the mesh resolves it the dose j_X E is lumped into them instead. The
 * vertices of the wall do not react; they take the mean of their neighbours
 * off the wall.
 *
 * Transport. Semi-Lagrangian: the trajectory is integrated back over
 * species_dt in sub-steps of one stored snapshot with ONE interpolation at
 * the foot, so a step of 0.1 s smears less than ten of 0.01 s. A foot beyond
 * a vein takes plasma; beyond the mitral plane or the wall, the value there.
 * The foot depends only on the stored cycle and its phase, so it is traced
 * once per phase and kept (FootCache): with the default steps the species and
 * tau_R visit 17 of the 85 phases, each of them thousands of times.
 * Diffusion (diffusion=1) is an explicit vertex Laplacian with D, D_G = D_M, D_X,
 * off by default: at Pe_cell = u h/D ~ 1e5 it moves nothing.
 *
 * Species keys: species (1), species_time (600 s), species_dt (0.1 s),
 * replay_every (10 flow steps), species_every (100 steps between rows of the
 * CSV), j_x (4e-13 mol m^-2 s^-1, Kastrup 2006), gain (0.035 1/s), f_xi (0),
 * kappa_x (10 1/s), eps_x (0.1), k_dx (1e-2 1/s), k_t (1e-5 mol/m^3),
 * k_on (7.1), k_f (42), k_g (3.6e-3), p0 (1.4e-3), a0 (2.8e-3),
 * g0 (7.35e-3 mol/m^3), d_p (4.6e-11), d_x (4.6e-11), d_g (4.6e-11 m^2/s),
 * k_tm_half (1e-5 mol/m^3), beta (0.7), apc (1), k_p (1e3 m^3 mol^-1 s^-1 =
 * 1e-3 nM^-1 s^-1), precursor (1), i_iia (0, I_T in mol/m^3), kd_iia (1e-5
 * mol/m^3), c_xa (0, C_X/K_app,X), hep_iia (0), hep_xa (0), warfarin (0),
 * tau_a (0.035 Pa), hill_n (2),
 * k_tau (30 s), tau_max (3600 s), tau_spin (20000 s), tau_tol (1e-3),
 * film_xi (5e-3 m), diffusion (0), seed (none; x,y,z,r,T in mesh units and
 * mol/m^3), foot_cache (1024 MB of device memory for the feet of the
 * characteristics; 0: traced at every step).
 *
 * Species output: <output>_species.csv, one row every species_every steps,
 * with the maxima and integrals of the atrium and of the region (film
 * included; fibrin is the deposit F), those of the film alone, the series of
 * the distal protocol (I_dist, <tau_R>_F, <tau_R>_LAA, min_LAA P over the
 * film and the volume), then maxActive (max d), conversion, conversionRegion
 * (int C) and precursor (int M). Ignition is d >= 100 nM.
 * <output>.xdmf gets thrombin, fibrin (F), prothrombin, factor_xa, precursor,
 * conversion, activation, film_thrombin (mol/m^3), film_fibrin (delta F,
 * mol/m^2) and residence (s).
 *
 * WALL. With wall=membrane the wall moves (fluid N or CY, order=1): a passive
 * atrium, as in atrial fibrillation. The wall is a membrane on the wall faces
 * of the fluid mesh with the passive law of the u-p shell of
 * examples/Heart/atriumShell (Demiray matrix and one fibre family, Kelvin-Voigt
 * viscosity; incompressible, the pressure of the wall eliminated by plane
 * stress; fsi/membrane.inc). Its velocity is that of the fluid at its
 * vertices, so wall and blood are one linear system per step, with no
 * coupling iteration and no added-mass instability (fsi/wall.inc):
 *
 *   (M_s/dt + dt K_T(d^n) + K_v) u^{n+1} + [fluid] = M_s u^n/dt + f(d^n) + r,
 *   d^{n+1} = d^n + dt u^{n+1}.
 *
 * The imaged wall is in equilibrium with the pressure wall_pressure: a
 * prestretch (uniform, or refined by prestress_iterations Newton steps;
 * fsi/prestress.inc) carries what a membrane can and the constant force r the
 * rest, which stands for the bending and the tissue around. A membrane has
 * no bending stiffness: where the wall is flat or bulges inwards (about a
 * third of an atrium) only the elastic bed of wall_support holds it against
 * a fall of the pressure. The fibres turn
 * around the axis from the mitral ring to wall_apex. The vertices of the wall
 * on the rim of a vein or of the mitral ring do not move.
 * The fluid is solved in ALE form on the mesh of the step (geometry explicit):
 * the convecting velocity is u* - w, w being the velocity of the mesh, the
 * mass matrix that of the mean of the cell volumes before and after the step
 * and the history that of the volume before, which keeps the energy balance
 * of the fixed mesh. The displacement of the wall is extended into the cavity
 * as a harmonic field (fsi/mesh.inc). The run starts at rest at
 * wall_pressure, and ramp blends the pressures of the openings from it.
 * The species see the motion: the stored snapshots are the velocity seen
 * from the reference mesh, F^-1 (u - w), with which the advection on the
 * reference mesh is the advection in the moving cavity and nothing crosses
 * the wall. Areas and volumes of the wall film stay those of the image.
 *
 * Stored cycle. cycle_out=<file> writes the cycle that the species replay
 * (snapshots, TAWSS, wall shear rate), with species=0 too; cycle=<file> reads
 * it instead of running the flow stage, on the same mesh and period. One
 * flow run then serves any number of species runs (doses, drugs).
 *
 * INDICES. A run that records its last cycle (species=1 or cycle_out) also
 * averages over it the vector tau_w at the wall and the speed, and writes
 * <output>_indices.csv, one row:
 *   the flow of the cycle: cardiacOutput (L/min), strokeVolume (mL),
 *     peakMitralFlow (mL/s), openFraction of the valve, the means of the
 *     pressure of the veins and of the mitral plane, pVentricleFilling (mean
 *     of the ventricle with the valve open) and pVentricleEnd (at the end of
 *     diastole, when the ventricle starts to contract) in Pa, and the mean
 *     kinetic energy (J);
 *   then, over the Wall and over the wall of the Region: area (m^2), tawss
 *     and its median (Pa), lowShearFraction (area with TAWSS < tau_a), osi,
 *     ecapMedian and ecapP90 of ECAP = OSI/TAWSS (1/Pa; its mean is that of
 *     the few points with no stress), rrtMedian with RRT = 1/((1 - 2 OSI)
 *     TAWSS), shearRate (1/s) and, with species=1, activation (area mean of
 *     E) and activatedArea (int E dA, m^2), which is what multiplies j_X;
 *   speedCavity and speedRegion (volume means of the cycle mean of |u|, m/s),
 *     residenceRegion and residenceWall (tau_R on the wall of the region and
 *     off it, s) and residenceConverged.
 * OSI = (1 - |int tau_w dt|/int |tau_w| dt)/2. The XDMF gets tawss, osi, ecap
 * and rrt at the last step of the flow. species=1 species_time=0 is the flow
 * with its wall (tau_R and E) and no chemistry.
 *
 * Wall keys: wall (rigid; membrane), wall_a (6000 Pa), wall_b (5.5), wall_af
 * (12000 Pa), wall_bf (11.75), wall_viscosity (1000 Pa s), wall_density
 * (1060), wall_thickness (1e-3 m), wall_pressure (p_in), prestress_iterations
 * (0), wall_apex (46.396,187.443,-205.033,3: x,y,z,r in mesh units),
 * wall_support (2e5 Pa/m) and wall_damping (5e3 Pa s/m): an elastic bed
 * across the wall, the support of the tissue around the atrium, with the
 * pericardial constants of Pfaller et al. 2019 (0 removes it),
 * wall_geometric (tensile; full, none: the geometric stiffness of the step),
 * wall_pc (vertex; jacobi: Jacobi by vertex blocks, see fsi/blockjacobi.inc),
 * solver (jacobi; schur: FGMRES with a Schur factorisation, multigrid on the
 * pressure and conjugate gradients on the closed valve and the moving wall,
 * see fsi/wallblock.inc),
 * mesh_tolerance (1e-5), cycle_out and cycle (none). The wall moves with
 * restart too: the checkpoint carries it. The CSV gains
 * cavityVolume, maxDisplacement, minCellRatio and meshIterations; the XDMF,
 * displacement (warp the reference mesh by it).
 *
 * Usage:
 *   KokkosAtriumThrombosisPETSc mesh.mesh [key=value ...] [PETSc options]
 * Keys: fluid (TVE; N, CY, VE, TVE), stab (asgs; split), order (2; 1), cycles
 * (2), steps (850, per cycle), t_end (stop at that time), period (0.85), rho
 * (1060), mu (0.0049, fluid N), p_in (1200), p_in_amplitude (200), ramp
 * (0.25, cycles), z_in (1000), lv (1), p_out (0), inlet (developed; relaxed),
 * n_in (1.5, with inlet=relaxed), n_init (-1: n_st(0)), devss (1), implicit
 * (2), ptt (0), eta_plasma (0.0012), lambda_h (0.005), eta_zero (0.0720),
 * eta_inf (0.0049), cy_lambda (6.1529), cy_n (0.2081), cy_a (1.4173: the
 * Carreau-Yasuda constants, e.g. those of another haematocrit), lv_stiffness
 * (1: factor on C0 and C2 of the passive law of the lumped ventricle, its
 * diastolic stiffness), mitral_scale (1: fraction of the orifice that a mitral
 * stenosis leaves; it scales the valve conductance of the lumped ventricle, open
 * and closed, and with it the impedance of the plane), output (AtriumThrombosis),
 * output_every (17), tolerance (1e-8;
 * 1e-10 with solver=schur, whose residual is not preconditioned), max_iterations (5000), pc_lag (1; 50
 * with solver=schur: most steps between two set-ups of the preconditioner),
 * restart (none),
 * checkpoint_every (steps per cycle), tracers (0), region (none),
 * age_threshold (3 periods), wall_shear (gradient: tau_w comes from the mean velocity
 * gradient of the cells of the vertex, first order and low by h/(2 R) in a tube of
 * radius R; balance: from the momentum of those cells, second order, see
 * rheology/walltraction.inc. It changes TAWSS, OSI, ECAP and RRT, and with TAWSS the
 * activation of the wall, not the flow nor the shear rate), assembly (fused; generic), check_assembly (0: the
 * step whose fused system is compared with the generic one), tau_order (2:
 * the rule of the convective terms of tau, that of the generic assembly),
 * renumber (1: vertices and cells along a Morton curve; 0: as in the mesh file.
 * A run takes the numbering of the restart or of the cycle that it reads).
 *
 * Checkpoints: every checkpoint_every steps (by default, at the end of every
 * cycle) and at its last step, the run writes <output>.restart
 * (u^n, u^{n-1}, psi, n, the state of the ventricle and the step). A run with
 * restart=<file> on the same mesh and time step continues from it: time, cycle
 * numbers and the ventricle go on, and cycles / t_end count from there. psi and
 * n are taken from the file only if it was written by the same fluid; otherwise
 * they start from c = I and n_init, so that every fluid can start from one
 * developed flow (e.g. a Newtonian spin-up). A run with wall=membrane also
 * writes the moving mesh and takes it from the file, so that a long FSI run
 * goes on from the end of a cycle instead of starting over.
 * PETSc options: the flow solver has no prefix; BiCGStab(4) with Jacobi by
 * default, and a step whose solve fails is solved again with GMRES(100)
 * before the run stops. The unknowns are split in u and p for -pc_type
 * fieldsplit. pc_lag keeps a preconditioner that costs to set up for at most
 * that number of steps; it is also renewed when the valve switches and when the
 * iterations grow by half.
 * Output: <output>.xdmf and <output>.csv, one row per step.
 */
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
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

#include <Eigen/Sparse>
#include <petscmat_kokkos.hpp>

#include "Copos/Run/Progress.h"
#include "Copos/Run/SchurSolver.h"
#include "Copos/Run/Settings.h"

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

#include "ptagx/chemistry.inc"
#include "rheology/owens.inc"
#include "ptagx/foot.inc"
#include "rheology/flow.inc"
#include "rheology/transport.inc"
#include "rheology/fused.inc"
#include "rheology/walltraction.inc"
#include "fsi/membrane.inc"
#include "fsi/prestress.inc"
#include "fsi/mesh.inc"
#include "fsi/wall.inc"
#include "fsi/wallblock.inc"
#include "fsi/blockjacobi.inc"
#include "rheology/indices.inc"

  /// @brief Run parameters, set by key=value arguments.
  struct Parameters
  {
      Fluid fluid = Fluid::Thixotropic;
      std::string fluidName = "TVE";
      bool residual = true; ///< stab=asgs
      bool wallBalance = false; ///< wall_shear=balance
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
      Rheology blood;            ///< Carreau-Yasuda constants (eta_zero ... cy_a).
      Real ventricleStiffness = 1; ///< lv_stiffness: factor on the passive law.
      Real mitralScale = 1;        ///< mitral_scale: open fraction of the mitral area.
      std::string output = "AtriumThrombosis";
      std::string restart;
      size_t checkpointEvery = 0; ///< Steps between checkpoints; 0: one cycle.
      size_t outputEvery = 17;
      Real tolerance = 0; ///< 0: 1e-8, or schurTolerance.
      size_t maxIterations = 5000;
      size_t preconditionerLag = 0; ///< 0: 1, or KeptPreconditioner::schurLag.
      bool schur = false; ///< solver=schur
      bool fused = true;        ///< assembly=fused
      bool renumber = true; ///< Mesh along a Morton curve.
      size_t checkAssembly = 0; ///< Step whose fused system is compared, 0: none.
      size_t tauOrder = 2;      ///< Rule of the convective terms of tau, as the generic assembly.
      bool tracers = false;
      std::array<Real, 4> region{0, 0, 0, -1}; ///< Centre and radius, mesh units.
      Real ageThreshold = -1;                  ///< -1: three periods.

      // Coagulation, PTAGX-c v2.4. See SPECIES in the file header.
      bool species = true;
      Real speciesTime = 600;   ///< Seconds of blood after the flow stage.
      Real speciesStep = 0.1;   ///< dt of the species (s).
      size_t replayEvery = 10;  ///< Flow steps between two stored snapshots.
      size_t speciesEvery = 100;///< Species steps between two rows of the CSV.
      Real xaFlux = 4.0e-13;    ///< j_X (mol m^-2 s^-1), Kastrup 2006.
      bool diffusion = false;
      std::array<Real, 5> seed{0, 0, 0, -1, 0}; ///< Centre, radius, thrombin.
      Real gain = 0.035;        ///< k_a + g(1 - eps) of eq. (28) (1/s).
      Real xaShare = 0;         ///< f of eq. (28).
      Chemistry chemistry;      ///< The other constants, at their defaults.
      // Wall, eq. (18). tau_a and K_tau are fixed constants of the model.
      Real threshold = 0.035;   ///< tau_a (Pa): the low edge of Taylor's band.
      Real hillExponent = 2;    ///< n
      Real residenceHalf = 30;  ///< K_tau (s)
      Real residenceMax = 3600; ///< Ceiling of tau_R (s).
      Real residenceSpin = 20000; ///< Most seconds of blood of the tau_R spin-up.
      Real residenceTol = 1e-3; ///< Drift rate d<tau_R>/dt that ends it.
      Real filmLength = 5e-3;   ///< xi of eq. (19), the ostium diameter (m).
      Real footCache = 1024;    ///< Device memory for the feet of the phases (MB).

      // Moving wall and stored cycle. See WALL in the file header.
      bool membrane = false;    ///< wall=membrane
      Membrane wallLaw;         ///< Constants of the wall.
      Real wallPressure = -1;   ///< Pressure the imaged wall balances (Pa); -1: p_in.
    // Pericardial support of Pfaller et al. (Biomech. Model. Mechanobiol.
    // 2019), 0.2 kPa/mm and 0.005 kPa s/mm: a damped elastic bed.
      Real wallSupport = 2e5;   ///< (Pa/m)
      Real wallDamping = 5e3;   ///< (Pa s/m)
      std::array<Real, 4> wallApex{46.396, 187.443, -205.033, 3}; ///< Mesh units.
      size_t prestressIterations = 0; ///< 0: the uniform prestretch.
      Real meshTolerance = 1e-5; ///< Of the extension of the displacement.
      bool vertexJacobi = true;  ///< wall_pc=vertex: Jacobi by vertex.
      std::string cycleIn;      ///< cycle=<file>: replay it, no flow stage.
      std::string cycleOut;     ///< cycle_out=<file>: write the stored cycle.
  };

  using FootTable = FootTableT<IntView, RealView>;

  /// @brief Fills @p t with the feet of every vertex for one phase.
  void traceFeet(const FlowData& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, const FootTable& t)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto code = t.code;
    const auto weight = t.weight;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::traceFeet", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        int c = 0;
        Real b[4];
        const Foot foot = traceFoot(i, replay, snapshots, first, substeps, dtSub, cv,
          neighbours, offsets, incident, x, nodes, c, b);
        code(i) = footCode(foot, c);
        for (int a = 0; a < 4; ++a)
          weight(i + a * nodes) = b[a];
      });
  }

  /**
   * @brief The feet of the characteristics by phase of the stored cycle,
   *        traced on first use and kept. They are exactly what traceFoot()
   *        returns, so the results do not change; past the memory budget get()
   *        returns an empty table and the kernels trace as before.
   */
  class FootCache
  {
    public:
      /// @return The feet of phase @p first, or an empty table.
      const FootTable& get(const FlowData& d, const RealView& replay, int snapshots,
        int first, int substeps, Real dtSub, Real budgetMb)
      {
        if (substeps != m_substeps || dtSub != m_dtSub ||
            static_cast<size_t>(snapshots) != m_tables.size())
        {
          m_tables.assign(snapshots, FootTable{});
          m_substeps = substeps;
          m_dtSub = dtSub;
          m_bytes = 0;
          m_full = false;
        }
        FootTable& t = m_tables[first];
        if (t.code.extent(0) > 0)
          return t;
        const size_t bytes =
          static_cast<size_t>(d.nodes) * (sizeof(int) + 4 * sizeof(Real));
        if (static_cast<Real>(m_bytes + bytes) > budgetMb * 1048576)
        {
          if (!m_full && budgetMb > 0)
          {
            std::cout << "[species] foot_cache full at " << phases() << " phases ("
                      << megabytes() << " MB): the others are traced at every step"
                      << std::endl;
          }
          m_full = true;
          return m_empty;
        }
        t.code = IntView("AtriumThrombosis::footCode", d.nodes);
        t.weight = RealView("AtriumThrombosis::footWeight", 4 * d.nodes);
        traceFeet(d, replay, snapshots, first, substeps, dtSub, t);
        m_bytes += bytes;
        return t;
      }

      /// @return The phases kept.
      size_t phases() const
      {
        size_t n = 0;
        for (const auto& t : m_tables)
          n += t.code.extent(0) > 0;
        return n;
      }

      /// @return The device memory they take (MB).
      Real megabytes() const { return static_cast<Real>(m_bytes) / 1048576; }

    private:
      std::vector<FootTable> m_tables;
      FootTable m_empty;
      int m_substeps = -1;
      Real m_dtSub = -1;
      size_t m_bytes = 0;
      bool m_full = false;
  };

  /// @brief The data of the flow and of the coagulation, in device memory.
  struct Nodal : FlowData
  {
      RealView tawss;      ///< Time mean of |tau_w| at the vertices of the wall.
      RealView wallShear;  ///< Time mean of the shear rate there (1/s).
      RealView wallMean;   ///< Time means there: tau_w at i + k nodes, |tau_w| at
                           ///< i + 3 nodes. Allocated for the wall indices.
      RealView speedMean;  ///< Time mean of |u| at every vertex, as wallMean.
      RealView film;       ///< P, T, G, X, M, F, C of the wall film at i + k nodes.
      RealView filmDelta;  ///< delta_c of the film; 0 where there is none.
      RealView filmArea;   ///< Lumped area A_i of a vertex with a film, 0 elsewhere.
      RealView filmOut;    ///< By film n: gift at 2 NS n + k, draw at 2 NS n + NS + k.
      IntView filmOffsets; ///< Neighbours off the wall, compressed rows.
      IntView filmNeighbours;
      IntView receivers;   ///< The vertices off the wall next to a film,
      IntView receiverOffsets; ///< and their films (by n), compressed rows.
      IntView receiverFilms;
      RealView activation; ///< E at the vertices of the wall, zero elsewhere.
      RealView residence;  ///< tau_R (s) at every vertex; 0 where not solved.
      RealView residenceAdvected;
      RealView source;     ///< s_X/j_X of the lumped layer (1/m), by vertex.
      RealView wallArea;   ///< Lumped area of the vertices of the wall.
      IntView wallVertices; ///< The vertices of the wall.
      IntView filmVertices; ///< The vertices of the wall that carry a film.
      RealView species;    ///< P, T, G, X, M of vertex i at NS i + k.
      RealView speciesAdvected;
      RealView fibrin;     ///< The deposit F.
      RealView conversion; ///< C, the fibrinogen converted (int R_F dt).
      IntView region;      ///< 1 in the region of the appendage.
      IntView interior;    ///< 1 off the wall.
      FootCache feet;      ///< Feet of the characteristics by phase.
      RealView basis;      ///< By cell c: the gradients of its basis functions at
                           ///< 13 c + 3 a + k and its volume at 13 c + 12.
  };

  /**
   * @brief Adds |tau_w| dt to the mean at the vertices of the wall. tau_s of
   *        updateTracers() is exactly |tau_w| there, because the gradient that
   *        recoverGradient() leaves on a no-slip wall is a simple shear. With
   *        wall_shear=balance it is the norm of the vector of balanceWallStress().
   *
   * Where wallMean and speedMean are allocated, the vector tau_w of
   * updateTracers() and its norm, and the speed of @p u, are averaged too.
   * @param d Vertex data; scalarStress is read, tawss is accumulated.
   * @param u Velocity of the step.
   * @param weight dt/period.
   * @param balance Whether wallStress is that of balanceWallStress().
   */
  void accumulateTawss(const Nodal& d, const RealView& u, Real weight, bool balance)
  {
    const int nodes = d.nodes;
    const auto wall = d.wallNormal;
    const auto scalar = d.scalarStress;
    const auto tawss = d.tawss;
    const auto shear = d.shearRate;
    const auto wallShear = d.wallShear;
    const auto traction = d.wallStress;
    const auto mean = d.wallMean;
    const auto speed = d.speedMean;
    const bool indices = mean.extent(0) > 0;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::tawss", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const bool onTheWall = wall(i) != 0 || wall(i + nodes) != 0 ||
          wall(i + 2 * nodes) != 0;
        Real t2 = 0;
        if (indices)
        {
          Real u2 = 0;
          for (int k = 0; k < 3; ++k)
          {
            u2 += u(i + k * nodes) * u(i + k * nodes);
            t2 += traction(i + k * nodes) * traction(i + k * nodes);
            mean(i + k * nodes) += weight * traction(i + k * nodes);
          }
          mean(i + 3 * nodes) += weight * ::Kokkos::sqrt(t2);
          speed(i) += weight * ::Kokkos::sqrt(u2);
        }
        if (onTheWall)
        {
          tawss(i) += weight * (balance ? ::Kokkos::sqrt(t2) : scalar(i));
          // The shear rate of the film (Leveque), not tau_w/eta: with an
          // elastic stress the two differ.
          wallShear(i) += weight * shear(i);
        }
      });
  }

  /**
   * @brief Transport and reaction of the species at every vertex off the
   *        wall, in one pass: the value at the foot of the characteristic
   *        traced over @p substeps stored snapshots (ONE interpolation per
   *        step), then the reaction step there.
   *
   * The trajectory follows the velocity of the snapshots, so a step of 0.1 s
   * still follows the E wave while the field is smeared once per step and
   * not once per sub-step. A foot beyond a vein takes plasma; beyond the
   * mitral plane or the wall, the value found there.
   *
   * @param d Vertex data; species is read, speciesAdvected written (the
   *        caller swaps them), fibrin and conversion updated.
   * @param replay Stored cycle, snapshot k at 3 k nodes.
   * @param first Snapshot of the end of the step; the walk goes backwards.
   * @param substeps Snapshots per step. @param dtSub Time between two.
   * @param flux j_X, for the dose of the lumped layer.
   * @param feet The feet of this phase, if already traced; empty: trace them.
   */
  void transportReact(const Nodal& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, const Chemistry& chem, Real dt, Real flux,
    const FootTable& feet)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto vein = d.veinNormal;
    const auto interior = d.interior;
    const auto source = d.source;
    const auto fibrin = d.fibrin;
    const auto conversion = d.conversion;
    const auto from = d.species;
    const auto to = d.speciesAdvected;
    const Chemistry kin = chem;
    const Real inletP = chem.plasmaProthrombin(), inletG = chem.fibrinogen0;
    const bool stored = feet.code.extent(0) > 0;
    const auto code = feet.code;
    const auto weight = feet.weight;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::transportReact", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (!interior(i))
        {
          // The wall: wallSpecies() sets it from the fluid above it.
          for (int k = 0; k < NS; ++k)
            to(NS * i + k) = from(NS * i + k);
          return;
        }
        int c = 0;
        Real b[4];
        const Foot foot = stored
          ? storedFoot(i, code, weight, nodes, c, b)
          : traceFoot(i, replay, snapshots, first, substeps, dtSub, cv, neighbours, offsets,
              incident, x, nodes, c, b);
        // Plasma beyond a vein: P_0 and G_0, no T, X or precursor.
        Real value[NS] = {0, 0, 0, 0, 0};
        if (foot == Foot::Still)
        {
          for (int k = 0; k < NS; ++k)
            value[k] = from(NS * i + k);
        }
        else
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * c + a);
            if (foot == Foot::Opening && onVein(vein, v, nodes))
            {
              value[0] += b[a] * inletP;
              value[2] += b[a] * inletG;
            }
            else
            {
              for (int k = 0; k < NS; ++k)
                value[k] += b[a] * from(NS * v + k);
            }
          }
        }
        Real F = fibrin(i), C = conversion(i);
        kin.react(value, F, C, dt, flux * source(i));
        for (int k = 0; k < NS; ++k)
          to(NS * i + k) = value[k];
        fibrin(i) = F;
        conversion(i) = C;
      });
  }

  /**
   * @brief The wall film: one step at every vertex of the wall that has one,
   *        then what left the films goes to their neighbours off the wall,
   *        eqs. (26)-(27) with w_ij = V_j/W_i.
   *
   * What a film gives is shared as the same increment to each neighbour;
   * what it takes is taken from each neighbour in proportion to what it
   * holds (the fraction q = m A_i/(W_i c_int) of its content, |q| <= A_i
   * delta/W_i << 1). Either way sum_k V_k dc_k = m A_i: the exchange is
   * exactly conservative, and the second way cannot drive a neighbour that a
   * reaction has emptied below zero.
   * @param d Vertex data; species (after transportReact) and film updated.
   */
  void filmSpecies(const Nodal& d, const Chemistry& chem, Real dt, Real flux)
  {
    const int nodes = d.nodes;
    const auto films = d.filmVertices;
    const int count = static_cast<int>(films.extent(0));
    const auto species = d.species;
    const auto film = d.film;
    const auto delta = d.filmDelta;
    const auto area = d.filmArea;
    const auto out = d.filmOut;
    const auto offsets = d.filmOffsets;
    const auto neighbours = d.filmNeighbours;
    const auto volume = d.volume;
    const auto activation = d.activation;
    const Chemistry kin = chem;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::film", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n) {
        const int i = films(n);
        Real cInt[NS] = {0, 0, 0, 0, 0};
        Real w = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int v = neighbours(j);
          const Real vol = volume(v);
          for (int k = 0; k < NS; ++k)
            cInt[k] += vol * species(NS * v + k);
          w += vol;
        }
        for (int k = 0; k < NS; ++k)
          cInt[k] /= w;
        Real f[NF];
        for (int k = 0; k < NF; ++k)
          f[k] = film(i + k * nodes);
        Real moles[NS];
        kin.film(f, cInt, dt, delta(i), activation(i), flux, moles);
        for (int k = 0; k < NF; ++k)
          film(i + k * nodes) = f[k];
        for (int k = 0; k < NS; ++k)
        {
          // An increment to each neighbour (a gift) or a fraction of each
          // neighbour's content (a draw).
          const Real gift = moles[k] > 0 ? moles[k] * area(i) / w : Real(0);
          const Real held = w * cInt[k];
          const Real draw = moles[k] < 0 && held > 0 ? moles[k] * area(i) / held : Real(0);
          out(2 * NS * n + k) = gift;
          out(2 * NS * n + NS + k) = draw > -1 ? draw : Real(-1);
        }
      });
    // Each neighbour gathers from its films, in their order: no atomics, and
    // the draws are fractions of its content before any of them.
    const auto receivers = d.receivers;
    const auto from = d.receiverOffsets;
    const auto sources = d.receiverFilms;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::filmGather",
      ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(receivers.extent(0))),
      KOKKOS_LAMBDA(const int r) {
        const int v = receivers(r);
        Real c[NS], before[NS];
        for (int k = 0; k < NS; ++k)
          c[k] = before[k] = species(NS * v + k);
        for (int j = from(r); j < from(r + 1); ++j)
        {
          const int n = sources(j);
          for (int k = 0; k < NS; ++k)
            c[k] += out(2 * NS * n + k) + out(2 * NS * n + NS + k) * before[k];
        }
        for (int k = 0; k < NS; ++k)
          species(NS * v + k) = c[k];
      });
  }

#include "ptagx/residence.inc"

  /**
   * @brief Species, deposit and conversion at the vertices of the wall: the volume-weighted
   *        mean of the neighbours off the wall (zero flux, the wall flux having
   *        become the source of the layer).
   * @param d Vertex data; read off the wall, written on it.
   */
  void wallSpecies(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto walls = d.wallVertices;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto interior = d.interior;
    const auto volume = d.volume;
    const auto species = d.species;
    const auto fibrin = d.fibrin;
    const auto conversion = d.conversion;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::wallSpecies",
      ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(walls.extent(0))),
      KOKKOS_LAMBDA(const int n) {
        const int i = walls(n);
        Real sum[NF] = {0, 0, 0, 0, 0, 0, 0};
        Real weight = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (!interior(v))
              continue;
            const Real w = volume(v);
            for (int k = 0; k < NS; ++k)
              sum[k] += w * species(NS * v + k);
            sum[NS] += w * fibrin(v);
            sum[NS + 1] += w * conversion(v);
            weight += w;
          }
        }
        if (weight <= 0)
          return;
        for (int k = 0; k < NS; ++k)
          species(NS * i + k) = sum[k] / weight;
        fibrin(i) = sum[NS] / weight;
        conversion(i) = sum[NS + 1] / weight;
      });
  }

  /**
   * @brief Explicit vertex Laplacian of the species, lumped mass:
   *        c_i += dt D_c (sum_c sum_a V_c (grad phi_a . grad phi_i) c_a)/V_i,
   *        with D for P and T, D_G for G and M and D_X for X.
   *
   * Stable for dt < h^2/(6 D); at D = 4.6e-11 m^2/s that is 700 s, so it never
   * binds. Zero flux everywhere, which is the condition left once the wall flux
   * is a source.
   *
   * @param d Vertex data; species is read and written. @param dt Time step.
   */
  void diffuseSpecies(Nodal& d, Real dt, const Chemistry& chem)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto volume = d.volume;
    if (d.basis.extent(0) == 0)
    {
      // The gradients of the basis functions and the volume of each cell,
      // once: the mesh does not move.
      d.basis = RealView("AtriumThrombosis::basis", 13 * static_cast<size_t>(d.cells));
      const auto x = d.coordinates;
      const auto basis = d.basis;
      ::Kokkos::parallel_for(
        "AtriumThrombosis::basis", ::Kokkos::RangePolicy<Exec>(0, d.cells),
        KOKKOS_LAMBDA(const int c) {
          Real P[4][3];
          for (int a = 0; a < 4; ++a)
          {
            for (int k = 0; k < 3; ++k)
              P[a][k] = x(cv(4 * c + a) + k * nodes);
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
          for (int a = 0; a < 4; ++a)
          {
            for (int k = 0; k < 3; ++k)
              basis(13 * c + 3 * a + k) = g[a][k];
          }
          basis(13 * c + 12) = ::Kokkos::fabs(det) / 6;
        });
    }
    const auto basis = d.basis;
    const auto from = d.speciesAdvected;
    const auto to = d.species;
    const Real D0 = chem.diffusivity, DG = chem.diffusivityFibrinogen,
               DX = chem.diffusivityXa;
    ::Kokkos::deep_copy(from, to);
    ::Kokkos::parallel_for(
      "AtriumThrombosis::diffuseSpecies", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real laplacian[NS] = {0, 0, 0, 0, 0};
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int c = incident(j);
          int self = 0;
          for (int a = 0; a < 4; ++a)
          {
            if (cv(4 * c + a) == i)
              self = a;
          }
          const Real cellVolume = basis(13 * c + 12);
          for (int a = 0; a < 4; ++a)
          {
            Real dot = 0;
            for (int k = 0; k < 3; ++k)
              dot += basis(13 * c + 3 * a + k) * basis(13 * c + 3 * self + k);
            const Real w = cellVolume * dot;
            const int v = cv(4 * c + a);
            for (int k = 0; k < NS; ++k)
              laplacian[k] -= w * from(NS * v + k);
          }
        }
        const Real D[NS] = {D0, D0, DG, DX, DG};
        for (int k = 0; k < NS; ++k)
        {
          const Real value = from(NS * i + k) + dt * D[k] / volume(i) * laplacian[k];
          to(NS * i + k) = value > 0 ? value : Real(0);
        }
      });
  }

  /// @brief Maxima and volume integrals of the species.
  struct Coagulation
  {
      Real maxThrombin = 0;     ///< max T (total).
      Real maxThrombinRegion = 0;
      Real maxActive = 0;       ///< max d, the thrombin not bound to the anti-IIa.
      Real maxFibrin = 0;
      Real thrombinVolume = 0;  ///< Volume with d above the burst.
      Real fibrin = 0;          ///< Deposit F (mol).
      Real fibrinRegion = 0;    ///< Q_g of section 18, with the film.
      Real conversion = 0;      ///< C (mol).
      Real conversionRegion = 0;
      Real precursor = 0;       ///< int M (mol), the soluble precursor.
      Real prothrombin = 0;     ///< int P + T, which the inflow renews.
      Real fibrinogen = 0;      ///< int G + M + F, conserved by the reaction.
  };

  /**
   * @brief Maxima and integrals of the species over the vertices off the wall.
   * @param d Vertex data. @param chem For d = d(T) and the burst.
   */
  Coagulation measure(const Nodal& d, const Chemistry& chem)
  {
    const int nodes = d.nodes;
    const auto species = d.species;
    const auto fibrin = d.fibrin;
    const auto conversion = d.conversion;
    const auto volume = d.volume;
    const auto region = d.region;
    const auto interior = d.interior;
    const Chemistry kin = chem;
    const Real burst = chem.burst;
    Coagulation res;
    // One reduction per maximum, as several Max reducers in one call need a
    // recent Kokkos; zero off the volume.
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxThrombin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = interior(i) ? species(NS * i + 1) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxThrombin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxThrombinRegion", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = interior(i) && region(i) ? species(NS * i + 1) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxThrombinRegion));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxActive", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = interior(i) ? kin.activeThrombin(species(NS * i + 1)) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxActive));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::maxFibrin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = interior(i) ? fibrin(i) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxFibrin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::integrals", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& hot, Real& total, Real& inside, Real& conv,
        Real& convIn, Real& prec, Real& pt, Real& gmf) {
        if (!interior(i))
          return;
        const Real w = volume(i);
        const Real T = species(NS * i + 1);
        const Real M = species(NS * i + 4);
        const Real F = fibrin(i), C = conversion(i);
        if (kin.activeThrombin(T) >= burst)
          hot += w;
        total += w * F;
        conv += w * C;
        prec += w * M;
        if (region(i))
        {
          inside += w * F;
          convIn += w * C;
        }
        pt += w * (species(NS * i) + T);
        gmf += w * (species(NS * i + 2) + M + F);
      },
      res.thrombinVolume, res.fibrin, res.fibrinRegion, res.conversion,
      res.conversionRegion, res.precursor, res.prothrombin, res.fibrinogen);
    return res;
  }

#include "ptagx/film_measure.inc"

#include "ptagx/film.inc"

  /// @brief Reads key=value arguments into the parameters.
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    const Copos::Run::Settings settings(argc - 1, argv + 1);
    const auto real = [&](const char* key, Real& out) { out = settings.get(key, out); };
    const auto count = [&](
                         const char* key, size_t& out) { out = settings.get(key, out); };
    const auto choice = [&](const char* key, const char* yes, const char* no, bool& out) {
      if (!settings.has(key))
        return;
      if (settings.get(key, "") != yes && settings.get(key, "") != no)
      {
        throw std::invalid_argument(std::string(key) + " is " + yes + " or " + no + ".");
      }
      out = settings.get(key, "") == yes;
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
    real("eta_zero", P.blood.etaZero);
    real("eta_inf", P.blood.etaInf);
    real("cy_lambda", P.blood.cyLambda);
    real("cy_n", P.blood.cyN);
    real("cy_a", P.blood.cyA);
    if (!(P.blood.etaInf > 0 && P.blood.etaZero >= P.blood.etaInf && P.blood.cyLambda > 0 &&
          P.blood.cyN > 0 && P.blood.cyN <= 1 && P.blood.cyA > 0))
    {
      throw std::invalid_argument(
        "Carreau-Yasuda: eta_zero >= eta_inf > 0, cy_lambda > 0, 0 < cy_n <= 1, cy_a > 0.");
    }
    real("lv_stiffness", P.ventricleStiffness);
    if (!(P.ventricleStiffness > 0))
      throw std::invalid_argument("lv_stiffness is positive.");
    real("mitral_scale", P.mitralScale);
    if (!(P.mitralScale > 0) || P.mitralScale > 1)
      throw std::invalid_argument("mitral_scale is in (0, 1].");
    real("tolerance", P.tolerance);
    count("max_iterations", P.maxIterations);
    count("pc_lag", P.preconditionerLag);
    count("check_assembly", P.checkAssembly);
    count("tau_order", P.tauOrder);
    count("checkpoint_every", P.checkpointEvery);
    count("output_every", P.outputEvery);
    real("age_threshold", P.ageThreshold);
    real("species_time", P.speciesTime);
    real("species_dt", P.speciesStep);
    real("j_x", P.xaFlux);
    Chemistry& c = P.chemistry;
    real("tau_a", P.threshold);
    real("hill_n", P.hillExponent);
    real("k_tau", P.residenceHalf);
    real("tau_max", P.residenceMax);
    real("tau_spin", P.residenceSpin);
    real("tau_tol", P.residenceTol);
    real("film_xi", P.filmLength);
    real("gain", P.gain);
    real("f_xi", P.xaShare);
    real("kappa_x", c.xaRate);
    real("eps_x", c.xaFloor);
    real("k_dx", c.xaDecay);
    real("k_t", c.amplificationHalf);
    real("k_on", c.inhibition);
    real("k_f", c.conversion);
    real("k_g", c.conversionHalf);
    real("p0", c.prothrombin0);
    real("a0", c.antithrombin0);
    real("g0", c.fibrinogen0);
    real("d_p", c.diffusivity);
    real("d_x", c.diffusivityXa);
    real("d_g", c.diffusivityFibrinogen);
    real("k_tm_half", c.thrombomodulinHalf);
    real("beta", c.thrombomodulinFloor);
    // The reservoir law of v2.2 is gone; the message says what replaces its key.
    if (settings.has("c_iia"))
    {
      throw std::invalid_argument("c_iia is gone: the anti-IIa is i_iia (I_T, mol/m^3) "
                                  "with kd_iia (1e-5); c_iia = 3.4 was i_iia = 3.4e-5.");
    }
    real("i_iia", c.iiaTotal);
    real("kd_iia", c.iiaKd);
    real("k_p", c.deposition);
    if (settings.has("precursor"))
      c.precursor = settings.get("precursor", "") != "0";
    real("c_xa", c.xaOccupancy);
    real("hep_iia", c.heparinIIa);
    real("hep_xa", c.heparinXa);
    real("warfarin", c.warfarin);
    if (settings.has("apc"))
      c.proteinC = settings.get("apc", "") != "0";
    count("replay_every", P.replayEvery);
    count("species_every", P.speciesEvery);
    real("foot_cache", P.footCache);
    if (!(P.threshold > 0) || !(P.residenceHalf > 0))
      throw std::invalid_argument("tau_a and k_tau are positive.");
    if (!(P.xaShare >= 0 && P.xaShare < 1))
      throw std::invalid_argument("f_xi is in [0, 1).");
    if (!(c.thrombomodulinFloor >= 0 && c.thrombomodulinFloor <= 1))
      throw std::invalid_argument("beta is in [0, 1].");
    if (!(c.warfarin >= 0 && c.warfarin < 1))
      throw std::invalid_argument("warfarin is in [0, 1).");
    if (!(c.iiaTotal >= 0) || !(c.iiaKd > 0) || !(c.deposition > 0) || !(c.xaOccupancy >= 0))
      throw std::invalid_argument("i_iia, c_xa >= 0 and kd_iia, k_p > 0.");
    if (settings.has("species"))
      P.species = settings.get("species", "") != "0";
    if (settings.has("diffusion"))
      P.diffusion = settings.get("diffusion", "") != "0";
    if (settings.has("seed"))
    {
      std::string r = settings.get("seed", "");
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      for (auto& v : P.seed)
      {
        if (!(in >> v))
          throw std::invalid_argument("seed is x,y,z,r,T.");
      }
    }
    if (settings.has("tracers"))
      P.tracers = settings.get("tracers", "") != "0";
    if (settings.has("region"))
    {
      std::string r = settings.get("region", "");
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      for (auto& v : P.region)
      {
        if (!(in >> v))
          throw std::invalid_argument("region is x,y,z,r.");
      }
    }
    choice("stab", "asgs", "split", P.residual);
    choice("wall_shear", "balance", "gradient", P.wallBalance);
    choice("assembly", "fused", "generic", P.fused);
    choice("renumber", "1", "0", P.renumber);
    choice("wall", "membrane", "rigid", P.membrane);
    choice("wall_pc", "vertex", "jacobi", P.vertexJacobi);
    choice("solver", "schur", "jacobi", P.schur);
    real("wall_a", P.wallLaw.matrixScale);
    real("wall_b", P.wallLaw.matrixExponent);
    real("wall_af", P.wallLaw.fiberScale);
    real("wall_bf", P.wallLaw.fiberExponent);
    real("wall_viscosity", P.wallLaw.viscosity);
    real("wall_density", P.wallLaw.density);
    real("wall_thickness", P.wallLaw.thickness);
    real("wall_pressure", P.wallPressure);
    real("wall_support", P.wallSupport);
    real("wall_damping", P.wallDamping);
    count("prestress_iterations", P.prestressIterations);
    real("mesh_tolerance", P.meshTolerance);
    if (settings.has("wall_apex"))
    {
      std::string r = settings.get("wall_apex", "");
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      for (auto& v : P.wallApex)
      {
        if (!(in >> v))
          throw std::invalid_argument("wall_apex is x,y,z,r.");
      }
    }
    if (settings.has("wall_geometric"))
    {
      const std::string g = settings.get("wall_geometric", "");
      if (g == "tensile")
        P.wallLaw.geometric = Membrane::Geometric::Tensile;
      else if (g == "full")
        P.wallLaw.geometric = Membrane::Geometric::Full;
      else if (g == "none")
        P.wallLaw.geometric = Membrane::Geometric::None;
      else
        throw std::invalid_argument("wall_geometric is tensile, full or none.");
    }
    if (settings.has("cycle"))
      P.cycleIn = settings.get("cycle", "");
    if (settings.has("cycle_out"))
      P.cycleOut = settings.get("cycle_out", "");
    choice("inlet", "developed", "relaxed", P.developedInlet);
    if (settings.has("lv"))
      P.ventricle = settings.get("lv", "") != "0";
    if (settings.has("output"))
      P.output = settings.get("output", "");
    if (settings.has("restart"))
      P.restart = settings.get("restart", "");
    if (settings.has("order"))
    {
      P.order = settings.get("order", P.order);
      if (P.order != 1 && P.order != 2)
        throw std::invalid_argument("order is 1 or 2.");
    }
    if (settings.has("fluid"))
    {
      std::string f = settings.get("fluid", "");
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
    // A stored cycle already holds the motion of its wall.
    if (!P.cycleIn.empty())
    {
      P.membrane = false;
      P.cycleOut.clear();
    }
    if (P.mitralScale != 1 && !P.ventricle)
      throw std::invalid_argument("mitral_scale needs the lumped ventricle (lv=1).");
    if (P.membrane)
    {
      if (P.fluid != Fluid::Newtonian && P.fluid != Fluid::CarreauYasuda)
        throw std::invalid_argument("wall=membrane runs with fluid=N or fluid=CY.");
      if (P.order != 1 || P.tracers || !P.fused || P.checkAssembly > 0)
      {
        throw std::invalid_argument(
          "wall=membrane needs order=1 and the fused assembly, and runs without tracers "
          "or check_assembly.");
      }
    }
    settings.requireAllRead();
    return P;
  }

  /**
   * @brief The activation E of the wall, eq. (18), from the TAWSS of the
   *        stored cycle and the converged tau_R, and the wall itself (the
   *        film where the mesh does not resolve it, the lumped layer
   *        elsewhere). Uploads activation, source, the film and the lists of
   *        wall and film vertices.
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
    // 1. Endocardial activation, eq. (18), from the TAWSS of the stored cycle
    //    and the converged tau_R, with the absolute threshold tau_a.
    const Vector tawss = toHost(nodal.tawss);
    const Vector residence = toHost(nodal.residence);
    wallActivation = Vector::Zero(nodes);
    Real wallArea = 0, activeArea = 0, regionArea = 0, regionActive = 0;
    for (size_t i = 0; i < nodes; ++i)
    {
      if (interior[i])
        continue;
      const Real e = endothelialActivation(
        tawss(i), P.threshold, P.hillExponent, residence(i), P.residenceHalf);
      wallActivation(i) = e;
      const Real a = area[i];
      wallArea += a;
      activeArea += a * e;
      if (region[i])
      {
        regionArea += a;
        regionActive += a * e;
      }
    }
    if (!(wallArea > 0))
    {
      std::cerr << "No wall area: the species have nothing to start from." << std::endl;
      return false;
    }
    std::cout << "[species] E: tau_a = " << P.threshold << " Pa, n = " << P.hillExponent
              << ", K_tau = " << P.residenceHalf << " s; mean E over the wall "
              << activeArea / wallArea;
    if (regionArea > 0 && wallArea > regionArea)
    {
      std::cout << ", region " << regionActive / regionArea << ", body "
                << (activeArea - regionActive) / (wallArea - regionArea);
    }
    std::cout << std::endl;
    if (regionArea > 0 && activeArea > 0)
    {
      // The dose is j_X int E dA: if the body emits most of it, the contrast
      // between rhythms has to come from the appendage alone.
      std::cout << "[species] share of the dose emitted by the region: "
                << 100 * regionActive / activeArea << " % (its share of the area: "
                << 100 * regionArea / wallArea << " %)" << std::endl;
    }

    // 2. The wall. Where the mesh does not resolve the film (delta_c < h_w)
    //    the vertex carries a film that exchanges with the mean of its
    //    neighbours off the wall; elsewhere its dose is lumped into those
    //    neighbours in proportion to their volume, so that
    //    sum_k V_k s_X,k = j_X E_i A_i.
    const Vector xH = toHost(nodal.coordinates);
    const Vector nH = toHost(nodal.wallNormal);
    const Vector gH = toHost(nodal.wallShear);
    const std::vector<Real> xV(xH.data(), xH.data() + 3 * nodes);
    const std::vector<Real> nV(nH.data(), nH.data() + 3 * nodes);
    const std::vector<Real> gV(gH.data(), gH.data() + nodes);
    const FilmSetup fs = buildFilm(nodes, offsets, incident, cv, interior, area, volume, xV,
      nV, gV, chem, P.filmLength);
    Vector layerSource = Vector::Zero(nodes);
    std::vector<int> films, walls;
    Real filmDose = 0, filmArea = 0, dMin = 1e300, dMax = 0, hMean = 0;
    size_t counted = 0;
    for (size_t i = 0; i < nodes; ++i)
    {
      if (!interior[i])
        walls.push_back(static_cast<int>(i));
      if (fs.offsets[i + 1] == fs.offsets[i])
        continue;
      hMean += fs.height[i];
      ++counted;
      if (fs.delta[i] > 0)
      {
        films.push_back(static_cast<int>(i));
        filmDose += wallActivation(i) * area[i];
        filmArea += area[i];
        dMin = std::min(dMin, fs.delta[i]);
        dMax = std::max(dMax, fs.delta[i]);
        continue;
      }
      const Real dose = wallActivation(i) * area[i] / fs.weight[i];
      for (int j = fs.offsets[i]; j < fs.offsets[i + 1]; ++j)
        layerSource(fs.neighbours[j]) += dose;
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
                << " wall vertices never reach the fluid; their dose is lost" << std::endl;
    }
    std::cout << "[species] film on " << fs.active << " of " << fs.wall
              << " wall vertices (" << 100 * filmArea / wallArea << " % of the area), delta_c "
              << 1e6 * (fs.active ? dMin : 0) << "-" << 1e6 * dMax << " um, mean h_w "
              << 1e6 * hMean / std::max<size_t>(counted, 1) << " um, xi = "
              << 1e3 * P.filmLength << " mm, Xa reach "
              << 1e6 * std::sqrt(chem.diffusivityXa / chem.xaDecay) << " um" << std::endl;
    Real dosed = 0;
    for (size_t i = 0; i < nodes; ++i)
      dosed += volume[i] * layerSource(i);
    std::cout << "[species] dose: (int s_X dV + int_film E dA) / int E dA = "
              << (activeArea > 0 ? (dosed + filmDose) / activeArea : Real(0))
              << " (1 = exact), j_X = " << P.xaFlux << " mol m^-2 s^-1 = "
              << P.xaFlux / 4e-13 << " x Kastrup" << std::endl;

    nodal.wallVertices = upload("AtriumThrombosis::wallVertices", walls.data(), walls.size());
    if (!films.empty())
    {
      nodal.filmVertices =
        upload("AtriumThrombosis::filmVertices", films.data(), films.size());
    }
    std::vector<Real> areaF(nodes, 0);
    for (int i : films)
      areaF[i] = area[i];
    nodal.filmDelta = upload("AtriumThrombosis::filmDelta", fs.delta.data(), nodes);
    nodal.filmArea = upload("AtriumThrombosis::filmArea", areaF.data(), nodes);
    nodal.filmOffsets =
      upload("AtriumThrombosis::filmOffsets", fs.offsets.data(), fs.offsets.size());
    nodal.filmNeighbours = upload("AtriumThrombosis::filmNeighbours", fs.neighbours.data(),
      std::max<size_t>(fs.neighbours.size(), 1));
    nodal.filmOut =
      RealView("AtriumThrombosis::filmOut", 2 * NS * std::max<size_t>(films.size(), 1));
    {
      // The films of each neighbour, in the order of the films.
      std::vector<std::vector<int>> of(nodes);
      for (size_t n = 0; n < films.size(); ++n)
      {
        const int i = films[n];
        for (int j = fs.offsets[i]; j < fs.offsets[i + 1]; ++j)
          of[fs.neighbours[j]].push_back(static_cast<int>(n));
      }
      std::vector<int> receivers, rowOffsets(1, 0), sources;
      for (size_t v = 0; v < nodes; ++v)
      {
        if (of[v].empty())
          continue;
        receivers.push_back(static_cast<int>(v));
        sources.insert(sources.end(), of[v].begin(), of[v].end());
        rowOffsets.push_back(static_cast<int>(sources.size()));
      }
      nodal.receivers =
        upload("AtriumThrombosis::receivers", receivers.data(), receivers.size());
      nodal.receiverOffsets =
        upload("AtriumThrombosis::receiverOffsets", rowOffsets.data(), rowOffsets.size());
      nodal.receiverFilms = upload("AtriumThrombosis::receiverFilms", sources.data(),
        std::max<size_t>(sources.size(), 1));
    }
    Vector f0 = Vector::Zero(NF * nodes);
    for (size_t i = 0; i < nodes; ++i)
    {
      f0(i) = chem.plasmaProthrombin();
      f0(i + 2 * nodes) = chem.fibrinogen0;
    }
    nodal.film = RealView("AtriumThrombosis::film", NF * nodes);
    toDevice(f0.data(), nodal.film);
    toDevice(wallActivation.data(), nodal.activation);
    toDevice(layerSource.data(), nodal.source);
    return true;
  }

  /**
   * @brief One step of the species: transport and reaction in the volume,
   *        the film, diffusion (if on) and the values on the wall. tau_R is
   *        frozen at its cyclic steady state.
   * @param phase Snapshot of the end of the step. @param substeps Snapshots
   *        per step. @param replayDt Time between two snapshots.
   */
  void speciesStep(Nodal& nodal, const RealView& replay, int snapshots, int phase,
    int substeps, Real replayDt, Real dt, const Chemistry& chem, const Parameters& P)
  {
    const FootTable& feet =
      nodal.feet.get(nodal, replay, snapshots, phase, substeps, replayDt, P.footCache);
    transportReact(
      nodal, replay, snapshots, phase, substeps, replayDt, chem, dt, P.xaFlux, feet);
    std::swap(nodal.species, nodal.speciesAdvected);
    filmSpecies(nodal, chem, dt, P.xaFlux);
    if (P.diffusion)
      diffuseSpecies(nodal, dt, chem);
    wallSpecies(nodal);
  }

#include "ptagx/residence_measure.inc"

  /// @brief measure() with the film: maxima, deposit and conversion of both.
  Coagulation measureAll(const Nodal& nodal, const Chemistry& chem, FilmMeasure& film)
  {
    Coagulation m = measure(nodal, chem);
    film = measureFilm(nodal, chem);
    m.maxThrombin = std::max(m.maxThrombin, film.maxThrombin);
    m.maxThrombinRegion = std::max(m.maxThrombinRegion, film.maxThrombinRegion);
    m.maxActive = std::max(m.maxActive, film.maxActive);
    m.fibrin += film.fibrin;
    m.fibrinRegion += film.fibrinRegion;
    m.conversion += film.conversion;
    m.conversionRegion += film.conversionRegion;
    return m;
  }
}

/// @brief Wall indices of the recorded cycle by vertex, zero off the wall.
  struct WallIndices
  {
      Rodin::Math::Vector<Real> tawss; ///< (Pa)
      Rodin::Math::Vector<Real> osi;   ///< 0 to 1/2.
      Rodin::Math::Vector<Real> ecap;  ///< OSI/TAWSS (1/Pa).
      Rodin::Math::Vector<Real> rrt;   ///< 1/((1 - 2 OSI) TAWSS) (1/Pa).
  };

  /**
   * @brief TAWSS, OSI, ECAP and RRT (rheology/indices.inc) from the means of
   *        accumulateTawss().
   * @param nodal Vertex data; tawss and wallMean are read.
   * @param interior 1 off the wall.
   */
  WallIndices wallIndices(const Nodal& nodal, const std::vector<char>& interior)
  {
    using Vector = Rodin::Math::Vector<Real>;
    const size_t nodes = interior.size();
    const Vector tawss = toHost(nodal.tawss);
    const Vector mean = toHost(nodal.wallMean);
    WallIndices w{Vector::Zero(nodes), Vector::Zero(nodes), Vector::Zero(nodes),
      Vector::Zero(nodes)};
    for (size_t i = 0; i < nodes; ++i)
    {
      if (interior[i])
        continue;
      const Real net[3] = {mean(i), mean(i + nodes), mean(i + 2 * nodes)};
      const WallIndex index = wallIndex(net, mean(i + 3 * nodes), tawss(i));
      w.tawss(i) = tawss(i);
      w.osi(i) = index.osi;
      w.ecap(i) = index.ecap;
      w.rrt(i) = index.rrt;
    }
    return w;
  }

  /**
   * @brief Writes <output>_indices.csv: one row with the flow of the recorded
   *        cycle and the wall indices over the wall and over the region. See
   *        INDICES in the file header.
   * @param cycle Sums of the recorded cycle. @param w Wall indices.
   * @param area Lumped wall area. @param volume Lumped volume.
   * @param shear Cycle mean of the wall shear rate. @param speed Of |u|.
   * @param activation E, or empty without species. @param residence tau_R
   *        means on the wall of the region and off it. @param settled Whether
   *        tau_R converged.
   */
  void writeIndices(const Parameters& P, const CycleSummary& cycle, const WallIndices& w,
    const std::vector<char>& interior, const std::vector<char>& region,
    const Rodin::Math::Vector<Real>& area, const Rodin::Math::Vector<Real>& volume,
    const Rodin::Math::Vector<Real>& shear, const Rodin::Math::Vector<Real>& speed,
    const Rodin::Math::Vector<Real>& activation, Real residenceRegion, Real residenceWall,
    bool settled)
  {
    using Samples = std::vector<std::pair<Real, Real>>;
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const size_t nodes = interior.size();
    const bool species = activation.size() > 0;
    Samples tawss[2], osi[2], ecap[2], rrt[2], rate[2], active[2];
    Real wallArea[2] = {0, 0}, low[2] = {0, 0}, speedSum[2] = {0, 0}, speedVolume[2] = {0, 0};
    for (size_t i = 0; i < nodes; ++i)
    {
      for (int r = 0; r < 2; ++r)
      {
        // 0: everywhere, 1: the region.
        if (r == 1 && !region[i])
          continue;
        speedSum[r] += volume(i) * speed(i);
        speedVolume[r] += volume(i);
        if (interior[i])
          continue;
        const Real a = area(i);
        wallArea[r] += a;
        low[r] += w.tawss(i) < P.threshold ? a : Real(0);
        tawss[r].emplace_back(w.tawss(i), a);
        osi[r].emplace_back(w.osi(i), a);
        ecap[r].emplace_back(w.ecap(i), a);
        rrt[r].emplace_back(w.rrt(i), a);
        rate[r].emplace_back(shear(i), a);
        if (species)
          active[r].emplace_back(activation(i), a);
      }
    }
    std::ostringstream header, row;
    row.precision(8);
    const auto put = [&](const std::string& name, Real value) {
      const char* comma = header.tellp() > 0 ? "," : "";
      header << comma << name;
      row << comma << value;
    };
    const Real T = cycle.time;
    put("period", P.period);
    put("cardiacOutput", T > 0 ? 6e4 * cycle.outflow / T : nan);           // L/min
    put("strokeVolume", 1e6 * cycle.outflow);                              // mL
    put("peakMitralFlow", 1e6 * cycle.peak);                               // mL/s
    put("openFraction", T > 0 ? cycle.open / T : nan);
    put("pVenousMean", T > 0 ? cycle.venous / T : nan);                    // Pa
    put("pMitralMean", T > 0 ? cycle.plane / T : nan);
    put("pVentricleFilling", cycle.open > 0 ? cycle.ventricle / cycle.open : nan);
    put("pVentricleEnd", cycle.ventricleEnd);
    put("kineticEnergyMean", T > 0 ? cycle.kinetic / T : nan);             // J
    static const char* const where[2] = {"Wall", "Region"};
    for (int r = 0; r < 2; ++r)
    {
      const auto name = [&](const char* base) { return std::string(base) + where[r]; };
      const auto t = areaStatistics(tawss[r]), o = areaStatistics(osi[r]),
                 e = areaStatistics(ecap[r]), rr = areaStatistics(rrt[r]),
                 g = areaStatistics(rate[r]), act = areaStatistics(active[r]);
      put(name("area"), wallArea[r]);                              // m^2
      put(name("tawss"), t[0]);                                    // Pa
      put(name("tawssMedian"), t[1]);
      put(name("lowShearFraction"), wallArea[r] > 0 ? low[r] / wallArea[r] : nan);
      put(name("osi"), o[0]);
      put(name("ecapMedian"), e[1]);                               // 1/Pa
      put(name("ecapP90"), e[2]);
      put(name("rrtMedian"), rr[1]);                               // 1/Pa
      put(name("shearRate"), g[0]);                                // 1/s
      put(name("activation"), act[0]);
      put(name("activatedArea"), species ? act[0] * wallArea[r] : nan); // m^2
    }
    put("speedCavity", speedVolume[0] > 0 ? speedSum[0] / speedVolume[0] : nan); // m/s
    put("speedRegion", speedVolume[1] > 0 ? speedSum[1] / speedVolume[1] : nan);
    put("residenceRegion", species ? residenceRegion : nan);               // s
    put("residenceWall", species ? residenceWall : nan);
    put("residenceConverged", species ? (settled ? 1 : 0) : nan);
    std::ofstream f(P.output + "_indices.csv");
    f << header.str() << '\n' << row.str() << '\n';
    std::cout << "[indices] " << P.output << "_indices.csv" << std::endl;
  }

#include "rheology/problem.inc"

int main(int argc, char** argv)
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumThrombosisPETSc mesh.mesh [key=value ...]"
              << std::endl;
    return EXIT_FAILURE;
  }
  const Parameters P = Copos::Run::readOrExit([&] { return parse(argc, argv); });
  ::Kokkos::ScopeGuard runtime(argc, argv);
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  {
    const Fluid fluid = P.fluid;
    // The cycle is stored for the species of this run or for those of others.
    const bool record = P.species || !P.cycleOut.empty();
    const bool elastic = isElastic(fluid);
    const bool thixotropic = fluid == Fluid::Thixotropic;

    const Rheology model = makeRheology(P.lambdaH, P.etaPlasma, P.blood);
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

    // Numbered along space, unless a file that the run reads is not.
    const bool renumbered = Signature::numbering(P.restart, Checkpoint::kind,
      Signature::numbering(P.cycleIn, Cycle::kind, P.renumber));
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
    if (renumbered)
      host = host.renumber(Ordering::Morton{});
    computeIncidences(host);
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

    Nodal nodal;
    const auto meshData = setupFlow(
      nodal, host, qh, vh, P.scale, P.region, P.tracers, P.tracers || record);
    if (!meshData)
      return EXIT_FAILURE;
    const HostVector& lumpedVolume = meshData->lumpedVolume;
    const std::vector<char>& interiorMask = meshData->interior;
    const std::vector<char>& regionMask = meshData->region;
    // Kept for the layer of the species, built once after the flow stage.
    const std::vector<int>& hostOffsets = meshData->offsets;
    const std::vector<int>& hostIncident = meshData->incident;
    const std::vector<int>& hostCellVertices = meshData->cellVertices;
    // momentumStress() writes the coefficients of the grid functions of the
    // flow problem in place.
    nodal.viscosity = coefficients(viscosity);
    nodal.increment = coefficients(increment);
    nodal.extra0 = coefficients(extra0);
    nodal.extra1 = coefficients(extra1);
    nodal.extra2 = coefficients(extra2);
    if (record)
    {
      nodal.tawss = RealView("AtriumThrombosis::tawss", nodes);
      nodal.wallShear = RealView("AtriumThrombosis::wallShear", nodes);
    }
    // The wall indices need the flow stage: a stored cycle does not hold tau_w.
    const bool indices = record && P.cycleIn.empty();
    if (indices)
    {
      nodal.wallStress = RealView("AtriumThrombosis::wallStress", 3 * nodes);
      nodal.wallMean = RealView("AtriumThrombosis::wallMean", 4 * nodes);
      nodal.speedMean = RealView("AtriumThrombosis::speedMean", nodes);
    }
    if (P.species)
    {
      nodal.activation = RealView("AtriumThrombosis::activation", nodes);
      nodal.source = RealView("AtriumThrombosis::source", nodes);
      nodal.species = RealView("AtriumThrombosis::species", NS * nodes);
      nodal.speciesAdvected = RealView("AtriumThrombosis::speciesAdvected", NS * nodes);
      nodal.fibrin = RealView("AtriumThrombosis::fibrin", nodes);
      nodal.conversion = RealView("AtriumThrombosis::conversion", nodes);
      nodal.residence = RealView("AtriumThrombosis::residence", nodes);
      nodal.residenceAdvected = RealView("AtriumThrombosis::residenceAdvected", nodes);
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
    std::optional<FusedFlow> fused;
    if (P.fused)
      fused = makeFusedFlow(nodal, host, qh, P.tauOrder, P.membrane);
    // Moving wall: the membrane, the motion of the mesh and its geometry. The
    // coordinates of nodal are those of the moving mesh during the flow stage.
    std::optional<Wall> membrane;
    MeshMotion motion;
    MovingMesh moving;
    RealView imagedNormal; // Of the wall: the bed acts along it; nodal.wallNormal follows the wall.
    // Pressure the imaged wall is in equilibrium with.
    const Real wallPressure = P.wallPressure < 0 ? P.inletPressureMean : P.wallPressure;
    if (P.membrane)
    {
      // The blood starts at rest at that pressure.
      pressure.setData(HostVector(HostVector::Constant(nodes, wallPressure)));
      WallBoundary boundary;
      const std::array<Real, 4> apex{P.scale * P.wallApex[0], P.scale * P.wallApex[1],
        P.scale * P.wallApex[2], P.scale * P.wallApex[3]};
      membrane = makeWall(host, qh, P.wallLaw, wallPressure, apex,
        static_cast<int>(P.prestressIterations), boundary);
      membrane->support = P.wallSupport;
      membrane->supportDamping = P.wallDamping;
      motion = makeMeshMotion(hostCellVertices, toHost(nodal.coordinates), boundary.boundary);
      motion.tolerance = P.meshTolerance;
      moving.reference = RealView("MovingMesh::reference", 3 * nodes);
      ::Kokkos::deep_copy(moving.reference, nodal.coordinates);
      moving.displacement = RealView("MovingMesh::displacement", 3 * nodes);
      moving.velocity = RealView("MovingMesh::velocity", 3 * nodes);
      moving.volumeOld = RealView("MovingMesh::volumeOld", cells);
      moving.volumeNew = RealView("MovingMesh::volumeNew", cells);
      cellVolumes(nodal, moving.volumeOld);
      moving.cavity = host.getVolume();
      fused->moving = true;
      fused->meshVelocity = moving.velocity;
      fused->volumeOld = moving.volumeOld;
      fused->volumeNew = moving.volumeNew;
      const Real wallStep = P.period / static_cast<Real>(P.steps);
      imagedNormal = RealView("Wall::imagedNormal", 3 * nodes);
      ::Kokkos::deep_copy(imagedNormal, nodal.wallNormal);
      fused->wallTerms = [&, wallStep](const CSRTarget& target, const FusedFields& f) {
        assembleWall(*membrane, nodal.coordinates, moving.displacement, f.velocity,
          fused->fixed, imagedNormal, wallStep, target);
      };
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
    const auto mitralFluxHost = mitralFlux.getVector().download();
    // Lumped area of a vertex of the wall, for the dose of the layer.
    LinearForm wallMean(qk);
    wallMean = BoundaryIntegral(RealFunction(1), qk).over(wall);
    wallMean.assemble();
    const auto wallAreaHost = wallMean.getVector().download();
    const auto mitralMeanHost = mitralMean.getVector().download();
    const Real veinArea = veinMean.getVector().download().sum();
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
    Real atrialPressure =
      P.membrane ? wallPressure : (P.rampCycles > 0 ? Real(0) : P.inletPressureMean);
    Ventricle::Input input =
      ventricleInput(P.period, &atrialPressure, P.ventricleStiffness);
    // A mitral stenosis leaves a fraction of the orifice: the conductance of the
    // valve, open and closed, scales with it, and the impedance of the plane,
    // mitralArea / K, follows. The ventricle then receives exactly the flow rate
    // that crosses the plane, as without the scale.
    input.Kat *= P.mitralScale;
    input.Kp *= P.mitralScale;
    Ventricle ventricle(input);
    startVentricle(ventricle, input);

    // Restart: flow, history, ventricle and, for the same fluid, psi and n.
    const Real dt = P.period / static_cast<Real>(P.steps);
    size_t stepOffset = 0;
    HostVector previousVelocity = HostVector::Zero(3 * nodes); // u^{n-1} of a restart
    if (!P.restart.empty())
    {
      std::ifstream f(P.restart, std::ios::binary);
      const bool known = Signature::check(f, Checkpoint::kind, renumbered);
      std::uint64_t savedNodes = 0, savedStep = 0;
      std::int32_t savedFluid = -1;
      Real savedDt = 0, savedPressure = 0;
      Checkpoint::get(f, savedNodes);
      Checkpoint::get(f, savedStep);
      Checkpoint::get(f, savedFluid);
      Checkpoint::get(f, savedDt);
      Checkpoint::get(f, savedPressure);
      if (!f || !known)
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
        const auto position = f.tellg();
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
        else
        {
          // The tag is of what comes after the tracers, or the file ends here.
          f.clear();
          f.seekg(position);
        }
      }
      // The moving mesh, appended by the checkpoints of a run with
      // wall=membrane: its displacement, its velocity w and the cell volumes
      // that the geometric conservation law carries from one step to the next.
      if (P.membrane)
      {
        char tag[4] = {};
        f.read(tag, 4);
        if (!f || std::string(tag, 4) != "FSI1")
        {
          std::cerr << "The checkpoint " << P.restart
                    << " is of a run with a rigid wall: it has no moving mesh"
                    << std::endl;
          return EXIT_FAILURE;
        }
        HostVector d(3 * nodes), w(3 * nodes), volumes(cells);
        if (!Checkpoint::getVector(f, d.data(), 3 * nodes) ||
          !Checkpoint::getVector(f, w.data(), 3 * nodes) ||
          !Checkpoint::getVector(f, volumes.data(), cells))
        {
          std::cerr << "The moving mesh of the checkpoint " << P.restart
                    << " is incomplete" << std::endl;
          return EXIT_FAILURE;
        }
        toDevice(d.data(), moving.displacement);
        toDevice(w.data(), moving.velocity);
        toDevice(volumes.data(), moving.volumeOld);
        // x = X + d, and the normals where the wall stands now. The prestress
        // and the fibres are those of the reference mesh, which has not moved.
        combine(nodal.coordinates, 1, moving.reference, 1, moving.displacement);
        wallNormals(*membrane, nodal.coordinates, imagedNormal, nodal.wallNormal);
        std::cout << "[restart] the wall and the mesh of the file" << std::endl;
      }
      if (P.tracers)
      {
        std::cout << "[restart] tracers "
                  << (tracersRead ? "from the file" : "start at zero") << std::endl;
      }
      velocity.setData(un);
      toDevice(previousVelocity.data(), nodal.previous);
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
    // u^n and u^{n-1} are those of the device at the end of the step.
    const auto writeCheckpoint = [&](size_t step) {
      const HostVector un = toHost(coefficients(velocity));
      const HostVector previousVelocity = toHost(nodal.previous);
      const std::string name = P.output + ".restart";
      {
        std::ofstream f(name + ".tmp", std::ios::binary);
        f << Signature::of(Checkpoint::kind, renumbered);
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
        if (P.membrane)
        {
          // The mesh of the step: the wall of the checkpoint stands where the
          // displacement puts it, and w and the old volumes start the next step.
          const HostVector d = toHost(moving.displacement);
          const HostVector w = toHost(moving.velocity);
          const HostVector volumes = toHost(moving.volumeOld);
          f.write("FSI1", 4);
          Checkpoint::putVector(f, d.data(), 3 * nodes);
          Checkpoint::putVector(f, w.data(), 3 * nodes);
          Checkpoint::putVector(f, volumes.data(), cells);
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
    GridFunction precursorField(qh);    ///< M (mol/m^3).
    GridFunction conversionField(qh);   ///< C (mol/m^3).
    GridFunction activationField(qh);
    GridFunction filmThrombinField(qh); ///< T of the film (mol/m^3), 0 off it.
    GridFunction filmFibrinField(qh);   ///< delta F of the film (mol/m^2).
    GridFunction residenceField(qh);    ///< tau_R (s).
    GridFunction displacementField(vh); ///< Of the mesh, that of the wall on it (m).
    GridFunction tawssField(qh);        ///< Wall indices of the recorded cycle,
    GridFunction osiField(qh);          ///< filled at its last step.
    GridFunction ecapField(qh);
    GridFunction rrtField(qh);
    WallIndices wallIndex;
    CycleSummary cycleSummary;
    if (indices)
    {
      const auto zero = HostVector(HostVector::Zero(nodes));
      tawssField.setData(zero);
      osiField.setData(zero);
      ecapField.setData(zero);
      rrtField.setData(zero);
    }
    if (P.membrane)
      displacementField.setData(HostVector(HostVector::Zero(3 * nodes)));
    Chemistry chem = P.chemistry;
    chem.setGain(P.gain, P.xaShare);
    if (P.species)
    {
      std::cout << "[species] PTAGX-c v2.4, f = " << P.xaShare << ": k_a = "
                << chem.amplification << " 1/s, k_XI = " << chem.xiRate
                << " 1/s, k_a + g(1 - eps) = " << P.gain << " 1/s; "
                << (chem.precursor ? "precursor M, k_p = " + std::to_string(chem.deposition)
                                   : std::string("no precursor (F = C)"))
                << "; anti-IIa I_T = " << chem.iiaTotal << ", K = " << chem.iiaKd
                << "; anti-Xa C_X/K = " << chem.xaOccupancy << std::endl;
      const auto zero = HostVector(HostVector::Zero(nodes));
      thrombinField.setData(zero);
      fibrinField.setData(zero);
      factorXaField.setData(zero);
      precursorField.setData(zero);
      conversionField.setData(zero);
      activationField.setData(zero);
      filmThrombinField.setData(zero);
      filmFibrinField.setData(zero);
      residenceField.setData(zero);
      prothrombinField.setData(
        HostVector(HostVector::Constant(nodes, chem.plasmaProthrombin())));
      if (chem.antithrombin0 < chem.plasmaProthrombin())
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
      if (P.membrane)
        grid.add("displacement", displacementField);
      if (indices)
      {
        grid.add("tawss", tawssField)
          .add("osi", osiField)
          .add("ecap", ecapField)
          .add("rrt", rrtField);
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
          .add("precursor", precursorField)
          .add("conversion", conversionField)
          .add("activation", activationField)
          .add("film_thrombin", filmThrombinField)
          .add("film_fibrin", filmFibrinField);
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
    if (P.membrane)
      csv << ",cavityVolume,maxDisplacement,minCellRatio,meshIterations";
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
    Real tolerance = P.tolerance;
    if (tolerance == 0)
      tolerance = P.schur ? schurTolerance : Real(1e-8);
    size_t lag = P.preconditionerLag;
    if (lag == 0)
      lag = P.schur ? KeptPreconditioner::schurLag : 1;
    if (P.schur)
      setSchurOptions();
    PETSc::Solver::KSP solver(flow);
    configureSolver(solver, tolerance, P.maxIterations);
    KeptPreconditioner kept(lag);
    // With a moving wall, Jacobi by vertex: the wall is stiff in its plane only.
    VertexJacobi vertexJacobi;
    if (P.schur)
    {
      std::cout << "[solver] schur, tolerance " << tolerance << ", pc_lag " << lag
                << std::endl;
    }
    else if (P.membrane && P.vertexJacobi)
    {
      const bool installed =
        useVertexJacobi(solver.getHandle(), vertexJacobi, static_cast<int>(nodes));
      std::cout << "[wall] preconditioner: "
                << (installed ? "Jacobi by vertex"
                              : "that of -pc_type, which replaces the Jacobi by vertex")
                << std::endl;
    }
    bool fieldSplits = false;
    size_t fallbacks = 0;

    const Real rho = P.rho;
    const Real pi = Math::Constants::pi();
    // No flow stage when the cycle comes from a file.
    size_t total = P.cycleIn.empty() ? P.cycles * P.steps : 0;
    if (P.endTime > 0)
      total = std::min<size_t>(total, static_cast<size_t>(std::llround(P.endTime / dt)));
    const bool second = P.order == 2;
    const Real dtEff = second ? 2 * dt / 3 : dt; // BDF2: (3/2)(u - past)/dt
    const size_t last = stepOffset + total;
    const size_t checkpointEvery = P.checkpointEvery > 0 ? P.checkpointEvery : P.steps;
    std::chrono::duration<double> rheologyTime{0}, assembly{0}, solve{0};
    // One stored cycle for the species: the velocity every replay_every steps
    // of the LAST cycle, and the TAWSS averaged over it.
    const size_t replayEvery = P.replayEvery > 0 ? P.replayEvery : 1;
    size_t snapshots = P.steps / replayEvery;
    RealView replay;
    size_t recordFrom = 0;
    if (!P.cycleIn.empty())
    {
      // The cycle of another run (cycle_out): no flow stage in this one.
      std::ifstream f(P.cycleIn, std::ios::binary);
      const bool known = Signature::check(f, Cycle::kind, renumbered);
      std::uint64_t savedNodes = 0, savedSnapshots = 0;
      Real savedPeriod = 0;
      std::uint8_t savedMoving = 0;
      Checkpoint::get(f, savedNodes);
      Checkpoint::get(f, savedSnapshots);
      Checkpoint::get(f, savedPeriod);
      Checkpoint::get(f, savedMoving);
      if (!f || !known)
      {
        std::cerr << "Cannot read the cycle " << P.cycleIn
                  << ", or its numbering is not that of " << P.restart << std::endl;
        return EXIT_FAILURE;
      }
      if (savedNodes != nodes || std::abs(savedPeriod - P.period) > 1e-12 * P.period)
      {
        std::cerr << "The cycle " << P.cycleIn << " is of another mesh or period ("
                  << savedNodes << " vertices, period = " << savedPeriod << " s)"
                  << std::endl;
        return EXIT_FAILURE;
      }
      snapshots = savedSnapshots;
      HostVector stored(3 * nodes * snapshots), tawss(nodes), wallShear(nodes);
      if (!Checkpoint::getVector(f, tawss.data(), nodes) ||
        !Checkpoint::getVector(f, wallShear.data(), nodes) ||
        !Checkpoint::getVector(f, stored.data(), 3 * nodes * snapshots))
      {
        std::cerr << "The cycle " << P.cycleIn << " is incomplete" << std::endl;
        return EXIT_FAILURE;
      }
      replay = RealView("AtriumThrombosis::replay", 3 * nodes * snapshots);
      toDevice(stored.data(), replay);
      toDevice(tawss.data(), nodal.tawss);
      toDevice(wallShear.data(), nodal.wallShear);
      std::cout << "[species] cycle " << P.cycleIn << ": " << snapshots << " snapshots"
                << (savedMoving ? ", of a moving wall, seen from the reference mesh" : "")
                << "; no flow stage" << std::endl;
    }
    else if (record)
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
      // With a moving wall the ramp starts from the pressure of its prestress,
      // at which the blood at rest and the wall are in equilibrium.
      const Real rampFrom = P.membrane ? wallPressure : Real(0);
      const Real pIn = rampFrom + ramp *
        (P.inletPressureMean +
          P.inletPressureAmplitude * std::sin(2 * pi * time / P.period) - rampFrom);

      // Mitral plane: ventricular pressure and valve law, or a prescribed pressure.
      Real pOut = rampFrom + ramp * (P.outletPressure - rampFrom);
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
        if (P.membrane)
          pOut = rampFrom + ramp * (pOut - rampFrom);
      }

      // Time levels of the velocity, on the device: u* = 2 u^n - u^{n-1}
      // convects, u^{n+1/2} = (3 u^n - u^{n-1})/2 carries psi and n,
      // (4 u^n - u^{n-1})/3 is the history of BDF2; all u^n for order 1.
      const RealView un = coefficients(velocity);
      const RealView uPrevious = second ? nodal.previous : un;
      combine(coefficients(advecting), 2, un, -1, uPrevious);
      combine(coefficients(past), 4.0 / 3, un, -1.0 / 3, uPrevious);
      // The guess of the solver: u* and p^n.
      copy(coefficients(advecting), u.getSolution().getData());
      copy(coefficients(pressure), p.getSolution().getData());

      const auto r0 = std::chrono::steady_clock::now();
      Diagnostics diagnostics;
      if (elastic)
      {
        // Steps 1 to 3: gradient of u^n, advection, prediction.
        ::Kokkos::deep_copy(nodal.velocity, un);
        recoverGradient(nodal);
        inflowValues(nodal, model, thixotropic, P.developedInlet, inletSize, P.ptt);
        combine(nodal.velocity, 1.5, un, -0.5, uPrevious);
        locateFeet(nodal, dt);
        advect(nodal);
        advanceStructure(
          nodal, nodal.psiPredicted, nodal.sizePredicted, model, thixotropic, dt, P.ptt);
        momentumStress(
          nodal, nodal.psiPredicted, model, fluid, P.mu, dt, P.devss, P.implicit);
      }
      else
      {
        // The viscosity and the stress of CY, from u*.
        ::Kokkos::deep_copy(nodal.velocity, coefficients(advecting));
        recoverGradient(nodal);
        momentumStress(nodal, nodal.psi, model, fluid, P.mu, dt, P.devss, P.implicit);
        diagnostics = diagnose(nodal, model, false);
      }
      if (P.tracers)
      {
        // Tracers at the feet of psi and n, with u^{n+1/2}.
        if (!elastic)
        {
          combine(nodal.velocity, 1.5, un, -0.5, uPrevious);
          locateFeet(nodal, dt);
        }
        advectTracers(nodal);
      }
      ::Kokkos::fence("AtriumThrombosis::rheology");
      const auto r1 = std::chrono::steady_clock::now();

      const FlowCoefficients coefficientsOfStep{
        rho, dtEff, pIn, pOut, P.inletImpedance, mitralImpedance, fluid, P.residual};
      const auto t0 = std::chrono::steady_clock::now();
      const FusedFields fields{coefficients(advecting), coefficients(past), un,
        nodal.viscosity, nodal.increment, nodal.extra0, nodal.extra1, nodal.extra2};
      assembleStep(
        flow, fused, !fieldSplits, step == P.checkAssembly,
        [&] {
          // Few terms: only the vectors, the type and the size of the matrix.
          flow = BoundaryIntegral(p, q).over(mitral);
          flow.assemble();
        },
        [&] {
          assembleFlow(flow, u, p, v, q, advecting, past, velocity, extra0, extra1,
            extra2, viscosity, increment, normal, coefficientsOfStep);
        },
        fields, coefficients(pressure), coefficientsOfStep);
      if (P.membrane && !fused)
      {
        std::cerr << "wall=membrane needs the fused assembly, which this matrix does "
                  << "not take." << std::endl;
        return EXIT_FAILURE;
      }
      if (!fieldSplits)
      {
        // Named splits u and p for -pc_type fieldsplit; harmless otherwise.
        flow.setFieldSplits();
        fieldSplits = true;
      }
      const auto t1 = std::chrono::steady_clock::now();
      kept.prepare(solver.getHandle(), valveOpen);
      const auto [reason, iterations] = solveFlow(flow, solver, kept, step, fallbacks);
      const auto t2 = std::chrono::steady_clock::now();
      if (reason < 0)
      {
        std::cerr << "The linear solver failed at step " << step << ": "
                  << KSPConvergedReasons[reason] << " after " << iterations
                  << " iterations" << std::endl;
        return EXIT_FAILURE;
      }
      copy(u.getSolution().getData(), nodal.next);
      copy(p.getSolution().getData(), coefficients(pressure));

      // Step 5: correction of psi and n with the gradient of the midpoint.
      const auto r2 = std::chrono::steady_clock::now();
      if (elastic)
      {
        if (second)
          combine(nodal.velocity, 0.5, un, 0.5, nodal.next);
        else
          ::Kokkos::deep_copy(nodal.velocity, nodal.next);
        recoverGradient(nodal);
        advanceStructure(nodal, nodal.psi, nodal.size, model, thixotropic, dt, P.ptt);
        diagnostics = diagnose(nodal, model, true);
      }
      const bool recording = record && step > recordFrom;
      if (P.tracers || recording)
      {
        updateTracers(nodal, model, fluid, P.mu, dt, P.tracers);
        if (P.tracers)
          wallTracers(nodal);
      }
      if (recording && P.wallBalance)
      {
        // On the mesh of the step, before it moves.
        balanceWallStress(nodal, fields, nodal.next, coefficients(pressure), rho, dtEff,
          P.membrane ? moving.velocity : RealView());
      }
      if (P.membrane)
      {
        // The wall follows the velocity of the step and the mesh follows the
        // wall; the volumes left by the assembly are those of the mesh of the
        // step, the old ones of the next.
        std::swap(moving.volumeOld, moving.volumeNew);
        fused->volumeOld = moving.volumeOld;
        fused->volumeNew = moving.volumeNew;
        moveMesh(moving, motion, *membrane, nodal.coordinates, nodal.next,
          nodal.cellVertices, nodal.cells, dt);
        if (!(moving.worst > 0.05))
        {
          std::cerr << "The mesh folds at step " << step << ": a cell is at "
                    << moving.worst << " of its volume" << std::endl;
          return EXIT_FAILURE;
        }
        wallNormals(*membrane, nodal.coordinates, imagedNormal, nodal.wallNormal);
      }
      if (recording)
      {
        accumulateTawss(nodal, nodal.next, dt / P.period, P.wallBalance);
        const size_t local = step - recordFrom;
        if (local % replayEvery == 0)
        {
          const size_t slot = (local / replayEvery) % snapshots;
          const auto stored = ::Kokkos::subview(
            replay, std::make_pair(3 * slot * nodes, 3 * (slot + 1) * nodes));
          // With a moving wall, the velocity seen from the reference mesh, on
          // which the species are carried.
          if (P.membrane)
            referenceVelocity(nodal, moving, nodal.next, RealView(stored));
          else
            ::Kokkos::deep_copy(stored, nodal.next);
        }
      }
      ::Kokkos::fence("AtriumThrombosis::rheology");
      const auto r3 = std::chrono::steady_clock::now();
      const double rheologySeconds =
        std::chrono::duration<double>((r1 - r0) + (r3 - r2)).count();
      const double assemblySeconds = std::chrono::duration<double>(t1 - t0).count();
      const double solveSeconds = std::chrono::duration<double>(t2 - t1).count();
      rheologyTime += (r1 - r0) + (r3 - r2);
      assembly += t1 - t0;
      solve += t2 - t1;

      // Flow rates, pressures and energies of the step, on the device. n is
      // outward: the venous flux is negated to read as the inflow.
      FlowSums::value_type sums;
      ::Kokkos::parallel_reduce("AtriumThrombosis::flowSums",
        ::Kokkos::RangePolicy<Exec>(0, nodal.nodes),
        FlowSums{nodal.nodes, second, nodal.next, un, nodal.previous,
          coefficients(pressure), nodal.volume, veinFlux.getVector().getView(),
          mitralFlux.getVector().getView(), veinMean.getVector().getView(),
          mitralMean.getVector().getView()},
        sums);
      const Real qIn = -sums.veinFlux;
      const Real qOut = sums.mitralFlux;
      const Real pVein = sums.veinPressure / veinArea;
      const Real planePressure = sums.mitralPressure / mitralArea;
      // With the skew-symmetric convection, the natural condition of the mitral
      // plane balances p + rho (u.n)^2/2, not p, against p_out + Z u.n. The
      // ventricle reads the mean of that balance, p_out + Q/K: its inflow
      // K (p_at - p_v) is then the flow rate of the plane, and the valve
      // closes when the flow reverses rather than when the jet lowers p.
      atrialPressure =
        P.ventricle ? pOut + mitralImpedance * qOut / mitralArea : planePressure;
      const Real speed = sums.speed;
      if (!std::isfinite(speed) || speed > 50)
      {
        std::cerr << "Diverged at step " << step << ": max |u_i| = " << speed << " m/s"
                  << std::endl;
        return EXIT_FAILURE;
      }
      // Kinetic energy, and the energy removed by the time scheme per unit
      // time: rho/(2 dt) |u^{n+1} - u^n|^2 for backward Euler, rho/(4 dt)
      // |u^{n+1} - 2 u^n + u^{n-1}|^2 for BDF2 (lumped mass).
      const Real kinetic = 0.5 * rho * sums.kinetic;
      const Real timeDissipation = rho / ((second ? 4 : 2) * dt) * sums.jump;
      // u^n becomes u^{n-1}, u^{n+1} becomes u^n.
      ::Kokkos::deep_copy(nodal.previous, un);
      ::Kokkos::deep_copy(un, nodal.next);
      const size_t cycle = (step - 1) / P.steps + 1;
      if (indices && recording)
      {
        cycleSummary.add(dt, valveOpen, qOut, pVein, planePressure, pOut, kinetic);
        // End of diastole: the last step before the ventricle contracts. The
        // valve closes later, with the ventricle already rising.
        if ((step - recordFrom) * dt <= activationOnset + 0.5 * dt)
          cycleSummary.ventricleEnd = pOut;
      }

      csv << time << ',' << cycle << ',' << pIn << ',' << pOut << ','
          << (valveOpen ? 1 : 0) << ',' << qIn << ',' << qOut << ',' << pVein << ','
          << planePressure << ',' << speed << ',' << kinetic << ',' << timeDissipation
          << ',' << diagnostics.solventDissipation << ',' << diagnostics.polymerPower
          << ',' << diagnostics.elasticEnergy << ',' << diagnostics.maxWeissenberg << ','
          << diagnostics.maxTrace << ',' << diagnostics.meanSize << ',' << rheologySeconds
          << ',' << assemblySeconds << ',' << solveSeconds << ',' << iterations;
      if (P.membrane)
      {
        csv << ',' << moving.cavity << ',' << moving.largest << ',' << moving.worst << ','
            << moving.iterations;
      }
      if (P.tracers)
      {
        const HostVector uh = toHost(un);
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
        writeCheckpoint(step);
      if (step % P.outputEvery == 0 || step == last)
      {
        const auto part = [](const RealView& v, size_t from, size_t count) {
          return ::Kokkos::subview(v, std::make_pair(from, from + count));
        };
        ::Kokkos::deep_copy(coefficients(shearRate), nodal.shearRate);
        if (P.membrane)
          ::Kokkos::deep_copy(coefficients(displacementField), moving.displacement);
        if (elastic)
        {
          ::Kokkos::deep_copy(coefficients(relaxation), nodal.relaxation);
          ::Kokkos::deep_copy(coefficients(aggregate), nodal.size);
          ::Kokkos::deep_copy(coefficients(trace), nodal.trace);
          ::Kokkos::deep_copy(coefficients(stress), nodal.stress);
          ::Kokkos::deep_copy(coefficients(psiDiagonal), part(nodal.psi, 0, 3 * nodes));
          ::Kokkos::deep_copy(
            coefficients(psiOffDiagonal), part(nodal.psi, 3 * nodes, 3 * nodes));
        }
        if (P.tracers)
        {
          ::Kokkos::deep_copy(coefficients(age), part(nodal.tracer, 0, nodes));
          ::Kokkos::deep_copy(coefficients(accumulation), part(nodal.tracer, nodes, nodes));
          ::Kokkos::deep_copy(
            coefficients(peakStress), part(nodal.tracer, 2 * nodes, nodes));
          ::Kokkos::deep_copy(coefficients(scalarStress), nodal.scalarStress);
        }
        if (indices && step == last)
        {
          wallIndex = wallIndices(nodal, interiorMask);
          tawssField.setData(wallIndex.tawss);
          osiField.setData(wallIndex.osi);
          ecapField.setData(wallIndex.ecap);
          rrtField.setData(wallIndex.rrt);
        }
        xdmf.write(time).flush();
        csv.flush();
        std::cout << Copos::Run::progress(step, last) << "Step " << step << " / " << last
                  << "  t=" << time
                  << " s  p_pv=" << pIn << "  p_out=" << pOut << " Pa  valve "
                  << (valveOpen ? "open" : "closed") << "  qIn=" << qIn
                  << "  qOut=" << qOut << " m^3/s  max|u_i|=" << speed << " m/s";
        if (P.membrane)
        {
          std::cout << "  V=" << 1e6 * moving.cavity << " mL  max|d_i|="
                    << 1e3 * moving.largest << " mm  mesh its=" << moving.iterations;
        }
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
      else
        Copos::Run::tick(step, last);
    }
    // The species live on the reference mesh.
    if (P.membrane)
    {
      ::Kokkos::deep_copy(nodal.coordinates, moving.reference);
      ::Kokkos::deep_copy(nodal.wallNormal, imagedNormal);
    }
    if (!P.cycleOut.empty())
    {
      const HostVector stored = toHost(replay), tawss = toHost(nodal.tawss),
                       wallShear = toHost(nodal.wallShear);
      {
        std::ofstream f(P.cycleOut + ".tmp", std::ios::binary);
        f << Signature::of(Cycle::kind, renumbered);
        Checkpoint::put(f, static_cast<std::uint64_t>(nodes));
        Checkpoint::put(f, static_cast<std::uint64_t>(snapshots));
        Checkpoint::put(f, P.period);
        Checkpoint::put(f, static_cast<std::uint8_t>(P.membrane ? 1 : 0));
        Checkpoint::putVector(f, tawss.data(), nodes);
        Checkpoint::putVector(f, wallShear.data(), nodes);
        Checkpoint::putVector(f, stored.data(), 3 * nodes * snapshots);
      }
      std::rename((P.cycleOut + ".tmp").c_str(), P.cycleOut.c_str());
      std::cout << "[cycle] " << P.cycleOut << ": " << snapshots
                << " snapshots of the last cycle, " << 1e-6 * 8.0 * stored.size() << " MB"
                << std::endl;
    }
    std::cout << "Rheology " << rheologyTime.count() << " s, assembly "
              << assembly.count() << " s, solve " << solve.count() << " s in " << total
              << " steps, " << fallbacks << " solved again with GMRES" << std::endl;
    if (indices && !P.species)
    {
      writeIndices(P, cycleSummary, wallIndex, interiorMask, regionMask, wallAreaHost,
        lumpedVolume, toHost(nodal.wallShear), toHost(nodal.speedMean), HostVector(), 0, 0,
        false);
    }

    // ----------------------------------------------------------- SPECIES ---
    if (P.species)
    {
      const Real endOfFlow = last * dt;
      // 1. Time step: a whole number of stored snapshots, so that the phase of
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

      // 2. tau_R, spun up to its cyclic steady state and then frozen.
      Real tauRegion = 0, tauBody = 0;
      bool settled = false;
      {
        std::vector<Real> area(nodes);
        for (size_t i = 0; i < nodes; ++i)
          area[i] = wallAreaHost(i);
        nodal.wallArea = upload("AtriumThrombosis::wallArea", area.data(), nodes);
        // tau_R starts at zero (section 5.1b) and is advected alone until the
        // drift rate of its wall means, d<tau_R>/dt, falls below tau_tol. The
        // rate is dimensionless and starts at exactly 1 (every parcel ages a
        // second per second); a relative change per period would not do, since
        // it shrinks with the window. A field still drifting would move E and
        // the denominator of I_dist during the chemistry.
        ::Kokkos::deep_copy(nodal.residence, Real(0));
        const size_t perPeriod =
          std::max<size_t>(1, static_cast<size_t>(std::llround(P.period / dtChem)));
        const size_t most =
          std::max<size_t>(perPeriod,
            static_cast<size_t>(std::llround(P.residenceSpin / dtChem)));
        Real wasRegion = 0, wasBody = 0;
        Real drift = 1;
        size_t k = 0, checked = 0;
        while (k < most && !settled)
        {
          ++k;
          const long phase = static_cast<long>(std::llround(k * dtChem / replayDt)) %
            static_cast<long>(snapshots);
          advectResidence(nodal, replay, static_cast<int>(snapshots),
            static_cast<int>(phase), static_cast<int>(substeps), replayDt, dtChem,
            P.residenceMax,
            nodal.feet.get(nodal, replay, static_cast<int>(snapshots),
              static_cast<int>(phase), static_cast<int>(substeps), replayDt, P.footCache));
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
        {
          std::cout << "[species] tau_R: STILL DRIFTING at " << drift
                    << " s/s; raise tau_spin (now " << P.residenceSpin
                    << " s). Both the denominator of I_dist and E(tau_R) would "
                       "move under the run." << std::endl;
        }
        if (tauRegion > 0.95 * P.residenceMax)
        {
          std::cout << "[species] tau_R: the region is pinned at the ceiling, so its "
                       "true residence is longer; raise tau_max to measure it"
                    << std::endl;
        }
      }

      // 3. Activation and wall, with the converged tau_R.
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
      const bool filmOn = nodal.filmVertices.extent(0) > 0;
      if (indices)
      {
        writeIndices(P, cycleSummary, wallIndex, interiorMask, regionMask, wallAreaHost,
          lumpedVolume, toHost(nodal.wallShear), toHost(nodal.speedMean), wallActivation,
          tauRegion, tauBody, settled);
        if (speciesSteps == 0)
        {
          // Flow only: one frame with the wall that the species would see.
          activationField.setData(wallActivation);
          residenceField.setData(toHost(nodal.residence));
          xdmf.write(endOfFlow + dtChem).flush();
        }
      }

      // 4. Plasma everywhere, and the seed if there is one.
      {
        HostVector c = HostVector::Zero(NS * nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          c(NS * i) = chem.plasmaProthrombin();
          c(NS * i + 2) = chem.fibrinogen0;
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
              c(NS * i + 1) = P.seed[4];
              ++seeded;
            }
          }
          std::cout << "[species] seed: " << seeded << " vertices at "
                    << 1e6 * P.seed[4] << " nM of thrombin" << std::endl;
        }
        toDevice(c.data(), nodal.species);
        ::Kokkos::deep_copy(nodal.fibrin, Real(0));
        ::Kokkos::deep_copy(nodal.conversion, Real(0));
      }

      std::ofstream scsv(P.output + "_species.csv");
      // maxThrombin and the fibrin columns include the film; fibrin is the
      // deposit F, conversion C = int R_F dt; maxActive is the thrombin not
      // bound to the anti-IIa (equal to T without it).
      scsv << "t,tBlood,cycle,maxThrombin,maxThrombinRegion,dTdt,hotVolume,fibrin,"
              "fibrinRegion,fibrinFraction,maxFibrin,intProthrombin,intFibrinogen,"
              "seconds,maxThrombinFilm,maxThrombinFilmRegion,fibrinFilm,fibrinFilmRegion,"
              // Section 7: the time series the distal-localisation protocol reads.
              "distalIndex,tauFibrinMean,tauRegionMean,minProthrombinFilmRegion,"
              "minProthrombinRegion,maxActive,conversion,conversionRegion,precursor\n";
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
          const Coagulation m = measureAll(nodal, chem, fm);
          const Real elapsed = tBlood - previousTime;
          const Real rate = elapsed > 0 ? (m.maxThrombin - previousMax) / elapsed : Real(0);
          previousMax = m.maxThrombin;
          previousTime = tBlood;
          if (ignition < 0 && m.maxActive >= chem.burst)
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
               << volumeProthrombinFloor(nodal) << ',' << m.maxActive << ','
               << m.conversion << ',' << m.conversionRegion << ',' << m.precursor << '\n';
          scsv.flush();
          if (k % (every * 10) == 0 || k == speciesSteps || k == 1)
          {
            const HostVector c = toHost(nodal.species);
            const auto component = [&](int k) {
              HostVector v(nodes);
              for (size_t i = 0; i < nodes; ++i)
                v(i) = c(NS * i + k);
              return v;
            };
            prothrombinField.setData(component(0));
            thrombinField.setData(component(1));
            factorXaField.setData(component(3));
            precursorField.setData(component(4));
            fibrinField.setData(toHost(nodal.fibrin));
            conversionField.setData(toHost(nodal.conversion));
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
                  ff(i) = dl(i) * f(i + NS * nodes);
                }
              }
              filmThrombinField.setData(ft);
              filmFibrinField.setData(ff);
            }
            residenceField.setData(toHost(nodal.residence));
            xdmf.write(endOfFlow + tBlood).flush();
            std::cout << "[species] t=" << tBlood << " s  max T = " << 1e6 * m.maxThrombin
                      << " nM (region " << 1e6 * m.maxThrombinRegion << ", film "
                      << 1e6 * fm.maxThrombin << ")  dT/dt = "
                      << 1e6 * rate << " nM/s  active " << 1e6 * m.maxActive
                      << " nM  deposit = " << m.fibrin << " mol ("
                      << 100 * (m.fibrin > 0 ? m.fibrinRegion / m.fibrin : Real(0))
                      << " % in the region)  " << seconds << " s" << std::endl;
          }
        }
      }
      const double speciesSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - speciesStart)
          .count();
      FilmMeasure summaryFilm;
      const Coagulation summary = measureAll(nodal, chem, summaryFilm);
      std::cout << "[species] " << speciesSteps * dtChem << " s of blood in "
                << speciesSeconds << " s of GPU; feet of " << nodal.feet.phases()
                << " phases kept (" << nodal.feet.megabytes() << " MB)" << std::endl;
      if (ignition >= 0)
      {
        std::cout << "[species] ignited at t = " << ignition
                  << " s of blood (thrombin not bound to the anti-IIa above 100 nM)"
                  << std::endl;
      }
      else
      {
        std::cout << "[species] did not ignite: max active T = " << 1e6 * summary.maxActive
                  << " nM after " << speciesSteps * dtChem
                  << " s. Read dTdt of the CSV: if it has reached zero, no window "
                     "would ignite at this dose." << std::endl;
      }
    }
  }
  PetscFinalize();
  return 0;
}
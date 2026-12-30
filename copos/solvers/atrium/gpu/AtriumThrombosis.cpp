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
 * region_file=<file> gives the region as vertices instead (the appendage up to its
 * neck, from geometria_auricula.py): a line is x y z of a vertex, coordinates of the
 * mesh file; with region too, the region is both.
 *
 * Openings, lumped ventricle and mesh: as AtriumFlow.cpp. The fluids and the
 * exact local updates are in rheology/owens.inc (checked by test_owens.cpp),
 * the vertex kernels (steps 1-3, 5, the stresses, the tracers and the
 * diagnostics) in rheology/flow.inc, and their order in a step in
 * rheology/blood.inc. The mesh, the openings, the ventricle and the files of a
 * run are in rheology/run.inc, the problem of step 4 and its solver in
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
 * The wall layer. The layer and the reach of Xa are below the first cell of
 * these meshes, so each vertex of the wall carries its own layer of thickness
 *   1/delta = c_L (gamma_w/(D_X xi))^(1/3) + sqrt(k_dX/D_X),
 * c_L = Gamma(2/3)/9^(1/3) = 0.651 (Leveque with a prescribed wall flux),
 * gamma_w the cycle mean of the wall shear rate and xi = film_xi, with its
 * own P, T, G, X, M, F and C. In it the thrombin is partitioned by
 * thrombomodulin, chi = b K_TM/(K_TM + T_w) with b = 1 - beta E, and the
 * protein C brake phi = (1 + (1 - w) chi d_w/K_TM)^-1 multiplies R and k_XI.
 *
 * layer=column (the default) resolves it: the vertex carries a column of
 * layer_r + 2 layer_k quadrature levels along its inward normal over [0, L],
 * L = min(layer_reach delta, layer_margin h_w), whose regulated part is
 * [0, delta] and whose buffer reaches the trace in the volume at h_w, the
 * mean height of the neighbours off the wall. A step of a column is
 * advection of the levels along the wall at their own level (layer_advect=1,
 * the feet kept by phase in layer_cache), then implicit normal diffusion
 * with the dose j_X E p_X(t) at s = 0 and the contact dt D/(h_w - s_last) to
 * the lagged trace, then the reaction of each level, with chi and phi on the
 * regulated levels and chi = 0, phi = 1 beyond, exactly as the volume. The
 * diffusion stage is conservative to the last digit, and one level at
 * delta/2 is the lumped film below, exchange 2 D/delta and all.
 *
 * layer=film is that lumped film, which the runs before this one used:
 *   delta dc_w/dt = J + delta S(c_w) - (2 D_c/delta)(c_w - c_int),  J_X = j_X E,
 * one value per vertex, and only where delta_c < h_w; where the mesh
 * resolved the layer the dose was lumped into the fluid with no regulation
 * at all. layer=none lumps it everywhere. c_int is the volume mean of the
 * neighbours off the wall, and what the layer exchanges goes to them
 * conservatively (eqs. 26-27) under either model: the same increment to each
 * when it gives, a share of what each holds when it takes. The vertices of
 * the wall do not react; they take the mean of their neighbours off the wall.
 *
 * Transport. Semi-Lagrangian: the trajectory is integrated back over
 * species_dt in sub-steps of one stored snapshot with ONE interpolation at
 * the foot, so a step of 0.1 s smears less than ten of 0.01 s. A foot beyond
 * an opening takes the entering plasma (inflow=plasma, eq. 14); with
 * inflow=vein only the pulmonary veins do, and blood re-entering by the
 * mitral plane keeps the values it had, which is what the runs before this
 * one did.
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
 * characteristics; 0: traced at every step), layer (column; film, none),
 * layer_r (6), layer_k (4), layer_reach (3), layer_margin (0.8),
 * layer_advect (1), layer_cache (1024 MB), inflow (plasma; vein),
 * xa_t0 (0 s), xa_tau (0: the sustained p_X = 1), xa_re (1): with xa_tau > 0
 * the dose follows the transient release p_X = xa_re exp(-(t - t0)/xa_tau)
 * for t >= t0 and nothing before.
 *
 * p0 is the untreated supply P_s of the patient, which normalises B and from
 * which the plasma P_0 = (1 - warfarin) p0 follows; a0 is A_0 of the closure
 * A = A_0 - P_0 + P + T, so p0 and a0 are not independent; g0 is G_0.
 *
 * Species output: <output>_species.csv, one row every species_every steps,
 * with the maxima and integrals of the atrium and of the region (film
 * included; fibrin is the deposit F), those of the film alone, the series of
 * the distal protocol (I_dist, <tau_R>_F, <tau_R>_LAA, min_LAA P over the
 * film and the volume), then maxActive (max d), conversion, conversionRegion
 * (int C), precursor (int M) and netPrecursor (int (M + F - C), the net
 * precursor transport). Ignition is d >= 100 nM.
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
 * checkpoint_every (steps per cycle), tracers (0), region (none), region_file (none),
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
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <cstdint>
#include <type_traits>
#include <unordered_map>
#include <utility>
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

#include "Copos/Run/Program.h"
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
#include "ptagx/column.inc"
#include "ptagx/foot.inc"
#include "rheology/flow.inc"
#include "rheology/transport.inc"
#include "rheology/run.inc"
#include "rheology/blood.inc"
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
  struct Parameters : FlowParameters
  {
    Rheology blood;              ///< Carreau-Yasuda constants (eta_zero ... cy_a).
      Real ventricleStiffness = 1; ///< lv_stiffness: factor on the passive law.
    Real mitralScale = 1;        ///< mitral_scale: open fraction of the mitral area.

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
    Real filmLength = 5e-3;   ///< xi of eq. (19), the transport length (m).
      Real footCache = 1024;    ///< Device memory for the feet of the phases (MB).

    /// @brief The wall layer: the resolved column of the formulation, the
    ///        lumped film of the earlier runs, or none at all.
    enum class Layer
    {
      Column, ///< One 1D column of levels per vertex of the wall.
      Film,   ///< One value per vertex, with the exchange 2 D/delta.
      None    ///< The dose goes straight into the fluid.
    };
    Layer layer = Layer::Column;
    size_t layerRegulated = 6;  ///< r: levels of the column inside delta_c.
    size_t layerBuffer = 4;     ///< k: 2k levels in the buffer beyond it.
    Real layerReach = 3;        ///< L/delta_c before the cap by the first cell.
    Real layerMargin = 0.8;     ///< L/h_w at most, so L stays under the trace.
    bool layerAdvect = true;    ///< Advect the levels along the wall.
    Real layerCache = 1024;     ///< Device memory for the feet of the levels (MB).
    bool plasmaInflow = true;   ///< Plasma at every opening, eq. (14); false:
    ///< at the pulmonary veins alone.
    Real pulseOnset = 0;        ///< t_0 of p_X(t) (s of blood).
    Real pulseDecay = 0;        ///< tau_e (s); 0: the sustained stimulus p_X = 1.
    Real pulseAmplitude = 1;    ///< r_e of the transient release.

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

#include "ptagx/layer_feet.inc"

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
    IntView filmVertices; ///< The vertices of the wall that carry a film
    ///< or, with layer=column, a column.
    int layerLevels = 0;  ///< Levels of every column; 0 without the layer.
    RealView layerState;  ///< NF values at NF (n levels + j) + k.
    RealView layerAdvected;
    RealView layerMass;   ///< m_j (m) at n levels + j.
    RealView layerLow;    ///< Thomas factors at (3 n + class) (levels - 1) + j.
    RealView layerInvp;   ///< Inverse pivots at (3 n + class) levels + j.
    RealView layerEll;    ///< Contact to the trace at 3 n + class.
    IntView layerRegulated; ///< Levels of column n inside delta_c.
    LayerWall layerWall;  ///< Where the levels sit and the wall they travel on.
    IntView layerColumnOf; ///< Column of a vertex, -1 where none.
    LayerFootCache layerFeet; ///< Feet of the levels by phase.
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
    const FootTable& feet, bool plasmaInflow)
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
            if (foot == Foot::Opening && (plasmaInflow || onVein(vein, v, nodes)))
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
   * @brief Hands the fluid what the wall layer left in filmOut: each vertex
   *        off the wall gathers from its films or columns, in their order, so
   *        that there are no atomics and the draws are fractions of its
   *        content before any of them.
   * @param d Vertex data; species updated, filmOut read.
   */
  void scatterToFluid(const Nodal& d)
  {
    const auto species = d.species;
    const auto out = d.filmOut;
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
    scatterToFluid(d);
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
   * It is conservative: the rows and the columns of the stiffness add up to
   * zero. Stable for dt < h^2/(6 D); at D = 4.6e-11 m^2/s that is 700 s, so it
   * never binds, and the bound of the mesh is measured once and stops the run
   * rather than let the floor below hide an oscillation. Zero flux everywhere,
   * which is the condition left once the wall flux is a source.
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
      // The explicit stage is stable while dt D lambda_max <= 1, and
      // lambda_max <= 2 max_i K_ii/V_i for the lumped mass. Past that the
      // floor below would hide an oscillation instead of an error.
      const auto gradients = d.basis;
      Real worst = 0;
      ::Kokkos::parallel_reduce(
        "AtriumThrombosis::diffusionBound", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& most) {
          Real diagonal = 0;
          for (int j = offsets(i); j < offsets(i + 1); ++j)
          {
            const int c = incident(j);
            int self = 0;
            for (int a = 0; a < 4; ++a)
            {
              if (cv(4 * c + a) == i)
                self = a;
            }
            Real dot = 0;
            for (int k = 0; k < 3; ++k)
            {
              const Real g = gradients(13 * c + 3 * self + k);
              dot += g * g;
            }
            diagonal += gradients(13 * c + 12) * dot;
          }
          const Real ratio = diagonal / volume(i);
          most = ratio > most ? ratio : most;
        },
        ::Kokkos::Max<Real>(worst));
      const Real largest =
        std::max({chem.diffusivity, chem.diffusivityFibrinogen, chem.diffusivityXa});
      const Real limit = worst > 0 ? 1 / (2 * largest * worst) : 0;
      if (limit > 0 && dt > limit)
      {
        throw std::runtime_error("species_dt = " + std::to_string(dt) +
          " s is past the stability of the explicit diffusion on this mesh (" +
          std::to_string(limit) + " s): lower species_dt or run with diffusion=0.");
      }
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
#include "ptagx/layer.inc"

  /// @brief Reads key=value arguments into the parameters.
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    const Copos::Run::Settings settings(argc - 1, argv + 1);
    P.output = "AtriumThrombosis";
    P.read(settings, {"N", "CY", "VE", "TVE"});
    const auto real = [&](const char* key, Real& out) { settings.read(key, out); };
    const auto count = [&](const char* key, size_t& out) { settings.read(key, out); };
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
    if (settings.has("layer"))
    {
      const std::string which = settings.get("layer", "column");
      if (which == "column")
        P.layer = Parameters::Layer::Column;
      else if (which == "film")
        P.layer = Parameters::Layer::Film;
      else if (which == "none")
        P.layer = Parameters::Layer::None;
      else
        throw std::invalid_argument("layer is column, film or none.");
    }
    count("layer_r", P.layerRegulated);
    count("layer_k", P.layerBuffer);
    real("layer_reach", P.layerReach);
    real("layer_margin", P.layerMargin);
    real("layer_cache", P.layerCache);
    if (settings.has("layer_advect"))
      P.layerAdvect = settings.get("layer_advect", "") != "0";
    if (settings.has("inflow"))
    {
      const std::string which = settings.get("inflow", "plasma");
      if (which == "plasma")
        P.plasmaInflow = true;
      else if (which == "vein")
        P.plasmaInflow = false;
      else
        throw std::invalid_argument("inflow is plasma or vein.");
    }
    real("xa_t0", P.pulseOnset);
    real("xa_tau", P.pulseDecay);
    real("xa_re", P.pulseAmplitude);
    if (P.layerRegulated < 1 || P.layerBuffer < 1 ||
      P.layerRegulated + 2 * P.layerBuffer > static_cast<size_t>(maxLevels))
    {
      throw std::invalid_argument(
        "layer_r >= 1, layer_k >= 1 and layer_r + 2 layer_k <= " +
        std::to_string(maxLevels) + ".");
    }
    if (!(P.layerReach > 1) || !(P.layerMargin > 0) || !(P.layerMargin < 1))
      throw std::invalid_argument("layer_reach > 1 and layer_margin in (0, 1).");
    if (!(P.pulseOnset >= 0) || !(P.pulseDecay >= 0) || !(P.pulseAmplitude > 0))
      throw std::invalid_argument("xa_t0 >= 0, xa_tau >= 0 and xa_re > 0.");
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
    P.membrane = settings.choose("wall", {"rigid", "membrane"}) == "membrane";
    P.vertexJacobi = settings.choose("wall_pc", {"vertex", "jacobi"}) == "vertex";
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
    settings.readNumbers("wall_apex", "x,y,z,r", P.wallApex);
    const std::string geometric =
      settings.choose("wall_geometric", {"tensile", "full", "none"});
    P.wallLaw.geometric = geometric == "full" ? Membrane::Geometric::Full
      : geometric == "none"                   ? Membrane::Geometric::None
                                              : Membrane::Geometric::Tensile;
    settings.read("cycle", P.cycleIn);
    settings.read("cycle_out", P.cycleOut);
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
  bool setupWall(Nodal& nodal, const Parameters& P, const Chemistry& chem, Real dt,
    size_t nodes, const std::vector<char>& interior, const std::vector<char>& region,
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
    // The resolved column of the formulation, where it was asked for: one per
    // vertex of the wall that reaches the fluid, whatever the mesh resolves,
    // so that the regulation of the wall never disappears under refinement.
    const bool column = P.layer == Parameters::Layer::Column;
    LayerSetup ls;
    if (column)
    {
      const std::vector<int> nbV = toHost(nodal.cellNeighbours);
      ls = buildLayer(nodes, fs, xV, nV, cv, nbV, offsets, incident, volume, chem, gV,
        P.filmLength, dt, static_cast<int>(P.layerRegulated),
        static_cast<int>(P.layerBuffer), P.layerReach, P.layerMargin);
    }
    std::vector<Real> deltaOf(nodes, 0);
    for (size_t i = 0; i < nodes; ++i)
    {
      if (column)
        deltaOf[i] = ls.columnOf[i] >= 0 ? ls.thickness[ls.columnOf[i]] : Real(0);
      else if (P.layer == Parameters::Layer::Film)
        deltaOf[i] = fs.delta[i];
    }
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
      if (deltaOf[i] > 0)
      {
        films.push_back(static_cast<int>(i));
        filmDose += wallActivation(i) * area[i];
        filmArea += area[i];
        dMin = std::min(dMin, deltaOf[i]);
        dMax = std::max(dMax, deltaOf[i]);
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
    std::cout << "[species] " << (column ? "column" : "film") << " on " << films.size()
              << " of " << fs.wall << " wall vertices (" << 100 * filmArea / wallArea
              << " % of the area), delta_c " << 1e6 * (films.empty() ? 0 : dMin) << "-"
              << 1e6 * dMax << " um, mean h_w "
              << 1e6 * hMean / std::max<size_t>(counted, 1)
              << " um, xi = " << 1e3 * P.filmLength << " mm, Xa reach "
              << 1e6 * std::sqrt(chem.diffusivityXa / chem.xaDecay) << " um" << std::endl;
    if (column && !films.empty())
    {
      std::cout << "[species] " << ls.levels << " levels per column (" << P.layerRegulated
                << " regulated + " << 2 * P.layerBuffer
                << " of buffer), L = " << 1e6 * ls.minLength << "-" << 1e6 * ls.maxLength
                << " um, " << ls.covered
                << " columns that delta_c covers whole, advection "
                << (P.layerAdvect ? "on" : "off") << std::endl;
      if (ls.outside > 0)
      {
        std::cout << "[species] " << ls.outside
                  << " levels fell outside the mesh and were brought back to its boundary"
                  << std::endl;
      }
    }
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
    nodal.filmDelta = upload("AtriumThrombosis::filmDelta", deltaOf.data(), nodes);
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
    if (column && !films.empty())
      uploadLayer(nodal, ls, chem);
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
    int substeps, Real replayDt, Real dt, const Chemistry& chem, const Parameters& P,
    Real flux)
  {
    const FootTable& feet =
      nodal.feet.get(nodal, replay, snapshots, phase, substeps, replayDt, P.footCache);
    if (nodal.layerLevels > 0 && P.layerAdvect)
    {
      const FootTable& levels = nodal.layerFeet.get(nodal, nodal.layerWall, replay,
        snapshots, phase, substeps, replayDt, P.layerCache);
      advectLayer(nodal, replay, snapshots, phase, substeps, replayDt, chem, levels,
        P.plasmaInflow);
    }
    transportReact(nodal, replay, snapshots, phase, substeps, replayDt, chem, dt, flux,
      feet, P.plasmaInflow);
    std::swap(nodal.species, nodal.speciesAdvected);
    if (nodal.layerLevels > 0)
      layerSpecies(nodal, chem, dt, flux);
    else
      filmSpecies(nodal, chem, dt, flux);
    if (P.diffusion)
      diffuseSpecies(nodal, dt, chem);
    wallSpecies(nodal);
  }

#include "ptagx/residence_measure.inc"

  /// @brief tau_R at the end of its spin-up.
  struct ResidenceState
  {
    Real region = 0;      ///< Mean on the wall of the region (s).
    Real body = 0;        ///< Mean on the rest of the wall (s).
    Real drift = 1;       ///< Rate of change of the means between two checks.
    Real time = 0;        ///< Seconds of blood advected.
    size_t steps = 0;     ///< Steps advected.
    bool settled = false; ///< Whether the drift fell below tau_tol.
  };

  /**
   * @brief Advects tau_R alone, from zero, until its cycle repeats.
   *
   * It stops when the drift rate of its wall means, d<tau_R>/dt, falls below tau_tol.
   * The rate is dimensionless and starts at exactly 1 (every parcel ages a second per
   * second). A relative change per period would not do, since it shrinks with the
   * window. A field still drifting would move E and the denominator of I_dist during
   * the chemistry.
   *
   * Two means are compared at the same phase of the cycle. With a step of s snapshots
   * in a cycle of n, the phase comes back after n / gcd(n, s) steps, which can be
   * several cycles. At other phases the difference is the beat of the field and says
   * nothing about its drift.
   *
   * @param[in,out] d Vertex data, with the area of the wall. Its residence is written.
   * @param[in] replay Velocity of the stored cycle.
   * @param[in] snapshots Snapshots of the cycle. @param[in] substeps Snapshots per step.
   * @param[in] replayDt Time between two snapshots (s).
   * @param[in] P Parameters: tau_max, tau_spin and tau_tol.
   */
  ResidenceState settleResidence(Nodal& d, const RealView& replay, int snapshots,
    int substeps, Real replayDt, const Parameters& P)
  {
    ResidenceState state;
    const Real dt = substeps * replayDt;
    const size_t repeat = static_cast<size_t>(snapshots / std::gcd(snapshots, substeps));
    // A whole number of repeats, so that the last mean is of the same phase too.
    const size_t most = repeat *
      std::max<size_t>(
        1, static_cast<size_t>(std::llround(P.residenceSpin / (repeat * dt))));
    ::Kokkos::deep_copy(d.residence, Real(0));
    while (state.steps < most && !state.settled)
    {
      ++state.steps;
      const int phase = static_cast<int>(
        (state.steps * static_cast<size_t>(substeps)) % static_cast<size_t>(snapshots));
      advectResidence(d, replay, snapshots, phase, substeps, replayDt, dt, P.residenceMax,
        d.feet.get(d, replay, snapshots, phase, substeps, replayDt, P.footCache));
      wallResidence(d);
      if (state.steps % repeat)
        continue;
      const Real region = state.region, body = state.body;
      measureResidence(d, state.region, state.body);
      state.drift =
        std::max(std::fabs(state.region - region), std::fabs(state.body - body)) /
        (repeat * dt);
      state.settled = state.steps > repeat && state.drift < P.residenceTol;
    }
    state.time = state.steps * dt;
    return state;
  }

  /// @brief Prints tau_R and warns when it still drifts or lies at its ceiling.
  void printResidence(const ResidenceState& state, const Parameters& P)
  {
    std::cout << "[species] tau_R " << (state.settled ? "converged" : "DID NOT CONVERGE")
              << " after " << state.time << " s of blood (" << state.steps
              << " steps), cap " << P.residenceMax << " s: " << state.region
              << " s on the wall of the region, " << state.body << " s off it, ratio "
              << (state.body > 0 ? state.region / state.body : Real(0)) << ", drift "
              << state.drift << " s/s" << std::endl;
    if (!state.settled)
    {
      std::cout << "[species] tau_R: STILL DRIFTING at " << state.drift
                << " s/s; raise tau_spin (now " << P.residenceSpin
                << " s). Both the denominator of I_dist and E(tau_R) would "
                   "move under the run."
                << std::endl;
    }
    if (state.region > 0.95 * P.residenceMax)
    {
      std::cout << "[species] tau_R: the region is pinned at the ceiling, so its "
                   "true residence is longer; raise tau_max to measure it"
                << std::endl;
    }
  }

  /// @brief measure() with the film: maxima, deposit and conversion of both.
  Coagulation measureAll(const Nodal& nodal, const Chemistry& chem, FilmMeasure& film)
  {
    Coagulation m = measure(nodal, chem);
    film = nodal.layerLevels > 0 ? measureLayer(nodal, chem) : measureFilm(nodal, chem);
    m.maxThrombin = std::max(m.maxThrombin, film.maxThrombin);
    m.maxThrombinRegion = std::max(m.maxThrombinRegion, film.maxThrombinRegion);
    m.maxActive = std::max(m.maxActive, film.maxActive);
    m.fibrin += film.fibrin;
    m.fibrinRegion += film.fibrinRegion;
    m.conversion += film.conversion;
    m.conversionRegion += film.conversionRegion;
    m.precursor += film.precursor;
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

namespace
{
  /**
   * @brief Solves the flow of all the cycles, records the last one and carries the species
   *        with it.
   * @param meshPath Path of the mesh of the blood. @param P Parameters of the run.
   * @return Exit code.
   */
  int run(const std::string& meshPath, const Parameters& P)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    using namespace Rodin::Variational;
    using HostVector = Math::Vector<Real>;

    const Fluid fluid = P.fluid;
    // The cycle is stored for the species of this run or for those of others.
    const bool record = P.species || !P.cycleOut.empty();
    const bool elastic = isElastic(fluid);
    const Rheology model = makeRheology(P.lambdaH, P.etaPlasma, P.blood);
    printFluid(P, model);
    std::cout << std::endl;

    // Numbered along space, unless a file that the run reads is not.
    const bool renumbered = Signature::numbering(P.restart, Checkpoint::kind,
      Signature::numbering(P.cycleIn, Cycle::kind, P.renumber));
    const auto host = loadAtrium(meshPath, P.scale, renumbered);
    const Mesh<DeviceContext> mesh(DeviceContext{}, host);

    H1 vh(std::integral_constant<size_t, 1>{}, mesh, 3);
    H1 qh(std::integral_constant<size_t, 1>{}, mesh);
    PETSc::Variational::TrialFunction u(vh);
    PETSc::Variational::TrialFunction p(qh);
    PETSc::Variational::TestFunction v(vh);
    PETSc::Variational::TestFunction q(qh);
    u.setName("u");
    p.setName("p");

    const size_t nodes = host.getVertexCount();
    const size_t cells = host.getCellCount();
    const Real volume = host.getVolume();
    Nodal nodal;
    const FlowMesh meshData = setupFlow(nodal, host, qh, vh, P.scale, P.region,
      P.regionFile, P.tracers, P.tracers || record);
    const HostVector& lumpedVolume = meshData.lumpedVolume;
    const std::vector<char>& interiorMask = meshData.interior;
    const std::vector<char>& regionMask = meshData.region;
    // Kept for the layer of the species, built once after the flow stage.
    const std::vector<int>& hostOffsets = meshData.offsets;
    const std::vector<int>& hostIncident = meshData.incident;
    const std::vector<int>& hostCellVertices = meshData.cellVertices;
    FlowFields fields(
      vh, qh, nodal, fluid == Fluid::Newtonian ? P.mu : model.viscosity(0));
    startBlood(nodal, model, P);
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
    std::optional<FusedFlow> fused;
    if (P.fused)
      fused = makeFusedFlow(nodal, host, qh, P.tauOrder, P.membrane);
    // Moving wall: the membrane, the motion of the mesh and its geometry. The
    // coordinates of nodal are those of the moving mesh during the flow stage.
    std::optional<Wall> membrane;
    MeshMotion motion;
    MovingMesh moving;
    // Of the wall: the bed acts along it; nodal.wallNormal follows the wall.
    RealView imagedNormal;
    // Pressure the imaged wall is in equilibrium with.
    const Real wallPressure = P.wallPressure < 0 ? P.inletPressureMean : P.wallPressure;
    if (P.membrane)
    {
      // The blood starts at rest at that pressure.
      ::Kokkos::deep_copy(coefficients(fields.pressure), wallPressure);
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
      moving.cavity = volume;
      fused->moving = true;
      fused->meshVelocity = moving.velocity;
      fused->volumeOld = moving.volumeOld;
      fused->volumeNew = moving.volumeNew;
      const Real wallStep = P.getStep();
      imagedNormal = RealView("Wall::imagedNormal", 3 * nodes);
      ::Kokkos::deep_copy(imagedNormal, nodal.wallNormal);
      fused->wallTerms = [&, wallStep](const CSRTarget& target, const FusedFields& f) {
        assembleWall(*membrane, nodal.coordinates, moving.displacement, f.velocity,
          fused->fixed, imagedNormal, wallStep, target);
      };
    }

    const BoundaryNormal normal(mesh);
    TestFunction vk(vh);
    TestFunction qk(qh);
    const Openings openings = makeOpenings(host, normal, vk, qk);
    // Lumped area of a vertex of the wall, for the dose of the layer.
    LinearForm wallMean(qk);
    wallMean = BoundaryIntegral(RealFunction(1), qk).over(wall);
    wallMean.assemble();
    const auto wallAreaHost = wallMean.getVector().download();

    Circulation circulation(P, openings.mitralArea,
      {P.ventricleStiffness, P.mitralScale,
        P.membrane ? std::optional<Real>(wallPressure) : std::nullopt});

    const Real dt = P.getStep();
    size_t stepOffset = 0;
    if (!P.restart.empty())
    {
      const auto readWall = [&](std::ifstream& f, bool) {
        // The moving mesh, appended by the checkpoints of a run with wall=membrane: its
        // displacement, its velocity w and the cell volumes that the geometric
        // conservation law carries from one step to the next.
        if (!P.membrane)
          return;
        if (!Checkpoint::findBlock(f, "FSI1"))
        {
          throw std::runtime_error("The checkpoint " + P.restart +
            " is of a run with a rigid wall: it has no moving mesh.");
        }
        if (!Checkpoint::getView(f, moving.displacement) ||
          !Checkpoint::getView(f, moving.velocity) ||
          !Checkpoint::getView(f, moving.volumeOld))
        {
          throw std::runtime_error(
            "The moving mesh of the checkpoint " + P.restart + " is incomplete.");
        }
        // x = X + d, and the normals where the wall stands now. The prestress
        // and the fibres are those of the reference mesh, which has not moved.
        combine(nodal.coordinates, 1, moving.reference, 1, moving.displacement);
        wallNormals(*membrane, nodal.coordinates, imagedNormal, nodal.wallNormal);
        std::cout << "[restart] the wall and the mesh of the file" << std::endl;
      };
      stepOffset = Checkpoint::read(
        P, renumbered, dt, coefficients(fields.velocity), nodal, circulation, readWall)
                     .first;
    }
    const auto writeCheckpoint = [&](size_t step) {
      Checkpoint::write(P.output + ".restart", renumbered, step, dt, P,
        coefficients(fields.velocity), nodal, circulation, [&](std::ofstream& f) {
          if (!P.membrane)
            return;
          // The mesh of the step: the wall of the checkpoint stands where the
          // displacement puts it, and w and the old volumes start the next step.
          f << "FSI1";
          Checkpoint::putView(f, moving.displacement);
          Checkpoint::putView(f, moving.velocity);
          Checkpoint::putView(f, moving.volumeOld);
        });
    };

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
    // Wall indices of the recorded cycle, filled at its last step.
    const HostVector none = HostVector::Zero(nodes);
    WallIndices wallIndex{none, none, none, none};
    CycleSummary cycleSummary;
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
    const HostSpaces onHost(host, qh, vh);
    FieldRecorder xdmf(P.output, onHost);
    recordBlood(xdmf, nodal, elastic, fields.velocity, fields.pressure);
    if (P.membrane)
      xdmf.add("displacement", moving.displacement);
    if (indices)
    {
      xdmf.add("tawss", wallIndex.tawss)
        .add("osi", wallIndex.osi)
        .add("ecap", wallIndex.ecap)
        .add("rrt", wallIndex.rrt);
    }
    if (P.tracers)
      recordTracers(xdmf, nodal);
    if (P.species)
    {
      xdmf.add("thrombin", thrombinField)
        .add("fibrin", fibrinField)
        .add("prothrombin", prothrombinField)
        .add("factor_xa", factorXaField)
        .add("precursor", precursorField)
        .add("conversion", conversionField)
        .add("activation", activationField)
        .add("film_thrombin", filmThrombinField)
        .add("film_fibrin", filmFibrinField)
        .add("residence", residenceField);
    }
    xdmf.write(stepOffset * dt).flush();
    std::ofstream csv(P.output + ".csv");
    csv << balanceColumns << bloodColumns
        << (P.membrane ? ",cavityVolume,maxDisplacement,minCellRatio,meshIterations" : "")
        << (P.tracers ? tracerColumns : "") << '\n';

    Problem flow(u, p, v, q);
    FlowSolver solver(flow, u, p, q, P);
    // With a moving wall, Jacobi by vertex: the wall is stiff in its plane only.
    VertexJacobi vertexJacobi;
    if (!P.schur && P.membrane && P.vertexJacobi)
    {
      const bool installed =
        useVertexJacobi(solver.getHandle(), vertexJacobi, static_cast<int>(nodes));
      std::cout << "[wall] preconditioner: "
                << (installed ? "Jacobi by vertex"
                              : "that of -pc_type, which replaces the Jacobi by vertex")
                << std::endl;
    }

    const bool second = P.order == 2;
    const Real dtEff = second ? 2 * dt / 3 : dt; // BDF2: (3/2)(u - past)/dt
    // No flow stage when the cycle comes from a file.
    const size_t total = P.cycleIn.empty() ? P.getStepCount() : 0;
    const size_t last = stepOffset + total;
    const size_t checkpointEvery = P.checkpointEvery > 0 ? P.checkpointEvery : P.steps;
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
    const RealView un = coefficients(fields.velocity);
    const RealView uPrevious = second ? nodal.previous : un;
    const RealView pn = coefficients(fields.pressure);
    const FusedFields views = fields.getViews();
    StageTimes totalTimes;
    for (size_t step = stepOffset + 1; step <= last; ++step)
    {
      const Real time = step * dt;
      const OpeningStep opening = circulation.step(time, dt);

      // Time levels of the velocity: u* = 2 u^n - u^{n-1} convects and
      // (4 u^n - u^{n-1})/3 is the history of BDF2; all u^n for order 1.
      combine(views.advecting, 2, un, -1, uPrevious);
      combine(views.past, 4.0 / 3, un, -1.0 / 3, uPrevious);

      // Steps 1 to 3 of AtriumRheology.cpp: the stress of the blood, predicted.
      Stopwatch watch;
      StageTimes times;
      predictBlood(nodal, model, P, views.advecting, un, uPrevious, dt);
      ::Kokkos::fence("AtriumThrombosis::predict");
      times.rheology = watch.lap();

      // Step 4: momentum and continuity, for u^{n+1} and p^{n+1}.
      const FlowCoefficients k{P.rho, dtEff, opening.pIn, opening.pOut, P.inletImpedance,
        opening.mitralImpedance, fluid, P.residual};
      solver.assemble(
        step, fused, [&] { assembleFlow(flow, u, p, v, q, fields, normal, k); }, views,
        pn, k);
      times.assembly = watch.lap();
      const auto iterations = solver.solve(step, opening.valveOpen, nodal.next, pn);
      times.solve = watch.lap();

      // Step 5: the stress, corrected with the new velocity.
      const Diagnostics diagnostics = correctBlood(nodal, model, P, un, dt);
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
        balanceWallStress(nodal, views, nodal.next, pn, P.rho, dtEff,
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
          throw std::runtime_error("The mesh folds at step " + std::to_string(step) +
            ": a cell is at " + std::to_string(moving.worst) + " of its volume.");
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
      ::Kokkos::fence("AtriumThrombosis::correct");
      times.rheology += watch.lap();
      totalTimes += times;

      const StepBalance balance = balanceStep(
        nodal, openings, step, second, P.rho, dt, nodal.next, un, nodal.previous, pn);
      circulation.close(balance.qOut, balance.pMitral);
      ::Kokkos::deep_copy(nodal.previous, un);
      ::Kokkos::deep_copy(un, nodal.next);
      if (indices && recording)
      {
        cycleSummary.add(dt, opening.valveOpen, balance.qOut, balance.pVein,
          balance.pMitral, opening.pOut, balance.kinetic);
        // End of diastole: the last step before the ventricle contracts. The
        // valve closes later, with the ventricle already rising.
        if ((step - recordFrom) * dt <= activationOnset + 0.5 * dt)
          cycleSummary.ventricleEnd = opening.pOut;
      }

      writeBalance(csv, time, (step - 1) / P.steps + 1, opening, balance);
      writeBlood(csv, diagnostics, times, iterations);
      if (P.membrane)
      {
        csv << ',' << moving.cavity << ',' << moving.largest << ',' << moving.worst << ','
            << moving.iterations;
      }
      if (P.tracers)
      {
        writeTracers(csv, nodal, meshData, un, openings.mitralFluxHost,
          P.ageThreshold > 0 ? P.ageThreshold : 3 * P.period);
      }
      csv << '\n';
      if (step % checkpointEvery == 0 || step == last)
        writeCheckpoint(step);
      if (step % P.outputEvery == 0 || step == last)
      {
        if (indices && step == last)
          wallIndex = wallIndices(nodal, interiorMask);
        xdmf.write(time).flush();
        csv.flush();
        printStep(step, last, time, opening, balance);
        if (P.membrane)
        {
          std::cout << "  V=" << 1e6 * moving.cavity
                    << " mL  max|d_i|=" << 1e3 * moving.largest
                    << " mm  mesh its=" << moving.iterations;
        }
        printBlood(elastic, diagnostics, times, iterations);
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
    printTimes(totalTimes, total, solver.getFallbacks());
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
      {
        std::vector<Real> area(nodes);
        for (size_t i = 0; i < nodes; ++i)
          area[i] = wallAreaHost(i);
        nodal.wallArea = upload("AtriumThrombosis::wallArea", area.data(), nodes);
      }
      const ResidenceState age = settleResidence(nodal, replay,
        static_cast<int>(snapshots), static_cast<int>(substeps), replayDt, P);
      printResidence(age, P);

      // 3. Activation and wall, with the converged tau_R.
      HostVector wallActivation;
      {
        std::vector<Real> area(nodes), volumeV(nodes);
        for (size_t i = 0; i < nodes; ++i)
        {
          area[i] = wallAreaHost(i);
          volumeV[i] = lumpedVolume(i);
        }
        if (!setupWall(nodal, P, chem, dtChem, nodes, interiorMask, regionMask, area,
              volumeV, hostOffsets, hostIncident, hostCellVertices, wallActivation))
          return EXIT_FAILURE;
      }
      const bool filmOn = nodal.filmVertices.extent(0) > 0;
      if (indices)
      {
        writeIndices(P, cycleSummary, wallIndex, interiorMask, regionMask, wallAreaHost,
          lumpedVolume, toHost(nodal.wallShear), toHost(nodal.speedMean), wallActivation,
          age.region, age.body, age.settled);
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
              "minProthrombinRegion,maxActive,conversion,conversionRegion,precursor,"
              // int (M + F - C): the net precursor transport of the formulation.
              "netPrecursor\n";
      Real previousMax = 0, previousTime = 0, ignition = -1;
      const auto speciesStart = std::chrono::steady_clock::now();
      for (size_t k = 1; k <= speciesSteps; ++k)
      {
        const Real tBlood = k * dtChem;
        const long phase =
          static_cast<long>(std::llround(tBlood / replayDt)) % static_cast<long>(snapshots);
        // p_X(t) of eq. (10): the sustained stimulus unless a pulse was asked for.
        const Real pulse = P.pulseDecay > 0
          ? (tBlood >= P.pulseOnset
                ? P.pulseAmplitude * std::exp(-(tBlood - P.pulseOnset) / P.pulseDecay)
                : Real(0))
          : Real(1);
        speciesStep(nodal, replay, static_cast<int>(snapshots), static_cast<int>(phase),
          static_cast<int>(substeps), replayDt, dtChem, chem, P, P.xaFlux * pulse);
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
               << fm.fibrin << ',' << fm.fibrinRegion << ',' << fm.distalIndex << ','
               << fm.residenceFibrin << ',' << fm.residenceRegion << ','
               << fm.minProthrombinRegion << ',' << volumeProthrombinFloor(nodal) << ','
               << m.maxActive << ',' << m.conversion << ',' << m.conversionRegion << ','
               << m.precursor << ',' << m.precursor + m.fibrin - m.conversion << '\n';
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
              HostVector ft = HostVector::Zero(nodes), ff = HostVector::Zero(nodes);
              if (nodal.layerLevels > 0)
              {
                // The column: the level nearest the wall and sum_j m_j F_j.
                std::vector<Real> t, f;
                layerWallFields(nodal, t, f);
                for (size_t i = 0; i < nodes; ++i)
                {
                  ft(i) = t[i];
                  ff(i) = f[i];
                }
              }
              else
              {
                const HostVector f = toHost(nodal.film);
                const HostVector dl = toHost(nodal.filmDelta);
                for (size_t i = 0; i < nodes; ++i)
                {
                  if (dl(i) > 0)
                  {
                    ft(i) = f(i + nodes);
                    ff(i) = dl(i) * f(i + NS * nodes);
                  }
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
    return EXIT_SUCCESS;
  }
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumThrombosisPETSc mesh.mesh [key=value ...]"
              << std::endl;
    return EXIT_FAILURE;
  }
  const Parameters P = Copos::Run::readOrExit([&] { return parse(argc, argv); });
  const std::string mesh = argv[1];
  const ::Kokkos::ScopeGuard runtime(argc, argv);
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    return run(mesh, P);
  });
}

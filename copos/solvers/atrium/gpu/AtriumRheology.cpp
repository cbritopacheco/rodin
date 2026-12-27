/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file AtriumRheology.cpp
 * @brief Pressure-driven flow of blood in the left atrium on a fixed domain,
 *        Newtonian, Carreau-Yasuda, viscoelastic and thixotropic-viscoelastic
 *        (Owens), assembled and solved on the device.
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
 * Constants of the blood. blood=legacy (the default) keeps the Carreau-Yasuda
 * constants of Atrium/Fluid. blood=ref takes the set of whole blood at 37 C of
 * Boyd, Buick & Green, Phys. Fluids 19, 093103 (2007): eta_0 = 0.16 and
 * eta_inf = 0.0035 Pa s, lambda = 8.2 s, n = 0.2128, a = 0.64, and mu =
 * eta_inf for the fluid N. Every constant has its key. A run writes its
 * constants to <output>.params.
 *
 * Multimode fluid (fluid=PTT): tau_p = sum_k G_k (c_k - I), G_k = eta_k/lambda_k,
 * each c_k a linear Phan-Thien-Tanner mode (affine) of relaxation time
 * lambda_k/(1 + epsilon_k (tr c_k - 3)), with the scheme of VE mode by mode
 * and the solvent eta_plasma. The default modes are those of whole blood of
 * Campo-Deano et al., Biomicrofluidics 7, 034102 (2013): (eta, lambda,
 * epsilon) = (0.05, 7, 0.2), (0.001, 0.4, 0.5), (0.001, 0.04, 0.5), (0.0016,
 * 0.006, 0.5). fluid=GNP is the generalised Newtonian fluid with the steady
 * shear viscosity of those modes, eta_plasma + sum_k eta_k/f_k, f_k^3 - f_k^2
 * = 2 epsilon_k (lambda_k gd)^2: the pair PTT, GNP isolates the memory as VE,
 * CY does for Owens.
 *
 * transport=2 adds to the linear interpolation at the foot of step 2 (and of
 * the tracers) the fraction `blend` (0.8) of the quadratic term built with
 * vertex gradients, kept within the values around the foot (Bermejo &
 * Staniforth, Mon. Wea. Rev. 120, 1992). The first order has a numerical
 * diffusion |u| h/2 that erases n, psi and the age over a few cycles where the
 * flow is slow; transport=2 leaves the fraction 1 - blend of it. A correction
 * by an advection with the reversed velocity (MacCormack) was tried and is not
 * used: on these meshes it is anti-diffusive and the limited field gains mass.
 * init=steady starts psi and n from the steady state of the first velocity
 * gradient instead of c = I and n_init, when they do not come from the
 * checkpoint.
 *
 * Openings, lumped ventricle and mesh: as AtriumFlow.cpp. The fluids and the
 * exact local updates are in rheology/owens.inc (checked by test_owens.cpp),
 * the vertex kernels (steps 1, 3 and 5, the stresses, the tracers and the
 * diagnostics) in rheology/flow.inc, step 2 in rheology/transport.inc, the
 * statistics in rheology/statistics.inc, the shear stress of wall_shear=balance in
 * rheology/walltraction.inc, the checks of the key verify in
 * rheology/verify.inc, the problem of step 4 and its solver in
 * rheology/problem.inc. From the second step on, that problem is assembled
 * by one kernel per cell straight into the PETSc matrix (rheology/fused.inc).
 * The fields of a step stay on the device: the host
 * reads back only the sums of the CSV, checkpoints and output. The solver
 * starts from u* and p^n. The flow problem is a PETSc matrix of the Kokkos
 * type solved by PETSc.
 *
 * Usage:
 *   KokkosAtriumRheologyPETSc mesh.mesh [key=value ...] [PETSc options]
 * Keys: fluid (TVE; N, CY, VE, TVE, PTT, GNP), blood (legacy; ref), transport
 * (1; 2), blend (0.8), stasis_rate (1), init (uniform; steady), solver (jacobi;
 * schur), eta0, eta_inf, cy_lambda, cy_n, cy_a, a0, a_crit, gd_crit, gd_max,
 * modes_eta, modes_lambda, modes_epsilon (lists of up to four), verify
 * (transport; rheology), verify_steps (200), stab (asgs; split), order (2; 1), cycles
 * (2), steps (850, per cycle), t_end (stop at that time), period (0.85), rho
 * (1060), mu (0.0049, fluid N), p_in (1200), p_in_amplitude (200), ramp
 * (0.25, cycles), z_in (1000), lv (1), p_out (0), inlet (developed; relaxed),
 * n_in (1.5, with inlet=relaxed), n_init (-1: n_st(0)), devss (1), implicit
 * (2), ptt (0), eta_plasma (0.0012), lambda_h (0.005), output (AtriumRheology),
 * output_every (17), tolerance (1e-8;
 * 1e-10 with solver=schur, whose residual is not preconditioned), max_iterations (5000), pc_lag (1; 50
 * with solver=schur: most steps between two set-ups of the preconditioner),
 * restart (none),
 * checkpoint_every (steps per cycle), tracers (0), region (none),
 * age_threshold (3 periods), wall_shear (gradient: the stress of the wall comes from
 * the mean velocity gradient of the cells of the vertex, first order and low by h/(2 R)
 * in a tube of radius R; balance: from the momentum of those cells, second order),
 * assembly (fused; generic), check_assembly (0: the
 * step whose fused system is compared with the generic one), tau_order (2:
 * the rule of the convective terms of tau, that of the generic assembly),
 * renumber (1: vertices and cells along a Morton curve; 0: as in the mesh file.
 * A run takes the numbering of the restart that it reads).
 *
 * Checkpoints: every checkpoint_every steps (by default, at the end of every
 * cycle) and at its last step, the run writes <output>.restart
 * (u^n, u^{n-1}, psi, n, the state of the ventricle, the step and the wall
 * shear stress integrated in the cycle under way). A run with
 * restart=<file> on the same mesh and time step continues from it: time, cycle
 * numbers and the ventricle go on, and cycles / t_end count from there. psi and
 * n are taken from the file only if it was written by the same fluid; otherwise
 * they start from c = I and n_init, so that every fluid can start from one
 * developed flow (e.g. a Newtonian spin-up).
 * PETSc options: the flow solver has no prefix; BiCGStab(4) with Jacobi by
 * default, and a step whose solve fails is solved again with GMRES(100)
 * before the run stops. The unknowns are split in u and p for -pc_type
 * fieldsplit. pc_lag keeps a preconditioner that costs to set up for at most
 * that number of steps; it is also renewed when the valve switches and when the
 * iterations grow by half.
 * solver=schur sets FGMRES with an upper Schur factorisation, Jacobi on the
 * velocity with conjugate gradients on the closed valve (fsi/wallblock.inc),
 * and algebraic multigrid on the pressure Schur complement.
 * Output: <output>.xdmf, <output>.csv (one row per step) and <output>.params.
 * The elastic fluids also write tau_p (polymer_stress_*) and
 * effective_viscosity = eta_plasma + tau_p:D/gd^2. The CSV ends with the
 * stagnant fraction of the volume (gd < stasis_rate, 1 1/s) in the atrium and
 * in the region, and the means in the region of gd, of the kinetic energy per
 * volume, of n and of the viscosity. <output>.cycles.csv has one row per
 * complete cycle with the area means on the wall, and on the wall inside the
 * region, of the time-averaged wall shear stress and of the oscillatory shear
 * index, both integrated over every step of the cycle, their ratio (ECAP) and
 * the fraction of the wall below 0.04 Pa; <output>.wall.xdmf has the two
 * fields, one frame per cycle.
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

#include "rheology/owens.inc"
#include "ptagx/foot.inc"
#include "rheology/flow.inc"
#include "rheology/transport.inc"
#include "rheology/indices.inc"
#include "rheology/statistics.inc"
#include "rheology/verify.inc"
#include "rheology/fused.inc"
#include "fsi/wallblock.inc"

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
      std::string output = "AtriumRheology";
      std::string restart;
      size_t checkpointEvery = 0; ///< Steps between checkpoints; 0: one cycle.
      size_t outputEvery = 17;
      Real tolerance = 0; ///< 0: 1e-8, or schurTolerance.
      size_t maxIterations = 5000;
      size_t preconditionerLag = 0; ///< 0: 1, or KeptPreconditioner::schurLag.
      bool fused = true;       ///< assembly=fused
      bool renumber = true;     ///< Mesh along a Morton curve.
      size_t checkAssembly = 0; ///< Step whose fused system is compared, 0: none.
      size_t tauOrder = 2;      ///< Rule of the convective terms of tau, as the generic assembly.
      bool tracers = false;
      std::array<Real, 4> region{0, 0, 0, -1}; ///< Centre and radius, mesh units.
      Real ageThreshold = -1;                  ///< -1: three periods.
      int transport = 1;        ///< Order of the advection of psi, n and the tracers.
      Real blend = 0.8;         ///< Fraction of the quadratic term, transport=2.
      bool wallBalance = false; ///< wall_shear=balance
      Real stasisRate = 1; ///< Shear rate below which the blood counts as stagnant.
      bool steadyStart = false; ///< init=steady
      std::string solver = "jacobi";
      std::string verify; ///< "", "transport" or "rheology".
      size_t verifySteps = 200;
      std::string blood = "legacy";
      bool modeViscosity = false; ///< Fluid GNP: the steady viscosity of the modes.
      // Material constants given by keys; negative: those of the set `blood`.
      Real etaZero = -1, etaInf = -1, cyLambda = -1, cyN = -1, cyA = -1;
      Real a0 = -1, aCrit = -1, gdCrit = -1, gdMax = -1;
      std::vector<Real> modeEta, modeLambda, modeEpsilon;
  };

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
    real("tolerance", P.tolerance);
    count("max_iterations", P.maxIterations);
    count("pc_lag", P.preconditionerLag);
    count("check_assembly", P.checkAssembly);
    count("tau_order", P.tauOrder);
    count("checkpoint_every", P.checkpointEvery);
    count("output_every", P.outputEvery);
    real("age_threshold", P.ageThreshold);
    const auto list = [&](const char* key, std::vector<Real>& out) {
      if (!settings.has(key))
        return;
      std::string r = settings.get(key, "");
      std::replace(r.begin(), r.end(), ',', ' ');
      std::istringstream in(r);
      out.clear();
      for (Real x; in >> x;)
        out.push_back(x);
    };
    const auto named = [&](const char* key, std::initializer_list<const char*> values,
                         std::string& out) {
      if (!settings.has(key))
        return;
      std::string all;
      for (const char* value : values)
      {
        if (settings.get(key, "") == value)
        {
          out = value;
          return;
        }
        all += std::string(all.empty() ? "" : ", ") + value;
      }
      throw std::invalid_argument(std::string(key) + " is one of: " + all + ".");
    };
    real("eta0", P.etaZero);
    real("eta_inf", P.etaInf);
    real("cy_lambda", P.cyLambda);
    real("cy_n", P.cyN);
    real("cy_a", P.cyA);
    real("a0", P.a0);
    real("a_crit", P.aCrit);
    real("gd_crit", P.gdCrit);
    real("gd_max", P.gdMax);
    list("modes_eta", P.modeEta);
    list("modes_lambda", P.modeLambda);
    list("modes_epsilon", P.modeEpsilon);
    count("verify_steps", P.verifySteps);
    real("stasis_rate", P.stasisRate);
    real("blend", P.blend);
    named("blood", {"legacy", "ref"}, P.blood);
    named("solver", {"jacobi", "schur"}, P.solver);
    named("verify", {"transport", "rheology"}, P.verify);
    choice("init", "steady", "uniform", P.steadyStart);
    if (settings.has("transport"))
    {
      P.transport = settings.get("transport", P.transport);
      if (P.transport != 1 && P.transport != 2)
        throw std::invalid_argument("transport is 1 or 2.");
    }
    // The Newtonian fluid of a set of constants has its eta_inf.
    if (!settings.has("mu") && (P.blood == "ref" || P.etaInf > 0))
      P.mu = P.etaInf > 0 ? P.etaInf : Real(0.0035);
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
      else if (f == "PTT")
        P.fluid = Fluid::Multimode;
      else if (f == "GNP")
      {
        // Generalised Newtonian with the steady viscosity of the modes of PTT.
        P.fluid = Fluid::CarreauYasuda;
        P.modeViscosity = true;
      }
      else
        throw std::invalid_argument("fluid is N, CY, VE, TVE, PTT or GNP.");
      P.fluidName = f;
    }
    settings.requireAllRead();
    return P;
  }

  /**
   * @brief The constants of the fluid: the set of the key blood, the modes of
   *        whole blood for PTT and GNP, and over them those given by keys.
   */
  Rheology fluidModel(const Parameters& P)
  {
    Rheology model = P.blood == "ref" ? referenceBlood() : Rheology();
    const auto given = [](Real value, Real& out) {
      if (value >= 0)
        out = value;
    };
    given(P.etaZero, model.etaZero);
    given(P.etaInf, model.etaInf);
    given(P.cyLambda, model.cyLambda);
    given(P.cyN, model.cyN);
    given(P.cyA, model.cyA);
    given(P.a0, model.a0);
    given(P.aCrit, model.aCrit);
    given(P.gdCrit, model.gdCrit);
    given(P.gdMax, model.gdMax);
    if (P.fluid == Fluid::Multimode || P.modeViscosity)
    {
      setBloodModes(model);
      if (!P.modeEta.empty() || !P.modeLambda.empty() || !P.modeEpsilon.empty())
      {
        const size_t count = P.modeEta.size();
        if (count == 0 || count > static_cast<size_t>(Rheology::maxModes) ||
          P.modeLambda.size() != count || P.modeEpsilon.size() != count)
        {
          throw std::invalid_argument(
            "modes_eta, modes_lambda and modes_epsilon take one "
            "to four values each, the same number.");
        }
        model.modes = static_cast<int>(count);
        for (size_t m = 0; m < count; ++m)
        {
          if (!(P.modeEta[m] > 0 && P.modeLambda[m] > 0 && P.modeEpsilon[m] >= 0))
          {
            throw std::invalid_argument(
              "modes_eta and modes_lambda are positive, modes_epsilon is not negative.");
          }
          model.modeEta[m] = P.modeEta[m];
          model.modeLambda[m] = P.modeLambda[m];
          model.modeEpsilon[m] = P.modeEpsilon[m];
        }
      }
      model.modeViscosity = P.modeViscosity;
    }
    else if (isElastic(P.fluid) && !(model.etaInf > P.etaPlasma))
      throw std::invalid_argument("Owens' fluids need eta_inf above eta_plasma.");
    return makeRheology(P.lambdaH, P.etaPlasma, model);
  }

  /// @brief Writes the constants of the run, for the scripts that read its output.
  void writeParameters(const Parameters& P, const Rheology& model)
  {
    std::ofstream f(P.output + ".params");
    f.precision(12);
    f << "fluid=" << P.fluidName << "\nblood=" << P.blood << "\nrho=" << P.rho
      << "\nmu=" << P.mu << "\neta0=" << model.etaZero << "\neta_inf=" << model.etaInf
      << "\ncy_lambda=" << model.cyLambda << "\ncy_n=" << model.cyN
      << "\ncy_a=" << model.cyA << "\neta_plasma=" << model.etaPlasma
      << "\nlambda_h=" << model.lambdaH << "\nmodulus=" << model.modulus
      << "\na0=" << model.a0 << "\na_crit=" << model.aCrit << "\ngd_crit=" << model.gdCrit
      << "\ngd_max=" << model.gdMax << "\nmodes=" << model.modes;
    const auto row = [&](const char* key, const Real* x) {
      f << "\n" << key << "=";
      for (int m = 0; m < model.modes; ++m)
        f << (m ? "," : "") << x[m];
    };
    row("modes_eta", model.modeEta);
    row("modes_lambda", model.modeLambda);
    row("modes_epsilon", model.modeEpsilon);
    f << "\nperiod=" << P.period << "\nsteps=" << P.steps << "\ntransport=" << P.transport
      << "\nwall_shear=" << (P.wallBalance ? "balance" : "gradient")
      << "\ntracers=" << (P.tracers ? 1 : 0) << "\nscale=" << P.scale << "\n";
  }
}

#include "rheology/problem.inc"
#include "rheology/walltraction.inc"

int main(int argc, char** argv)
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumRheologyPETSc mesh.mesh [key=value ...]"
              << std::endl;
    return EXIT_FAILURE;
  }
  ::Kokkos::ScopeGuard runtime(argc, argv);
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  {
    const Parameters P = parse(argc, argv);
    const Fluid fluid = P.fluid;
    const bool multimode = fluid == Fluid::Multimode;
    const bool elastic = isElastic(fluid);
    const bool thixotropic = fluid == Fluid::Thixotropic;

    const Rheology model = fluidModel(P);
    const Real inletSize = P.inletSize > 0 ? P.inletSize : model.steadySize(0);
    const Real initialSize = P.initialSize < 0
      ? model.steadySize(0)
      : (P.initialSize > 0 ? P.initialSize : inletSize);
    std::cout << "[fluid] " << P.fluidName << "  stabilisation "
              << (P.residual ? "asgs" : "split");
    if (fluid == Fluid::Newtonian)
      std::cout << "  mu = " << P.mu << " Pa s";
    else if (model.modes > 0)
    {
      Real sum = model.etaPlasma;
      std::cout << "  solvent " << model.etaPlasma
                << " Pa s  modes (eta, lambda, epsilon):";
      for (int m = 0; m < model.modes; ++m)
      {
        sum += model.modeEta[m];
        std::cout << " (" << model.modeEta[m] << ", " << model.modeLambda[m] << ", "
                  << model.modeEpsilon[m] << ")";
      }
      std::cout << "  eta(0) = " << sum << " Pa s";
    }
    else
    {
      std::cout << "  eta_CY(0) = " << model.viscosity(0)
                << "  eta_CY(inf) = " << model.etaInf << " Pa s  [" << P.blood << "]";
    }
    if (elastic && !multimode)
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
    if (elastic || P.tracers)
      std::cout << "  transport order " << P.transport;
    std::cout << std::endl;
    writeParameters(P, model);
    if (P.verify == "rheology")
    {
      const bool passed = verifyRheology(model, P.period / static_cast<Real>(P.steps));
      return passed ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    // Numbered along space, unless a file that the run reads is not.
    const bool renumbered = Signature::numbering(P.restart, Checkpoint::kind, P.renumber);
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
    GridFunction increment(qh);
    GridFunction extra0(vh);
    GridFunction extra1(vh);
    GridFunction extra2(vh);
    // Convecting velocity u* and history of the time derivative.
    GridFunction advecting(vh);
    GridFunction past(vh);
    velocity = Zero(3);
    pressure = 0.0;
    increment.setData(HostVector(HostVector::Zero(nodes)));
    viscosity.setData(HostVector(HostVector::Constant(
      nodes, fluid == Fluid::Newtonian ? P.mu : model.viscosity(0))));
    extra0.setData(HostVector(HostVector::Zero(3 * nodes)));
    extra1.setData(HostVector(HostVector::Zero(3 * nodes)));
    extra2.setData(HostVector(HostVector::Zero(3 * nodes)));
    std::cout << "[mesh] " << argv[1] << "  cells=" << cells << " vertices=" << nodes
              << " unknowns=" << (vh.getSize() + qh.getSize()) << std::endl;

    FlowData nodal;
    const auto meshData = setupFlow(nodal, host, qh, vh, P.scale, P.region, P.tracers,
      true, multimode ? model.modes : 1);
    if (!meshData)
      return EXIT_FAILURE;
    const size_t components = static_cast<size_t>(nodal.psiComponents);
    const HostVector& lumpedVolume = meshData->lumpedVolume;
    const std::vector<char>& interiorMask = meshData->interior;
    const std::vector<char>& regionMask = meshData->region;
    // momentumStress() writes the coefficients of the grid functions of the
    // flow problem in place.
    nodal.viscosity = coefficients(viscosity);
    nodal.increment = coefficients(increment);
    nodal.extra0 = coefficients(extra0);
    nodal.extra1 = coefficients(extra1);
    nodal.extra2 = coefficients(extra2);
    ::Kokkos::deep_copy(nodal.size, initialSize);
    ::Kokkos::deep_copy(
      nodal.relaxation, multimode ? model.modeLambda[0] : model.steadyRelaxation(0));
    ::Kokkos::deep_copy(nodal.trace, Real(3));
    if (elastic)
    {
      nodal.effective = RealView("AtriumRheology::effective", nodes);
      ::Kokkos::deep_copy(nodal.effective, model.etaPlasma);
    }
    nodal.wallStress = RealView("AtriumRheology::wallStress", 3 * nodes);
    nodal.wallSum = RealView("AtriumRheology::wallSum", 3 * nodes);
    nodal.wallAbs = RealView("AtriumRheology::wallAbs", nodes);
    if (P.transport == 2)
    {
      nodal.cellBasis = RealView("AtriumRheology::cellBasis", 12 * cells);
      nodal.cellVolume = RealView("AtriumRheology::cellVolume", cells);
      nodal.fieldGradient =
        RealView("AtriumRheology::fieldGradient", 3 * components * nodes);
      cellGeometry(nodal);
    }
    if (P.verify == "transport")
    {
      if (P.transport != 2)
      {
        std::cerr << "verify=transport takes transport=2." << std::endl;
        return EXIT_FAILURE;
      }
      // The sphere of region=x,y,z,r or, without it, the largest found.
      Real centre[3] = {
        P.scale * P.region[0], P.scale * P.region[1], P.scale * P.region[2]};
      Real radius = P.scale * P.region[3];
      if (!(radius > 0))
        radius = largestSphere(host, centre);
      std::cout << "[verify] sphere: region=" << centre[0] / P.scale << ","
                << centre[1] / P.scale << "," << centre[2] / P.scale << ","
                << radius / P.scale << std::endl;
      return verifyTransport(nodal, centre, radius, P.verifySteps,
               static_cast<Real>(P.period / P.steps), P.blend)
        ? 0
        : EXIT_FAILURE;
    }
    // The vertices of the statistics of a step: off the wall, in the region.
    std::vector<int> regionCode(nodes);
    for (size_t i = 0; i < nodes; ++i)
      regionCode[i] = interiorMask[i] ? (regionMask[i] ? 2 : 1) : 0;
    const IntView statisticsMask =
      upload("AtriumRheology::statisticsMask", regionCode.data(), nodes);
    RealView wallArea;
    if (P.wallBalance)
      wallArea = upload("AtriumRheology::wallArea", meshData->wallArea.data(), nodes);
    std::optional<FusedFlow> fused;
    if (P.fused)
      fused = makeFusedFlow(nodal, host, qh, P.tauOrder);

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
    Real atrialPressure = P.rampCycles > 0 ? Real(0) : P.inletPressureMean;
    Ventricle::Input input = ventricleInput(P.period, &atrialPressure);
    Ventricle ventricle(input);
    startVentricle(ventricle, input);

    // Restart: flow, history, ventricle and, for the same fluid, psi and n.
    const Real dt = P.period / static_cast<Real>(P.steps);
    size_t stepOffset = 0;
    bool structureRead = false; // psi and n come from the checkpoint.
    std::uint64_t wallSteps = 0; // Steps in the integrals of the wall shear stress.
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
      HostVector un(3 * nodes), psi, size(nodes);
      bool ok = Checkpoint::getVector(f, un.data(), 3 * nodes) &&
        Checkpoint::getVector(f, previousVelocity.data(), 3 * nodes) &&
        Checkpoint::getBlocks(f, psi, nodes, 6 * Rheology::maxModes) &&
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
      const bool sameFluid = savedFluid == static_cast<std::int32_t>(fluid) &&
        static_cast<size_t>(psi.size()) == components * nodes;
      // Blocks appended to the checkpoint: the tracers (tracers=1) and the
      // integrals of the wall shear stress of the cycle under way.
      bool tracersRead = false;
      for (char tag[4] = {}; f.read(tag, 4);)
      {
        if (std::string(tag, 4) == "TRC1")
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
        else if (std::string(tag, 4) == "WSS1")
        {
          HostVector ws(4 * nodes);
          std::uint64_t count = 0;
          Checkpoint::get(f, count);
          if (!Checkpoint::getVector(f, ws.data(), 4 * nodes))
            break;
          if (sameFluid)
          {
            toDevice(ws.data(), nodal.wallSum);
            toDevice(ws.data() + 3 * nodes, nodal.wallAbs);
            wallSteps = count;
          }
        }
        else
          break;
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
      if (elastic && sameFluid)
      {
        toDevice(psi.data(), nodal.psi);
        toDevice(size.data(), nodal.size);
        structureRead = true;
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
        Checkpoint::putVector(f, psi.data(), components * nodes);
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
        HostVector ws(4 * nodes);
        ws.head(3 * nodes) = toHost(nodal.wallSum);
        ws.tail(nodes) = toHost(nodal.wallAbs);
        f.write("WSS1", 4);
        Checkpoint::put(f, wallSteps);
        Checkpoint::putVector(f, ws.data(), 4 * nodes);
      }
      std::rename((name + ".tmp").c_str(), name.c_str());
    };

    // Host spaces and fields of the output, built once: a device field
    // registered in the XDMF file is copied onto a new host copy of the mesh
    // and a new host space at every write.
    const auto outputVector = vh.download(host);
    const auto outputScalar = qh.download(host);
    GridFunction outVelocity(outputVector);
    GridFunction outPressure(outputScalar);
    GridFunction outShearRate(outputScalar);
    GridFunction outViscosity(outputScalar);
    GridFunction outRelaxation(outputScalar);
    GridFunction outAggregate(outputScalar);
    GridFunction outTrace(outputScalar);
    GridFunction outStress(outputScalar);
    GridFunction outPsiDiagonal(outputVector);
    GridFunction outPsiOffDiagonal(outputVector);
    GridFunction outPolymerDiagonal(outputVector);
    GridFunction outPolymerOffDiagonal(outputVector);
    GridFunction outEffective(outputScalar);
    GridFunction outAge(outputScalar);
    GridFunction outAccumulation(outputScalar);
    GridFunction outPeakStress(outputScalar);
    GridFunction outScalarStress(outputScalar);
    const Real ageThreshold = P.ageThreshold > 0 ? P.ageThreshold : 3 * P.period;
    IO::XDMF xdmf(P.output);
    {
      auto grid = xdmf.grid();
      grid.setMesh(host).add("velocity", outVelocity).add("pressure", outPressure);
      grid.add("shear_rate", outShearRate).add("viscosity", outViscosity);
      if (elastic)
      {
        grid.add("relaxation_time", outRelaxation)
          .add("aggregate_size", outAggregate)
          .add("trace_conformation", outTrace)
          .add("elastic_stress", outStress)
          .add("psi_diagonal", outPsiDiagonal)
          .add("psi_off_diagonal", outPsiOffDiagonal)
          .add("polymer_stress_diagonal", outPolymerDiagonal)
          .add("polymer_stress_off_diagonal", outPolymerOffDiagonal)
          .add("effective_viscosity", outEffective);
      }
      if (P.tracers)
      {
        grid.add("age", outAge)
          .add("stress_accumulation", outAccumulation)
          .add("max_stress", outPeakStress)
          .add("scalar_stress", outScalarStress);
      }
    }
    // Host copies of the fields of the output.
    const auto fillOutput = [&]() {
      outVelocity.getData() = toHost(coefficients(velocity));
      outPressure.getData() = toHost(coefficients(pressure));
      outViscosity.getData() = toHost(coefficients(viscosity));
      outShearRate.getData() = toHost(nodal.shearRate);
      if (elastic)
      {
        outRelaxation.getData() = toHost(nodal.relaxation);
        outAggregate.getData() = toHost(nodal.size);
        outTrace.getData() = toHost(nodal.trace);
        outStress.getData() = toHost(nodal.stress);
        const HostVector psi = toHost(nodal.psi); // the first mode
        outPsiDiagonal.getData() = HostVector(psi.segment(0, 3 * nodes));
        outPsiOffDiagonal.getData() = HostVector(psi.segment(3 * nodes, 3 * nodes));
        const HostVector tp = toHost(nodal.polymer);
        outPolymerDiagonal.getData() = HostVector(tp.head(3 * nodes));
        outPolymerOffDiagonal.getData() = HostVector(tp.tail(3 * nodes));
        outEffective.getData() = toHost(nodal.effective);
      }
      if (P.tracers)
      {
        const HostVector tr = toHost(nodal.tracer);
        outAge.getData() = HostVector(tr.head(nodes));
        outAccumulation.getData() = HostVector(tr.segment(nodes, nodes));
        outPeakStress.getData() = HostVector(tr.tail(nodes));
        outScalarStress.getData() = toHost(nodal.scalarStress);
      }
    };
    fillOutput();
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
    csv << ",stasis,regionStasis,regionShearRate,regionKineticEnergy,"
           "regionAggregateSize,regionViscosity";
    csv << '\n';
    // One row per complete cycle: area means on the wall of the time-averaged
    // wall shear stress (TAWSS) and of the oscillatory shear index, on the
    // whole wall and in the region; ECAP is the ratio of the two means.
    std::ofstream cyclesCsv(P.output + ".cycles.csv");
    cyclesCsv << "cycle,tawss,osi,ecap,regionTawss,regionOsi,regionEcap,"
                 "lowTawssArea,regionLowTawssArea\n";
    GridFunction outTawss(outputScalar);
    GridFunction outOsi(outputScalar);
    outTawss.getData() = HostVector(HostVector::Zero(nodes));
    outOsi.getData() = HostVector(HostVector::Zero(nodes));
    IO::XDMF wallXdmf(P.output + ".wall");
    wallXdmf.grid().setMesh(host).add("tawss", outTawss).add("osi", outOsi);

    // Flow problem and solver; the sparsity pattern is the same at every step.
    Problem flow(u, p, v, q);
    Real tolerance = P.tolerance;
    if (tolerance == 0)
      tolerance = P.solver == "schur" ? schurTolerance : Real(1e-8);
    size_t lag = P.preconditionerLag;
    if (lag == 0)
      lag = P.solver == "schur" ? KeptPreconditioner::schurLag : 1;
    if (P.solver == "schur")
      setSchurOptions();
    std::cout << "[solver] " << P.solver << "  tolerance " << tolerance << "  pc_lag "
              << lag << std::endl;
    PETSc::Solver::KSP solver(flow);
    configureSolver(solver, tolerance, P.maxIterations);
    KeptPreconditioner kept(lag);
    bool fieldSplits = false;
    size_t fallbacks = 0;
    const Real rho = P.rho;
    const Real pi = Math::Constants::pi();
    size_t total = P.cycles * P.steps;
    if (P.endTime > 0)
      total = std::min<size_t>(total, static_cast<size_t>(std::llround(P.endTime / dt)));
    const bool second = P.order == 2;
    const Real dtEff = second ? 2 * dt / 3 : dt; // BDF2: (3/2)(u - past)/dt
    const size_t last = stepOffset + total;
    const size_t checkpointEvery = P.checkpointEvery > 0 ? P.checkpointEvery : P.steps;
    std::chrono::duration<double> rheologyTime{0}, assembly{0}, solve{0};
    bool steadyPending = P.steadyStart && elastic && !structureRead;
    if (steadyPending)
      std::cout << "[init] psi and n of the steady flow" << std::endl;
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
        if (steadyPending)
        {
          // init=steady: n and psi of the steady flow of the gradient found.
          steadyStructure(nodal, model, thixotropic);
          steadyPending = false;
        }
        inflowValues(nodal, model, thixotropic, P.developedInlet, inletSize, P.ptt);
        combine(nodal.velocity, 1.5, un, -0.5, uPrevious);
        locateFeet(nodal, dt);
        advect(nodal, P.transport, P.blend);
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
        advectTracers(nodal, P.transport, P.blend);
      }
      ::Kokkos::fence("AtriumRheology::rheology");
      const auto r1 = std::chrono::steady_clock::now();

      const FlowCoefficients coefficientsOfStep{rho, dtEff, pIn, pOut, P.inletImpedance,
        mitralImpedance, fluid, P.residual};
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
      updateTracers(nodal, model, fluid, P.mu, dt, P.tracers);
      if (P.tracers)
        wallTracers(nodal);
      if (P.wallBalance)
        balanceWallStress(
          nodal, fields, nodal.next, coefficients(pressure), wallArea, rho, dtEff);
      accumulateWallStress(nodal, dt);
      ++wallSteps;
      ::Kokkos::fence("AtriumRheology::rheology");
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
      ::Kokkos::parallel_reduce("AtriumRheology::flowSums",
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

      csv << time << ',' << cycle << ',' << pIn << ',' << pOut << ','
          << (valveOpen ? 1 : 0) << ',' << qIn << ',' << qOut << ',' << pVein << ','
          << planePressure << ',' << speed << ',' << kinetic << ',' << timeDissipation
          << ',' << diagnostics.solventDissipation << ',' << diagnostics.polymerPower
          << ',' << diagnostics.elasticEnergy << ',' << diagnostics.maxWeissenberg << ','
          << diagnostics.maxTrace << ',' << diagnostics.meanSize << ',' << rheologySeconds
          << ',' << assemblySeconds << ',' << solveSeconds << ',' << iterations;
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
      {
        // The stagnant volume off the wall, and the means of the region; the
        // viscosity is mu, eta(gd) or the effective one of the elastic fluids.
        RegionSums::value_type r;
        ::Kokkos::parallel_reduce("AtriumRheology::regionSums",
          ::Kokkos::RangePolicy<Exec>(0, nodal.nodes),
          RegionSums{nodal.nodes, P.stasisRate, statisticsMask, nodal.volume,
            nodal.shearRate, un, nodal.size, elastic ? nodal.effective : nodal.viscosity},
          r);
        const Real nan = std::numeric_limits<Real>::quiet_NaN();
        const auto ratio = [&](Real a, Real b) { return b > 0 ? a / b : nan; };
        csv << ',' << ratio(r.stagnant, r.volume) << ','
            << ratio(r.regionStagnant, r.regionVolume) << ','
            << ratio(r.shearRate, r.regionVolume) << ','
            << ratio(0.5 * rho * r.speed2, r.regionVolume) << ','
            << (thixotropic ? ratio(r.size, r.regionVolume) : Real(1)) << ','
            << ratio(r.viscosity, r.regionVolume);
      }
      csv << '\n';
      if (step % P.steps == 0)
      {
        // End of a cycle: TAWSS and OSI, if all of its steps were integrated.
        if (wallSteps == P.steps)
        {
          const WallCycle wallOfCycle = wallCycle(toHost(nodal.wallSum),
            toHost(nodal.wallAbs), meshData->wallArea, regionMask, P.period);
          cyclesCsv << step / P.steps;
          for (const Real value : wallOfCycle.row)
            cyclesCsv << ',' << value;
          cyclesCsv << std::endl;
          outTawss.getData() = wallOfCycle.tawss;
          outOsi.getData() = wallOfCycle.osi;
          wallXdmf.write(time).flush();
        }
        ::Kokkos::deep_copy(nodal.wallSum, Real(0));
        ::Kokkos::deep_copy(nodal.wallAbs, Real(0));
        wallSteps = 0;
      }
      if (step % checkpointEvery == 0 || step == last)
        writeCheckpoint(step);
      if (step % P.outputEvery == 0 || step == last)
      {
        fillOutput();
        xdmf.write(time).flush();
        csv.flush();
        std::cout << Copos::Run::progress(step, last) << "Step " << step << " / " << last
                  << "  t=" << time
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
      else
        Copos::Run::tick(step, last);
    }
    std::cout << "Rheology " << rheologyTime.count() << " s, assembly "
              << assembly.count() << " s, solve " << solve.count() << " s in " << total
              << " steps, " << fallbacks << " solved again with GMRES" << std::endl;
  }
  PetscFinalize();
  return 0;
}

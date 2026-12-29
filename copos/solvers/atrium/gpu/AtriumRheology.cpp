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
 * region_file=<file> gives the region as vertices instead (the appendage up to its
 * neck, from geometria_auricula.py): a line is x y z of a vertex, coordinates of the
 * mesh file; with region too, the region is both.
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
 * diagnostics) in rheology/flow.inc, step 2 in rheology/transport.inc, and their
 * order in a step, with the settings of the blood, in rheology/blood.inc. The mesh, the
 * openings, the ventricle and the files of a run are in rheology/run.inc, the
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
 * output_every (17), tolerance (1e-8; 1e-10 with solver=schur, whose residual is not
 * preconditioned), max_iterations (5000), pc_lag (1; 50 with solver=schur: most steps
 * between two set-ups of the preconditioner), restart (none),
 * checkpoint_every (steps per cycle), tracers (0), region (none), region_file (none),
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
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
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

#include "rheology/owens.inc"
#include "ptagx/foot.inc"
#include "rheology/flow.inc"
#include "rheology/transport.inc"
#include "rheology/run.inc"
#include "rheology/blood.inc"
#include "rheology/indices.inc"
#include "rheology/statistics.inc"
#include "rheology/verify.inc"
#include "rheology/fused.inc"
#include "fsi/wallblock.inc"

  /// @brief Run parameters, set by key=value arguments.
  struct Parameters : FlowParameters
  {
    std::string blood; ///< Set of constants: legacy or ref.
    Rheology model;    ///< The fluid, with the constants given by keys.
      bool steadyStart = false; ///< init=steady
    Real stasisRate = 1; ///< Shear rate below which the blood counts as stagnant.
    std::string verify; ///< none, transport or rheology.
    size_t verifySteps = 200;
  };

  /**
   * @brief The constants of the fluid: the set of the key blood, the modes of whole blood
   *        for PTT and GNP, and over them those given by keys.
   */
  Rheology readModel(const Copos::Run::Settings& settings, const Parameters& P)
  {
    Rheology model = P.blood == "ref" ? referenceBlood() : Rheology();
    settings.read("eta0", model.etaZero);
    settings.read("eta_inf", model.etaInf);
    settings.read("cy_lambda", model.cyLambda);
    settings.read("cy_n", model.cyN);
    settings.read("cy_a", model.cyA);
    settings.read("a0", model.a0);
    settings.read("a_crit", model.aCrit);
    settings.read("gd_crit", model.gdCrit);
    settings.read("gd_max", model.gdMax);
    for (const Real value : {model.etaZero, model.etaInf, model.cyLambda, model.cyN,
           model.cyA, model.a0, model.aCrit, model.gdCrit, model.gdMax})
    {
      if (!(value >= 0))
        throw std::invalid_argument("The constants of the blood are not negative.");
    }
    const auto eta = settings.getNumbers("modes_eta");
    const auto lambda = settings.getNumbers("modes_lambda");
    const auto epsilon = settings.getNumbers("modes_epsilon");
    model.modeViscosity = P.fluidName == "GNP";
    if (P.fluid == Fluid::Multimode || model.modeViscosity)
    {
      setBloodModes(model);
      const size_t count = std::max({eta.size(), lambda.size(), epsilon.size()});
      if (count > 0)
      {
        if (count > static_cast<size_t>(Rheology::maxModes) || eta.size() != count ||
          lambda.size() != count || epsilon.size() != count)
        {
          throw std::invalid_argument(
            "modes_eta, modes_lambda and modes_epsilon take one "
            "to four values each, the same number.");
        }
        model.modes = static_cast<int>(count);
        for (size_t m = 0; m < count; ++m)
        {
          if (!(eta[m] > 0 && lambda[m] > 0 && epsilon[m] >= 0))
          {
            throw std::invalid_argument(
              "modes_eta and modes_lambda are positive, modes_epsilon is not negative.");
          }
          model.modeEta[m] = eta[m];
          model.modeLambda[m] = lambda[m];
          model.modeEpsilon[m] = epsilon[m];
        }
      }
    }
    else if (isElastic(P.fluid) && !(model.etaInf > P.etaPlasma))
      throw std::invalid_argument("Owens' fluids need eta_inf above eta_plasma.");
    return makeRheology(P.lambdaH, P.etaPlasma, model);
  }

  /// @brief Reads key=value arguments into the parameters.
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    const Copos::Run::Settings settings(argc - 1, argv + 1);
    P.output = "AtriumRheology";
    P.read(settings, {"N", "CY", "VE", "TVE", "PTT", "GNP"});
    settings.read("transport", P.transport);
    if (P.transport != 1 && P.transport != 2)
      throw std::invalid_argument("transport is 1 or 2.");
    settings.read("blend", P.blend);
    P.blood = settings.choose("blood", {"legacy", "ref"});
    P.model = readModel(settings, P);
    // The Newtonian fluid of a set of constants has its eta_inf.
    if (!settings.has("mu") && P.model.etaInf > 0 &&
      (P.blood == "ref" || settings.has("eta_inf")))
      P.mu = P.model.etaInf;
    P.steadyStart = settings.choose("init", {"uniform", "steady"}) == "steady";
    settings.read("stasis_rate", P.stasisRate);
    P.verify = settings.choose("verify", {"none", "transport", "rheology"});
    settings.read("verify_steps", P.verifySteps);
    settings.requireAllRead();
    if (P.verify == "transport" && P.transport != 2)
      throw std::invalid_argument("verify=transport takes transport=2.");
    return P;
  }

  /// @brief Writes the constants of the run, for the scripts that read its output.
  void writeParameters(const Parameters& P)
  {
    const Rheology& model = P.model;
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

namespace
{
  /// @brief Carries a Gaussian inside the mesh (rheology/verify.inc): in the sphere of
  ///        the key region or, without it, in the largest one. @return Whether it passes.
  template <class Mesh>
  bool verifyAdvection(const Mesh& mesh, const FlowData& nodal, const Parameters& P)
  {
    Real centre[3] = {
      P.scale * P.region[0], P.scale * P.region[1], P.scale * P.region[2]};
    Real radius = P.scale * P.region[3];
    if (!(radius > 0))
      radius = largestSphere(mesh, centre);
    std::cout << "[verify] sphere: region=" << centre[0] / P.scale << ","
              << centre[1] / P.scale << "," << centre[2] / P.scale << ","
              << radius / P.scale << std::endl;
    return verifyTransport(nodal, centre, radius, P.verifySteps, P.getStep(), P.blend);
  }

  /**
   * @brief Solves the flow of all the cycles, or runs the check of the key verify.
   * @param meshPath Path of the mesh of the blood. @param P Parameters of the run.
   * @return Exit code.
   */
  int run(const std::string& meshPath, const Parameters& P)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    using namespace Rodin::Variational;

    const Fluid fluid = P.fluid;
    const Rheology& model = P.model;
    const bool elastic = isElastic(fluid);
    printFluid(P, model);
    std::cout << "  [" << P.blood << "]";
    if (elastic || P.tracers)
      std::cout << "  transport order " << P.transport;
    std::cout << std::endl;
    writeParameters(P);
    const Real dt = P.getStep();
    if (P.verify == "rheology")
      return verifyRheology(model, dt) ? EXIT_SUCCESS : EXIT_FAILURE;

    // Numbered along space, unless a file that the run reads is not.
    const bool renumbered = Signature::numbering(P.restart, Checkpoint::kind, P.renumber);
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

    FlowData nodal;
    const FlowMesh meshData = setupFlow(nodal, host, qh, vh, P.scale, P.region,
      P.regionFile, P.tracers, true, fluid == Fluid::Multimode ? model.modes : 1);
    const size_t nodes = host.getVertexCount();
    const size_t cells = host.getCellCount();
    FlowFields fields(
      vh, qh, nodal, fluid == Fluid::Newtonian ? P.mu : model.viscosity(0));
    startBlood(nodal, model, P);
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
        RealView("AtriumRheology::fieldGradient", 3 * nodal.psi.extent(0));
      cellGeometry(nodal);
    }
    if (P.verify == "transport")
      return verifyAdvection(host, nodal, P) ? EXIT_SUCCESS : EXIT_FAILURE;

    const BoundaryNormal normal(mesh);
    TestFunction vk(vh);
    TestFunction qk(qh);
    const Openings openings = makeOpenings(host, normal, vk, qk);
    Circulation circulation(P, openings.mitralArea, {});

    // The time integrals of the wall shear stress over the cycle under way.
    std::uint64_t wallSteps = 0;
    std::pair<size_t, bool> start{0, false};
    if (!P.restart.empty())
    {
      start = Checkpoint::read(P, renumbered, dt, coefficients(fields.velocity), nodal,
        circulation, [&](std::ifstream& f, bool sameFluid) {
          std::uint64_t count = 0;
          Math::Vector<Real> sums(4 * nodes);
          if (!Checkpoint::findBlock(f, "WSS1"))
            return;
          Checkpoint::get(f, count);
          if (!Checkpoint::getVector(f, sums.data(), 4 * nodes) || !sameFluid)
            return;
          toDevice(sums.data(), nodal.wallSum);
          toDevice(sums.data() + 3 * nodes, nodal.wallAbs);
          wallSteps = count;
        });
    }
    const auto writeCheckpoint = [&](size_t step) {
      Checkpoint::write(P.output + ".restart", renumbered, step, dt, P,
        coefficients(fields.velocity), nodal, circulation, [&](std::ofstream& f) {
          Math::Vector<Real> sums(4 * nodes);
          sums.head(3 * nodes) = toHost(nodal.wallSum);
          sums.tail(nodes) = toHost(nodal.wallAbs);
          f << "WSS1";
          Checkpoint::put(f, wallSteps);
          Checkpoint::putVector(f, sums.data(), 4 * nodes);
        });
    };
    const auto [stepOffset, structureRead] = start;
    bool steadyPending = P.steadyStart && elastic && !structureRead;
    if (steadyPending)
      std::cout << "[init] psi and n of the steady flow" << std::endl;

    const HostSpaces onHost(host, qh, vh);
    FieldRecorder xdmf(P.output, onHost);
    recordBlood(xdmf, nodal, elastic, fields.velocity, fields.pressure);
    if (elastic)
    {
      xdmf.add("polymer_stress_diagonal", nodal.polymer, 0, 3 * nodes)
        .add("polymer_stress_off_diagonal", nodal.polymer, 3 * nodes, 3 * nodes)
        .add("effective_viscosity", nodal.effective);
    }
    if (P.tracers)
      recordTracers(xdmf, nodal);
    xdmf.write(stepOffset * dt).flush();
    std::ofstream csv(P.output + ".csv");
    csv << balanceColumns << bloodColumns << (P.tracers ? tracerColumns : "")
        << regionColumns << '\n';
    // One row and one frame per complete cycle.
    std::ofstream cyclesCsv(P.output + ".cycles.csv");
    cyclesCsv << cycleColumns << '\n';
    WallCycle wallOfCycle;
    wallOfCycle.tawss = wallOfCycle.osi = Math::Vector<Real>::Zero(nodes);
    FieldRecorder wallXdmf(P.output + ".wall", onHost);
    wallXdmf.add("tawss", wallOfCycle.tawss).add("osi", wallOfCycle.osi);
    const IntView statisticsMask = regionMask(meshData);

    std::optional<FusedFlow> fused;
    if (P.fused)
      fused = makeFusedFlow(nodal, host, qh, P.tauOrder);
    Problem flow(u, p, v, q);
    FlowSolver solver(flow, u, p, q, P);

    const bool second = P.order == 2;
    const Real dtEff = second ? 2 * dt / 3 : dt; // BDF2: (3/2)(u - past)/dt
    const size_t total = P.getStepCount();
    const size_t last = stepOffset + total;
    const size_t checkpointEvery = P.checkpointEvery > 0 ? P.checkpointEvery : P.steps;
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

      // Steps 1 to 3: the stress of the blood, predicted.
      Stopwatch watch;
      StageTimes times;
      predictBlood(nodal, model, P, views.advecting, un, uPrevious, dt,
        std::exchange(steadyPending, false));
      ::Kokkos::fence("AtriumRheology::predict");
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
      updateTracers(nodal, model, fluid, P.mu, dt, P.tracers);
      if (P.tracers)
        wallTracers(nodal);
      if (P.wallBalance)
        balanceWallStress(nodal, views, nodal.next, pn, P.rho, dtEff);
      accumulateWallStress(nodal, dt);
      ++wallSteps;
      ::Kokkos::fence("AtriumRheology::correct");
      times.rheology += watch.lap();
      totalTimes += times;

      const StepBalance balance = balanceStep(
        nodal, openings, step, second, P.rho, dt, nodal.next, un, nodal.previous, pn);
      circulation.close(balance.qOut, balance.pMitral);
      ::Kokkos::deep_copy(nodal.previous, un);
      ::Kokkos::deep_copy(un, nodal.next);

      writeBalance(csv, time, (step - 1) / P.steps + 1, opening, balance);
      writeBlood(csv, diagnostics, times, iterations);
      if (P.tracers)
      {
        writeTracers(csv, nodal, meshData, un, openings.mitralFluxHost,
          P.ageThreshold > 0 ? P.ageThreshold : 3 * P.period);
      }
      writeRegion(csv, nodal, P, P.stasisRate, statisticsMask, un);
      csv << '\n';
      if (step % P.steps == 0)
      {
        // End of a cycle: TAWSS and OSI, if all of its steps were integrated.
        if (wallSteps == P.steps)
        {
          wallOfCycle = wallCycle(toHost(nodal.wallSum), toHost(nodal.wallAbs),
            meshData.wallArea, meshData.region, P.period);
          cyclesCsv << step / P.steps;
          for (const Real value : wallOfCycle.row)
            cyclesCsv << ',' << value;
          cyclesCsv << std::endl;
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
        xdmf.write(time).flush();
        csv.flush();
        printStep(step, last, time, opening, balance);
        printBlood(elastic, diagnostics, times, iterations);
      }
      else
        Copos::Run::tick(step, last);
    }
    printTimes(totalTimes, total, solver.getFallbacks());
    return EXIT_SUCCESS;
  }
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumRheologyPETSc mesh.mesh [key=value ...]"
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

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Atrium.cpp
 * @brief Driver for the 3D atrium flow and coagulation-kinetics example.
 *
 * Run:
 *   mpirun -n 8 ./copos/bin/Atrium -atrium_mesh <path> -atrium_dt 1e-3
 *
 * Options, with their default values:
 *   -atrium_mesh                    mesh of the fluid, in the format of MEDIT
 *                                   (../resources/examples/Heart/Atrium/Coarse.mesh)
 *   -atrium_mesh_scale (1e-3)       factor from the units of the mesh to metres
 *   -atrium_order (1)               degree of the velocity, 1 or 2
 *   -atrium_dt (1e-3)               time step, s
 *   -atrium_flow_cycles (2)         cycles solved before the species
 *   -atrium_species_cycles (10)     cycles solved with the species
 *   -atrium_kinetics (true)         solves the species. Without them the run ends
 *                                   after the flow cycles
 *   -atrium_steps                   largest number of steps of the run
 *   -atrium_output_every (10)       steps between two outputs of the fields. The
 *                                   last step of each cycle is always written
 *   -atrium_pin (1200)              mean pressure of the pulmonary veins, Pa
 *   -atrium_newton (false)          Newton passes on the convective term at each
 *                                   step, instead of one Oseen solve
 *   -atrium_newton_rtol (1e-6)      relative update that ends the passes
 *   -atrium_newton_max_it (25)      largest number of passes of a step
 *   -atrium_vms (true)              subscales of the convection and the divergence
 *   -atrium_vms_scale (1)           factor of the subscale of the convection
 *   -atrium_graddiv_scale (1)       factor of the subscale of the divergence
 *   -atrium_pspg_scale              factor of the subscale of the pressure gradient.
 *                                   1 with velocity of degree 1, which needs it,
 *                                   and 0 with degree 2
 *   -atrium_species_temam (1)       factor of the term that makes the advection of
 *                                   the species skew symmetric
 *   -atrium_pc_reuse (true)         keeps the preconditioner of the flow between
 *                                   solves
 *   -atrium_pc_refresh_ratio (1.5)  growth of the iterations that rebuilds it
 *
 * Options of the build with Kokkos:
 *   -atrium_device (false)          assembles and solves the flow on the device
 *   -atrium_nest (false)            nests the operator by field, so that the field
 *                                   split copies no block
 *   -atrium_velocity_bs (false)     blocks the velocity of the nested operator by
 *                                   vertex, for its multigrid
 *   -atrium_transient_pattern (0)   sorted patterns released after every assembly.
 *                                   0 none. 1 those of the projections and the wall
 *                                   shear, and the columns of the flow pattern wait
 *                                   on the host. 2 that of the flow too
 *   -atrium_sort_budget (0)         memory of the device for the keys of the sorts
 *                                   of the patterns, MiB. 0 is that of the assembly
 *
 * The solver of the scalars has the prefix atrium_species_. A direct solver of
 * the flow with velocity of degree 2 has no pressure block to factor: it needs
 * -pc_factor_mat_solver_type mumps.
 */
#include <cstdlib>
#include <limits>
#include <string>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <petscsys.h>

#include <Rodin/Configure.h>

#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
#include <Kokkos_Core.hpp>
#endif

#include "Atrium.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

namespace
{
  using Copos::Run::readOption;
  using Copos::Run::setDefaultOption;
  using Rodin::Real;
  using Config = Rodin::Examples::Heart::AtriumBase::Config;

  /**
   * @brief Reads the configuration from the command line.
   * @return Configuration, without the preconditioners of the flow.
   */
  Config readConfig()
  {
    constexpr Real positive = std::numeric_limits<Real>::min();
    Config cfg;
    readOption("-atrium_mesh", cfg.meshPath);
    readOption("-atrium_mesh_scale", cfg.meshScale, positive);
    readOption("-atrium_dt", cfg.dt, positive);
    readOption("-atrium_flow_cycles", cfg.flowCycles, 0);
    readOption("-atrium_species_cycles", cfg.speciesCycles, 0);
    readOption("-atrium_kinetics", cfg.solveKinetics);
    readOption("-atrium_steps", cfg.maxSteps, 0);
    readOption("-atrium_output_every", cfg.outputEvery, 0);
    readOption("-atrium_pin", cfg.inletPressureMean);
    readOption("-atrium_newton", cfg.newton);
    readOption("-atrium_newton_rtol", cfg.newtonRelativeTolerance, 0);
    readOption("-atrium_newton_max_it", cfg.newtonMaxIterations, 1);
    readOption("-atrium_vms", cfg.useVMS);
    readOption("-atrium_vms_scale", cfg.vmsScale, 0);
    readOption("-atrium_graddiv_scale", cfg.gradDivScale, 0);
    Real pressureScale = 0;
    if (readOption("-atrium_pspg_scale", pressureScale, 0))
      cfg.pspgScale = pressureScale;
    readOption("-atrium_species_temam", cfg.speciesTemamScale, 0);
    readOption("-atrium_pc_reuse", cfg.pcReuse);
    readOption("-atrium_pc_refresh_ratio", cfg.pcRefreshRatio, 0);
    readOption("-atrium_device", cfg.device);
    readOption("-atrium_nest", cfg.nest);
    readOption("-atrium_velocity_bs", cfg.velocityBlocks);
    readOption("-atrium_transient_pattern", cfg.transientPattern, 0, 2);
    readOption("-atrium_sort_budget", cfg.sortBudget, 0);
    return cfg;
  }

  /**
   * @brief Sets the default solver of the flow.
   *
   * It is flexible GMRES on the full Schur factorization of the
   * velocity-pressure splits, the Schur complement approximated by
   * A10 diag(A00)^-1 A01 and preconditioned by one GAMG V-cycle. On the P1P1
   * atrium at 1800 Pa it gives the same max|u|, fluxes and wall shear as the
   * MUMPS LU to six digits. The velocity block takes block Jacobi with ILU(0)
   * on each process: inertia dominates it, so it needs as many iterations as
   * GAMG and each one costs less than half. ILU is several times slower than
   * GAMG on a GPU, so there the block takes one GAMG V-cycle while the mitral
   * valve is open. The closed valve adds a large n n^T Robin block to the
   * outlet velocity rows, which the Chebyshev/Jacobi smoothers of GAMG do not
   * see on the component-major numbering (fgmres stalls at the closure, step
   * 175, l1 Jacobi included), and ILU takes its place. With many processes and
   * a step far above rho h^2 / mu, GAMG can be better. Naming
   * -fieldsplit_velocity_pc_type keeps one preconditioner for the whole run. The command line wins. The direct solver is
   * -pc_type lu -pc_factor_mat_solver_type mumps, in which case the field
   * split is not used.
   *
   * @param[in,out] cfg Configuration, which gets the preconditioners of the
   * velocity block.
   */
  void setFlowSolver(Config& cfg)
  {
    std::string named;
    if (readOption("-pc_factor_mat_solver_type", named))
    {
      Copos::Run::setDirectSolver();
      return;
    }
    setDefaultOption("-ksp_type", "fgmres");
    setDefaultOption("-ksp_rtol", "1e-10");
    setDefaultOption("-pc_type", "fieldsplit");
    setDefaultOption("-pc_fieldsplit_type", "schur");
    setDefaultOption("-pc_fieldsplit_schur_fact_type", "full");
    setDefaultOption("-pc_fieldsplit_schur_precondition", "selfp");
    // The splits carry the names of the trial functions on both paths.
    setDefaultOption("-fieldsplit_velocity_ksp_type", "preonly");
    if (!readOption("-fieldsplit_velocity_pc_type", named))
    {
      cfg.velocityPCOpen = cfg.device ? "gamg" : "bjacobi";
      cfg.velocityPCClosed = "bjacobi";
    }
    setDefaultOption("-fieldsplit_velocity_pc_type", cfg.device ? "gamg" : "bjacobi");
    setDefaultOption("-fieldsplit_velocity_sub_pc_type", "ilu");
#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
    // The device matrices are factored and solved by Kokkos Kernels.
    if (cfg.device)
      setDefaultOption("-fieldsplit_velocity_sub_pc_factor_mat_solver_type", "kokkos");
#endif
    setDefaultOption("-fieldsplit_pressure_ksp_type", "preonly");
    setDefaultOption("-fieldsplit_pressure_pc_type", "gamg");
    // The aggressive coarsening squares the graph of the selfp Schur
    // complement, which is denser than the velocity block: on a MI210 the
    // product took 3.3 of the 4.8 s of each preconditioner rebuild, and the
    // plain aggregation also converges in fewer iterations.
    setDefaultOption("-fieldsplit_pressure_pc_gamg_aggressive_coarsening", "0");
    // PCMG smooths its finest level with Amat by default, which for this
    // split is the implicit Schur complement: every smoother product then
    // runs a velocity V-cycle. Smoothing on the assembled selfp matrix
    // halves the solve time for the same iteration count.
    setDefaultOption("-fieldsplit_pressure_pc_use_amat", "false");
  }
}

int main(int argc, char** argv)
{
#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
  // Kokkos is started before PETSc and outlives it.
  const ::Kokkos::ScopeGuard kokkos(argc, argv);
#endif
  return Copos::Run::program(argc, argv, [] {
    using Rodin::Examples::Heart::Atrium;

    const boost::mpi::environment environment;
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(environment, world);

    Config cfg = readConfig();
    setFlowSolver(cfg);

    int order = 1;
    readOption("-atrium_order", order, 1, 2);
    if (order == 1)
      Atrium<1>(context, cfg).run();
    else
      Atrium<2>(context, cfg).run();
    return EXIT_SUCCESS;
  });
}

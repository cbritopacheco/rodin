/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file SchurSolver.h
 * @brief The iterative solver of a stabilized flow step: FGMRES with a Schur
 *        factorization of the velocity and pressure splits.
 */
#ifndef COPOS_RUN_SCHURSOLVER_H
#define COPOS_RUN_SCHURSOLVER_H

#include <string>

#include "Copos/Run/Options.h"

namespace Copos::Run
{
  /// @brief What changes between the programs that take the Schur solver.
  struct SchurSolver
  {
      /// Name of the velocity split, that of its trial function.
      std::string velocity = "velocity";
      /// Name of the pressure split.
      std::string pressure = "pressure";
      /// Factorization: full, or upper, which skips one solve with the velocity.
      std::string factorization = "full";
      /// Preconditioner of the velocity block.
      std::string velocityPC = "bjacobi";
  };

  /**
   * @brief Sets the default options of the solver. The command line wins.
   *
   * The Schur complement is approximated by A10 diag(A00)^-1 A01 (selfp) and
   * preconditioned by one V-cycle of algebraic multigrid. Three defaults of PETSc
   * are changed, each one measured:
   *
   * - The multigrid smooths on the assembled selfp matrix. By default PCMG takes
   *   the implicit complement on its finest level, and every product of the
   *   smoother runs the velocity preconditioner. It halves the solve time.
   * - No aggressive coarsening, which squares the graph of selfp, already denser
   *   than the velocity block: on a MI210 the product took 3.3 of the 4.8 s of a
   *   set-up, and the plain aggregation also converges in fewer iterations.
   * - Each solve starts from the projection of the system on the last four
   *   solutions, with the model for matrices that change (Fischer 1998). A
   *   method named by the user may not take a guess (preonly), so it is left
   *   out then.
   *
   * @param[in] prefix Prefix of the options of the KSP, without the dash.
   * @param[in] solver The variant.
   */
  inline void setSchurSolver(const std::string& prefix, const SchurSolver& solver = {})
  {
    const std::string name = "-" + prefix;
    std::string method;
    if (!readOption(name + "ksp_type", method))
    {
      setDefaultOption(name + "ksp_type", "fgmres");
      setDefaultOption(name + "ksp_guess_type", "fischer");
      setDefaultOption(name + "ksp_guess_fischer_model", "3,4");
    }
    setDefaultOption(name + "pc_type", "fieldsplit");
    setDefaultOption(name + "pc_fieldsplit_type", "schur");
    setDefaultOption(name + "pc_fieldsplit_schur_fact_type", solver.factorization);
    setDefaultOption(name + "pc_fieldsplit_schur_precondition", "selfp");

    const std::string velocity = name + "fieldsplit_" + solver.velocity + "_";
    setDefaultOption(velocity + "ksp_type", "preonly");
    setDefaultOption(velocity + "pc_type", solver.velocityPC);

    const std::string pressure = name + "fieldsplit_" + solver.pressure + "_";
    setDefaultOption(pressure + "ksp_type", "preonly");
    setDefaultOption(pressure + "pc_type", "gamg");
    setDefaultOption(pressure + "pc_use_amat", "false");
    setDefaultOption(pressure + "pc_gamg_aggressive_coarsening", "0");
  }
}

#endif

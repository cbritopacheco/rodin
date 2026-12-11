/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_NEWTON_H
#define RODIN_ATRIUMSHELL_NEWTON_H

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <Rodin/PETSc.h>

#include <Rodin/PETSc/Math/LinearSystem.h>
#include <Rodin/PETSc/Math/Vector.h>
#include <Rodin/Variational/Problem.h>

#include "Parameters.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /**
   * @brief Newton solver of the wall equations with their coupling to the
   * cavity pressure.
   *
   * The variational problem supplies the residual @f$ \mathbf R(\mathbf x; P) @f$
   * and its matrix @f$ \mathbf A = \partial\mathbf R/\partial\mathbf x @f$ at
   * fixed cavity pressure @f$ P @f$. The equations solved are
   * @f[
   *   \mathbf F(\mathbf x) = \mathbf R(\mathbf x; P(\mathbf x)) - \mathbf f_0 = 0,
   * @f]
   * with a constant load @f$ \mathbf f_0 @f$ and a pressure that depends on
   * the unknowns through the cavity volume. Their Jacobian is the rank-one
   * correction
   * @f[
   *   \mathbf J = \mathbf A + \alpha\,\mathbf g\,\mathbf c^T ,
   * @f]
   * which is dense on the endocardium and is therefore applied, not
   * assembled: the Krylov method works on @f$ \mathbf J @f$ and the
   * preconditioner is built from @f$ \mathbf A @f$. An exact preconditioner
   * of @f$ \mathbf A @f$ leaves two distinct eigenvalues, so the correction
   * costs about one extra iteration.
   *
   * The preconditioner is a Schur field split: the fields with equations
   * local to a cell (the active variables) are eliminated with the diagonal
   * of their block, and the resulting system of the nodal fields is
   * factorized. The factorization is kept across Newton iterations and time
   * steps and rebuilt once a solve needs more Krylov iterations than a
   * threshold, or a linear solve fails. The matrix itself, whose assembly
   * dominates the cost of an iteration, is kept for a given number of
   * iterations (a modified Newton method) and reassembled with every new
   * factorization. All options use the prefix given at construction and may
   * be replaced at run time.
   */
  class Newton
  {
    public:
      using Problem = Variational::ProblemBase<PETSc::Math::LinearSystem>;

      /// @brief Synchronizes the fields from an iterate. Collective.
      using StateUpdate = std::function<void(const PETSc::Math::Vector&)>;

      /// @brief Tells whether the synchronized state admits assembly. Collective.
      using StateValidation = std::function<bool()>;

      /**
       * @brief Fills the vectors of the rank-one correction at the synchronized
       * state and returns its factor, or nothing when there is none.
       */
      using Coupling = std::function<Optional<Real>(::Vec column, ::Vec row)>;

      /// @brief Remainders of the Taylor test for one increment size.
      struct TaylorRemainder
      {
        Real size;      ///< @f$ \varepsilon @f$.
        Real
          zeroth; ///< @f$ \|\mathbf F(\mathbf x + \varepsilon\mathbf d) - \mathbf F(\mathbf x)\| @f$.
        Real first; ///< The same minus @f$ \varepsilon\mathbf J\mathbf d @f$.

        /// First-order remainder of every field of the problem.
        std::vector<Real> fields;
      };

      /**
       * @brief Creates the solver of an assembled problem.
       * @param problem Problem whose solution vector holds the unknowns.
       * @param prefix Prefix of the PETSc options of this solver.
       * @param primary Fields kept in the factorized system; the others are eliminated.
       * @param parameters Tolerances and iteration limits.
       */
      Newton(Problem& problem, const std::string& prefix,
        const std::vector<size_t>& primary, const Parameters::Newton& parameters);
      ~Newton();
      Newton(const Newton&) = delete;
      Newton& operator=(const Newton&) = delete;

      Newton& setStateUpdate(StateUpdate update);
      Newton& setStateValidation(StateValidation validation);
      Newton& setCoupling(Coupling coupling);

      /**
       * @brief Sets the constant load subtracted from the residual.
       * @param load Vector in the layout of the unknowns; copied.
       */
      Newton& setLoad(::Vec load);

      /// @returns A new vector with the layout of the unknowns; the caller destroys it.
      ::Vec createVector() const;

      /**
       * @brief Solves from the solution vector of the problem, which receives
       * the solution. On failure the initial state is restored.
       * @returns Whether the iteration converged.
       */
      bool solve();

      /// @returns Newton iterations of the last solve.
      PetscInt getIterations() const;

      /// @returns Residual norm at the end of the last solve.
      Real getResidualNorm() const;

      /// @returns Krylov iterations of the last solve.
      PetscInt getLinearIterations() const;

      /// @returns Preconditioner constructions since the solver was created.
      size_t getFactorizations() const noexcept
      {
        return m_factorizations;
      }

      /// @returns PETSc convergence reason of the last solve.
      SNESConvergedReason getReason() const;

      /**
       * @brief Compares the residual with its linearization along a direction.
       *
       * For @f$ \varepsilon = \varepsilon_0, \varepsilon_0/\rho, \dots @f$
       * evaluates the remainders of zeroth and first order at the state of
       * the problem's solution vector, which is restored afterwards. A
       * consistent Jacobian makes the first-order remainder decrease as
       * @f$ \varepsilon^2 @f$ until rounding dominates.
       * @param direction Increment direction in the layout of the unknowns.
       * @param sizes Increment sizes.
       * @returns One row per size.
       */
      std::vector<TaylorRemainder> testTaylor(
        ::Vec direction, const std::vector<Real>& sizes);

    private:
      static PetscErrorCode Residual(::SNES snes, ::Vec x, ::Vec f, void* context);
      static PetscErrorCode Jacobian(
        ::SNES snes, ::Vec x, ::Mat J, ::Mat P, void* context);
      static PetscErrorCode Multiply(::Mat J, ::Vec x, ::Vec y);

      /// @brief Synchronizes the fields unless the iterate is the synchronized one.
      void update(::Vec x);

      /// @brief Evaluates F(x). @returns False for an inadmissible state.
      bool evaluate(::Vec x, ::Vec f);

      /// @brief Assembles A and the coupling at x. @returns False if inadmissible.
      bool linearize(::Vec x);

      Problem& m_problem;
      const Parameters::Newton m_parameters;
      StateUpdate m_update;
      StateValidation m_validation;
      Coupling m_coupling;
      ::SNES m_snes;
      ::Mat m_jacobian;
      ::Vec m_load, m_column, m_row, m_initial;
      std::vector<::IS> m_fields;
      ::IS m_primary, m_eliminated;
      Optional<Real> m_factor;
      Optional<std::pair<PetscObjectId, PetscObjectState>> m_synchronized;
      bool m_admissible;
      bool m_rebuild;
      size_t m_age; ///< Newton iterations since the matrix was assembled.
      size_t m_factorizations;
  };
}

#endif

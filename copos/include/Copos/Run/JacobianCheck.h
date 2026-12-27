/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file JacobianCheck.h
 * @brief Compares the tangent of a Newton solver with differences of its residual.
 *
 * A wrong tangent does not change the solution, but Newton needs more iterations or
 * stops. PETSc has -snes_test_jacobian, which differentiates column by column. This
 * check differentiates along one direction, so it also runs on a real mesh and with
 * several processes.
 */
#ifndef COPOS_RUN_JACOBIANCHECK_H
#define COPOS_RUN_JACOBIANCHECK_H

#include <algorithm>
#include <array>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <petscsnes.h>

#include <Rodin/Types.h>

#include "Copos/Run/Options.h"

namespace Copos::Run
{
  /// @brief Result of @ref compareJacobian.
  struct JacobianErrors
  {
    /// Relative error of the tangent at the state.
      Rodin::Real tangent = 0;

      /// The same with the tangent of a state a tenth away. It is the control: if it is
      /// as small as the other, the comparison sees no nonlinearity.
      Rodin::Real control = 0;
  };

  /**
   * @brief Compares the tangent with central differences of the residual.
   *
   * With @f$d_i=r_i|x_i|@f$ and a random @f$r_i@f$ in @f$(-1,1)@f$, each field moves in
   * proportion to its size. The error is the smallest one of
   * @f[
   *   \frac{\|(F(x+hd)-F(x-hd))/(2h)-J(x)d\|}{\|J(x)d\|}
   * @f]
   * over several steps @f$h@f$, because rounding spoils the small ones and curvature the
   * large ones. The prescribed unknowns do not move: their columns are not in the
   * tangent.
   *
   * @param[in,out] snes Solver with its residual and its tangent. Its matrix is
   *                that of @p x at the end.
   * @param[in] x State. It must not be zero.
   * @param[in] fields Rows of each field. The error is then the one of the worst field.
   * @return Relative errors.
   */
  inline JacobianErrors compareJacobian(
    ::SNES snes, ::Vec x, const std::vector<::IS>& fields = {})
  {
    static constexpr std::array<Rodin::Real, 5> Steps = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6};
    static constexpr Rodin::Real Away = 0.1;

    enum Names
    {
      Direction,
      Point,
      Product,
      Forward,
      Backward,
      Count
    };
    std::array<::Vec, Count> v{};
    for (auto& vector : v)
      checkPETSc(VecDuplicate(x, &vector));

    ::Mat a = nullptr;
    ::Mat p = nullptr;
    checkPETSc(SNESGetJacobian(snes, &a, &p, nullptr, nullptr));
    checkPETSc(SNESSetLagJacobian(snes, 1));

    PetscRandom random = nullptr;
    checkPETSc(PetscRandomCreate(PetscObjectComm((PetscObject)x), &random));
    checkPETSc(PetscRandomSetInterval(random, -1, 1));
    checkPETSc(VecSetRandom(v[Direction], random));
    checkPETSc(PetscRandomDestroy(&random));
    checkPETSc(VecCopy(x, v[Point]));
    checkPETSc(VecAbs(v[Point]));

    // A prescribed unknown has the row of the identity, which gives back its number.
    checkPETSc(SNESComputeJacobian(snes, x, a, p));
    checkPETSc(MatMult(a, v[Direction], v[Product]));
    PetscInt size = 0;
    checkPETSc(VecGetLocalSize(x, &size));
    PetscScalar* direction = nullptr;
    const PetscScalar *product = nullptr, *scale = nullptr;
    checkPETSc(VecGetArray(v[Direction], &direction));
    checkPETSc(VecGetArrayRead(v[Product], &product));
    checkPETSc(VecGetArrayRead(v[Point], &scale));
    for (PetscInt i = 0; i < size; ++i)
      direction[i] = product[i] == direction[i] ? 0 : direction[i] * scale[i];
    checkPETSc(VecRestoreArrayRead(v[Point], &scale));
    checkPETSc(VecRestoreArrayRead(v[Product], &product));
    checkPETSc(VecRestoreArray(v[Direction], &direction));

    // Norms of the rows of each field. A small field would not show in the norm of all.
    const auto getNorms = [&](::Vec vector) {
      std::vector<PetscReal> norms;
      if (fields.empty())
        checkPETSc(VecNorm(vector, NORM_2, &norms.emplace_back()));
      for (const ::IS field : fields)
      {
        ::Vec part = nullptr;
        checkPETSc(VecGetSubVector(vector, field, &part));
        checkPETSc(VecNorm(part, NORM_2, &norms.emplace_back()));
        checkPETSc(VecRestoreSubVector(vector, field, &part));
      }
      return norms;
    };

    const auto getError = [&] {
      checkPETSc(MatMult(a, v[Direction], v[Product]));
      const auto norms = getNorms(v[Product]);
      if (!(*std::max_element(norms.begin(), norms.end()) > 0))
        throw std::runtime_error("The tangent cannot be checked at a state of zeros.");
      std::vector<PetscReal> smallest(
        norms.size(), std::numeric_limits<PetscReal>::infinity());
      for (const PetscReal step : Steps)
      {
        checkPETSc(VecWAXPY(v[Point], step, v[Direction], x));
        checkPETSc(SNESComputeFunction(snes, v[Point], v[Forward]));
        checkPETSc(VecWAXPY(v[Point], -step, v[Direction], x));
        checkPETSc(SNESComputeFunction(snes, v[Point], v[Backward]));
        checkPETSc(
          VecAXPBYPCZ(v[Forward], -0.5 / step, -1, 0.5 / step, v[Backward], v[Product]));
        const auto errors = getNorms(v[Forward]);
        for (size_t f = 0; f < norms.size(); ++f)
        {
          if (norms[f] > 0)
            smallest[f] = std::min(smallest[f], errors[f] / norms[f]);
        }
      }
      PetscReal largest = 0;
      for (size_t f = 0; f < norms.size(); ++f)
      {
        if (norms[f] > 0)
          largest = std::max(largest, smallest[f]);
      }
      return largest;
    };

    JacobianErrors errors;
    errors.tangent = getError();
    checkPETSc(VecWAXPY(v[Point], Away, v[Direction], x));
    checkPETSc(SNESComputeJacobian(snes, v[Point], a, p));
    errors.control = getError();

    // The fields of the program follow the last state that the solver evaluated.
    checkPETSc(SNESComputeJacobian(snes, x, a, p));
    checkPETSc(SNESComputeFunction(snes, x, v[Forward]));
    for (auto& vector : v)
      checkPETSc(VecDestroy(&vector));
    return errors;
  }

  /**
   * @brief Checks the tangent and stops the program if it is wrong.
   * @param[in,out] snes Solver, see @ref compareJacobian.
   * @param[in] x State.
   * @param[in] fields Rows of each field.
   */
  inline void checkJacobian(::SNES snes, ::Vec x, const std::vector<::IS>& fields = {})
  {
    static constexpr Rodin::Real Tolerance = 1e-6;
    static constexpr Rodin::Real Contrast = 100;
    const auto [tangent, control] = compareJacobian(snes, x, fields);
    std::ostringstream text;
    text << "Jacobian: relative error " << tangent << " against central differences, and "
         << control << " with the tangent of a state 10 % away";
    if (!(tangent < Tolerance))
      throw std::runtime_error(text.str() + ". The tangent is wrong.");
    if (!(control > Contrast * tangent))
      throw std::runtime_error(text.str() + ". The check is not sensitive here.");
    checkPETSc(PetscPrintf(PetscObjectComm((PetscObject)x), "%s\n", text.str().c_str()));
  }
}

#endif

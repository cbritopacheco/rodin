/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FlowJacobianCheck.h
 * @brief Finite-difference check of the Newton matrix of (u, p, psi_D, psi_O).
 */
#ifndef COPOS_ARTERIALLESION3D_FLOWJACOBIANCHECK_H
#define COPOS_ARTERIALLESION3D_FLOWJACOBIANCHECK_H

#include <algorithm>
#include <array>
#include <functional>
#include <limits>
#include <string>
#include <utility>

#include <petscksp.h>

#include <Rodin/Alert.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>

#include "Copos/Run/GhostedVector.h"
#include "Copos/Run/Options.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /// @brief A PETSc vector that this object owns, a copy of another one.
  class VectorCopy
  {
    public:
      explicit VectorCopy(::Vec v)
      {
        Copos::Run::checkPETSc(VecDuplicate(v, &m_data));
        Copos::Run::checkPETSc(VecCopy(v, m_data));
      }

      VectorCopy(const VectorCopy& other)
        : VectorCopy(other.m_data)
      {}

      VectorCopy& operator=(const VectorCopy&) = delete;

      ~VectorCopy()
      {
        VecDestroy(&m_data);
      }

      ::Vec& get()
      {
        return m_data;
      }

    private:
      ::Vec m_data = PETSC_NULLPTR;
  };

  /**
   * @brief Compares the Newton matrix with a finite difference of the residual.
   *
   * The system of an iterate is A(x^k) x = b(x^k), the linearisation about x^k of F(x) =
   * A(x) x - b(x), with F'(x^k) = A(x^k). So, for a direction d,
   *
   *   (F(x0 + e d) - F(x0))/e - A0 d = O(e)
   *
   * if A0 is the exact matrix, and a wrong term leaves an error that does not decay.
   *
   * The Newton increment of a smooth step is too small to excite the nonlinear terms,
   * and the check then passes whatever they are: its verdict is VACUOUS. With an
   * amplitude, the state and the direction are pseudo-random fields around the solution
   * of the first solve. Its Dirichlet values are kept: the columns of these unknowns are
   * not part of the matrix.
   */
  class FlowJacobianCheck
  {
    public:
      using LinearSystem = PETSc::Math::LinearSystem;

      static constexpr size_t Blocks = 4; ///< u, p, psi_D and psi_O.

      /// @brief Vectors of the four fields, in the order of the system.
      using Fields = std::array<::Vec, Blocks>;

      /**
       * @brief Keeps the system of an iterate, before it is solved.
       * @param[in] system Assembled system.
       * @param[in] iterate The fields that it is assembled at. The check writes them.
       * @param[in] assemble Assembles the system at the iterate.
       */
      FlowJacobianCheck(
        LinearSystem& system, const Fields& iterate, std::function<void()> assemble)
        : m_system(system),
          m_iterate(iterate),
          m_assemble(std::move(assemble)),
          m_vector(system.getVector()),
          m_solution(system.getSolution()),
          m_start(copy(iterate))
      {
        Copos::Run::checkPETSc(
          MatDuplicate(system.getOperator(), MAT_COPY_VALUES, &m_matrix));
      }

      FlowJacobianCheck(const FlowJacobianCheck&) = delete;
      FlowJacobianCheck& operator=(const FlowJacobianCheck&) = delete;

      ~FlowJacobianCheck()
      {
        MatDestroy(&m_matrix);
      }

      /**
       * @brief Runs the check, after the solve.
       * @param[in] solution The four fields of the solution.
       * @param[in] amplitude Relative size of the random fields; 0 takes the increment.
       * @param[in] sizes Size of the random part of each field.
       * @param[in] when Step and time, for the report.
       * @param[in] isRoot Whether this process reports.
       * @return Whether the verdict is CONSISTENT.
       */
      bool run(const Fields& solution, Real amplitude,
        const std::array<Real, Blocks>& sizes, const std::string& when, bool isRoot)
      {
        using Copos::Run::checkPETSc;
        auto end = copy(solution);
        VectorCopy increment(m_solution);
        if (amplitude > 0.0)
          randomize(end, sizes);
        else
          checkPETSc(
            VecWAXPY(increment.get(), -1.0, m_solution.get(), m_system.getSolution()));
        const Real length = amplitude > 0.0 ? 0.0 : getNorm(increment.get());
        if (isRoot)
          Alert::Info()
            << "[jacobian] " << when << ": "
            << (amplitude > 0.0
                   ? "random state and direction, amplitude " + std::to_string(amplitude)
                   : "Newton increment, |d| = " + std::to_string(length))
            << "; err(e) = |(F(x0 + e d) - F(x0))/e - A0 d| / |A0 d| should fall like e"
            << Alert::Raise;

        VectorCopy residual(m_vector); // F(x0)
        VectorCopy difference(m_vector);
        VectorCopy product(m_vector);
        checkPETSc(MatMult(m_matrix, m_solution.get(), residual.get()));
        checkPETSc(VecAXPY(residual.get(), -1.0, m_vector.get()));

        // The error of each block at its best e, and at the largest one: the decay
        // between them tells an exact matrix from a vacuous check.
        std::array<Real, Blocks> best, first{};
        best.fill(std::numeric_limits<Real>::infinity());
        for (const Real e : Steps)
        {
          for (size_t b = 0; b < Blocks; ++b)
            Copos::Run::combine(1.0 - e, m_start[b].get(), e, end[b].get(), m_iterate[b]);
          m_assemble();
          const ::Vec x = m_system.getSolution();
          // (F(x) - F(x0))/e and A0 (x - x0)/e.
          checkPETSc(MatMult(m_system.getOperator(), x, difference.get()));
          checkPETSc(VecAXPY(difference.get(), -1.0, m_system.getVector()));
          checkPETSc(VecAXPY(difference.get(), -1.0, residual.get()));
          checkPETSc(VecScale(difference.get(), 1.0 / e));
          checkPETSc(VecWAXPY(increment.get(), -1.0, m_solution.get(), x));
          checkPETSc(VecScale(increment.get(), 1.0 / e));
          checkPETSc(MatMult(m_matrix, increment.get(), product.get()));

          checkPETSc(VecAXPY(difference.get(), -1.0, product.get()));
          std::array<Real, Blocks> errors;
          forEachBlock([&](size_t b, ::IS rows) {
            errors[b] = getNorm(difference.get(), rows) /
              std::max<Real>(getNorm(product.get(), rows), Smallest);
            best[b] = std::min(best[b], errors[b]);
          });
          if (e == Steps.front())
            first = errors;
          const auto getError = [&](::NormType norm) {
            Real error = 0.0, size = 0.0;
            checkPETSc(VecNorm(difference.get(), norm, &error));
            checkPETSc(VecNorm(product.get(), norm, &size));
            return error / std::max<Real>(size, Smallest);
          };
          const Real euclidean = getError(NORM_2);
          const Real largest = getError(NORM_INFINITY);
          if (isRoot)
            Alert::Info() << "[jacobian] e = " << e << "  err_2 = " << euclidean
                          << "  err_inf = " << largest
                          << "  | by block u, p, psi_D, psi_O: " << errors[0] << ", "
                          << errors[1] << ", " << errors[2] << ", " << errors[3]
                          << Alert::Raise;
        }

        // Above this error a block misses a term of the derivative.
        constexpr Real Consistent = 1.0e-5;
        // Below this error at the largest e the direction excites no nonlinearity.
        constexpr Real Vacuous = 1.0e-4;
        const bool isExact = *std::max_element(best.begin(), best.end()) < Consistent;
        const bool isExcited = std::min(first[2], first[3]) >= Vacuous;
        if (isRoot)
          Alert::Info() << "[jacobian] verdict: "
                        << (!isExact        ? "INCONSISTENT"
                               : !isExcited ? "VACUOUS"
                                            : "CONSISTENT")
                        << "  | best error by block u, p, psi_D, psi_O: " << best[0]
                        << ", " << best[1] << ", " << best[2] << ", " << best[3]
                        << Alert::Raise;
        return isExact && isExcited;
      }

    private:
      using Copies = std::array<VectorCopy, Blocks>;

      static constexpr std::array<Real, 7> Steps{
        1.0e-1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7};
      static constexpr Real Smallest = 1.0e-300; ///< Keeps a quotient finite.

      static Copies copy(const Fields& fields)
      {
        return {{VectorCopy(fields[0]), VectorCopy(fields[1]), VectorCopy(fields[2]),
          VectorCopy(fields[3])}};
      }

      static Real getNorm(::Vec v)
      {
        Real norm = 0.0;
        Copos::Run::checkPETSc(VecNorm(v, NORM_2, &norm));
        return norm;
      }

      static Real getNorm(::Vec v, ::IS rows)
      {
        ::Vec part = PETSC_NULLPTR;
        Copos::Run::checkPETSc(VecGetSubVector(v, rows, &part));
        const Real norm = getNorm(part);
        Copos::Run::checkPETSc(VecRestoreSubVector(v, rows, &part));
        return norm;
      }

      /// @brief Calls a function with each block and its rows in the system, which holds
      ///        one field after the other.
      template <class Function>
      void forEachBlock(const Function& f)
      {
        using Copos::Run::checkPETSc;
        PetscInt offset = 0;
        for (size_t b = 0; b < Blocks; ++b)
        {
          PetscInt begin = 0, end = 0, size = 0;
          checkPETSc(VecGetOwnershipRange(m_iterate[b], &begin, &end));
          checkPETSc(VecGetSize(m_iterate[b], &size));
          ::IS rows = PETSC_NULLPTR;
          checkPETSc(ISCreateStride(PetscObjectComm((PetscObject)m_vector.get()),
            end - begin, offset + begin, 1, &rows));
          f(b, rows);
          checkPETSc(ISDestroy(&rows));
          offset += size;
        }
      }

      /// @brief 1 in the free unknowns and 0 in those of Dirichlet, whose row has only
      ///        its diagonal.
      VectorCopy getFreeUnknowns()
      {
        using Copos::Run::checkPETSc;
        VectorCopy free(m_vector);
        checkPETSc(VecSet(free.get(), 1.0));
        PetscInt begin = 0, end = 0;
        checkPETSc(MatGetOwnershipRange(m_matrix, &begin, &end));
        for (PetscInt row = begin; row < end; ++row)
        {
          PetscInt size = 0;
          const PetscInt* columns = nullptr;
          const PetscScalar* values = nullptr;
          checkPETSc(MatGetRow(m_matrix, row, &size, &columns, &values));
          bool isFree = false;
          for (PetscInt j = 0; j < size && !isFree; ++j)
            isFree = columns[j] != row && values[j] != 0.0;
          checkPETSc(MatRestoreRow(m_matrix, row, &size, &columns, &values));
          if (!isFree)
            checkPETSc(VecSetValue(free.get(), row, 0.0, INSERT_VALUES));
        }
        checkPETSc(VecAssemblyBegin(free.get()));
        checkPETSc(VecAssemblyEnd(free.get()));
        return free;
      }

      /// @brief start = solution + random, end = start + random, and the system at start.
      void randomize(Copies& end, const std::array<Real, Blocks>& sizes)
      {
        using Copos::Run::checkPETSc;
        VectorCopy free = getFreeUnknowns();
        ::PetscRandom random = PETSC_NULLPTR;
        checkPETSc(PetscRandomCreate(PetscObjectComm((PetscObject)free.get()), &random));
        checkPETSc(PetscRandomSetInterval(random, -1.0, 1.0));
        checkPETSc(PetscRandomSetFromOptions(random));
        const auto perturb = [&](Copies& fields) {
          forEachBlock([&](size_t b, ::IS rows) {
            ::Vec mask = PETSC_NULLPTR;
            checkPETSc(VecGetSubVector(free.get(), rows, &mask));
            VectorCopy change(mask);
            checkPETSc(VecSetRandom(change.get(), random));
            checkPETSc(VecPointwiseMult(change.get(), change.get(), mask));
            checkPETSc(VecAXPY(fields[b].get(), sizes[b], change.get()));
            checkPETSc(VecRestoreSubVector(free.get(), rows, &mask));
          });
        };
        for (size_t b = 0; b < Blocks; ++b)
          checkPETSc(VecCopy(end[b].get(), m_start[b].get()));
        perturb(m_start);
        for (size_t b = 0; b < Blocks; ++b)
          checkPETSc(VecCopy(m_start[b].get(), end[b].get()));
        perturb(end);
        checkPETSc(PetscRandomDestroy(&random));

        for (size_t b = 0; b < Blocks; ++b)
          Copos::Run::combine(1.0, m_start[b].get(), 0.0, end[b].get(), m_iterate[b]);
        m_assemble();
        checkPETSc(MatCopy(m_system.getOperator(), m_matrix, DIFFERENT_NONZERO_PATTERN));
        checkPETSc(VecCopy(m_system.getVector(), m_vector.get()));
        checkPETSc(VecCopy(m_system.getSolution(), m_solution.get()));
      }

      LinearSystem& m_system;
      Fields m_iterate;
      std::function<void()> m_assemble;
      ::Mat m_matrix = PETSC_NULLPTR; ///< A0
      VectorCopy m_vector; ///< b0
      VectorCopy m_solution; ///< x0
      Copies m_start; ///< The fields of x0.
  };
}

#endif

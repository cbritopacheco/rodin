/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file MatrixFreeSolver.h
 * @brief Linear solver of a system whose matrix is only known by its products.
 */
#ifndef COPOS_RUN_MATRIXFREESOLVER_H
#define COPOS_RUN_MATRIXFREESOLVER_H

#include <cstddef>
#include <exception>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>

#include <petscksp.h>

#include "Copos/Run/Options.h"

namespace Copos::Run
{
  /// @brief Krylov solver of PETSc for a system given by a function.
  class MatrixFreeSolver
  {
    public:
      /// @brief Function that computes the product y = J z from z and y.
      using Product = std::function<void(::Vec, ::Vec)>;

      /**
       * @brief Prepares the solver.
       * @param[in] layout Vector with the sizes of the unknown.
       * @param[in] prefix Prefix of the options of the solver.
       * @param[in] product Function that computes the product.
       */
      MatrixFreeSolver(::Vec layout, const std::string& prefix, Product product)
        : m_product(std::move(product))
      {
        MPI_Comm processes = PetscObjectComm(reinterpret_cast<PetscObject>(layout));
        PetscInt local = 0, global = 0;
        checkPETSc(VecGetLocalSize(layout, &local));
        checkPETSc(VecGetSize(layout, &global));
        checkPETSc(
          MatCreateShell(processes, local, local, global, global, &m_product, &m_matrix));
        checkPETSc(MatShellSetOperation(
          m_matrix, MATOP_MULT, reinterpret_cast<void (*)(void)>(&multiply)));
        checkPETSc(KSPCreate(processes, &m_solver));
        checkPETSc(KSPSetOperators(m_solver, m_matrix, m_matrix));
        checkPETSc(KSPSetOptionsPrefix(m_solver, prefix.c_str()));
        checkPETSc(KSPSetFromOptions(m_solver));
      }

      MatrixFreeSolver(const MatrixFreeSolver&) = delete;
      MatrixFreeSolver& operator=(const MatrixFreeSolver&) = delete;

      /// @brief Destroys the objects of PETSc.
      ~MatrixFreeSolver()
      {
        KSPDestroy(&m_solver);
        MatDestroy(&m_matrix);
      }

      /**
       * @brief Solves the system up to the tolerance or the limit of iterations.
       *
       * It is for the updates of Newton's method: one that is not exact only slows the
       * method down, so the limit is not an error.
       *
       * @param[in] rhs Right hand side.
       * @param[out] solution Solution.
       * @return Number of iterations.
       */
      std::size_t solve(::Vec rhs, ::Vec solution)
      {
        if (KSPSolve(m_solver, rhs, solution) != PETSC_SUCCESS)
          throw std::runtime_error("A linear system without matrix failed.");
        PetscInt iterations = 0;
        checkPETSc(KSPGetIterationNumber(m_solver, &iterations));
        return static_cast<std::size_t>(iterations);
      }

    private:
      /**
       * @brief Calls the function from PETSc, which is written in C: no exception can
       *        cross it.
       * @param[in] matrix Matrix of this class.
       * @param[in] z Vector to multiply.
       * @param[out] y Product.
       * @return Error code.
       */
      static PetscErrorCode multiply(::Mat matrix, ::Vec z, ::Vec y)
      {
        void* product = nullptr;
        PetscCall(MatShellGetContext(matrix, &product));
        try
        {
          (*static_cast<Product*>(product))(z, y);
        }
        catch (const std::exception& e)
        {
          SETERRQ(PETSC_COMM_SELF, PETSC_ERR_NOT_CONVERGED, "%s", e.what());
        }
        return PETSC_SUCCESS;
      }

      Product m_product;
      ::Mat m_matrix = nullptr;
      ::KSP m_solver = nullptr;
  };
}

#endif

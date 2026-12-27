/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file OrthogonalProjection.h
 * @brief L2 projection Pi_h onto a finite element space, the building block of
 *        orthogonal subgrid scales: P_h^perp[f] = f - Pi_h[f].
 *
 * Templated on the space, so one class serves scalars (div u), vectors
 * (grad p, div sigma, (grad u)u) and symmetric tensors stored in Voigt order
 * (a vector space of dimension d(d+1)/2). A Voigt field is projected component
 * by component, so the factor 2 that the Frobenius product puts on the
 * off-diagonal entries does not enter the projection.
 *
 * The mesh of the space does not move, so the mass matrix is assembled once.
 */
#ifndef RODIN_EXAMPLES_HEART_ORTHOGONALPROJECTION_H
#define RODIN_EXAMPLES_HEART_ORTHOGONALPROJECTION_H

#include <string>

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/MassSolver.h"
#include "Copos/Run/LinearSolve.h"

namespace Rodin::Examples::Heart
{
  template <class FES>
  class OrthogonalProjection
  {
    public:
      using GridFunctionType = PETSc::Variational::GridFunction<FES>;
      using TrialFunctionType = PETSc::Variational::TrialFunction<GridFunctionType, FES>;
      using TestFunctionType = PETSc::Variational::TestFunction<FES>;
      using ProblemType = Variational::Problem<PETSc::Math::LinearSystem,
        TrialFunctionType, TestFunctionType>;

      /// @param prefix PETSc options prefix of the mass solve; CG + Jacobi
      ///        unless overridden on the command line.
      OrthogonalProjection(const FES& fes, const std::string& prefix)
        : m_trial(fes),
          m_test(fes),
          m_problem(m_trial, m_test),
          m_ksp(m_problem),
          m_projection(fes)
      {
        Copos::Flow::configureMassSolver(m_ksp, prefix);
      }

      OrthogonalProjection(const OrthogonalProjection&) = delete;
      OrthogonalProjection& operator=(const OrthogonalProjection&) = delete;

      /// @brief Pi_h[f]: find pi in V_h with (pi, w) = (f, w) for all w in V_h.
      template <class Expression>
      OrthogonalProjection& project(const Expression& f)
      {
        m_problem =
          Variational::Integral(m_trial, m_test) - Variational::Integral(f, m_test);
        return solve({});
      }

      /**
       * @brief Pi_h[f] with a written order for the load.
       *
       * A callable, or a VectorFunction made of expressions, declares no order.
       * The load then takes the degree of the test function, one point for P1,
       * and the projection changes the functions of its own space.
       *
       * @param f Function to project.
       * @param order Quadrature order of (f, w), test function included.
       * @return This projection.
       */
      template <class Expression>
      OrthogonalProjection& project(const Expression& f, size_t order)
      {
        auto load = Variational::Integral(f, m_test);
        load.setOrder(order);
        m_problem = Variational::Integral(m_trial, m_test) - load;
        return solve({});
      }

      /**
       * @brief Pi_h[f] in a weighted product: (w pi, v) = (w f, v) for all v.
       * @param weight Weight w > 0, such as the radius of an axisymmetric form.
       *        One object always takes the same one: its matrix is kept.
       * @param f Function to project.
       * @param order Quadrature order of both sides. If it integrates the left
       *        one exactly, the projection does not increase the weighted norm.
       * @return This projection.
       */
      template <class Weight, class Expression>
      OrthogonalProjection& project(
        const Weight& weight, const Expression& f, size_t order)
      {
        auto mass = Variational::Integral(weight * m_trial, m_test);
        mass.setOrder(order);
        auto load = Variational::Integral(weight * f, m_test);
        load.setOrder(order);
        m_problem = mass - load;
        return solve(order);
      }

      /// @brief The last projection, usable inside any form.
      const GridFunctionType& get() const
      {
        return m_projection;
      }

      GridFunctionType& get()
      {
        return m_projection;
      }

    private:
      /**
       * @brief Assembles the load, and the matrix only if it is not the last one.
       * @param weightedOrder Order of the weighted matrix, empty without weight.
       * @return This projection.
       */
      OrthogonalProjection& solve(const Optional<size_t>& weightedOrder)
      {
        if (m_hasMatrix && weightedOrder == m_weightedOrder)
          m_problem.assemble(Variational::AssemblyTarget::RHS);
        else
          m_problem.assemble();
        m_hasMatrix = true;
        m_weightedOrder = weightedOrder;
        Copos::Run::solve(m_problem, m_ksp);
        m_projection.setData(m_trial.getSolution().getData());
        return *this;
      }

      TrialFunctionType m_trial;
      TestFunctionType m_test;
      ProblemType m_problem;
      Solver::KSP m_ksp;
      GridFunctionType m_projection;
      bool m_hasMatrix = false;         ///< Whether the matrix is assembled.
      Optional<size_t> m_weightedOrder; ///< Order of the weighted matrix.
  };
}

#endif

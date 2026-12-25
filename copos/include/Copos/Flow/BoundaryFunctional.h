/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BoundaryFunctional.h
 * @brief Integrals over parts of the boundary, such as a flow rate.
 */
#ifndef COPOS_FLOW_BOUNDARYFUNCTIONAL_H
#define COPOS_FLOW_BOUNDARYFUNCTIONAL_H

#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

namespace Copos::Flow
{
  /**
   * @brief Integrates functions over parts of the boundary.
   * @tparam Space Space of continuous scalar functions of degree one.
   */
  template <class Space>
  class BoundaryFunctional
  {
    public:
      using Real = Rodin::Real;

      /// @param[in] space Space of the test function.
      explicit BoundaryFunctional(const Space& space)
        : m_one(space),
          m_test(space),
          m_form(m_test)
      {
        m_one = Real(1);
      }

      /**
       * @brief Integral of a function.
       * @tparam Function Type of the function.
       * @tparam Part An attribute or a set of them.
       * @param[in] f Function.
       * @param[in] part Part of the boundary.
       * @param[in] order Order of the quadrature, for a function that does not declare it.
       * @return Integral of f over that part, in all the processes.
       */
      template <class Function, class Part>
      Real integrate(
        const Function& f, const Part& part, Rodin::Optional<std::size_t> order = {})
      {
        auto integral = Rodin::Variational::BoundaryIntegral(f, m_test);
        integral.over(part);
        if (order)
          integral.setOrder(*order);
        m_form = integral;
        m_form.assemble();
        return m_form(m_one);
      }

      /// @brief Length of a part of the boundary.
      /// @param[in] part Part of the boundary.
      /// @return Its length, or its area in space.
      template <class Part>
      Real measure(const Part& part)
      {
        return integrate(m_one, part);
      }

    private:
      Rodin::PETSc::Variational::GridFunction<Space> m_one;
      Rodin::PETSc::Variational::TestFunction<Space> m_test;
      Rodin::Variational::LinearForm<Space, ::Vec> m_form;
  };
}

#endif

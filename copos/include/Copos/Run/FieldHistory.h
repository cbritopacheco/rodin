/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FieldHistory.h
 * @brief The last values of a field on a mesh at rest, for backward differences with a
 *        constant step.
 */
#ifndef COPOS_RUN_FIELDHISTORY_H
#define COPOS_RUN_FIELDHISTORY_H

#include <cassert>
#include <cstddef>
#include <span>
#include <vector>

#include <Rodin/Types.h>

#include "Copos/Run/BackwardDifferences.h"
#include "Copos/Run/GhostedVector.h"

namespace Copos::Run
{
  /**
   * @brief Makes a scheme for a run whose values before the start are known.
   *
   * All the steps have then the same coefficients, and a form can hold them as numbers.
   * A flow that starts from rest is an example, since it was at rest before too.
   *
   * @param[in] order Order in time.
   * @param[in] dt Length of the steps.
   * @return The scheme, with its coefficients for every step.
   */
  inline BackwardDifferences makeConstantScheme(std::size_t order, Rodin::Real dt)
  {
    BackwardDifferences scheme(order);
    scheme.setStep(dt);
    while (scheme.getOrder() < order)
    {
      scheme.advance();
      scheme.setStep(dt);
    }
    return scheme;
  }

  /**
   * @brief The last values of a field, with the two sums that a step takes from them.
   *
   * The sums are fields that keep their address, so a form refers to them. With order one
   * both are the last value, to the last bit.
   *
   * @tparam Field Type of a distributed grid function.
   */
  template <class Field>
  class FieldHistory
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Makes the history of a field that has always been zero.
       * @tparam Space Type of the finite element space.
       * @param[in] space Space of the field.
       * @param[in] order Order in time.
       */
      template <class Space>
      FieldHistory(const Space& space, std::size_t order)
        : m_history(space),
          m_extrapolation(space)
      {
        m_values.reserve(order);
        for (std::size_t k = 0; k < order; ++k)
          m_values.emplace_back(space);
      }

      /// @return Number of values.
      std::size_t getSize() const
      {
        return m_values.size();
      }

      /**
       * @brief Sets a value before the start. @ref update has to follow.
       * @param[in] k Steps before the last value.
       * @param[in] value Its new value.
       */
      void setValue(std::size_t k, const Field& value)
      {
        assert(k < m_values.size());
        m_values[k].setData(value.getData());
      }

      /**
       * @brief Computes the two sums.
       * @param[in] scheme Coefficients of the next step.
       */
      void update(const BackwardDifferences& scheme)
      {
        combine(scheme.getHistory(), m_history);
        combine(scheme.getExtrapolation(), m_extrapolation);
      }

      /**
       * @brief Takes the value of a step that has been accepted.
       * @param[in] value Its value.
       * @param[in] scheme Coefficients of the next step.
       */
      void advance(const Field& value, const BackwardDifferences& scheme)
      {
        for (std::size_t k = m_values.size() - 1; k > 0; --k)
          m_values[k].setData(m_values[k - 1].getData());
        m_values.front().setData(value.getData());
        update(scheme);
      }

      /// @return The last value.
      const Field& getLast() const
      {
        return m_values.front();
      }

      /// @return @f$ \sum_k h_k x^{n-k} @f$: the time derivative is the new value less
      ///         this one, over BackwardDifferences::getMassStep.
      const Field& getHistory() const
      {
        return m_history;
      }

      /// @return @f$ \sum_k e_k x^{n-k} @f$, the field extrapolated to the new time.
      const Field& getExtrapolation() const
      {
        return m_extrapolation;
      }

    private:
      /// @brief Sets a field to a combination of the values.
      void combine(std::span<const Real> weights, Field& sum) const
      {
        assert(weights.size() <= m_values.size());
        sum.setData(m_values.front().getData());
        checkPETSc(VecScale(sum.getData(), weights[0]));
        for (std::size_t k = 1; k < weights.size(); ++k)
          checkPETSc(VecAXPY(sum.getData(), weights[k], m_values[k].getData()));
        updateGhosts(sum.getData());
      }

      std::vector<Field> m_values; ///< The newest first.
      Field m_history;
      Field m_extrapolation;
  };
}

#endif

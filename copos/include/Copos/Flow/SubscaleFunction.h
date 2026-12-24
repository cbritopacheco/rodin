/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_FLOW_SUBSCALEFUNCTION_H
#define COPOS_FLOW_SUBSCALEFUNCTION_H

/**
 * @file SubscaleFunction.h
 * @brief The dynamic subscale of the convection as a coefficient of a form.
 */

#include <cstdint>
#include <functional>
#include <utility>

#include "Copos/Flow/ConvectiveSubscale.h"

namespace Copos::Flow
{
  /**
   * @brief Vector function with the value of a @ref ConvectiveSubscale in each
   * cell.
   *
   * It is constant in a cell and declares order zero. A callable has no order, and
   * the integral that contains it would lose the orders of its other factors.
   */
  class SubscaleFunction final
    : public Rodin::Variational::VectorFunctionBase<Rodin::Real, SubscaleFunction>
  {
    public:
      using Parent =
        Rodin::Variational::VectorFunctionBase<Rodin::Real, SubscaleFunction>;

      /**
       * @brief Reads a subscale.
       * @param[in] subscale Subscale; it must outlive the function.
       * @param[in] dimension Space dimension.
       */
      SubscaleFunction(const ConvectiveSubscale& subscale, size_t dimension)
        : m_subscale(subscale),
          m_dimension(dimension)
      {}

      SubscaleFunction(const SubscaleFunction& other)
        : Parent(other),
          m_subscale(other.m_subscale),
          m_dimension(other.m_dimension)
      {}

      SubscaleFunction(SubscaleFunction&& other)
        : Parent(std::move(other)),
          m_subscale(other.m_subscale),
          m_dimension(other.m_dimension)
      {}

      Rodin::Math::SpatialVector<Rodin::Real> getValue(
        const Rodin::Geometry::Point& p) const
      {
        const auto& subscale = m_subscale.get()[p.getPolytope().getIndex()];
        Rodin::Math::SpatialVector<Rodin::Real> value(m_dimension);
        for (std::uint8_t c = 0; c < m_dimension; ++c)
          value(c) = subscale[c];
        return value;
      }

      size_t getDimension() const
      {
        return m_dimension;
      }

      Rodin::Optional<size_t> getOrder(const Rodin::Geometry::Polytope&) const noexcept
      {
        return 0;
      }

      SubscaleFunction* copy() const noexcept override
      {
        return new SubscaleFunction(*this);
      }

    private:
      std::reference_wrapper<const ConvectiveSubscale> m_subscale;
      size_t m_dimension;
  };
}

#endif

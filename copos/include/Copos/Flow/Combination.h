/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Combination.h
 * @brief The components of a vector, or the columns of a matrix, as the coefficients
 * of three tensors.
 */
#ifndef COPOS_FLOW_COMBINATION_H
#define COPOS_FLOW_COMBINATION_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <type_traits>
#include <utility>

#include <Rodin/Variational.h>

namespace Copos::Flow
{
  template <class Coefficient, class Operand>
  class Combination;
}

namespace Rodin::FormLanguage
{
  /// @brief A combination belongs to the space of its operand.
  template <class Coefficient, class Derived, class FES,
    Variational::ShapeFunctionSpaceType Space>
  struct Traits<Copos::Flow::Combination<Coefficient,
    Variational::ShapeFunctionBase<Derived, FES, Space>>>
  {
      using FESType = FES;
      static constexpr Variational::ShapeFunctionSpaceType SpaceType = Space;
      using ScalarType = typename Traits<FES>::ScalarType;
  };
}

namespace Copos::Flow
{
  /**
   * @brief c_0 w_0 + c_1 w_1 + c_2 w_2, with w a trial or test expression.
   *
   * If w is a vector, w_k is its component k. If it is a matrix, w_k is its column k,
   * and the products are of a matrix by a vector.
   *
   * As a sum of three products the same expression holds w three times and
   * evaluates it three times for each basis function, with three coefficients
   * looked up again at each one. Here w is evaluated once, and the coefficients
   * once per point. The sum has the same order and the same bits.
   *
   * @tparam Coefficient Matrix or vector function, the same type for all.
   * @tparam Derived Type of the expression w.
   */
  template <class Coefficient, class Derived, class FES,
    Rodin::Variational::ShapeFunctionSpaceType Space>
  class Combination<Coefficient,
    Rodin::Variational::ShapeFunctionBase<Derived, FES, Space>>
    final : public Rodin::Variational::ShapeFunctionBase<
              Combination<Coefficient,
                Rodin::Variational::ShapeFunctionBase<Derived, FES, Space>>,
              FES, Space>
  {
    public:
      using FESType = FES;
      static constexpr Rodin::Variational::ShapeFunctionSpaceType SpaceType = Space;
      using ScalarType = typename Rodin::FormLanguage::Traits<FES>::ScalarType;
      using Operand = Rodin::Variational::ShapeFunctionBase<Derived, FES, Space>;
      using Parent =
        Rodin::Variational::ShapeFunctionBase<Combination<Coefficient, Operand>, FES,
          Space>;

      Combination(const std::array<Coefficient, 3>& coefficients, const Operand& w)
        : Parent(w.getFiniteElementSpace()),
          m_coefficients(coefficients),
          m_operand(w.copy())
      {}

      Combination(const Combination& other)
        : Parent(other),
          m_coefficients(other.m_coefficients),
          m_operand(other.m_operand->copy())
      {}

      Combination(Combination&& other)
        : Parent(std::move(other)),
          m_coefficients(std::move(other.m_coefficients)),
          m_operand(std::move(other.m_operand))
      {}

      constexpr const auto& getLeaf() const
      {
        return m_operand->getLeaf();
      }

      constexpr const auto& getFiniteElementSpace() const
      {
        return m_operand->getFiniteElementSpace();
      }

      std::size_t getDOFs(const Rodin::Geometry::Polytope& polytope) const
      {
        return m_operand->getDOFs(polytope);
      }

      const Rodin::Variational::IntegrationPoint& getIntegrationPoint() const
      {
        return m_operand->getIntegrationPoint();
      }

      Combination& setPolytope(const Rodin::Geometry::Polytope& polytope)
      {
        m_operand->setPolytope(polytope);
        return *this;
      }

      Combination& setIntegrationPoint(const Rodin::Variational::IntegrationPoint& ip)
      {
        m_operand->setIntegrationPoint(ip);
        for (std::size_t k = 0; k < m_values.size(); ++k)
          m_values[k] = m_coefficients[k].getValue(ip.getPoint());
        return *this;
      }

      auto getBasis(std::size_t local) const
      {
        const auto w = m_operand->getBasis(local);
        if constexpr (std::is_same_v<std::decay_t<decltype(w)>,
                        Rodin::Math::SpatialMatrix<ScalarType>>)
        {
          Rodin::Math::SpatialVector<ScalarType> sum(3);
          sum.getData() = m_values[0].getData() * w.getData().col(0) +
            m_values[1].getData() * w.getData().col(1) +
            m_values[2].getData() * w.getData().col(2);
          return sum;
        }
        else
        {
          const auto w0 = w(0), w1 = w(1), w2 = w(2);
          Value sum(m_values[0]);
          auto& entries = sum.getData();
          for (Eigen::Index k = 0; k < entries.size(); ++k)
          {
            entries(k) = m_values[0].getData()(k) * w0 + m_values[1].getData()(k) * w1 +
              m_values[2].getData()(k) * w2;
          }
          return sum;
        }
      }

      Rodin::Optional<std::size_t> getOrder(
        const Rodin::Geometry::Polytope& polytope) const noexcept
      {
        std::size_t order = 0;
        for (const auto& coefficient : m_coefficients)
        {
          const auto c = coefficient.getOrder(polytope);
          if (!c)
            return {};
          order = std::max(order, *c);
        }
        const auto w = m_operand->getOrder(polytope);
        if (!w)
          return {};
        return order + *w;
      }

      Combination* copy() const noexcept override
      {
        return new Combination(*this);
      }

    private:
      using Value = std::decay_t<decltype(std::declval<const Coefficient&>().getValue(
        std::declval<const Rodin::Geometry::Point&>()))>;

      std::array<Coefficient, 3> m_coefficients;
      std::unique_ptr<Operand> m_operand;

      // Coefficients at the current point.
      std::array<Value, 3> m_values;
  };

  /**
   * @brief c(0) w_0 + c(1) w_1 + c(2) w_2.
   * @param w Trial or test expression with three components or three columns, or field
   * with three components.
   * @param c Gives the coefficient of a component.
   */
  template <class W, class Coefficients>
  auto combine(const W& w, const Coefficients& c)
  {
    using Coefficient = std::decay_t<decltype(c(std::size_t(0)))>;
    if constexpr (requires { w.getLeaf(); })
    {
      const auto make =
        [&]<class Derived, class FES, Rodin::Variational::ShapeFunctionSpaceType Space>(
          const Rodin::Variational::ShapeFunctionBase<Derived, FES, Space>& operand) {
          return Combination<Coefficient,
            Rodin::Variational::ShapeFunctionBase<Derived, FES, Space>>(
            {c(0), c(1), c(2)}, operand);
        };
      return make(w);
    }
    else
    {
      using namespace Rodin::Variational;
      return c(0) * Component(w, 0) + c(1) * Component(w, 1) + c(2) * Component(w, 2);
    }
  }
}

#endif

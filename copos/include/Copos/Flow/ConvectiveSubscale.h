/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_FLOW_CONVECTIVESUBSCALE_H
#define COPOS_FLOW_CONVECTIVESUBSCALE_H

/**
 * @file ConvectiveSubscale.h
 * @brief The dynamic subscale of the convection, one vector per cell.
 */

#include <array>
#include <cassert>
#include <cstdint>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/QF.h>
#include <Rodin/Variational.h>

namespace Copos::Flow
{
  /**
   * @brief Velocity subscale @f$u'@f$ driven by the convection that the finite
   * element space does not represent.
   *
   * One step of backward Euler of
   * @f$\rho\,\partial_t u' + \rho\,u'/\tau_1 = -\rho\,r@f$ gives
   * @f[
   *   u'^{n+1} = \tau_s\,\rho\,\Bigl(\frac{u'^n}{\Delta t} - \bar r\Bigr),
   *   \qquad \tau_s = \Bigl(\frac{\rho}{\Delta t} + \frac{\rho}{\tau_1}\Bigr)^{-1},
   *   \qquad r = (\nabla u^{n+1})\,a - \xi^n,
   * @f]
   * where @f$\xi^n@f$ is the projected convection that the step used and
   * @f$\bar r@f$ the mean of @f$r@f$ over the cell. The residual is orthogonal to
   * the finite element space. Hence the subscale is stored per cell: projected
   * onto that space it vanishes, and with it the memory of the stabilization.
   */
  class ConvectiveSubscale
  {
    public:
      /// @brief Value in a cell; the third component is zero in the plane.
      using Value = std::array<Rodin::Real, 3>;

      /**
       * @brief Builds the subscale of a fluid at rest.
       * @param[in] mesh Local mesh; its cells own the values.
       */
      explicit ConvectiveSubscale(const Rodin::Geometry::MeshBase& mesh)
      {
        // The cell count of a distributed mesh is the global one.
        size_t cells = 0;
        for (auto cell = mesh.getCell(); cell; ++cell)
          ++cells;
        m_values.resize(cells);
      }

      /**
       * @brief Advances the subscale, once per step and after the flow solve.
       * @tparam Residual Type of a vector function.
       * @tparam Parameter Type of a callable from a cell index to a real.
       * @param[in] mesh Local mesh, in the position of the step.
       * @param[in] residual Unresolved convection @f$r@f$ of the step. It must
       * declare its polynomial order, which sets the quadrature of the mean.
       * @param[in] parameter Value of @f$\rho\,\tau_s@f$ that the step used in a cell.
       * @param[in] dt Time step.
       */
      template <class Residual, class Parameter>
      void advance(const Rodin::Geometry::MeshBase& mesh, const Residual& residual,
        const Parameter& parameter, Rodin::Real dt)
      {
        advance(mesh, Rodin::Variational::RealFunction(Rodin::Real(1)), residual,
          parameter, dt);
      }

      /**
       * @brief Same, in a weighted product.
       *
       * The form of an axisymmetric flow carries the radius. Its projections are
       * orthogonal in that product, and @f$\bar r@f$ has to be the mean in it.
       *
       * @param[in] weight Positive scalar function, with a polynomial order.
       */
      template <class Weight, class Residual, class Parameter>
      void advance(const Rodin::Geometry::MeshBase& mesh, const Weight& weight,
        const Residual& residual, const Parameter& parameter, Rodin::Real dt)
      {
        const size_t dim = mesh.getSpaceDimension();
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          const auto order = residual.getOrder(*cell);
          const auto weightOrder = weight.getOrder(*cell);
          assert(order && weightOrder);
          const auto& qf =
            Rodin::QF::QuadratureFormula::get(*order + *weightOrder, cell->getGeometry());
          const auto& quadrature = cell->getQuadrature(qf);
          Value mean{};
          Rodin::Real volume = 0;
          for (size_t q = 0; q < quadrature.getSize(); ++q)
          {
            const Rodin::Variational::IntegrationPoint ip(quadrature, q);
            const auto& point = quadrature.getPoint(q);
            const Rodin::Real measure =
              weight.getValue(point) * qf.getWeight(q) * point.getDistortion();
            const Rodin::Math::SpatialVector<Rodin::Real> value = residual.getValue(ip);
            volume += measure;
            for (std::uint8_t c = 0; c < dim; ++c)
              mean[c] += measure * value(c);
          }
          const Rodin::Index index = cell->getIndex();
          auto& subscale = m_values[index];
          for (size_t c = 0; c < dim; ++c)
          {
            subscale[c] = parameter(index) * (subscale[c] / dt - mean[c] / volume);
          }
        }
      }

      /**
       * @brief Gets the subscale of a cell.
       * @param[in] cell Local index of the cell.
       * @return The subscale.
       */
      const Value& operator[](Rodin::Index cell) const
      {
        assert(cell < m_values.size());
        return m_values[cell];
      }

    private:
      std::vector<Value> m_values;
  };
}

#endif

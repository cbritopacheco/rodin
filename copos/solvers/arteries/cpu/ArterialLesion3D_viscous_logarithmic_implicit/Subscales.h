/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Subscales.h
 * @brief Dynamic subscales at the points of quadrature.
 */
#ifndef COPOS_ARTERIALLESION3D_SUBSCALES_H
#define COPOS_ARTERIALLESION3D_SUBSCALES_H

#include <stdexcept>
#include <utility>

#include "Fields.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /// @brief The subscales at a point. Those of the momentum are split term by term.
  struct Subscale
  {
      Eigen::Vector3d convection = Eigen::Vector3d::Zero(); ///< u1, of rho (u . grad) u.
      Eigen::Vector3d pressure = Eigen::Vector3d::Zero(); ///< u2, of grad p.
      Eigen::Vector3d stress = Eigen::Vector3d::Zero(); ///< u3, of div sigma.

      /// @brief Of the constitutive equation: a log-conformation ("psi_rb") or a stress
      ///        ("exp").
      Eigen::Matrix3d law = Eigen::Matrix3d::Zero();
  };

  /**
   * @brief The subscales of step n, zero before the first one.
   *
   * The equation of a subscale is an ordinary one at each point: advance() moves them
   * once the step is accepted.
   */
  class SubscaleStore
  {
    public:
      explicit SubscaleStore(const ScalarSpace& space)
        : m_test(space),
          m_sweep(m_test)
      {}

      const Subscale& at(const Point& p) const
      {
        static const Subscale zero{};
        if (const Subscale* stored = m_now.find(p))
          return *stored;
        if (!m_now.empty())
          throw std::runtime_error(
            "A subscale is read at a point where none was stored.");
        return zero;
      }

      /// @brief A subscale of the velocity as a vector function.
      /// @param[in] part Which one, such as &Subscale::pressure.
      auto get(Eigen::Vector3d Subscale::*part) const
      {
        return pointwiseVector([this, part](const Point& p) { return at(p).*part; });
      }

      /**
       * @brief Moves the subscales to step n+1.
       * @param[in] order Order of the quadrature of all the integrals that read them.
       * @param[in] next Callable of a point and its subscales of step n that returns
       *            those of step n+1.
       */
      template <class Next>
      void advance(size_t order, const Next& next)
      {
        // The assembly of an integral goes over the points; its value is not used.
        auto sweep = Integral(RealFunction([this, &next](const Point& p) -> Real {
          m_next[p] = next(p, at(p));
          return 0.0;
        }),
          m_test);
        sweep.setOrder(order);
        m_sweep = sweep;
        m_sweep.assemble();
        std::swap(m_now, m_next);
        m_next.clear();
      }

    private:
      PETSc::Variational::TestFunction<ScalarSpace> m_test;
      LinearForm<ScalarSpace, ::Vec> m_sweep;
      PointTable<Subscale> m_now;
      PointTable<Subscale> m_next;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExtrapolatedProjection.h
 * @brief The projection that an orthogonal subscale takes from the last steps.
 */
#ifndef COPOS_FLOW_EXTRAPOLATEDPROJECTION_H
#define COPOS_FLOW_EXTRAPOLATEDPROJECTION_H

#include <cstddef>
#include <string>

#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Run/FieldHistory.h"

namespace Copos::Flow
{
  /**
   * @brief Projections of the last steps, extrapolated to the new time.
   *
   * With order one it is the projection of the last step, to the last bit. Each step has
   * the same length. See @ref SplitTerm for what a higher order does to the energy.
   *
   * @tparam FES Finite element space.
   */
  template <class FES>
  class ExtrapolatedProjection
  {
    public:
      using Projection = Rodin::Examples::Heart::OrthogonalProjection<FES>;
      using GridFunctionType = typename Projection::GridFunctionType;

      /**
       * @brief Starts with projections that vanish.
       * @param[in] space Finite element space.
       * @param[in] prefix Prefix of the options of the mass solve.
       * @param[in] order Order of the extrapolation, from one to three.
       */
      ExtrapolatedProjection(
        const FES& space, const std::string& prefix, std::size_t order)
        : m_scheme(Run::makeConstantScheme(order, 1.0)),
          m_projection(space, prefix),
          m_history(space, order),
          m_value(space)
      {}

      /**
       * @brief Projects the term of a step that has been accepted.
       * @param[in] arguments Those of OrthogonalProjection::project.
       */
      template <class... Arguments>
      void project(const Arguments&... arguments)
      {
        m_projection.project(arguments...);
        m_history.advance(m_projection.get(), m_scheme);
        m_value.setData(m_history.getExtrapolation().getData());
      }

      /**
       * @brief Projects a term and takes that projection in place of the extrapolation.
       *
       * The term can be that of each iterate of a step. If the iterations converge, the
       * subscale is orthogonal at the new time: it has the order of the scheme, and it
       * only dissipates.
       *
       * @param[in] arguments Those of OrthogonalProjection::project.
       */
      template <class... Arguments>
      void replace(const Arguments&... arguments)
      {
        m_projection.project(arguments...);
        m_value.setData(m_projection.get().getData());
      }

      /// @return The projection at the new time, a field that keeps its address.
      const GridFunctionType& get() const
      {
        return m_value;
      }

    private:
      Run::BackwardDifferences m_scheme;
      Projection m_projection;
      Run::FieldHistory<GridFunctionType> m_history;
      GridFunctionType m_value;
  };
}

#endif

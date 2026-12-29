/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "PolytopeQuadrature.h"
#include "PolytopeTransformation.h"
#include "Rodin/QF/QuadratureFormula.h"

namespace Rodin::Geometry
{
  PolytopeQuadrature::PolytopeQuadrature(
    const Polytope& polytope, const QF::QuadratureFormula& qf)
    : m_qf(&qf)
  {
    assign(polytope, qf);
  }

  void PolytopeQuadrature::bind(std::unique_ptr<PolytopeQuadrature>& quadrature,
    const Polytope& polytope, const QF::QuadratureFormula& qf)
  {
    if (quadrature)
      quadrature->assign(polytope, qf);
    else
      quadrature = std::make_unique<PolytopeQuadrature>(polytope, qf);
  }

  void PolytopeQuadrature::assign(
    const Polytope& polytope, const QF::QuadratureFormula& qf)
  {
    m_qf = &qf;
    polytope.getTransformation().jacobian(m_jacobians, qf);
    const size_t count = m_jacobians.size();
    assert(count == qf.getSize());
    m_ps.clear();
    m_ps.reserve(count);
    for (size_t qp = 0; qp < count; ++qp)
      m_ps.emplace_back(m_jacobians[qp], polytope, qf, qp, qp ? &m_ps.front() : nullptr);
  }
}

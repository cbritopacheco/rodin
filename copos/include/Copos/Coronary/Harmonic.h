/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Harmonic.h
 * @brief Smooth function of a mesh with given values on some faces.
 */
#ifndef COPOS_CORONARY_HARMONIC_H
#define COPOS_CORONARY_HARMONIC_H

#include <map>
#include <string>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "Copos/Run/LinearSolve.h"

namespace Copos::Coronary
{
  /**
   * @brief Sets a field to the harmonic function with one value on each label.
   *
   * The other faces have no flux.
   *
   * @tparam Field Type of the scalar field.
   * @param[out] field Field.
   * @param[in] values Value of the field on the faces of each label.
   * @param[in] prefix Prefix of the options of the solver.
   */
  template <class Field>
  void setHarmonic(Field& field,
    const std::map<Rodin::Geometry::Attribute, Rodin::Real>& values,
    const std::string& prefix)
  {
    using namespace Rodin;
    using namespace Rodin::Variational;

    FlatSet<Geometry::Attribute> labels;
    for (const auto& [label, value] : values)
      labels.insert(label);

    PETSc::Variational::TrialFunction u(field.getFiniteElementSpace());
    PETSc::Variational::TestFunction v(field.getFiniteElementSpace());
    Problem laplacian(u, v);
    laplacian = Integral(Grad(u), Grad(v)) +
      DirichletBC(u, RealFunction([&](const Geometry::Point& x) {
        return values.at(*x.getPolytope().getAttribute());
      }))
        .on(labels);
    laplacian.assemble();
    Run::solve(laplacian, prefix);
    field.setData(u.getSolution().getData());
  }
}

#endif

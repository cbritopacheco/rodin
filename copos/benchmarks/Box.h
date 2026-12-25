/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_BOX_H
#define COPOS_BENCHMARKS_BOX_H

/**
 * @file Box.h
 * @brief Meshes of a box, integrals and observed orders for the benchmarks.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/QF/QuadratureFormula.h>
#include <Rodin/Variational.h>

namespace Copos::Benchmarks
{
  /// @brief Mesh of one process.
  using MeshType = Rodin::Geometry::Mesh<Rodin::Context::Local>;

  /**
   * @brief Attribute of a face of a box.
   * @param[in] axis Axis normal to the face.
   * @param[in] end True for the face where the coordinate is largest.
   * @return The attribute given by @ref makeBox.
   */
  constexpr Rodin::Geometry::Attribute getFace(int axis, bool end)
  {
    return 2 * axis + (end ? 2 : 1);
  }

  /**
   * @brief Simplicial mesh of a box with one corner at the origin.
   * @tparam D Dimension, two or three.
   * @param[in] cells Cells of the grid along each axis, each one split in simplices.
   * @param[in] h Side of the cells of the grid.
   * @return The mesh, whose faces carry the attributes of @ref getFace.
   */
  template <int D>
  MeshType makeBox(const std::array<size_t, D>& cells, Rodin::Real h)
  {
    using Rodin::Real;
    using Rodin::Geometry::Polytope;
    MeshType mesh;
    if constexpr (D == 2)
    {
      mesh = mesh.UniformGrid(Polytope::Type::Triangle, {cells[0] + 1, cells[1] + 1});
    }
    else
    {
      mesh = mesh.UniformGrid(
        Polytope::Type::Tetrahedron, {cells[0] + 1, cells[1] + 1, cells[2] + 1});
    }
    mesh.scale(h);
    for (size_t d = 0; d <= D; ++d)
    {
      for (size_t dp = 0; dp <= D; ++dp)
        mesh.getConnectivity().compute(d, dp);
    }
    // The faces are flat: the facets of one of them share one end coordinate.
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      for (int axis = 0; axis < D; ++axis)
      {
        const Real length = cells[axis] * h;
        Real low = length, high = 0;
        for (auto v = it->getVertex(); v; ++v)
        {
          const Real x = v->getCoordinates()(axis);
          low = std::min(low, x);
          high = std::max(high, x);
        }
        if (high < h / 2)
          mesh.setAttribute({D - 1, it->getIndex()}, getFace(axis, false));
        if (low > length - h / 2)
          mesh.setAttribute({D - 1, it->getIndex()}, getFace(axis, true));
      }
    }
    return mesh;
  }

  /**
   * @brief Mesh of the unit square or cube, see @ref makeBox.
   * @tparam D Dimension, two or three.
   * @param[in] n Cells of the grid along each side.
   * @return The mesh.
   */
  template <int D>
  MeshType makeUnitBox(size_t n)
  {
    std::array<size_t, D> cells;
    cells.fill(n);
    return makeBox<D>(cells, Rodin::Real(1) / n);
  }

  /**
   * @brief Visits the quadrature points of the cells that this process owns.
   * @param[in] mesh Mesh of one process or distributed.
   * @param[in] order Degree integrated exactly.
   * @param[in] visit Callable that takes an integration point and its weight.
   */
  template <class Mesh, class Visitor>
  void visitQuadrature(const Mesh& mesh, size_t order, const Visitor& visit)
  {
    for (auto it = mesh.getCell(); it; ++it)
    {
      if constexpr (requires { mesh.getShard(); })
      {
        if (!mesh.getShard().isOwned(mesh.getDimension(), it->getIndex()))
          continue;
      }
      const auto& qf = Rodin::QF::QuadratureFormula::get(order, it->getGeometry());
      const auto& quadrature = it->getQuadrature(qf);
      for (size_t q = 0; q < quadrature.getSize(); ++q)
      {
        visit(Rodin::Variational::IntegrationPoint(quadrature, q),
          qf.getWeight(q) * quadrature.getPoint(q).getDistortion());
      }
    }
  }

  /**
   * @brief Integral of a scalar function over the cells of a mesh.
   * @param[in] mesh Mesh.
   * @param[in] order Degree integrated exactly.
   * @param[in] f Callable that gives the integrand at an integration point.
   * @return The integral.
   */
  template <class Integrand>
  Rodin::Real integrate(const MeshType& mesh, size_t order, const Integrand& f)
  {
    Rodin::Real sum = 0;
    visitQuadrature(mesh, order,
      [&](const Rodin::Variational::IntegrationPoint& ip, Rodin::Real weight) {
        sum += weight * f(ip);
      });
    return sum;
  }

  /**
   * @brief Observed orders of a sequence of errors, which are also printed.
   * @param[in] name Name of the sequence in the output.
   * @param[in] errors Errors, each one at a resolution twice that of the previous.
   * @return The exponents @f$p@f$ with @f$e_i / e_{i+1} = 2^p@f$.
   */
  inline std::vector<Rodin::Real> getOrders(
    const std::string& name, const std::vector<Rodin::Real>& errors)
  {
    std::vector<Rodin::Real> orders;
    std::cout << name << ": errors";
    for (size_t i = 0; i < errors.size(); ++i)
    {
      std::cout << ' ' << errors[i];
      if (i > 0)
        orders.push_back(std::log2(errors[i - 1] / errors[i]));
    }
    std::cout << ", orders";
    for (const Rodin::Real order : orders)
      std::cout << ' ' << order;
    std::cout << std::endl;
    return orders;
  }
}

#endif

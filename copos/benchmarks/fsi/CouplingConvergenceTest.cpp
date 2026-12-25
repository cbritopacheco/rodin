/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Manufactured solution of a fluid and a wall with the explicit couplings.
 *
 * It is that of He, Wick, Yue and Zheng (arXiv:2612.16745, section 5.1). The fluid
 * fills the unit square, the wall the square below it, and every coefficient is one:
 *
 *   u_t - div(2 e(u) - p I) = f,  div u = 0,   d_tt - div(2 e(d) + div(d) I) = g.
 *
 * With a(t) = (1 - cos 4t)^2 / 2, b(x) = sin^2(pi x) and the stream function
 * psi = b (a' A(y) + a B(y)), A = y (1 - y)^2 (1 + 2y), B = y^2 (1 - y)^2 / 2,
 *
 *   u = (psi_y, -psi_x),   p = -(2 a' + a) b',   d = (a b (1 + y), 0)
 *
 * have the same velocity and the same traction, (a b, a b'), on the line y = 0. The
 * steps go through Copos/Coupling/ExplicitCoupling.h, with one iteration each. The
 * fluid is P2/P1, the wall P2, and both follow the implicit Euler scheme.
 *
 * Control: without the update of the traction the error does not vanish.
 */

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coupling/ExplicitCoupling.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Copos::Coupling::ExplicitCoupling;
using Copos::Coupling::Scheme;

namespace
{
  constexpr Attribute Interface = 1;
  constexpr Attribute Fixed = 2;
  constexpr Real Pi = std::numbers::pi;
  constexpr Real Duration = 0.5;

  /// @brief Exact solution and its data at one time.
  struct Exact
  {
    /// Factor a(t) and its derivatives.
    Real a, a1, a2;

    explicit Exact(Real t)
    {
      const Real c = std::cos(4 * t), s = std::sin(4 * t);
      a = 0.5 * (1 - c) * (1 - c);
      a1 = 4 * (1 - c) * s;
      a2 = 16 * (s * s + (1 - c) * c);
    }

    /// @brief Derivative of b = sin^2(pi x), of order 0 to 3.
    static Real b(int order, Real x)
    {
      const Real w = 2 * Pi;
      switch (order)
      {
        case 0:
          return 0.5 * (1 - std::cos(w * x));
        case 1:
          return 0.5 * w * std::sin(w * x);
        case 2:
          return 0.5 * w * w * std::cos(w * x);
        default:
          return -0.5 * w * w * w * std::sin(w * x);
      }
    }

    /// @brief Derivative of A = y - 3 y^3 + 2 y^4, of order 0 to 3.
    static Real A(int order, Real y)
    {
      switch (order)
      {
        case 0:
          return y * (1 - y) * (1 - y) * (1 + 2 * y);
        case 1:
          return 1 + y * y * (8 * y - 9);
        case 2:
          return y * (24 * y - 18);
        default:
          return 48 * y - 18;
      }
    }

    /// @brief Derivative of B = (y^2 - 2 y^3 + y^4) / 2, of order 0 to 3.
    static Real B(int order, Real y)
    {
      switch (order)
      {
        case 0:
          return 0.5 * y * y * (1 - y) * (1 - y);
        case 1:
          return y * (1 + y * (2 * y - 3));
        case 2:
          return 1 + 6 * y * (y - 1);
        default:
          return 12 * y - 6;
      }
    }

    Math::SpatialVector<Real> getVelocity(Real x, Real y) const
    {
      return {{b(0, x) * (a1 * A(1, y) + a * B(1, y)),
        -b(1, x) * (a1 * A(0, y) + a * B(0, y))}};
    }

    /// @brief Force f of the fluid, u_t - Laplacian(u) + grad(p).
    Math::SpatialVector<Real> getFluidForce(Real x, Real y) const
    {
      const auto psi = [&](int i, int j) {
        return b(i, x) * (a1 * A(j, y) + a * B(j, y));
      };
      const auto psiRate = [&](int i, int j) {
        return b(i, x) * (a2 * A(j, y) + a1 * B(j, y));
      };
      return {{psiRate(0, 1) - psi(2, 1) - psi(0, 3) - (2 * a1 + a) * b(2, x),
        -psiRate(1, 0) + psi(3, 0) + psi(1, 2)}};
    }

    Math::SpatialVector<Real> getDisplacement(Real x, Real y) const
    {
      return {{a * b(0, x) * (1 + y), 0}};
    }

    /// @brief Force g of the wall.
    Math::SpatialVector<Real> getWallForce(Real x, Real y) const
    {
      return {{(a2 * b(0, x) - 3 * a * b(2, x)) * (1 + y), -2 * a * b(1, x)}};
    }
  };

  /// @brief Quadratic field on the interface, by its values at the nodes and midpoints.
  class Trace
  {
    public:
      explicit Trace(size_t cells)
        : m_values(2 * cells + 1, Math::SpatialVector<Real>{{0, 0}})
      {}

      /// @brief Takes the values of a field, with the edges in the order of the abscissa.
      template <class Field>
      void copy(const Field& field, const std::vector<Index>& edges)
      {
        const auto& mesh = field.getFiniteElementSpace().getMesh();
        for (const Index edge : edges)
        {
          for (const Real s : {0.0, 0.5, 1.0})
          {
            const Point p(*mesh.getFace(edge), Math::SpatialPoint{{s}});
            const auto node = std::lround(p.x() * (m_values.size() - 1));
            m_values[node] = field.getValue(p);
          }
        }
      }

      /// @brief Adds a multiple of the difference of two fields.
      void add(Real factor, const Trace& u, const Trace& w)
      {
        for (size_t i = 0; i < m_values.size(); ++i)
          m_values[i] += factor * (u.m_values[i] - w.m_values[i]);
      }

      Math::SpatialVector<Real> operator()(Real x) const
      {
        const size_t cells = (m_values.size() - 1) / 2;
        const Real z = std::clamp(x, Real(0), Real(1)) * cells;
        const size_t i = std::min(static_cast<size_t>(z), cells - 1);
        const Real s = z - i;
        return (1 - s) * (1 - 2 * s) * m_values[2 * i] +
          4 * s * (1 - s) * m_values[2 * i + 1] + s * (2 * s - 1) * m_values[2 * i + 2];
      }

    private:
      std::vector<Math::SpatialVector<Real>> m_values;
  };

  /// @brief Unit square with its lower side at `bottom`. The line y = 0 is the interface.
  Mesh<Context::Local> getSquare(size_t cells, Real bottom)
  {
    Mesh mesh = Mesh().UniformGrid(Polytope::Type::Triangle, {cells + 1, cells + 1});
    mesh.scale(1.0 / cells);
    for (Index vertex = 0; vertex < mesh.getVertexCount(); ++vertex)
    {
      Math::SpatialPoint x = mesh.getVertexCoordinates(vertex);
      x(1) += bottom;
      mesh.setVertexCoordinates(vertex, x);
    }
    mesh.flush();
    mesh.getConnectivity().compute(1, 2);
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      Real distance = 0;
      for (auto v = it->getVertex(); v; ++v)
        distance = std::max(distance, std::abs(v->y()));
      mesh.setAttribute({1, it->getIndex()}, distance < 1e-9 ? Interface : Fixed);
    }
    return mesh;
  }

  std::vector<Index> getInterface(const Mesh<Context::Local>& mesh)
  {
    std::vector<Index> edges;
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      if (it->getAttribute() == Interface)
        edges.push_back(it->getIndex());
    }
    return edges;
  }

  struct Case
  {
    size_t cells;
    size_t steps;
    Copos::Coupling::Parameters coupling{.iterations = 1};
    bool updatesTraction = true;
  };

  /// @brief Errors at the last time, in the norm of L2.
  struct Errors
  {
    Real velocity;
    Real displacement;
  };

  Errors run(const Case& data)
  {
    const Real dt = Duration / data.steps;
    const ExplicitCoupling coupling(data.coupling, 1);
    const Real alpha = coupling.getCoefficient();
    const auto fluidMesh = getSquare(data.cells, 0), wallMesh = getSquare(data.cells, -1);
    const auto fluidEdges = getInterface(fluidMesh), wallEdges = getInterface(wallMesh);
    H1 uh(std::integral_constant<size_t, 2>{}, fluidMesh, 2);
    H1 ph(std::integral_constant<size_t, 1>{}, fluidMesh);
    H1 dh(std::integral_constant<size_t, 2>{}, wallMesh, 2);

    Exact exact(0);
    const VectorFunction zero{0.0, 0.0};
    GridFunction uOld(uh), dOld(dh), wOld(dh), w(dh);
    uOld = zero;
    dOld = zero;
    wOld = zero;
    Trace lambda(data.cells), fluidVelocity(data.cells), wallVelocity(data.cells);

    const auto symmetric = [](const auto& field) {
      return Jacobian(field) + Transpose(Jacobian(field));
    };
    // The wall solves for its velocity.
    const VectorFunction wallForce(
      size_t(2), [&](const Point& x) { return exact.getWallForce(x.x(), x.y()); });
    const VectorFunction wallDatum(size_t(2), [&](const Point& x) {
      return Math::SpatialVector<Real>(alpha * fluidVelocity(x.x()) + lambda(x.x()));
    });
    TrialFunction velocity(dh);
    TestFunction z(dh);
    auto wallLoad = BoundaryIntegral(wallDatum, z);
    wallLoad.over(Interface).setOrder(4);
    auto wallSource = Integral(wallForce, z);
    wallSource.setOrder(6);
    Problem wall(velocity, z);
    wall = (1 / dt) * Integral(velocity, z) - (1 / dt) * Integral(wOld, z) +
      dt * LinearElasticityIntegral(velocity, z)(1.0, 1.0) + Integral(Div(dOld), Div(z)) +
      Integral(symmetric(dOld), Jacobian(z)) +
      alpha * BoundaryIntegral(velocity, z).over(Interface) - wallLoad - wallSource +
      DirichletBC(velocity, zero).on(Fixed);

    const VectorFunction fluidForce(
      size_t(2), [&](const Point& x) { return exact.getFluidForce(x.x(), x.y()); });
    const VectorFunction fluidDatum(size_t(2), [&](const Point& x) {
      return Math::SpatialVector<Real>(alpha * wallVelocity(x.x()) - lambda(x.x()));
    });
    TrialFunction u(uh);
    TrialFunction p(ph);
    TestFunction v(uh);
    TestFunction q(ph);
    auto fluidLoad = BoundaryIntegral(fluidDatum, v);
    fluidLoad.over(Interface).setOrder(4);
    auto fluidSource = Integral(fluidForce, v);
    fluidSource.setOrder(6);
    Problem fluid(u, p, v, q);
    fluid = (1 / dt) * Integral(u, v) - (1 / dt) * Integral(uOld, v) +
      Integral(symmetric(u), Jacobian(v)) - Integral(p, Div(v)) + Integral(Div(u), q) +
      alpha * BoundaryIntegral(u, v).over(Interface) - fluidLoad - fluidSource +
      DirichletBC(u, zero).on(Fixed);

    for (size_t step = 1; step <= data.steps; ++step)
    {
      exact = Exact(step * dt);
      coupling.advance(
        [&] {
          wall.assemble();
          Solver::SparseLU(wall).solve();
          w = velocity.getSolution();
          wallVelocity.copy(w, wallEdges);
          return Real(1); // One iteration: no change to compare.
        },
        [] {},
        [&] {
          if (data.updatesTraction)
            lambda.add(alpha, fluidVelocity, wallVelocity);
        },
        [&] {
          fluid.assemble();
          Solver::SparseLU(fluid).solve();
          fluidVelocity.copy(u.getSolution(), fluidEdges);
        });
      uOld = u.getSolution();
      wOld = w;
      dOld.getData() += dt * w.getData();
    }

    const auto getError = [](const auto& field, const auto& solution) {
      H1 space(
        std::integral_constant<size_t, 1>{}, field.getFiniteElementSpace().getMesh());
      TestFunction test(space);
      const RealFunction square([&](const Point& x) {
        return (field.getValue(x) - solution(x.x(), x.y())).squaredNorm();
      });
      auto integral = Integral(square, test);
      integral.setOrder(8);
      LinearForm sum(test);
      sum = integral;
      sum.assemble();
      return std::sqrt(sum.getVector().sum());
    };
    return {getError(uOld, [&](Real x, Real y) { return exact.getVelocity(x, y); }),
      getError(dOld, [&](Real x, Real y) { return exact.getDisplacement(x, y); })};
  }

  // The step is the square of the size of the cells, so the errors are of second order in
  // the size.
  TEST(Copos_CouplingConvergence, ErrorsAreOfFirstOrderInTheStep)
  {
    for (const Scheme scheme : {Scheme::Robin, Scheme::Theta})
    {
      for (const Real scale : {1.0, 10.0})
      {
        const Copos::Coupling::Parameters coupling{
          .scheme = scheme, .scale = scale, .iterations = 1};
        const Errors coarse = run({.cells = 6, .steps = 40, .coupling = coupling});
        const Errors fine = run({.cells = 12, .steps = 160, .coupling = coupling});
        const std::string name = getName(scheme) + ", scale " + std::to_string(scale);
        EXPECT_GT(std::log2(coarse.velocity / fine.velocity), 1.8) << name;
        EXPECT_GT(std::log2(coarse.displacement / fine.displacement), 1.8) << name;
      }
    }
  }

  TEST(Copos_CouplingConvergence, WithoutTheTractionTheErrorStays)
  {
    const Errors coarse = run({.cells = 6, .steps = 40, .updatesTraction = false});
    const Errors fine = run({.cells = 12, .steps = 160, .updatesTraction = false});
    EXPECT_GT(fine.displacement, 0.5 * coarse.displacement);
  }
}

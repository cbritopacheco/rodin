/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Energy of convection through the open boundaries of a box.
 *
 * For any convecting velocity c and any u, integration by parts gives
 *
 *   rho ((c.grad) u, u) + rho/2 ((div c) u, u) = rho/2 int_Gamma (c.n) |u|^2.
 *
 * With the entering part added on the whole boundary, what remains is
 * rho/2 int_Gamma max(c.n, 0) |u|^2, which is never negative. The control puts
 * max(+c.n, 0) on the inlet instead, as the solvers once did: the energy
 * brought in by the entering fluid survives, and the bound must fail.
 */

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/Backflow.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  constexpr Real Density = 1.3;

  /// @brief Degree of (c.n) |u|^2 for affine fields: every rule is exact.
  constexpr size_t ExactOrder = 3;

  /// @brief Rounding of sums of a few thousand terms of size one.
  constexpr Real Rounding = 1e-12;

  using MeshType = Mesh<Context::Local>;
  using VelocityFES = H1<1, Math::SpatialVector<Real>, MeshType>;

  template <class Integrand>
  auto exact(Integrand integral)
  {
    integral.setOrder(ExactOrder);
    return integral;
  }

  struct Box
  {
      static MeshType makeMesh()
      {
        MeshType mesh;
        mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {4, 4, 4});
        mesh.scale(1.0 / 3.0);
        mesh.getConnectivity().compute(2, 3);
        mesh.getConnectivity().compute(3, 2);
        mesh.getConnectivity().compute(2, 1);
        mesh.getConnectivity().compute(1, 2);
        mesh.getConnectivity().compute(1, 0);
        // Fluid enters through x = 0, attribute 1, and leaves elsewhere.
        for (auto it = mesh.getBoundary(); it; ++it)
        {
          Real x = 0;
          for (auto v = it->getVertex(); v; ++v)
            x = std::max(x, v->x());
          mesh.setAttribute({2, it->getIndex()}, x < Rounding ? 1 : 2);
        }
        return mesh;
      }

      MeshType mesh = makeMesh();
      VelocityFES vh{std::integral_constant<size_t, 1>{}, mesh, 3};
      GridFunction<VelocityFES, Math::Vector<Real>> c{vh}, u{vh};

      Box()
      {
        // Affine, so that c.n keeps its sign on each face of the box, with
        // div c = 0.6.
        c = VectorFunction{[](const Point& p) { return 1.0 + 0.2 * p.y(); },
          [](const Point& p) { return 0.3 * p.y() - 0.1; },
          [](const Point& p) { return 0.3 * p.z() + 0.1 * p.x(); }};
        u = VectorFunction{
          [](const Point& p) { return std::sin(2 * p.x() + p.y()) + 1.5; },
          [](const Point& p) { return std::cos(p.y() - 3 * p.z()); },
          [](const Point& p) { return p.x() * p.y() - p.z(); }};
      }

      template <class Form>
      Real power(Form& form)
      {
        form.assemble();
        const auto& x = u.getData();
        return x.dot(form.getOperator() * x);
      }

      /// @brief int g |u|^2 over the faces of the given attributes.
      template <class Weight>
      Real boundary(const Weight& g, const FlatSet<Attribute>& faces = {1, 2})
      {
        TrialFunction w(vh);
        TestFunction v(vh);
        BilinearForm b(w, v);
        auto integral = exact(BoundaryIntegral(g * w, v));
        integral.over(faces);
        b = integral;
        return power(b);
      }

      Real convection()
      {
        TrialFunction w(vh);
        TestFunction v(vh);
        BilinearForm a(w, v);
        a = exact(Integral(Density * Mult(Jacobian(w), c), v)) +
          exact(Integral(0.5 * Density * Div(c) * w, v));
        return power(a);
      }
  };

  TEST(Copos_Backflow, ConvectionLeavesTheBoundaryFlux)
  {
    Box box;
    const BoundaryNormal n(box.mesh);
    const Real flux = 0.5 * Density * box.boundary(Dot(box.c, n));
    EXPECT_NEAR(box.convection(), flux, Rounding * std::abs(flux));
  }

  TEST(Copos_Backflow, EnteringPartBoundsTheEnergy)
  {
    Box box;
    const BoundaryNormal n(box.mesh);
    const Real leaving = 0.5 * Density * box.boundary(Max(Dot(box.c, n), 0.0));
    const Real total = box.convection() +
      0.5 * Density * box.boundary(Copos::Flow::entering(box.c, n));
    EXPECT_GT(leaving, 0);
    EXPECT_NEAR(total, leaving, Rounding * leaving);
  }

  TEST(Copos_Backflow, OppositeSignAtTheInletFails)
  {
    Box box;
    const BoundaryNormal n(box.mesh);
    const auto leavingSpeed = Max(Dot(box.c, n), 0.0);
    const Real leaving = 0.5 * Density * box.boundary(leavingSpeed);
    const Real total = box.convection() +
      0.5 * Density * box.boundary(leavingSpeed, {1}) +
      0.5 * Density * box.boundary(Copos::Flow::entering(box.c, n), {2});
    // The inlet brings in rho/2 int (1 + 0.2 y) |u|^2, of the size of the flux.
    EXPECT_LT(total, 0.8 * leaving);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

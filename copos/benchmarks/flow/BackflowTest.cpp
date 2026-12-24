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
 *
 * The bound holds for every velocity only if the damping is integrated with the
 * order of the flux, 3K. The entering speed declares its own order, so that the
 * solvers get it without writing it. The second control uses 2K, the order of
 * the mass, which the solvers used to take.
 */

#include <iostream>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"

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

  // A Newton step convects with its own velocity. The other half of the
  // convection and the damping need that velocity too. The control takes them
  // from a previous step at rest: fluid that enters fast and slows down then
  // gives energy to the box.
  TEST(Copos_Backflow, NewtonNeedsOneVelocityInTheThreeTerms)
  {
    Box box;
    const BoundaryNormal n(box.mesh);
    box.c = VectorFunction{[](const Point& p) { return 1.0 - 0.5 * p.x(); },
      [](const Point& p) { return 0.25 * p.y(); },
      [](const Point& p) { return 0.25 * p.z(); }};
    box.u = box.c;
    GridFunction rest(box.vh);
    rest = VectorFunction{0.0, 0.0, 0.0};

    const auto getPower = [&](const auto& other) {
      TrialFunction w(box.vh);
      TestFunction v(box.vh);
      BilinearForm a(w, v);
      a = exact(Integral(Density * Mult(Jacobian(w), box.c), v)) +
        exact(Integral(0.5 * Density * Div(other) * w, v));
      return box.power(a) + 0.5 * Density * box.boundary(Copos::Flow::entering(other, n));
    };
    const Real leaving = 0.5 * Density * box.boundary(Max(Dot(box.c, n), 0.0));
    EXPECT_GT(leaving, 0);
    EXPECT_NEAR(getPower(box.c), leaving, Rounding * leaving);
    EXPECT_LT(getPower(rest), -0.5 * leaving);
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

  /**
   * @brief Largest entry of the damping plus the flux over a face where the
   * fluid enters, relative to the largest entry of the flux.
   *
   * It is zero when no velocity, however localized, keeps energy that it brings
   * in through the face. The entering profile vanishes at the edges of the face.
   *
   * @tparam K Degree of the velocities.
   * @param[in] moving Whether the mesh moves, against the entering fluid.
   * @param[in] order Order of the damping; empty for the one it declares.
   * @return The relative defect.
   */
  template <size_t K>
  Real getLargestDefect(bool moving, const Optional<size_t>& order = {})
  {
    const MeshType mesh = Box::makeMesh();
    const H1 vh(std::integral_constant<size_t, K>{}, mesh, 3);
    GridFunction c(vh);
    c = VectorFunction{
      [](const Point& p) { return K == 1 ? p.y() : 4 * p.y() * (1 - p.y()); }, 0.0, 0.0};
    const H1 wh(std::integral_constant<size_t, 1>{}, mesh, 3);
    GridFunction w(wh);
    w = VectorFunction{[](const Point& p) { return -0.5 * p.y(); },
      [](const Point& p) { return 0.3 * p.x(); },
      [](const Point& p) { return 0.2 * p.z(); }};
    const BoundaryNormal n(mesh);
    TrialFunction u(vh);
    TestFunction v(vh);

    const auto getDefect = [&](const auto& transport) {
      BilinearForm flux(u, v);
      auto left = BoundaryIntegral(0.5 * Density * Dot(transport, n) * u, v);
      left.over(1).setOrder(3 * K);
      flux = left;
      flux.assemble();

      // The solvers write the damping in this form.
      BilinearForm damping(u, v);
      auto entering =
        BoundaryIntegral(0.5 * Density * Copos::Flow::entering(transport, n) * Dot(u, v));
      entering.over(1);
      if (order)
        entering.setOrder(*order);
      damping = entering;
      damping.assemble();

      const Math::SparseMatrix<Real> sum = flux.getOperator() + damping.getOperator();
      return Copos::Benchmarks::getLargest(sum.coeffs()) /
        Copos::Benchmarks::getLargest(flux.getOperator().coeffs());
    };
    constexpr Real TimeStep = 0.1;
    return moving ? getDefect(c - Copos::Flow::meshTransport(w, TimeStep)) : getDefect(c);
  }

  TEST(Copos_Backflow, NoModeKeepsEnteringEnergy)
  {
    for (const bool moving : {false, true})
    {
      EXPECT_LT(getLargestDefect<1>(moving), Rounding);
      EXPECT_LT(getLargestDefect<2>(moving), Rounding);
    }
  }

  TEST(Copos_Backflow, QuadratureOfTheMassFails)
  {
    for (const bool moving : {false, true})
    {
      const Real linear = getLargestDefect<1>(moving, 2);
      const Real quadratic = getLargestDefect<2>(moving, 4);
      std::cout << "defect with order 2K: " << linear << " (P1), " << quadratic
                << " (P2)\n";
      EXPECT_GT(linear, 1e-3);
      EXPECT_GT(quadratic, 1e-3);
    }
  }

  // A Newton step convects with its own unknown and damps with it. While no flux
  // changes its sign the damping is quadratic, so that central differences are
  // exact. The control keeps the entering speed fixed, as a lagged one.
  TEST(Copos_Backflow, TangentIsTheDerivativeOfTheDamping)
  {
    constexpr size_t K = 2;
    const MeshType mesh = Box::makeMesh();
    const H1 vh(std::integral_constant<size_t, K>{}, mesh, 3);
    GridFunction velocity(vh);
    velocity = VectorFunction{[](const Point& p) { return 1 + p.y() * p.z(); },
      [](const Point& p) { return 0.2 * p.x() - 1; }, 0.3};
    GridFunction direction(vh);
    direction = VectorFunction{[](const Point& p) { return std::sin(3 * p.x() + p.y()); },
      [](const Point& p) { return std::cos(2 * p.y() * p.z()); },
      [](const Point& p) { return p.x() - p.z(); }};
    const BoundaryNormal n(mesh);
    TrialFunction du(vh);
    TestFunction v(vh);

    constexpr Real Step = 0.01;
    const auto getDamping = [&](Real factor) {
      GridFunction u(vh);
      u = velocity;
      u.getData() += factor * Step * direction.getData();
      LinearForm damping(v);
      damping = BoundaryIntegral(Copos::Flow::entering(u, n) * Dot(u, v));
      damping.assemble();
      return Math::Vector<Real>(damping.getVector());
    };
    const Math::Vector<Real> exact = (getDamping(1) - getDamping(-1)) / (2 * Step);

    const auto getDefect = [&](auto&& integral) {
      integral.setOrder(3 * K);
      BilinearForm tangent(du, v);
      tangent = integral;
      tangent.assemble();
      const Math::Vector<Real> image = tangent.getOperator() * direction.getData();
      return Copos::Benchmarks::getLargest(image - exact) /
        Copos::Benchmarks::getLargest(exact);
    };
    EXPECT_LT(
      getDefect(BoundaryIntegral(Dot(Copos::Flow::enteringTangent(velocity, du, n), v))),
      Rounding);
    EXPECT_GT(
      getDefect(BoundaryIntegral(Copos::Flow::entering(velocity, n) * Dot(du, v))), 0.1);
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

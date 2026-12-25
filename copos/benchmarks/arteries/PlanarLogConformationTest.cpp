/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Newton matrices of the plane and axisymmetric log-conformation forms.
 *
 * With R(psi, u) the residual assembled from the nonlinear functions, and
 * A(psi, u) the matrix assembled from the linearised operators, for any fields
 * psi, u and any directions d
 *
 *   A d = [R(x + eps d) - R(x - eps d)] / (2 eps) + O(eps^2).
 *
 * The terms are N(psi, grad u) of the psi equation, linear in u, and
 * div exp(psi) of the pressure-like stabilisation. The nonlinear functions
 * come from the pointwise kernel, which LogConformationTest proves; here the
 * components, the derivatives of the fields, the known parts and the common
 * quadrature rule of the terms are at stake. The advection and the divergence
 * have no kernel, so they are compared with the values of a linear tensor.
 *
 * The control linearises div exp(psi) with Dexp_psi frozen, as the plane
 * solvers did: its matrix must miss the difference by far.
 */

#include <cmath>
#include <cstdint>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/PlanarLogConformation.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Flow;
using namespace Copos::Flow::Planar;

namespace
{
  using MeshType = Mesh<Context::Local>;
  using ScalarFES = H1<1, Real, MeshType>;
  using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
  using ScalarField = GridFunction<ScalarFES, Math::Vector<Real>>;
  using VectorField = GridFunction<VectorFES, Math::Vector<Real>>;

  /// @brief Step of the central differences, near the cube root of rounding.
  constexpr Real Step = 1e-5;

  /// @brief Step^2 times the size of a third derivative here, below 1e3.
  constexpr Real Tolerance = 1e-7;

  /// @brief Rounding of identities linear in the unknown.
  constexpr Real Rounding = 1e-12;

  /// @brief Relative distance.
  Real distance(const Math::Vector<Real>& a, const Math::Vector<Real>& b)
  {
    return (a - b).norm() / b.norm();
  }

  struct Flow
  {
    static MeshType makeMesh()
    {
      constexpr size_t Nodes = 5;
      MeshType mesh;
      mesh = mesh.UniformGrid(Polytope::Type::Triangle, {Nodes, Nodes});
      mesh.scale(1.0 / (Nodes - 1));
      mesh.getConnectivity().compute(1, 0);
      return mesh;
    }

    static constexpr std::integral_constant<size_t, 1> P1{};

    MeshType mesh = makeMesh();
    ScalarFES th{P1, mesh};
    VectorFES vh{P1, mesh, 2}, sh{P1, mesh, 3};
    VectorField psi{sh}, dPsi{sh}, u{vh}, dU{vh};
    ScalarField t{th}, dT{th};

    // lambda0 != lambda and eps != 0, so that every term is present.
    LogModel model{0.1, 0.03, 0.2, 2.0 * (1.0 - 0.03 / 0.1)};

    /**
     * @brief One counter for all flows: a new one may take the address of
     * the last, whose coefficients are kept.
     */
    static inline LogRevision revision;

    Flow()
    {
      const auto wave = [](Real size, Real a, Real b, Real phase) {
        return [=](const Point& p) {
          return size * std::sin(a * p.x() + b * p.y() + phase);
        };
      };
      // Conformations up to exp(4) and shear rates up to 100/s.
      psi = VectorFunction{
        wave(4.0, 2.0, 1.0, 0.5), wave(1.5, 1.0, -2.0, 0.2), wave(3.0, -1.0, 1.0, 2.0)};
      dPsi = VectorFunction{
        wave(1.0, 3.0, 1.0, 0.0), wave(0.7, -1.0, 2.0, 1.0), wave(0.9, 1.0, 1.0, 2.0)};
      u = VectorFunction{wave(30.0, 1.0, 3.0, 0.0), wave(20.0, 2.0, -1.0, 1.0)};
      dU = VectorFunction{wave(10.0, -2.0, 1.0, 0.3), wave(25.0, 1.0, 1.0, 0.0)};
      t = wave(-2.0, 1.0, 1.0, 0.6);
      dT = wave(1.0, 2.0, -1.0, 0.4);
      ++revision;
    }

    /// @brief The fields moved by eps along the directions.
    void move(Real eps)
    {
      psi.getData() += eps * dPsi.getData();
      t.getData() += eps * dT.getData();
      ++revision;
    }

    /// @brief The vector of a linear form in the test function of `space`.
    template <class Integrand>
    static Math::Vector<Real> vector(const VectorFES& space, const Integrand& integrand)
    {
      TestFunction v(space);
      LinearForm l(v);
      l = integrand(v);
      l.assemble();
      return l.getVector();
    }

    /// @brief The matrix of a bilinear form, applied to `direction`.
    template <class Integrand>
    static Math::Vector<Real> product(
      const VectorField& direction, const VectorFES& tests, const Integrand& integrand)
    {
      TrialFunction w(direction.getFiniteElementSpace());
      TestFunction v(tests);
      BilinearForm a(w, v);
      a = integrand(w, v);
      a.assemble();
      return a.getOperator() * direction.getData();
    }

    /// @brief Central difference of a residual along the directions.
    template <class Residual>
    Math::Vector<Real> difference(const Residual& residual)
    {
      move(Step);
      const Math::Vector<Real> plus = residual();
      move(-2 * Step);
      const Math::Vector<Real> minus = residual();
      move(Step);
      return (plus - minus) / (2 * Step);
    }

    auto plane() const
    {
      return LogConformation(psi, u, model, revision);
    }

    auto axisymmetric() const
    {
      return LogConformation(psi, u, model, revision, &t);
    }
  };

  TEST(Copos_PlanarLogConformation, OperatorsOfALinearTensor)
  {
    Flow flow;
    // The six derivatives of (xx, xy, yy) are powers of two, so that a sum tells
    // which of them it has.
    flow.psi =
      VectorFunction{RealFunction([](const Point& p) { return p.x() + 2 * p.y(); }),
        RealFunction([](const Point& p) { return 4 * p.x() + 8 * p.y(); }),
        RealFunction([](const Point& p) { return 16 * p.x() + 32 * p.y(); })};
    flow.u = VectorFunction{3.0, 5.0};
    const auto cell = *flow.mesh.getCell();
    const Point p(cell, Polytope::Traits(cell.getGeometry()).getCentroid());
    const auto advected = advection(flow.psi, flow.u).getValue(p);
    EXPECT_NEAR(advected(0, 0), 3 * 1 + 5 * 2, Rounding);
    EXPECT_NEAR(advected(0, 1), 3 * 4 + 5 * 8, Rounding);
    EXPECT_NEAR(advected(1, 0), 3 * 4 + 5 * 8, Rounding);
    EXPECT_NEAR(advected(1, 1), 3 * 16 + 5 * 32, Rounding);
    const auto force = divergence(flow.psi).getValue(p);
    EXPECT_NEAR(force(0), 1 + 8, Rounding);
    EXPECT_NEAR(force(1), 4 + 32, Rounding);
  }

  /// @brief Error of dN/dpsi (and dN/dt with a hoop component) in a law.
  template <class Law>
  Real psiEquationError(Flow& flow, const Law& law)
  {
    const auto residual = [&] {
      return Flow::vector(
        flow.sh, [&](const auto& chi) { return Integral(law.N(), tensor(chi)); });
    };
    const Math::Vector<Real> exact = flow.difference(residual);
    const auto dNdt =
      law.tensorAt(LogNewton, [](const PlanarLogPoint& q) { return q.JNT; });
    const Math::Vector<Real> linear = Flow::product(flow.dPsi, flow.sh,
                                        [&](const auto& w, const auto& chi) {
                                          return Integral(law.jacobianN(w), tensor(chi));
                                        }) +
      Flow::vector(
        flow.sh, [&](const auto& chi) { return Integral(dNdt * flow.dT, tensor(chi)); });
    return distance(linear, exact);
  }

  TEST(Copos_PlanarLogConformation, NewtonMatrixOfTheAxisymmetricPsiEquation)
  {
    Flow flow;
    EXPECT_LT(psiEquationError(flow, flow.axisymmetric()), Tolerance);
  }

  TEST(Copos_PlanarLogConformation, NewtonMatrixOfThePlanePsiEquation)
  {
    Flow flow;
    // The plane keeps t = 0, so its derivative must not see dT.
    flow.dT = RealFunction(0.0);
    EXPECT_LT(psiEquationError(flow, flow.plane()), Tolerance);
  }

  TEST(Copos_PlanarLogConformation, VelocityMapIsTheExactDependenceOnTheVelocity)
  {
    Flow flow;
    const auto law = flow.axisymmetric();
    const auto residual = [&] {
      return Flow::vector(
        flow.sh, [&](const auto& chi) { return Integral(law.N(), tensor(chi)); });
    };
    const Math::Vector<Real> before = residual();
    const Math::Vector<Real> map =
      Flow::product(flow.dU, flow.sh, [&](const auto& w, const auto& chi) {
        return Integral(law.velocityMap(w), tensor(chi));
      });
    flow.u.getData() += flow.dU.getData();
    ++Flow::revision;
    EXPECT_LT(distance(map, residual() - before), Rounding);
  }

  TEST(Copos_PlanarLogConformation, DivergenceOfTheExponential)
  {
    Flow flow;
    const auto law = flow.axisymmetric();
    const auto residual = [&] {
      return Flow::vector(flow.sh, [&](const auto& chi) {
        auto integral = Integral(law.divExp(flow.psi), divergence(chi));
        integral.setOrder(LawOrder);
        return integral;
      });
    };
    const Math::Vector<Real> exact = flow.difference(residual);
    const auto derivative = [&](const VectorField& d) {
      return Flow::product(d, flow.sh, [&](const auto& w, const auto& chi) {
        return Integral(law.divExpDerivative(w), divergence(chi));
      });
    };
    EXPECT_LT(distance(derivative(flow.dPsi), exact), Tolerance);

    // At psi itself the linearisation gives the function back.
    const Math::Vector<Real> known = Flow::vector(flow.sh,
      [&](const auto& chi) { return Integral(law.divExpKnown(), divergence(chi)); });
    EXPECT_LT(distance(derivative(flow.psi) - known, residual()), Rounding);

    // The change of Dexp_psi is of the size of the derivative.
    const Math::Vector<Real> frozen =
      Flow::product(flow.dPsi, flow.sh, [&](const auto& w, const auto& chi) {
        return Integral(law.divExp(w), divergence(chi));
      });
    EXPECT_GT(distance(frozen, exact), 0.1);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

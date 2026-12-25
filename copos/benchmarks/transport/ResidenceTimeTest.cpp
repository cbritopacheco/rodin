/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Age of the fluid in a uniform stream.
 *
 * In u = U e_x with a = 0 on x = 0, the steady solution of
 * d_t a + u . grad a = 1 is a = x/U. It is affine, and BDF, Galerkin and SUPG
 * are all consistent with it: started there, the discrete age must stay there
 * to rounding, for any mesh and time step. The upwind term of an outlet must
 * also vanish when the age outside is the age inside.
 *
 * The controls integrate the history with one point, the rule that a form gets
 * from a coefficient that declares no degree. Each step then loses
 * O(h^2) |grad a| to a spurious diffusion, so the error at a fixed time must
 * grow like 1/dt.
 */

#include <algorithm>
#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Transport/ResidenceTime.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Transport;

namespace
{
  constexpr Real Speed = 0.7;

  /// @brief Time of the comparisons, the transit time of the box.
  constexpr Real FinalTime = 1.0 / Speed;

  /// @brief Rounding, after a few dozen linear solves.
  constexpr Real Rounding = 1e-11;

  constexpr Attribute Inlet = 1;
  constexpr Attribute Outlet = 2;
  constexpr Attribute Wall = 3;

  using MeshType = Mesh<Context::Local>;
  using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
  using ScalarFES = H1<1, Real, MeshType>;

  struct Stream
  {
    static constexpr size_t Cells = 8;

    static MeshType makeMesh()
    {
      MeshType mesh;
      mesh = mesh.UniformGrid(Polytope::Type::Triangle, {Cells + 1, Cells + 1});
      mesh.scale(1.0 / Cells);
      mesh.getConnectivity().compute(1, 0);
      mesh.getConnectivity().compute(1, 2);
      for (auto it = mesh.getBoundary(); it; ++it)
      {
        Real lowest = 1, highest = 0;
        for (auto v = it->getVertex(); v; ++v)
        {
          lowest = std::min(lowest, v->x());
          highest = std::max(highest, v->x());
        }
        mesh.setAttribute({1, it->getIndex()},
          highest < Rounding        ? Inlet
            : lowest > 1 - Rounding ? Outlet
                                    : Wall);
      }
      return mesh;
    }

    static constexpr std::integral_constant<size_t, 1> P1{};

    MeshType mesh = makeMesh();
    VectorFES vh{P1, mesh, 2};
    ScalarFES sh{P1, mesh};
    GridFunction<VectorFES, Math::Vector<Real>> u{vh};
    GridFunction<ScalarFES, Math::Vector<Real>> steady{sh}, history{sh};

    explicit Stream(Real speed)
    {
      u = VectorFunction{speed, 0.0};
      steady = [](const Point& p) { return p.x() / Speed; };
      history = steady;
    }

    /// @brief SUPG time of the 3D artery solver.
    auto tau(Real dt) const
    {
      return [this, dt](const Point& p) {
        const auto v = u.getValue(p);
        const Real a = 2 / dt, b = 2 * std::sqrt(Math::dot(v, v)) * Cells;
        return 1 / std::sqrt(a * a + b * b);
      };
    }

    /// @brief Largest nodal error at the final time, from the steady state.
    template <class Form>
    Real error(size_t steps, const Form& form)
    {
      const Real dt = FinalTime / steps;
      history = steady;
      TrialFunction a(sh);
      TestFunction b(sh);
      Problem problem(a, b);
      problem = form(a, b, dt) + DirichletBC(a, Zero()).on(Inlet);
      for (size_t n = 0; n < steps; ++n)
      {
        problem.assemble();
        Solver::SparseLU(problem).solve();
        history = a.getSolution();
      }
      return Copos::Benchmarks::getLargest(history.getData() - steady.getData());
    }
  };

  TEST(Copos_ResidenceTime, KeepsTheSteadyAge)
  {
    Stream stream(Speed);
    const auto form = [&](const auto& a, const auto& b, Real dt) {
      return residenceTime(
        a, b, stream.u, stream.history, [dt] { return dt; }, stream.tau(dt));
    };
    for (const size_t steps : {4, 8, 16, 32})
      EXPECT_LT(stream.error(steps, form), Rounding) << steps << " steps";
  }

  TEST(Copos_ResidenceTime, MassIsExact)
  {
    // The steady age cancels between the two sides whatever their rule is, so the
    // rule is tested on the square of x, whose integral is 1/3.
    Stream stream(Speed);
    TrialFunction a(stream.sh);
    TestFunction b(stream.sh);
    BilinearForm mass(a, b);
    mass =
      withResidenceOrder(Integral(RealFunction([](const Point&) { return 1; }) * a, b));
    mass.assemble();
    const Math::Vector<Real> x = Speed * stream.steady.getData();
    EXPECT_NEAR(x.dot(mass.getOperator() * x), 1.0 / 3, Rounding);
  }

  TEST(Copos_ResidenceTime, OnePointHistoryDiffusesMoreWithSmallerSteps)
  {
    // The forms of the solver without the common order of withResidenceOrder.
    Stream stream(Speed);
    const auto form = [&](const auto& a, const auto& b, Real dt) {
      const auto tau = stream.tau(dt);
      const RealFunction rate([dt](const Point&) { return 1 / dt; });
      const RealFunction weight([tau](const Point& p) { return tau(p); });
      const auto known = [&stream, dt](const Point& p) {
        return 1 + stream.history.getValue(p) / dt;
      };
      const RealFunction source(known);
      const RealFunction weightedSource(
        [tau, known](const Point& p) { return tau(p) * known(p); });
      const auto transport = Dot(stream.u, Grad(a));
      const auto streamwise = Dot(stream.u, Grad(b));
      return Integral(rate * a, b) + Integral(transport, b) - Integral(source, b) +
        Integral(weight * rate * a, streamwise) +
        Integral(weight * transport, streamwise) - Integral(weightedSource, streamwise);
    };
    const Real coarse = stream.error(8, form);
    const Real fine = stream.error(16, form);
    RecordProperty("error of 8 steps", std::to_string(coarse));
    RecordProperty("error of 16 steps", std::to_string(fine));
    EXPECT_GT(coarse, 1e-3);
    EXPECT_GT(fine, 1.4 * coarse);
  }

  /// @brief Largest entry of A a - b for the steady age.
  template <class Form>
  Real residual(Stream& stream, const Form& form)
  {
    TrialFunction a(stream.sh);
    TestFunction b(stream.sh);
    Problem problem(a, b);
    problem = form(a, b);
    problem.assemble();
    const auto& system = problem.getLinearSystem();
    return Copos::Benchmarks::getLargest(
      system.getOperator() * stream.steady.getData() - system.getVector());
  }

  TEST(Copos_ResidenceTime, OutletCarriesItsOwnAgeBack)
  {
    // Reversed, so that the fluid enters through the outlet. The transversal
    // slope of the age makes the two rules differ there.
    Stream stream(-Speed);
    stream.steady = [](const Point& p) { return 1 + p.y(); };
    const BoundaryNormal normal(stream.mesh);
    const auto speed = Copos::Flow::entering(stream.u, normal);
    const Real kept = residual(stream, [&](const auto& a, const auto& b) {
      return withResidenceOrder(BoundaryIntegral(speed * a, b)).over(Outlet) -
        withResidenceOrder(BoundaryIntegral(speed * stream.steady, b)).over(Outlet);
    });
    EXPECT_LT(kept, Rounding);

    // The orders that both integrals take if the coefficient declares none.
    const Real onePoint = residual(stream, [&](const auto& a, const auto& b) {
      auto unknown = BoundaryIntegral(speed * a, b);
      unknown.over(Outlet).setOrder(2);
      auto known = BoundaryIntegral(speed * stream.steady, b);
      known.over(Outlet).setOrder(1);
      return unknown - known;
    });
    EXPECT_GT(onePoint, 1e-4);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

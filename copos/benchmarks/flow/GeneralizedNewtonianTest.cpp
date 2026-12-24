/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Steady flow of a shear-thinning fluid in a plane channel.
 *
 * The step of ExactFlowTest with the viscosity of the previous velocity is
 * repeated until the flow is steady. The exact profile comes from the balance of
 * the shear stress, mu(s) s = G (1/2 - y), solved for the rate s and integrated
 * once. The velocity converges with order two. In the control the scheme uses an
 * exponent one percent larger, and the error stops decreasing.
 */

#include <cmath>
#include <vector>

#include <boost/math/quadrature/gauss.hpp>

#include "ExactFlow.h"

using namespace Copos::Benchmarks;
using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  using Vector = Math::SpatialVector<Real>;
  using Matrix = Math::SpatialMatrix<Real>;

  /// @brief Carreau-Yasuda law with a drop of twenty between its two plateaus.
  struct Carreau
  {
      Real exponent = 0.4;
      Real zero = 1;
      Real infinite = 0.05;
      Real relaxation = 2;
      Real yasuda = 1.5;

      Real operator()(Real squaredShear) const
      {
        const Real x = std::pow(relaxation * relaxation * squaredShear, yasuda / 2);
        return infinite + (zero - infinite) * std::pow(1 + x, (exponent - 1) / yasuda);
      }

      /// @brief The shear rate s with mu(s) s = stress, for a positive stress.
      Real getShearRate(Real stress) const
      {
        // The stress increases with the rate and is at least infinite * s.
        Real low = 0, high = stress / infinite;
        while (true)
        {
          const Real middle = (low + high) / 2;
          if (middle <= low || middle >= high)
            return middle;
          ((*this)(middle * middle) * middle < stress ? low : high) = middle;
        }
      }
  };

  constexpr Real Density = 1.3;
  constexpr Real Gradient = 4;

  /**
   * @brief Fully developed flow under the pressure gradient G.
   *
   * The momentum balance gives the shear stress G (1/2 - y), hence the shear
   * rate s(y). With r = |s(y)| and w the rate at the wall, integration by parts
   * of du = s dy = -r d(mu(r) r) / G gives
   *
   *   G u = w^2 mu(w) - r^2 mu(r) - int_r^w mu(s) s ds.
   */
  ExactFlow<2> makeChannel(const Carreau& law, Real length)
  {
    const Real wall = law.getShearRate(Gradient / 2);
    const auto getRate = [law](Real y) {
      const Real stress = Gradient * (0.5 - y);
      return std::copysign(law.getShearRate(std::abs(stress)), stress);
    };
    return {Density, law,
      [=](const Point& x, Real) {
        const auto stress = [&law](Real s) { return law(s * s) * s; };
        const Real rate = std::abs(getRate(x(1)));
        Vector u(2);
        u(0) = (wall * stress(wall) - rate * stress(rate) -
                 boost::math::quadrature::gauss<Real, 30>::integrate(stress, rate, wall)) /
          Gradient;
        u(1) = 0;
        return u;
      },
      [=](const Point& x, Real) {
        Matrix g(2, 2);
        g(0, 0) = g(1, 0) = g(1, 1) = 0;
        g(0, 1) = getRate(x(1));
        return g;
      },
      [=](const Point& x, Real) { return Gradient * (length - x(0)); }};
  }

  /// @brief Errors of the steady velocity when the scheme uses the given law.
  std::vector<Real> solveChannel(const Carreau& law)
  {
    std::vector<Real> errors;
    for (size_t n : {8, 16, 32, 64})
    {
      const auto exact = makeChannel({}, Real(4) / n);
      FixedMeshFlow<2> flow(exact, makeChannelMesh(n), 5, {.viscosity = law});
      advanceChannel(flow, 40);
      errors.push_back(flow.getVelocityError());
    }
    return errors;
  }

  TEST(Copos_GeneralizedNewtonian, SecondOrderInTheChannel)
  {
    for (Real order : getOrders("velocity", solveChannel({})))
      EXPECT_GT(order, 1.8);
    EXPECT_LT(
      getOrders("velocity, control", solveChannel({.exponent = 0.404})).back(), 0.3);
  }
}

int main(int argc, char** argv)
{
  return runFlowTests(argc, argv);
}

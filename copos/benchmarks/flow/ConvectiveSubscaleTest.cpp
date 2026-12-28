/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file ConvectiveSubscaleTest.cpp
 * @brief The dynamic subscale of a cell in a weighted product.
 *
 * **Recursion.** With the weight @f$r=y@f$ of an axisymmetric form and a linear
 * residual @f$R@f$, the values at the vertices of a triangle give the mean
 * @f[
 *   \bar R=\frac{\sum_i r_i R_i+\sum_i r_i\sum_j R_j}{4\sum_i r_i}.
 * @f]
 * Two steps with the parameter @f$c@f$ have to give @f$u'^1=-c\bar R@f$ and
 * @f$u'^2=c\,(u'^1/\Delta t-\bar R)@f$. The controls are the mean without the
 * radius and a second step without memory.
 *
 * **Schemes of several steps.** With BDF2 the step starts from
 * @f$h_0u'^n+h_1u'^{n-1}@f$ over @f$\Delta t_m@f$, and the values before the start are the
 * first one. The control is the recursion of backward Euler.
 *
 * **Order in a form.** The subscale is constant in a cell, and its load against
 * @f$r\,v@f$ is a polynomial. The control is a callable with the same values: it
 * declares no order, the load takes one point, and its value changes.
 */

#include <array>
#include <cmath>
#include <utility>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/ConvectiveSubscale.h"
#include "Copos/Flow/SubscaleFunction.h"
#include "Copos/Run/BackwardDifferences.h"

#include "../Box.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Copos::Flow::ConvectiveSubscale;
using Copos::Flow::SubscaleFunction;

namespace
{
  constexpr size_t Dimension = 2;

  /// @brief Squares per side of the unit square.
  constexpr size_t Cells = 4;

  constexpr Real TimeStep = 0.1;

  /// @brief Product of the density and the parameter of the subscale.
  constexpr Real Parameter = 0.03;

  constexpr Real RoundOff = 1.0e-13;

  /// @brief Least error of a control, nine orders above the rounding.
  constexpr Real ControlError = 1.0e-4;

  using Vector = std::array<Real, Dimension>;
  using Space = P1<Math::SpatialVector<Real>>;

  /// @brief A linear residual.
  Vector getResidual(const Point& x)
  {
    return {1 + 2 * x.x() - x.y(), 3 * x.y() - x.x()};
  }

  /// @brief Integral of the radius over a triangle, and of the radius times the residual.
  struct Moments
  {
    Real radius = 0;
    Vector residual{};
  };

  /// @brief Moments of a cell from the values at its vertices.
  Moments getMoments(const Polytope& cell)
  {
    Moments sum;
    Vector total{};
    for (auto vertex = cell.getVertex(); vertex; ++vertex)
    {
      const auto& x = vertex->getCoordinates();
      const Vector value{1 + 2 * x(0) - x(1), 3 * x(1) - x(0)};
      sum.radius += x(1);
      for (size_t i = 0; i < Dimension; ++i)
      {
        sum.residual[i] += x(1) * value[i];
        total[i] += value[i];
      }
    }
    const Real area = cell.getMeasure();
    for (size_t i = 0; i < Dimension; ++i)
      sum.residual[i] = area / 12 * (sum.residual[i] + sum.radius * total[i]);
    sum.radius *= area / 3;
    return sum;
  }

  /// @brief Two steps of a subscale from rest, on the unit square.
  struct Evolution
  {
    const Copos::Benchmarks::MeshType mesh = Copos::Benchmarks::makeUnitBox<2>(Cells);
    const Space fes{mesh, Dimension};
    GridFunction<Space, Math::Vector<Real>> residual{fes};
    ConvectiveSubscale weighted{mesh};
    ConvectiveSubscale plain{mesh};

    Evolution()
    {
      residual = VectorFunction{[](const Point& x) { return getResidual(x)[0]; },
        [](const Point& x) { return getResidual(x)[1]; }};
      const auto parameter = [](Index) { return Parameter; };
      for (int step = 0; step < 2; ++step)
      {
        weighted.advance(mesh, F::y, residual, parameter, TimeStep);
        plain.advance(mesh, residual, parameter, TimeStep);
      }
    }

    /**
     * @brief Sum over the cells of the distance of a subscale to the exact second
     * step.
     *
     * It is a sum because std::max can lose a value that is not a number.
     *
     * @param[in] subscale Subscale after two steps.
     * @param[in] memory Part of the first step that the second one receives.
     */
    Real getError(const ConvectiveSubscale& subscale, Real memory) const
    {
      Real error = 0;
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        const Moments moments = getMoments(*cell);
        for (size_t i = 0; i < Dimension; ++i)
        {
          const Real mean = moments.residual[i] / moments.radius;
          const Real first = -Parameter * mean;
          const Real second = Parameter * (memory * first / TimeStep - mean);
          error += std::abs(subscale[cell->getIndex()][i] - second);
        }
      }
      return error;
    }
  };

  TEST(ConvectiveSubscale, WeightedRecursion)
  {
    const Evolution flow;
    EXPECT_LT(flow.getError(flow.weighted, 1), RoundOff);
    EXPECT_GT(flow.getError(flow.plain, 1), ControlError);
    EXPECT_GT(flow.getError(flow.weighted, 0), ControlError);
  }

  TEST(ConvectiveSubscale, SecondOrderRecursion)
  {
    constexpr int Steps = 5;
    // The weights are those of a uniform step: 4/3, -1/3 and a mass step of 2/3.
    constexpr Real Mass = TimeStep * 2 / 3;
    const Evolution flow;
    ConvectiveSubscale subscale(flow.mesh);
    Copos::Run::BackwardDifferences scheme(2);
    for (int step = 0; step < Steps; ++step)
    {
      scheme.setStep(TimeStep);
      subscale.beginStep(scheme.getHistory());
      // A step that begins again forgets nothing.
      subscale.beginStep(scheme.getHistory());
      subscale.advance(
        flow.mesh, F::y, flow.residual, [](Index) { return Parameter; },
        scheme.getMassStep());
      scheme.advance();
    }
    // Each subscale is a number times the mean of the residual. The first step is that
    // of backward Euler.
    Real last = 0, value = -Parameter, euler = -Parameter;
    for (int step = 1; step < Steps; ++step)
    {
      const Real next = Parameter * ((4 * value - last) / 3 / Mass - 1);
      last = std::exchange(value, next);
      euler = Parameter * (euler / TimeStep - 1);
    }
    Real error = 0, control = 0;
    for (auto cell = flow.mesh.getCell(); cell; ++cell)
    {
      const Moments moments = getMoments(*cell);
      for (size_t i = 0; i < Dimension; ++i)
      {
        const Real mean = moments.residual[i] / moments.radius;
        error += std::abs(subscale[cell->getIndex()][i] - value * mean);
        control += std::abs(subscale[cell->getIndex()][i] - euler * mean);
      }
    }
    EXPECT_LT(error, RoundOff);
    EXPECT_GT(control, ControlError);
  }

  TEST(ConvectiveSubscale, OrderInAForm)
  {
    const Evolution flow;
    const ConvectiveSubscale& subscale = flow.weighted;
    // The load against the residual itself, which is a function of the space.
    Real expected = 0;
    for (auto cell = flow.mesh.getCell(); cell; ++cell)
    {
      const Moments moments = getMoments(*cell);
      for (size_t i = 0; i < Dimension; ++i)
        expected += subscale[cell->getIndex()][i] * moments.residual[i];
    }
    const auto getDefect = [&](const auto& function) {
      TestFunction v(flow.fes);
      LinearForm load(v);
      load = Integral(F::y * function, v);
      load.assemble();
      return std::abs(load.getVector().dot(flow.residual.getData()) / expected - 1);
    };
    EXPECT_LT(getDefect(SubscaleFunction(subscale, Dimension)), RoundOff);

    const VectorFunction callable(Dimension, [&](const Point& p) {
      const auto& value = subscale[p.getPolytope().getIndex()];
      return Math::SpatialVector<Real>{{value[0], value[1]}};
    });
    EXPECT_GT(getDefect(callable), ControlError);
  }
}

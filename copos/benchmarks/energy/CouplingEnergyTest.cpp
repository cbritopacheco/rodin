/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Energy of the partitioned fluid-structure coupling over many steps.
 *
 * A channel of fluid lies under an elastic wall of the same density. The wall
 * starts deformed and is released; nothing else gives energy, so the total can
 * only decrease. A light wall is where a partitioned scheme fails: the fluid
 * acts on it as an added mass larger than its own.
 *
 * The step is the explicit coupling of the coronary solvers, on a fixed domain
 * and with a linear wall (see Copos/Coupling/ExplicitCoupling.h):
 *
 *   wall:   sigma_s n_s + alpha d'^{n+1} = alpha u^n + lambda^n,
 *   fluid:  sigma_f n_f + alpha u^{n+1}  = alpha d'^{n+1} - lambda*,
 *   lambda^{n+1} = lambda* + alpha (u^{n+1} - d'^{n+1}),
 *
 * with d'^{n+1} = (d^{n+1} - d^n) / dt. For a wall integrated by the midpoint
 * rule, the sum of the three balances gives, for every alpha and dt,
 *
 *   E = rho_f/2 |u|^2 + rho_s/2 |d'|^2 + a(d, d)/2 + E_wall,
 *
 * - Robin, lambda* = lambda^n: E_wall = dt/(2 alpha) |lambda|^2 + alpha dt/2 |u|^2,
 *   E^{n+1} - E^n = -dt (viscous + alpha/2 |d'^{n+1} - u^n|^2) <= 0;
 * - Theta, lambda* = lambda^n + alpha (u^n - d'^{n+1}), the traction of the wall:
 *   E_wall = dt/(4 alpha) |alpha u + lambda|^2, E^{n+1} - E^n = -dt viscous <= 0.
 *
 * The solvers integrate the wall with Newmark, whose balance is not that sum,
 * so for them the same energy is measured and required to stay below the initial
 * one. The parameters are those that each coupling needs.
 *
 * Controls: Theta blows up with the Newmark scheme that keeps the energy of the
 * wall, interface loads integrated with fewer points than the matrices give
 * energy, and the explicit Dirichlet-Neumann exchange blows up.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Newmark.h"
#include "Copos/Coupling/ExplicitCoupling.h"

#include "../Maximum.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief Number of cells along the channel.
  constexpr size_t Columns = 24;

  /// @brief Number of cells across the fluid and across the wall.
  constexpr size_t FluidRows = 6;
  constexpr size_t WallRows = 2;

  constexpr Real Length = 4;
  constexpr Real WallThickness = 0.1;

  constexpr Real FluidDensity = 1;
  constexpr Real WallDensity = 1;
  constexpr Real Viscosity = 1e-3;
  constexpr Real LameLambda = 400;
  constexpr Real LameMu = 200;

  /// @brief Coefficient of the pressure stabilization of the P1/P1 pair.
  constexpr Real PressureStabilization = 0.05;

  /// @brief Attributes of the boundaries of both meshes.
  enum Boundary : Attribute
  {
    Interface = 1,
    Ends = 2,
    Outer = 3
  };

  enum class Coupling
  {
    Robin,
    Theta,
    DirichletNeumann
  };

  constexpr std::array RobinCouplings{Coupling::Robin, Coupling::Theta};

  /// @brief Returns the parameter gamma that the solvers take with a coupling.
  constexpr Real getNewmarkGamma(Coupling coupling)
  {
    using namespace Copos::Coupling;
    return getSmallestNewmarkGamma(
      coupling == ::Coupling::Theta ? Scheme::Theta : Scheme::Robin);
  }

  enum class WallScheme
  {
    Midpoint,
    Newmark
  };

  struct Case
  {
    Real timeStep = 0.05;
    size_t steps = 200;

    /// @brief Multiplier of alpha = sqrt(rho_s (lambda + 2 mu)).
    Real robinScale = 1;

    Coupling coupling = Coupling::Robin;
    WallScheme scheme = WallScheme::Newmark;

    /// @brief Parameter gamma of Newmark. It also gives the other one.
    Real newmarkGamma = 0.5;

    /// @brief Gives the fluid the Newmark velocity instead of (d - d_old)/dt.
    bool newmarkVelocity = false;

    /// @brief Quadrature order of the interface loads. The matrices use two.
    size_t loadOrder = 2;
  };

  /// @brief Nodal values of a vector field along the interface.
  class Trace
  {
    public:
      Trace()
        : m_values(Columns + 1, {0, 0})
      {}

      /// @brief Gets the value of a node, counted along the channel.
      std::array<Real, 2>& operator[](size_t node)
      {
        return m_values[node];
      }

      /// @brief Gets the value of a node, counted along the channel.
      const std::array<Real, 2>& operator[](size_t node) const
      {
        return m_values[node];
      }

      /// @brief Evaluates the piecewise linear field at an abscissa.
      Math::SpatialVector<Real> operator()(Real x) const
      {
        const Real s = std::clamp(x / Length, Real(0), Real(1)) * Columns;
        const size_t i = std::min(static_cast<size_t>(s), Columns - 1);
        Math::SpatialVector<Real> value(2);
        for (int c = 0; c < 2; ++c)
          value(c) = (1 - (s - i)) * m_values[i][c] + (s - i) * m_values[i + 1][c];
        return value;
      }

      /// @brief Integrates the square of the field along the channel.
      Real getSquaredNorm() const
      {
        Real sum = 0;
        for (size_t i = 0; i < Columns; ++i)
        {
          for (int c = 0; c < 2; ++c)
          {
            const Real a = m_values[i][c], b = m_values[i + 1][c];
            sum += (a * a + a * b + b * b) / 3;
          }
        }
        return sum * Length / Columns;
      }

    private:
      std::vector<std::array<Real, 2>> m_values;
  };

  /// @brief Builds the rectangle (0, Length) x (bottom, bottom + height).
  Mesh<Context::Local> getRectangle(size_t rows, Real bottom, Real height, Real interface)
  {
    Mesh mesh = Mesh().UniformGrid(Polytope::Type::Triangle, {Columns + 1, rows + 1});
    for (Index vertex = 0; vertex < mesh.getVertexCount(); ++vertex)
    {
      Math::SpatialPoint x = mesh.getVertexCoordinates(vertex);
      x(0) *= Length / Columns;
      x(1) = bottom + x(1) * height / rows;
      mesh.setVertexCoordinates(vertex, x);
    }
    mesh.flush();
    mesh.getConnectivity().compute(1, 2);
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      Real low = 1e9, high = -1e9;
      for (auto v = it->getVertex(); v; ++v)
      {
        low = std::min(low, v->y());
        high = std::max(high, v->y());
      }
      const Attribute side = high - low > 1e-9 ? Ends
        : std::abs(low - interface) < 1e-9     ? Interface
                                               : Outer;
      mesh.setAttribute({1, it->getIndex()}, side);
    }
    return mesh;
  }

  /// @brief Runs the coupled step and returns the energy of every step.
  std::vector<Real> run(const Case& data)
  {
    const Real dt = data.timeStep;
    const Real alpha =
      data.robinScale * std::sqrt(WallDensity * (LameLambda + 2 * LameMu));
    const bool robin = data.coupling != Coupling::DirichletNeumann;
    const bool theta = data.coupling == Coupling::Theta;
    const bool midpoint = data.scheme == WallScheme::Midpoint;
    const auto [beta, gamma] = Copos::Coronary::getNewmarkParameters(data.newmarkGamma);

    const auto fluidMesh = getRectangle(FluidRows, 0, 1, 1);
    const auto wallMesh = getRectangle(WallRows, 1, WallThickness, 1);
    H1 uh(std::integral_constant<size_t, 1>{}, fluidMesh, 2);
    H1 ph(std::integral_constant<size_t, 1>{}, fluidMesh);
    H1 dh(std::integral_constant<size_t, 1>{}, wallMesh, 2);

    // Nodes of the interface in each mesh, in the order of the channel.
    const auto getNodes = [](const auto& mesh) {
      std::vector<Index> nodes(Columns + 1);
      for (Index vertex = 0; vertex < mesh.getVertexCount(); ++vertex)
      {
        const auto x = mesh.getVertexCoordinates(vertex);
        if (std::abs(x(1) - 1) < 1e-9)
          nodes[static_cast<size_t>(std::lround(x(0) * Columns / Length))] = vertex;
      }
      return nodes;
    };
    const auto fluidNodes = getNodes(fluidMesh), wallNodes = getNodes(wallMesh);
    const auto getTrace = [](const auto& field, const std::vector<Index>& nodes) {
      const auto& fes = field.getFiniteElementSpace();
      Trace trace;
      for (size_t i = 0; i < nodes.size(); ++i)
      {
        for (int c = 0; c < 2; ++c)
          trace[i][c] = field.getData()(fes.getGlobalIndex({0, nodes[i]}, c));
      }
      return trace;
    };

    Trace lambda, fluidVelocity, wallVelocity, robinData, load;
    GridFunction uOld(uh), d(dh), dOld(dh), v(dh), a(dh), predictor(dh);
    uOld = VectorFunction{0.0, 0.0};
    v = VectorFunction{0.0, 0.0};
    a = VectorFunction{0.0, 0.0};
    dOld = VectorFunction(size_t(2), [](const Point& x) {
      const Real pi = std::numbers::pi;
      Math::SpatialVector<Real> value(2);
      value(0) = 0;
      value(1) = 0.02 * std::pow(std::sin(pi * x.x() / Length), 2) *
        (1 + std::sin(5 * pi * x.x() / Length));
      return value;
    });

    // The wall solves for d^{n+1}: mass (d - predictor) + stiffness = load. The
    // midpoint rule takes the stiffness of the mean displacement.
    const Real mass =
      midpoint ? 2 * WallDensity / (dt * dt) : WallDensity / (beta * dt * dt);
    const Real implicitPart = midpoint ? 0.5 : 1.0;
    const bool newmarkVelocity = data.newmarkVelocity && !midpoint;
    const Real velocityFactor = newmarkVelocity ? gamma / (beta * dt) : 1 / dt;
    const VectorFunction robinWall(
      size_t(2), [&](const Point& x) { return robinData(x.x()); });
    TrialFunction dTrial(dh);
    TestFunction dTest(dh);
    auto wallLoad = BoundaryIntegral(robinWall, dTest);
    wallLoad.over(Interface).setOrder(data.loadOrder);
    Problem wall(dTrial, dTest);
    wall = mass * Integral(dTrial, dTest) - mass * Integral(predictor, dTest) +
      implicitPart * LinearElasticityIntegral(dTrial, dTest)(LameLambda, LameMu) +
      (1 - implicitPart) * LameLambda * Integral(Div(dOld), Div(dTest)) +
      (1 - implicitPart) * LameMu *
        Integral(Jacobian(dOld) + Transpose(Jacobian(dOld)), Jacobian(dTest)) +
      (robin ? alpha * velocityFactor : 0) *
        BoundaryIntegral(dTrial, dTest).over(Interface) -
      wallLoad + DirichletBC(dTrial, VectorFunction{0.0, 0.0}).on(Ends);

    const VectorFunction robinFluid(
      size_t(2), [&](const Point& x) { return load(x.x()); });
    const VectorFunction wallMotion(
      size_t(2), [&](const Point& x) { return wallVelocity(x.x()); });
    TrialFunction u(uh);
    TrialFunction p(ph);
    TestFunction w(uh);
    TestFunction q(ph);
    const Real h = Length / Columns;
    const Real tau =
      PressureStabilization * h * h / (Viscosity + h * h * FluidDensity / dt);
    const auto symmetric = [](const auto& field) {
      return Jacobian(field) + Transpose(Jacobian(field));
    };
    const auto fluidForm = [&] {
      return (FluidDensity / dt) * Integral(u, w) -
        (FluidDensity / dt) * Integral(uOld, w) +
        Viscosity * Integral(symmetric(u), Jacobian(w)) - Integral(p, Div(w)) +
        Integral(Div(u), q) + tau * Integral(Grad(p), Grad(q)) +
        DirichletBC(u, VectorFunction{0.0, 0.0}).on(Outer);
    };
    auto fluidLoad = BoundaryIntegral(robinFluid, w);
    fluidLoad.over(Interface).setOrder(data.loadOrder);
    Problem fluid(u, p, w, q);
    if (robin)
    {
      fluid = fluidForm() + alpha * BoundaryIntegral(u, w).over(Interface) - fluidLoad;
    }
    else
      fluid = fluidForm() + DirichletBC(u, wallMotion).on(Interface);

    // Traction on the wall of the Dirichlet-Neumann exchange.
    const auto pressure = [&](size_t node) {
      return p.getSolution().getData()(ph.getGlobalIndex({0, fluidNodes[node]}, 0));
    };

    const auto getEnergy = [&](const auto& displacement, const auto& velocity,
                             const auto& flow) {
      TestFunction test(ph);
      H1 scalar(std::integral_constant<size_t, 1>{}, wallMesh);
      TestFunction wallTest(scalar);
      LinearForm fluidPart(test), wallPart(wallTest);
      fluidPart = Integral(0.5 * FluidDensity * Dot(flow, flow), test);
      wallPart = Integral(0.5 * WallDensity * Dot(velocity, velocity) +
          0.5 * LameLambda * Div(displacement) * Div(displacement) +
          0.5 * LameMu *
            Dot(Jacobian(displacement) + Transpose(Jacobian(displacement)),
              Jacobian(displacement)),
        wallTest);
      fluidPart.assemble();
      wallPart.assemble();
      Real energy = fluidPart.getVector().sum() + wallPart.getVector().sum();
      if (theta)
      {
        Trace datum;
        for (size_t i = 0; i <= Columns; ++i)
        {
          for (int c = 0; c < 2; ++c)
            datum[i][c] = alpha * fluidVelocity[i][c] + lambda[i][c];
        }
        energy += dt / (4 * alpha) * datum.getSquaredNorm();
      }
      else if (robin)
      {
        energy += 0.5 * dt / alpha * lambda.getSquaredNorm() +
          0.5 * dt * alpha * fluidVelocity.getSquaredNorm();
      }
      return energy;
    };

    std::vector<Real> energy{getEnergy(dOld, v, uOld)};
    for (size_t step = 1; step <= data.steps; ++step)
    {
      if (midpoint)
        predictor.getData() = dOld.getData() + dt * v.getData();
      else
      {
        predictor.getData() =
          dOld.getData() + dt * v.getData() + dt * dt * (0.5 - beta) * a.getData();
      }
      const auto old = getTrace(dOld, wallNodes), next = getTrace(predictor, wallNodes);
      const auto speed = getTrace(v, wallNodes), rate = getTrace(a, wallNodes);
      for (size_t i = 0; i <= Columns; ++i)
      {
        for (int c = 0; c < 2; ++c)
        {
          const Real known = newmarkVelocity
            ? speed[i][c] + dt * (1 - gamma) * rate[i][c] - velocityFactor * next[i][c]
            : -velocityFactor * old[i][c];
          robinData[i][c] =
            lambda[i][c] + (robin ? alpha * (fluidVelocity[i][c] - known) : 0);
        }
      }
      wall.assemble();
      Solver::SparseLU(wall).solve();
      d = dTrial.getSolution();

      GridFunction newVelocity(dh), newAcceleration(dh);
      if (midpoint)
      {
        newVelocity.getData() = (2 / dt) * (d.getData() - dOld.getData()) - v.getData();
        newAcceleration.getData() = a.getData();
      }
      else
      {
        newAcceleration.getData() =
          (d.getData() - predictor.getData()) / (beta * dt * dt);
        newVelocity.getData() = v.getData() +
          dt * ((1 - gamma) * a.getData() + gamma * newAcceleration.getData());
      }
      const auto moved = getTrace(d, wallNodes);
      const auto reached = getTrace(newVelocity, wallNodes);
      for (size_t i = 0; i <= Columns; ++i)
      {
        for (int c = 0; c < 2; ++c)
        {
          wallVelocity[i][c] =
            newmarkVelocity ? reached[i][c] : (moved[i][c] - old[i][c]) / dt;
          if (theta)
            lambda[i][c] += alpha * (fluidVelocity[i][c] - wallVelocity[i][c]);
          load[i][c] = alpha * wallVelocity[i][c] - lambda[i][c];
        }
      }
      fluid.assemble();
      Solver::SparseLU(fluid).solve();
      uOld = u.getSolution();
      fluidVelocity = getTrace(uOld, fluidNodes);
      for (size_t i = 0; i <= Columns; ++i)
      {
        if (robin)
        {
          for (int c = 0; c < 2; ++c)
            lambda[i][c] += alpha * (fluidVelocity[i][c] - wallVelocity[i][c]);
        }
        else
          lambda[i] = {0, pressure(i)};
      }
      dOld = d;
      v = newVelocity;
      a = newAcceleration;
      energy.push_back(getEnergy(dOld, v, uOld));
      if (!(energy.back() < 1e12 * energy.front()))
        break;
    }
    return energy;
  }

  /// @brief Largest energy, relative to the initial one.
  Real getPeak(const std::vector<Real>& energy)
  {
    Real peak = 0;
    for (const Real value : energy)
      peak = Copos::Benchmarks::Maximum{}(peak, value / energy.front());
    return peak;
  }

  /// @brief Largest increase in one step, relative to the initial energy.
  Real getLargestGrowth(const std::vector<Real>& energy)
  {
    Real growth = -INFINITY;
    for (size_t i = 1; i < energy.size(); ++i)
    {
      growth = Copos::Benchmarks::Maximum{}(
        growth, (energy[i] - energy[i - 1]) / energy.front());
    }
    return growth;
  }

  constexpr std::array TimeSteps{0.2, 0.05, 0.01};
  constexpr std::array RobinScales{0.1, 1.0, 10.0};

  TEST(Copos_CouplingEnergy, MidpointWallLosesEnergyAtEveryStep)
  {
    for (const Coupling coupling : RobinCouplings)
    {
      for (const Real dt : TimeSteps)
      {
        for (const Real scale : RobinScales)
        {
          const auto energy = run({.timeStep = dt,
            .robinScale = scale,
            .coupling = coupling,
            .scheme = WallScheme::Midpoint});
          EXPECT_LT(getLargestGrowth(energy), 0) << "dt " << dt << ", scale " << scale;
        }
      }
    }
  }

  // The Newmark balance is not the sum of the others: single steps gain up to
  // five percent of the initial energy, which is never exceeded.
  TEST(Copos_CouplingEnergy, NewmarkWallNeverExceedsTheInitialEnergy)
  {
    for (const Coupling coupling : RobinCouplings)
    {
      for (const Real dt : TimeSteps)
      {
        for (const Real scale : RobinScales)
        {
          for (const bool newmarkVelocity : {false, true})
          {
            const auto energy = run({.timeStep = dt,
              .robinScale = scale,
              .coupling = coupling,
              .newmarkGamma = getNewmarkGamma(coupling),
              .newmarkVelocity = newmarkVelocity});
            EXPECT_LE(getPeak(energy), 1) << "dt " << dt << ", scale " << scale;
            EXPECT_LT(energy.back(), 0.2 * energy.front())
              << "dt " << dt << ", scale " << scale;
          }
        }
      }
    }
  }

  TEST(Copos_CouplingEnergy, ThetaBlowsUpWithoutDampingInTheWall)
  {
    EXPECT_GT(getPeak(run({.timeStep = 0.01, .coupling = Coupling::Theta})), 1e6);
  }

  // The lagged data are callables without a declared degree. Integrated with one
  // point against matrices that use two, they no longer cancel and give energy.
  TEST(Copos_CouplingEnergy, LoadsOfLowerOrderGiveEnergy)
  {
    for (const Coupling coupling : RobinCouplings)
    {
      for (const auto scheme : {WallScheme::Midpoint, WallScheme::Newmark})
      {
        const auto energy = run({.timeStep = 0.01,
          .robinScale = 10,
          .coupling = coupling,
          .scheme = scheme,
          .newmarkGamma = getNewmarkGamma(coupling),
          .loadOrder = 1});
        EXPECT_GT(getPeak(energy), 1.5);
      }
    }
  }

  // Without this a run that fails at one step would look stable.
  TEST(Copos_CouplingEnergy, RunThatIsNotANumberFails)
  {
    constexpr Real Undefined = std::numeric_limits<Real>::quiet_NaN();
    for (const auto& energy : {std::vector<Real>{1, Undefined},
           std::vector<Real>{Undefined, 1, 0.5}, std::vector<Real>{1, Undefined, 0.5}})
    {
      EXPECT_FALSE(getLargestGrowth(energy) < 0);
      EXPECT_FALSE(getPeak(energy) <= 1);
    }
  }

  TEST(Copos_CouplingEnergy, ExplicitDirichletNeumannBlowsUp)
  {
    for (const Real dt : TimeSteps)
      EXPECT_GT(
        getPeak(run({.timeStep = dt, .coupling = Coupling::DirichletNeumann})), 1e6);
  }
}

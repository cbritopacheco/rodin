/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Energy of the stabilized flow solvers over many steps.
 *
 * Without forces a fluid only loses energy. The stabilized step has its own
 * version of that law. Test the step with (u, p) = (u^{n+1}, p^{n+1}), multiply
 * the subscale equation by the subscale, and add:
 *
 *   E^{n+1} - E^n = -dt (viscous + subscale + boundary) - increments + dt L,
 *
 *   E = rho/2 |u|^2 + rho/2 |s|^2 + dt/2 |X_c|^2 + dt/2 |X_p|^2,
 *
 * with s the convective subscale and X_c = sqrt(tau_c) div u, X_p =
 * sqrt(tau_p) grad p, whose lagged projections telescope if each one is taken
 * with the parameters of its own step. The remainder L has no sign: it is the
 * work rho (xi^n, s^{n+1}) of the lagged projection of the convection, zero if
 * s were orthogonal to the finite element space, and the change of the mesh.
 * Whether the energy blows up is therefore a question for the computation, and
 * these cases ask it where it is hardest: viscosity almost absent, Courant
 * numbers above one, hundreds of steps.
 *
 * - Closed box, on a fixed and on a moving mesh: E never grows.
 * - Open box under a pressure that reverses: the kinetic energy never exceeds
 *   what the pressure has given.
 *
 * Each has a control with a term removed or reversed that must blow up or
 * break the bound; a benchmark that no wrong scheme can fail proves nothing.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/SplitSubscales.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples;

namespace
{
  constexpr Real Density = 1.0;

  /// @brief Number of elements per side of the unit square.
  constexpr size_t Divisions = 12;

  /// @brief Penalty that fixes the constant of the pressure in the closed box.
  constexpr Real PressurePenalty = 1e-9;

  using MeshType = Mesh<Context::Local>;

  enum Boundary : Attribute
  {
    Wall = 1,
    Left = 2,
    Right = 3
  };

  struct Case
  {
    Real viscosity = 1e-6;
    Real timeStep = 0.1;
    size_t steps = 200;

    /// @brief Multiplier of the three stabilization terms.
    Real stabilization = 1;

    /// @brief Multiplier of the convective subscale alone.
    Real convection = 1;

    /// @brief Removes the skew-symmetric term when zero.
    Real temam = 1;

    /// @brief Largest displacement of the interior mesh nodes.
    Real meshAmplitude = 0;

    /// @brief Opens the left and right sides under this pressure amplitude.
    Real pressure = 0;

    /// @brief Damps the leaving flux at the left side, not the entering one.
    bool reversedInlet = false;

    /// @brief Projects with the parameters of the next step, not of this one.
    bool updateBeforeProjecting = false;
  };

  struct History
  {
    /// @brief Total energy of each step, the initial one first.
    std::vector<Real> total;

    /// @brief Kinetic energy of the resolved velocity.
    std::vector<Real> kinetic;

    /// @brief Accumulated work of the boundary pressure.
    std::vector<Real> work;

    /// @brief Smallest cell measure met, relative to the first mesh.
    Real smallestCell = 1;

    /// @brief Largest relative increase of the total energy in one step.
    Real getLargestGrowth() const
    {
      Real growth = -1;
      for (size_t i = 1; i < total.size(); ++i)
      {
        growth = Copos::Benchmarks::Maximum{}(
          growth, (total[i] - total[i - 1]) / total.front());
      }
      return growth;
    }

    /// @brief Largest kinetic energy.
    Real getPeak() const
    {
      Real peak = 0;
      for (const Real value : kinetic)
        peak = Copos::Benchmarks::Maximum{}(peak, value);
      return peak;
    }

    /// @brief Largest excess of the kinetic energy over the work received.
    Real getLargestExcess() const
    {
      Real excess = 0;
      for (size_t i = 0; i < kinetic.size(); ++i)
        excess = Copos::Benchmarks::Maximum{}(excess, kinetic[i] - work[i]);
      return excess;
    }
  };

  template <class Field>
  Real integrateSquare(const MeshType& mesh, const Field& value)
  {
    Real sum = 0;
    for (auto it = mesh.getCell(); it; ++it)
    {
      const auto& qf = QF::QuadratureFormula::get(4, it->getGeometry());
      const auto& quadrature = it->getQuadrature(qf);
      for (size_t q = 0; q < quadrature.getSize(); ++q)
      {
        const IntegrationPoint ip(quadrature, q);
        sum += qf.getWeight(q) * quadrature.getPoint(q).getDistortion() * value(ip);
      }
    }
    return sum;
  }

  /// @brief Runs the stabilized step of degree K / P1 on the unit square.
  template <size_t K>
  History run(const Case& data)
  {
    using VelocityFES = H1<K, Math::SpatialVector<Real>, MeshType>;
    using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using ScalarFES = H1<1, Real, MeshType>;
    using Velocity = PETSc::Variational::GridFunction<VelocityFES>;
    using Pressure = PETSc::Variational::GridFunction<ScalarFES>;
    using MeshVelocity = PETSc::Variational::GridFunction<VectorFES>;

    const Real dt = data.timeStep;
    const bool open = data.pressure != 0;

    MeshType mesh;
    mesh = mesh.UniformGrid(Polytope::Type::Triangle, {Divisions + 1, Divisions + 1});
    mesh.scale(1.0 / Divisions);
    for (size_t d = 0; d <= 2; ++d)
    {
      for (size_t dp = 0; dp <= 2; ++dp)
        mesh.getConnectivity().compute(d, dp);
    }
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      Real low = 1, high = 0;
      for (auto v = it->getVertex(); v; ++v)
      {
        low = std::min(low, v->x());
        high = std::max(high, v->x());
      }
      const Attribute side = high < 1e-12 ? Left : low > 1 - 1e-12 ? Right : Wall;
      mesh.setAttribute({1, it->getIndex()}, side);
    }

    std::vector<Math::SpatialPoint> reference;
    for (Index vertex = 0; vertex < mesh.getVertexCount(); ++vertex)
      reference.push_back(mesh.getVertexCoordinates(vertex));

    VelocityFES uh(std::integral_constant<size_t, K>{}, mesh, 2);
    VectorFES wh(std::integral_constant<size_t, 1>{}, mesh, 2);
    ScalarFES ph(std::integral_constant<size_t, 1>{}, mesh);
    Velocity uOld(uh);
    Pressure pOld(ph);
    MeshVelocity w(wh);
    pOld = 0.0;
    w = VectorFunction{0.0, 0.0};
    if (open)
      uOld = VectorFunction{0.0, 0.0};
    else
    {
      // A vortex with fine structure that the mesh does not resolve, so the
      // discrete velocity is far from solenoidal.
      uOld = VectorFunction(size_t(2), [](const Point& x) {
        const Real pi = std::numbers::pi;
        const Real a = std::sin(pi * x.x()), b = std::sin(pi * x.y());
        Math::SpatialVector<Real> value(2);
        value(0) = 2 * a * a * b * std::cos(pi * x.y()) + a * b * std::sin(17 * x.y());
        value(1) = -2 * b * b * a * std::cos(pi * x.x()) + a * b * std::cos(13 * x.x());
        return value;
      });
    }

    Heart::SplitSubscalesParameters parameters;
    parameters.density = Density;
    parameters.timeStep = dt;
    parameters.convectionScale = data.convection * data.stabilization;
    parameters.divergenceScale = data.stabilization;
    parameters.pressureScale = K == 1 ? 1 : 0;
    parameters.viscosity = [mu = data.viscosity](Real) { return mu; };
    Heart::SplitSubscales<Velocity, Pressure, MeshVelocity> subscales(parameters, ph, wh);
    const Heart::OseenStep step(uOld, w, subscales);

    const RealFunction sqrtTauP([&](const Point& x) {
      return subscales.getSqrtPressureParameter(x.getPolytope().getIndex());
    });
    const BoundaryNormal n(mesh);
    Real pressure = 0;
    const RealFunction applied([&](const Point&) { return pressure; });
    const auto reversed = Max(Dot(uOld, n), 0.0);
    const auto entering = Copos::Flow::entering(uOld, n);

    PETSc::Variational::TrialFunction u(uh), p(ph);
    PETSc::Variational::TestFunction v(uh), q(ph);
    auto missing = Integral(0.5 * Density * (data.temam - 1) * Div(uOld) * u, v);
    auto left = BoundaryIntegral(
      0.5 * Density * (data.reversedInlet ? 0.0 : 1.0) * entering * u, v);
    auto leftReversed = BoundaryIntegral(
      0.5 * Density * (data.reversedInlet ? 1.0 : 0.0) * reversed * u, v);
    auto right = BoundaryIntegral(0.5 * Density * entering * u, v);
    left.over(Left).setOrder(3 * K);
    leftReversed.over(Left).setOrder(3 * K);
    right.over(Right).setOrder(3 * K);
    missing.setOrder(3 * K - 1);

    const auto solve = [&](auto& flow) {
      flow.assemble();
      Solver::KSP solver(flow);
      solver.setType(KSPPREONLY);
      ::PC pc = PETSC_NULLPTR;
      KSPGetPC(solver.getHandle(), &pc);
      PCSetType(pc, PCLU);
      PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
      solver.solve();
    };
    Problem flow(u, p, v, q);
    const auto zero = VectorFunction{0.0, 0.0};
    auto wall = DirichletBC(u, zero);
    if (open)
      wall.on(Wall);
    else
      wall.on(Wall, Left, Right);
    flow = Heart::FlowBilinearIntegrator(step, u, v) -
      Heart::FlowLinearIntegrator(step, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
      PressurePenalty * Integral(p, q) +
      Integral(sqrtTauP * sqrtTauP * Grad(p), Grad(q)) -
      Integral(sqrtTauP * subscales.getPressureGradient(), Grad(q)) + missing + left +
      leftReversed + right + BoundaryIntegral(applied * n, v).over(Left) + wall;

    const auto square = [](const auto& a) {
      Real sum = 0;
      for (int i = 0; i < 2; ++i)
        sum += a(i) * a(i);
      return sum;
    };
    const auto kinetic = [&](const Velocity& velocity) {
      return integrateSquare(mesh, [&](const IntegrationPoint& ip) {
        return 0.5 * Density * square(velocity.getValue(ip));
      });
    };
    const auto total = [&](const Velocity& velocity, const Pressure& scalar) {
      const auto gradient = Jacobian(velocity);
      const auto slope = Grad(scalar);
      return integrateSquare(mesh, [&](const IntegrationPoint& ip) {
        const Index cell = ip.getPoint().getPolytope().getIndex();
        const auto g = gradient.getValue(ip);
        const Real divergence =
          subscales.getSqrtDivergenceParameter(cell) * (g(0, 0) + g(1, 1));
        const Real sqrtPressure = subscales.getSqrtPressureParameter(cell);
        const auto& s = subscales.getSubscale(cell);
        return 0.5 * Density * (square(velocity.getValue(ip)) + s[0] * s[0] + s[1] * s[1]) +
          0.5 * dt * divergence * divergence +
          0.5 * dt * sqrtPressure * sqrtPressure * square(slope.getValue(ip));
      });
    };

    subscales.setTransport(uOld, w);
    History history;
    history.total.push_back(total(uOld, pOld));
    history.kinetic.push_back(kinetic(uOld));
    history.work.push_back(0);
    PETSc::Variational::TestFunction flux(uh);
    for (size_t i = 1; i <= data.steps; ++i)
    {
      const Real t = i * dt;
      if (data.meshAmplitude > 0)
      {
        // The displacement is a function of the first position, so the motion is
        // periodic and the cells never invert.
        const auto displacement = [&](const Math::SpatialPoint& x, Real time) {
          const Real pi = std::numbers::pi;
          const Real size = data.meshAmplitude * std::sin(2 * time) *
            std::sin(pi * x(0)) * std::sin(pi * x(1));
          return std::array<Real, 2>{size, -size * std::sin(2 * pi * x(0))};
        };
        PetscScalar* speed = nullptr;
        VecGetArray(w.getData(), &speed);
        for (Index vertex = 0; vertex < reference.size(); ++vertex)
        {
          const auto next = displacement(reference[vertex], t);
          const auto last = displacement(reference[vertex], t - dt);
          Math::SpatialPoint x = reference[vertex];
          for (int c = 0; c < 2; ++c)
          {
            x(c) += next[c];
            speed[wh.getGlobalIndex({0, vertex}, c)] = (next[c] - last[c]) / dt;
          }
          mesh.setVertexCoordinates(vertex, x);
        }
        VecRestoreArray(w.getData(), &speed);
        mesh.flush();
        for (auto it = mesh.getCell(); it; ++it)
        {
          history.smallestCell = std::min(history.smallestCell,
            it->getMeasure() * 2 * Divisions * Divisions);
        }
      }
      pressure = data.pressure * std::sin(3 * t);
      subscales.setTransport(uOld, w);
      solve(flow);
      PETSc::Variational::LinearForm load(flux);
      load = BoundaryIntegral(applied * n, flux).over(Left);
      load.assemble();
      PetscScalar power = 0;
      VecDot(load.getVector(), u.getSolution().getData(), &power);

      // The energy that the step stores, with the parameters that it used.
      const auto stored = [&] { return total(u.getSolution(), p.getSolution()); };
      if (!data.updateBeforeProjecting)
        subscales.advance(uOld, u.getSolution(), p.getSolution(), w);
      const Real energy = stored();
      if (data.updateBeforeProjecting)
      {
        subscales.setTransport(u.getSolution(), w);
        subscales.advance(uOld, u.getSolution(), p.getSolution(), w);
      }
      uOld.setData(u.getSolution().getData());
      pOld.setData(p.getSolution().getData());
      history.work.push_back(history.work.back() - dt * PetscRealPart(power));
      history.total.push_back(energy);
      history.kinetic.push_back(kinetic(uOld));
      // The history keeps a value that is not a number, and no test passes with it.
      if (!(history.kinetic.back() < 1e6))
        break;
    }
    return history;
  }

  /// @brief A run whose kinetic energy grows this many times has blown up.
  constexpr Real BlowUp = 100;

  TEST(Copos_StabilizedFlowEnergy, ClosedBoxOnlyLosesEnergy)
  {
    EXPECT_LT(run<1>({.timeStep = 0.1, .steps = 100}).getLargestGrowth(), 0);
    EXPECT_LT(run<1>({.timeStep = 1, .steps = 40}).getLargestGrowth(), 0);
    EXPECT_LT(run<2>({.timeStep = 0.1, .steps = 40}).getLargestGrowth(), 0);
  }

  // With long steps the grad-div and pressure energies weigh as much as the
  // kinetic one, and the parameters change from step to step. A projection taken
  // with the next parameters gives back more than the step stored. The control
  // has no convective subscale: the new parameters would change that term too,
  // and the comparison would not see the projections alone.
  TEST(Copos_StabilizedFlowEnergy, ProjectionKeepsTheParametersOfItsStep)
  {
    for (const Real timeStep : {3.0, 10.0, 100.0})
    {
      EXPECT_LT(run<1>({.timeStep = timeStep, .steps = 40}).getLargestGrowth(), 0);
      Case data{.timeStep = timeStep, .steps = 40, .convection = 0};
      const Real growth = run<1>(data).getLargestGrowth();
      data.updateBeforeProjecting = true;
      const Real control = run<1>(data).getLargestGrowth();
      std::cout << "dt " << timeStep << ": largest growth " << growth << ", control "
                << control << '\n';
      EXPECT_LT(growth, 0);
      EXPECT_GT(control, 1e-3);
    }
  }

  // The skew-symmetric term is seen alone: with the stabilization on, grad-div
  // keeps the divergence small and hides its absence.
  TEST(Copos_StabilizedFlowEnergy, SkewSymmetricTermPreventsBlowUp)
  {
    for (const Real amplitude : {0.0, 0.15})
    {
      Case data{.steps = 30, .stabilization = 0, .meshAmplitude = amplitude};
      EXPECT_LT(run<2>(data).getLargestGrowth(), 0);
      data.temam = 0;
      const auto control = run<2>(data);
      EXPECT_GT(control.getPeak(), BlowUp * control.kinetic.front());
    }
  }

  TEST(Copos_StabilizedFlowEnergy, MovingMeshGivesNoEnergy)
  {
    const auto history = run<1>({.steps = 100, .meshAmplitude = 0.15});
    EXPECT_LT(history.getLargestGrowth(), 0);
    EXPECT_GT(history.smallestCell, 0.3);
    EXPECT_LT(history.smallestCell, 0.6);
  }

  // The pressure reverses, so both sides are inlet and outlet in turn. With
  // P1 and an amplitude of one the wrong damping needs more than 300 steps to
  // blow up, so the amplitude is larger there.
  TEST(Copos_StabilizedFlowEnergy, OpenBoxKeepsLessThanThePressureGives)
  {
    const History linear = run<1>({.steps = 60, .pressure = 4});
    EXPECT_EQ(linear.kinetic.size(), 61);
    EXPECT_LE(linear.getLargestExcess(), 0);
    const History quadratic = run<2>({.steps = 45, .pressure = 1});
    EXPECT_EQ(quadratic.kinetic.size(), 46);
    EXPECT_LE(quadratic.getLargestExcess(), 0);
  }

  // Without this a run that fails at one step would look stable.
  TEST(Copos_StabilizedFlowEnergy, RunThatIsNotANumberFails)
  {
    constexpr Real Undefined = std::numeric_limits<Real>::quiet_NaN();
    for (const auto& values :
      {std::vector<Real>{1, Undefined}, std::vector<Real>{Undefined, 1, 0.5}})
    {
      const History history{values, values, std::vector<Real>(values.size(), 2)};
      EXPECT_FALSE(history.getLargestGrowth() < 0);
      EXPECT_FALSE(history.getLargestExcess() <= 0);
      EXPECT_FALSE(history.getPeak() > BlowUp);
    }
  }

  TEST(Copos_StabilizedFlowEnergy, DampingTheLeavingFluxBlowsUp)
  {
    EXPECT_GT(
      run<1>({.steps = 60, .pressure = 4, .reversedInlet = true}).getPeak(), BlowUp);
    EXPECT_GT(
      run<2>({.steps = 45, .pressure = 1, .reversedInlet = true}).getPeak(), BlowUp);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  PetscErrorCode ierr = PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  if (ierr != PETSC_SUCCESS)
    return 1;
  const int result = RUN_ALL_TESTS();
  ierr = PetscFinalize();
  return ierr == PETSC_SUCCESS ? result : 1;
}

/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Contracts of the stabilized Oseen step of the coronary examples.
 *
 * - The parameters of the stabilization have the values computed by hand.
 * - The tabulated integrators equal the variational forms they stand for.
 * - One moving-mesh step satisfies the kinetic energy balance with the old mass
 *   integrated on the old mesh.
 * - The subscale obeys its evolution equation and is not lost by projection.
 * - The lagged pressure stabilization vanishes for affine pressures.
 * - The pressure of an accelerated flow converges with the time step.
 */

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>

#include <gtest/gtest.h>

#include <petsc.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Flow/VMSConvectionIntegrator.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples;

namespace
{
  constexpr Real Density = 1.3;
  constexpr Real Viscosity = 0.07;
  constexpr Real TimeStep = 0.05;

  /// @brief Relative bound between two exact quadratures of one polynomial.
  constexpr Real FormTolerance = 1e-12;

  using MeshType = Mesh<Context::Local>;

  template <int D, size_t K>
  struct Fixture
  {
    using VelocityFES = H1<K, Math::SpatialVector<Real>, MeshType>;
    using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using ScalarFES = H1<1, Real, MeshType>;
    using Subscales =
      Heart::SplitSubscales<PETSc::Variational::GridFunction<VelocityFES>,
        PETSc::Variational::GridFunction<ScalarFES>,
        PETSc::Variational::GridFunction<VectorFES>>;

    static MeshType makeMesh()
    {
      MeshType mesh;
      if constexpr (D == 2)
        mesh = mesh.UniformGrid(Polytope::Type::Triangle, {4, 4});
      else
        mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {3, 3, 3});
      mesh.scale(1.0 / (D == 2 ? 3.0 : 2.0));
      for (size_t d = 0; d <= mesh.getDimension(); ++d)
      {
        for (size_t dp = 0; dp <= mesh.getDimension(); ++dp)
          mesh.getConnectivity().compute(d, dp);
      }
      return mesh;
    }

    static auto wave(Real a, Real b, Real scale, bool closed)
    {
      return VectorFunction(size_t(D), [=](const Point& x) {
        Real bubble = 1;
        for (int i = 0; i < D && closed; ++i)
          bubble *= 4 * x(i) * (1 - x(i));
        Math::SpatialVector<Real> value(D);
        for (int i = 0; i < D; ++i)
        {
          value(i) = scale * bubble *
            std::sin(a * x(i) + b * x((i + 1) % D) + Real(i) + Real(0.3));
        }
        return value;
      });
    }

    MeshType mesh = makeMesh();
    VelocityFES uh{std::integral_constant<size_t, K>{}, mesh, D};
    VectorFES dh{std::integral_constant<size_t, 1>{}, mesh, D};
    ScalarFES ph{std::integral_constant<size_t, 1>{}, mesh};
    PETSc::Variational::GridFunction<VelocityFES> u{uh};
    PETSc::Variational::GridFunction<VelocityFES> uOld{uh};
    PETSc::Variational::GridFunction<VectorFES> w{dh};
    PETSc::Variational::GridFunction<ScalarFES> p{ph};

    explicit Fixture(bool closed)
    {
      u = wave(2.1, 1.3, 1.0, closed);
      uOld = wave(1.2, 2.3, 0.7, closed);
      w = wave(1.7, 0.9, 0.6, false);
      p = 0.0;
    }

    static Heart::SplitSubscalesParameters getParameters(Real scale)
    {
      Heart::SplitSubscalesParameters parameters;
      parameters.density = Density;
      parameters.timeStep = TimeStep;
      parameters.convectionScale = scale;
      parameters.divergenceScale = scale;
      parameters.pressureScale = scale;
      parameters.viscosity = [](Real) { return Viscosity; };
      return parameters;
    }
  };

  template <class Form, class Expected>
  void expectEqualMatrices(Form& actual, Expected& expected)
  {
    actual.assemble();
    expected.assemble();
    ::Mat difference = PETSC_NULLPTR;
    MatDuplicate(expected.getOperator(), MAT_COPY_VALUES, &difference);
    MatAXPY(difference, -1, actual.getOperator(), DIFFERENT_NONZERO_PATTERN);
    PetscReal norm = 0, error = 0;
    MatNorm(expected.getOperator(), NORM_FROBENIUS, &norm);
    MatNorm(difference, NORM_FROBENIUS, &error);
    MatDestroy(&difference);
    EXPECT_GT(norm, 0);
    EXPECT_LT(error, FormTolerance * norm);
  }

  template <class Form, class Expected>
  void expectEqualVectors(Form& actual, Expected& expected)
  {
    actual.assemble();
    expected.assemble();
    ::Vec difference = PETSC_NULLPTR;
    VecDuplicate(expected.getVector(), &difference);
    VecWAXPY(difference, -1, actual.getVector(), expected.getVector());
    PetscReal norm = 0, error = 0;
    VecNorm(expected.getVector(), NORM_2, &norm);
    VecNorm(difference, NORM_2, &error);
    VecDestroy(&difference);
    EXPECT_GT(norm, 0);
    EXPECT_LT(error, FormTolerance * norm);
  }

  /// @brief Highest degree in the convective products of P2 fields.
  constexpr size_t ExactOrder = 8;

  template <class Integrand>
  auto exact(Integrand integral)
  {
    integral.setOrder(ExactOrder);
    return integral;
  }

  template <int D, size_t K>
  void checkSeparateIntegrators()
  {
    Fixture<D, K> f(false);
    PETSc::Variational::TrialFunction u(f.uh);
    PETSc::Variational::TestFunction v(f.uh);
    const RealFunction tau([](const Point&) { return 0.4; });

    PETSc::Variational::BilinearForm a(u, v), aExpected(u, v);
    a = Heart::VMSConvectionBilinearIntegrator(u, v, f.uOld, tau, Density);
    aExpected = 0.4 * Density * Density *
      exact(Integral(Mult(Jacobian(u), f.uOld), Mult(Jacobian(v), f.uOld)));
    expectEqualMatrices(a, aExpected);

    PETSc::Variational::BilinearForm c(u, v), cExpected(u, v);
    c = Heart::VMSGradDivBilinearIntegrator(u, v, tau);
    cExpected = 0.4 * exact(Integral(Div(u), Div(v)));
    expectEqualMatrices(c, cExpected);

    PETSc::Variational::LinearForm l(v), lExpected(v);
    l = Heart::VMSConvectionLinearIntegrator(v, f.w, f.uOld, f.u, tau, Density, TimeStep);
    lExpected = 0.4 * Density * Density *
      exact(Integral(f.u + (1 / TimeStep) * f.w, Mult(Jacobian(v), f.uOld)));
    expectEqualVectors(l, lExpected);

    f.p = [](const Point& x) { return 1 + x(0); };
    PETSc::Variational::LinearForm g(v), gExpected(v);
    g = Heart::VMSGradDivLinearIntegrator(v, f.p, tau);
    gExpected = exact(Integral(0.4 * f.p, Div(v)));
    expectEqualVectors(g, gExpected);
  }

  /// @brief Compares the combined integrator with one form per term.
  template <int D, size_t K>
  void checkCombinedIntegrator()
  {
    Fixture<D, K> f(false);
    typename Fixture<D, K>::Subscales subscales(f.getParameters(0.8), f.ph, f.dh);
    f.p = [](const Point& x) { return std::sin(2 * x(0) + x(1)); };
    // A first step gives nonzero subscales and projections.
    subscales.setTransport(f.uOld, f.w);
    subscales.advance(f.uOld, f.u, f.p, f.w);
    subscales.setTransport(f.uOld, f.w);

    PETSc::Variational::TrialFunction u(f.uh);
    PETSc::Variational::TestFunction v(f.uh);
    const Heart::OseenStep step(f.uOld, f.w, subscales);
    const auto cell = [](const Point& x) { return x.getPolytope().getIndex(); };
    const auto geometry = [&](const Point& x) {
      return ALE::MeshStepGeometry(Jacobian(f.w).getValue(x), TimeStep);
    };
    const RealFunction ratio(
      [&](const Point& x) { return geometry(x).getVolumeRatio(); });
    const auto transport = VectorFunction(size_t(D),
      [&](const Point& x) { return geometry(x).getTransport(f.w.getValue(x)); });
    const RealFunction tau([&](const Point& x) {
      return subscales.getConvectionParameter(cell(x)) * Density * Density;
    });
    const RealFunction sqrtDivergence(
      [&](const Point& x) { return subscales.getSqrtDivergenceParameter(cell(x)); });
    const auto subscale = VectorFunction(size_t(D), [&](const Point& x) {
      Math::SpatialVector<Real> value(D);
      for (int i = 0; i < D; ++i)
        value(i) = subscales.getSubscale(cell(x))[i] / TimeStep;
      return value;
    });
    const auto a = f.uOld - f.w;

    // Streamline products have degree 2(2k-1), above the order of the kernel.
    const auto matched = [](auto integral) {
      integral.setOrder(3 * K - 1);
      return integral;
    };
    PETSc::Variational::BilinearForm actual(u, v), expected(u, v);
    actual = Heart::FlowBilinearIntegrator(step, u, v);
    expected = matched(Integral((Density / TimeStep) * ratio * Dot(u, v))) +
      matched(Integral(0.5 * Density * Div(f.uOld) * Dot(u, v))) +
      Density * matched(Integral(Mult(Jacobian(u), f.uOld - transport), v)) +
      Viscosity * matched(Integral(Jacobian(u) + Transpose(Jacobian(u)), Jacobian(v))) +
      matched(Integral(tau * Mult(Jacobian(u), a), Mult(Jacobian(v), a))) +
      matched(Integral(sqrtDivergence * sqrtDivergence * Div(u), Div(v)));
    expectEqualMatrices(actual, expected);

    PETSc::Variational::LinearForm load(v), loadExpected(v);
    load = Heart::FlowLinearIntegrator(step, v);
    loadExpected = matched(Integral((Density / TimeStep) * ratio * f.uOld, v)) +
      matched(
        Integral(tau * (subscales.getConvection() + subscale), Mult(Jacobian(v), a))) +
      matched(Integral(sqrtDivergence * subscales.getDivergence(), Div(v)));
    expectEqualVectors(load, loadExpected);
  }

  template <int D, class Field>
  Real integrateSquare(const MeshType& mesh, const Field& field)
  {
    Real sum = 0;
    for (auto it = mesh.getCell(); it; ++it)
    {
      const auto& qf = QF::QuadratureFormula::get(ExactOrder, it->getGeometry());
      const auto& quadrature = it->getQuadrature(qf);
      for (size_t q = 0; q < quadrature.getSize(); ++q)
      {
        const IntegrationPoint ip(quadrature, q);
        const auto value = field.getValue(ip);
        sum += qf.getWeight(q) * quadrature.getPoint(q).getDistortion() *
          Math::dot(value, value);
      }
    }
    return sum;
  }

  /**
   * @brief Tests one inviscid, unstabilized step with the new velocity.
   *
   * The velocity vanishes on the boundary, so
   * @f$2\Delta t\,(a(u,u)-l(u))=\rho(\|u\|^2_{n+1}-\|u^n\|^2_n+\|u-u^n\|^2_n)@f$.
   */
  template <int D, size_t K>
  void checkEnergyBalance()
  {
    Fixture<D, K> f(true);
    auto parameters = f.getParameters(0);
    parameters.viscosity = [](Real) { return 0; };
    // The parameters divide by the viscous rate; the speed keeps it positive.
    typename Fixture<D, K>::Subscales subscales(parameters, f.ph, f.dh);
    subscales.setTransport(f.uOld, f.w);
    PETSc::Variational::TrialFunction u(f.uh);
    PETSc::Variational::TestFunction v(f.uh);
    const Heart::OseenStep step(f.uOld, f.w, subscales);
    PETSc::Variational::BilinearForm a(u, v);
    a = Heart::FlowBilinearIntegrator(step, u, v);
    a.assemble();
    PETSc::Variational::LinearForm l(v);
    l = Heart::FlowLinearIntegrator(step, v);
    l.assemble();
    ::Vec product = PETSC_NULLPTR;
    VecDuplicate(f.u.getData(), &product);
    MatMult(a.getOperator(), f.u.getData(), product);
    VecAXPY(product, -1, l.getVector());
    PetscScalar power = 0;
    VecDot(product, f.u.getData(), &power);
    VecDestroy(&product);

    const Real energy = integrateSquare<D>(f.mesh, f.u);
    // Return to the old mesh, where nodal values are carried by the vertices.
    std::vector<Math::SpatialPoint> vertices;
    for (Index i = 0; i < f.mesh.getVertexCount(); ++i)
    {
      Math::SpatialPoint x = f.mesh.getVertexCoordinates(i);
      const auto& motion = std::as_const(f.w);
      for (int c = 0; c < D; ++c)
        x(c) -= TimeStep * motion[f.dh.getGlobalIndex({0, i}, c)];
      vertices.push_back(x);
    }
    for (Index i = 0; i < vertices.size(); ++i)
      f.mesh.setVertexCoordinates(i, vertices[i]);
    f.mesh.flush();
    const Real energyOld = integrateSquare<D>(f.mesh, f.uOld);
    f.u -= f.uOld;
    const Real increment = integrateSquare<D>(f.mesh, f.u);
    const Real expected = Density * (energy - energyOld + increment) / (2 * TimeStep);
    EXPECT_NEAR(PetscRealPart(power), expected, 1e-11 * Density * energy / TimeStep);
  }

  /**
   * @brief Compares the parameters of every cell with values computed by hand.
   *
   * The cells have @f$h^2=1/18@f$. With @f$\rho=2@f$, @f$\mu=1/576@f$,
   * @f$\Delta t=1/4@f$ and @f$|a|=3h/4@f$ the rate is
   * @f$1/\tau_1=k^4/16+3k/2@f$, that is 25/16 for @f$k=1@f$ and 4 for
   * @f$k=2@f$. The three multipliers are different, 2, 4 and 9.
   *
   * @tparam K Degree of the velocity.
   * @param[in] convection Expected @f$\tau_s@f$.
   * @param[in] sqrtDivergence Expected @f$\sqrt{\tau_c}@f$.
   * @param[in] sqrtPressure Expected @f$\sqrt{\tau_p}@f$.
   */
  template <size_t K>
  void checkParameters(Real convection, Real sqrtDivergence, Real sqrtPressure)
  {
    Fixture<2, K> f(false);
    Heart::SplitSubscalesParameters parameters;
    parameters.density = 2;
    parameters.timeStep = 0.25;
    parameters.convectionScale = 2;
    parameters.divergenceScale = 4;
    parameters.pressureScale = 9;
    parameters.viscosity = [](Real) { return Real(1) / 576; };
    typename Fixture<2, K>::Subscales subscales(parameters, f.ph, f.dh);
    // The relative velocity is 3h/4 times (3, 4)/5.
    const Real h = std::sqrt(Real(1) / 18);
    f.w = VectorFunction(1.0, -2.0);
    f.u = VectorFunction(1 + 0.45 * h, -2 + 0.6 * h);
    subscales.setTransport(f.u, f.w);
    for (Index cell = 0; cell < f.mesh.getCellCount(); ++cell)
    {
      EXPECT_NEAR(subscales.getConvectionParameter(cell), convection, 1e-14);
      EXPECT_NEAR(subscales.getSqrtDivergenceParameter(cell), sqrtDivergence, 1e-14);
      EXPECT_NEAR(subscales.getSqrtPressureParameter(cell), sqrtPressure, 1e-14);
    }
  }

  template <int D, size_t K>
  void checkSubscaleEvolution()
  {
    Fixture<D, K> f(false);
    auto parameters = f.getParameters(1);
    typename Fixture<D, K>::Subscales subscales(parameters, f.ph, f.dh);
    // The convection by a uniform transport of a linear field is uniform, so
    // the projection reproduces it and the first subscale is its full response.
    f.w = VectorFunction(size_t(D), [](const Point&) {
      return Math::SpatialVector<Real>(Math::SpatialVector<Real>::Zero(D));
    });
    f.uOld = VectorFunction(size_t(D), [](const Point&) {
      Math::SpatialVector<Real> value(D);
      for (int i = 0; i < D; ++i)
        value(i) = 1;
      return value;
    });
    f.u = VectorFunction(size_t(D), [](const Point& x) {
      Math::SpatialVector<Real> value(D);
      for (int i = 0; i < D; ++i)
        value(i) = Real(i + 1) * x(0);
      return value;
    });
    subscales.setTransport(f.uOld, f.w);
    const Real tau = subscales.getConvectionParameter(0);
    subscales.advance(f.uOld, f.u, f.p, f.w);
    for (int i = 0; i < D; ++i)
    {
      EXPECT_NEAR(subscales.getSubscale(0)[i], -tau * Density * Real(i + 1), 1e-12);
    }
    // The next transport is u itself: Pi[(grad u) u] is linear and exact.
    const auto expected = [](const Point& x, int i) { return Real(i + 1) * x(0); };
    for (auto it = f.mesh.getCell(); it; ++it)
    {
      const auto& qf = QF::QuadratureFormula::get(1, it->getGeometry());
      const IntegrationPoint ip(it->getQuadrature(qf), 0);
      const auto value = subscales.getConvection().getValue(ip);
      for (int i = 0; i < D; ++i)
        EXPECT_NEAR(value(i), expected(ip.getPoint(), i), 1e-8);
    }
    // With exact projections the subscale decays at the rate of its equation.
    const auto before = subscales.getSubscale(0);
    subscales.setTransport(f.u, f.w);
    const Real next = subscales.getConvectionParameter(0);
    subscales.advance(f.u, f.u, f.p, f.w);
    for (int i = 0; i < D; ++i)
    {
      EXPECT_NEAR(
        subscales.getSubscale(0)[i], next * Density / TimeStep * before[i], 1e-8);
    }
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, Parameters)
  {
    checkParameters<1>(16.0 / 89, 5.0 / 12, std::sqrt(72.0 / 89));
    checkParameters<2>(1.0 / 8, 1.0 / 6, 3.0 / 4);
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, SeparateIntegrators)
  {
    checkSeparateIntegrators<2, 1>();
    checkSeparateIntegrators<2, 2>();
    checkSeparateIntegrators<3, 1>();
    checkSeparateIntegrators<3, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, CombinedIntegrator)
  {
    checkCombinedIntegrator<2, 1>();
    checkCombinedIntegrator<2, 2>();
    checkCombinedIntegrator<3, 1>();
    checkCombinedIntegrator<3, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, EnergyBalance)
  {
    checkEnergyBalance<2, 1>();
    checkEnergyBalance<2, 2>();
    checkEnergyBalance<3, 1>();
    checkEnergyBalance<3, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, SubscaleEvolution)
  {
    checkSubscaleEvolution<2, 1>();
    checkSubscaleEvolution<2, 2>();
    checkSubscaleEvolution<3, 1>();
    checkSubscaleEvolution<3, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, AffinePressure)
  {
    // On a uniform mesh at rest every cell has the same parameter.
    Fixture<2, 1> f(false);
    Fixture<2, 1>::Subscales subscales(f.getParameters(1), f.ph, f.dh);
    f.w = VectorFunction(size_t(2), [](const Point&) {
      return Math::SpatialVector<Real>(Math::SpatialVector<Real>::Zero(2));
    });
    f.u.setData(f.w.getData());
    f.uOld.setData(f.w.getData());
    f.p = [](const Point& x) { return 2 * x(0) - 3 * x(1); };
    subscales.setTransport(f.uOld, f.w);
    subscales.advance(f.uOld, f.u, f.p, f.w);
    PETSc::Variational::TestFunction q(f.ph);
    PETSc::Variational::LinearForm residual(q);
    const RealFunction weight([&](const Point& x) {
      return subscales.getSqrtPressureParameter(x.getPolytope().getIndex());
    });
    residual =
      Integral(weight * (weight * Grad(f.p) - subscales.getPressureGradient()), Grad(q));
    residual.assemble();
    PetscReal norm = 0;
    VecNorm(residual.getVector(), NORM_INFINITY, &norm);
    EXPECT_LT(norm, 1e-9);
  }

  /**
   * @brief Largest pressure error of an accelerated plug flow.
   *
   * The traction @f$P(t)(1-x)n@f$ with @f$P=\sin 2\pi t@f$ accelerates a square
   * of fluid between two slip walls. The fields @f$u=(U,0)@f$ and
   * @f$p=P(1-x)@f$ solve the discrete equations but for the pressure
   * stabilization, since the pressure gradient and its lagged projection differ.
   *
   * @param[in] steps Number of steps over one half of the period.
   * @param[in] inertial Whether the parameter of the subscales is used, or the one
   * of the steady equations.
   */
  Real getPlugPressureError(int steps, bool inertial)
  {
    const Real timeStep = 0.5 / steps;
    Fixture<2, 1> f(false);
    auto parameters = Fixture<2, 1>::getParameters(1);
    parameters.timeStep = timeStep;
    Fixture<2, 1>::Subscales subscales(parameters, f.ph, f.dh);
    f.uOld = VectorFunction(0.0, 0.0);
    f.w = VectorFunction(0.0, 0.0);

    const Heart::OseenStep step(f.uOld, f.w, subscales);
    const auto normal = BoundaryNormal(f.mesh);
    Real amplitude = 0;
    const RealFunction traction([&](const Point& x) { return amplitude * (1 - x(0)); });
    const RealFunction wall(
      [](const Point& x) { return std::min(x(1), 1 - x(1)) < 1e-10 ? 1e6 : 0.0; });
    // 1 / tau = density / timeStep + (the same of the steady equations)
    const RealFunction ratio([&](const Point& x) {
      const Real tau = subscales.getConvectionParameter(x.getPolytope().getIndex());
      return inertial ? 1 : 1 / (1 - tau * Density / timeStep);
    });
    const RealFunction weight([&](const Point& x) {
      return subscales.getSqrtPressureParameter(x.getPolytope().getIndex());
    });

    PETSc::Variational::TrialFunction u(f.uh);
    PETSc::Variational::TrialFunction p(f.ph);
    PETSc::Variational::TestFunction v(f.uh);
    PETSc::Variational::TestFunction q(f.ph);
    auto wallReaction = BoundaryIntegral(wall * Dot(Dot(u, normal) * normal, v));
    auto load = BoundaryIntegral(traction * Dot(v, normal));
    wallReaction.setOrder(2);
    load.setOrder(2);
    Problem flow(u, p, v, q);
    flow = Heart::FlowBilinearIntegrator(step, u, v) -
      Heart::FlowLinearIntegrator(step, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
      Integral(ratio * weight * weight * Grad(p), Grad(q)) -
      Integral(ratio * weight * subscales.getPressureGradient(), Grad(q)) + wallReaction +
      load;

    Real error = 0;
    for (int n = 1; n <= steps; ++n)
    {
      amplitude = std::sin(2 * M_PI * n * timeStep);
      subscales.setTransport(f.uOld, f.w);
      flow.assemble();
      Solver::KSP solver(flow);
      ::PC preconditioner = PETSC_NULLPTR;
      KSPGetPC(solver.getHandle(), &preconditioner);
      PCSetType(preconditioner, PCLU);
      solver.setType(KSPPREONLY);
      solver.solve();
      subscales.advance(f.uOld, u.getSolution(), p.getSolution(), f.w);
      f.uOld.setData(u.getSolution().getData());
      f.p = p.getSolution() - traction;
      PetscReal norm = 0;
      VecNorm(f.p.getData(), NORM_INFINITY, &norm);
      error = Copos::Benchmarks::Maximum{}(error, static_cast<Real>(norm));
    }
    return error;
  }

  TEST(Rodin_Manufactured_PETSc_StabilizedFlow, AcceleratedPlug)
  {
    const Real coarse = getPlugPressureError(40, true);
    const Real fine = getPlugPressureError(80, true);
    EXPECT_NEAR(std::log2(coarse / fine), 1, 0.15);
    // Negative control: the pressure of the lagged projection relaxes over the
    // time of the steady parameter, which does not follow the step.
    const Real steadyCoarse = getPlugPressureError(40, false);
    const Real steadyFine = getPlugPressureError(80, false);
    EXPECT_LT(std::log2(steadyCoarse / steadyFine), 0.6);
    EXPECT_GT(steadyFine, 5 * fine);
    std::cout << "with inertia " << coarse << ' ' << fine << ", steady " << steadyCoarse
              << ' ' << steadyFine << '\n';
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

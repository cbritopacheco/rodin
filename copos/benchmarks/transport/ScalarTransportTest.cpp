/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Stabilized transport of a scalar with P1 elements and backward Euler.
 *
 * One step of dc/dt + a.grad c - D Laplace(c) + k c = f, for a P1 velocity a
 * whose divergence is not zero, finds c = c^{n+1} such that for every q
 *
 *   (R(c), q + tau a.grad q) + ((D I + D' (I - a a^T/|a|^2)) grad c, grad q) = 0,
 *   R(c) = (c - c^n)/dt + a.grad c + div(a) (c - c_in)/2 + k c - f.
 *
 * tau and D' are supgParameter and crosswindDiffusivity; D' takes the residual
 * and the gradient of the previous step.
 *
 * The coefficients are checked by value, because a wrong factor in them keeps
 * every order. What the scheme has, each with a control that loses it:
 * - order two in space in two and three dimensions, and order one in time;
 * - affine states of an affine velocity are exact, which needs the skew term
 *   div(a) (c - c_in)/2 in the strong residual. Without it the scheme is of
 *   first order, unless a approximates a field of zero divergence;
 * - c = c_in is exact, which needs the skew term on the difference, and the
 *   streamline load integrated with the order of the streamline mass;
 * - without load and sink the L2 norm of c - c_in does not grow when no fluid
 *   crosses the boundary, for any velocity and step, if the skew term stays out
 *   of the strong residual;
 * - the crosswind flux has no component along a, and is of order h^2 on resolved
 *   fields.
 *
 * What it does not have:
 * - exact affine states and a bounded norm at once: with the skew term in the
 *   residual the norm can grow for a rough velocity;
 * - conservation: the total mass changes by int div(a) (c + c_in)/2, which is of
 *   order h^2 for the interpolant of a field of zero divergence;
 * - a maximum principle. The crosswind term reduces the overshoot of a front
 *   ten times, but next to the inlet an undershoot of a tenth remains.
 */

#include <array>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Transport/AdvectionDiffusion.h"

#include "../Box.h"
#include "../Maximum.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Benchmarks;

namespace
{
  /**
   * @brief Degree of the products of affine fields in the streamline term.
   *
   * The parameter is not a polynomial, but it multiplies a residual that vanishes.
   */
  constexpr size_t FormOrder = 4;

  /// @brief Degree used for the errors, above that of their leading term.
  constexpr size_t ErrorOrder = 5;

  /// @brief Rounding of a few solves with values of size one.
  constexpr Real Rounding = 1e-13;

  /// @brief Rounding of a balance divided by the time step.
  constexpr Real MassTolerance = 1e-11;

  /// @brief Codina's constant for linear elements.
  constexpr Real CrosswindConstant = 0.7;

  /// @brief The scheme by default; each switch breaks one of its properties.
  struct Scheme
  {
    bool skew = true;                    ///< Skew term in the Galerkin form.
    bool skewInResidual = true;          ///< Skew term in the strong residual.
    bool shifted = true;                 ///< Skew term on c - c_in, not on c.
    Real streamline = 1;                 ///< Factor of the streamline term.
    Real crosswind = CrosswindConstant;  ///< Constant of the crosswind term.
    bool exactLoad = true; ///< Streamline load with the order of its form.
  };

  /// @brief An integral with the quadrature of degree FormOrder.
  template <class Integrand>
  auto exact(Integrand integral)
  {
    integral.setOrder(FormOrder);
    return integral;
  }

  /// @brief One scalar carried by a P1 velocity on a box.
  template <int D>
  struct Transport
  {
    using ScalarFES = H1<1, Real, MeshType>;
    using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;

    /// @brief Function of space and time.
    using Field = std::function<Real(const Point&, Real)>;

    size_t cells;
    MeshType mesh = makeUnitBox<D>(cells);
    ScalarFES vh{std::integral_constant<size_t, 1>{}, mesh};
    VectorFES wh{std::integral_constant<size_t, 1>{}, mesh, D};
    GridFunction<VectorFES, Math::Vector<Real>> a{wh};
    GridFunction<ScalarFES, Math::Vector<Real>> c{vh}, cOld{vh};
    TrialFunction<GridFunction<ScalarFES, Math::Vector<Real>>, ScalarFES> u{vh};
    TestFunction<ScalarFES> q{vh};

    Real diffusivity = 0;
    Real sink = 0;
    Real inflow = 0;
    Real dt = 1;
    Real time = 0;
    Field source = [](const Point&, Real) { return 0; };
    Scheme scheme;

    static auto function(std::function<Real(const Point&)> f)
    {
      return RealFunction(std::move(f));
    }

    static Real getSize(const Point& p)
    {
      return std::pow(p.getPolytope().getMeasure(), Real(1) / D);
    }

    auto getStreamlineParameter() const
    {
      return function([this](const Point& p) {
        const auto velocity = a.getValue(p);
        return scheme.streamline *
          Copos::Transport::supgParameter(getSize(p),
            std::sqrt(Math::dot(velocity, velocity)), diffusivity, sink, dt);
      });
    }

    /// @brief Strong residual of the last step; P1 has no second derivatives.
    Real getResidual(const Point& p, const Math::SpatialVector<Real>& gradient) const
    {
      const Real value = c.getValue(p);
      return (value - cOld.getValue(p)) / dt + Math::dot(a.getValue(p), gradient) +
        Div(a).getValue(p) * (value - inflow) / 2 + sink * value - source(p, time);
    }

    /// @brief The tensor k (I - a a^T / |a|^2), isotropic where the fluid rests.
    Math::SpatialMatrix<Real> getCrosswind(const Point& p) const
    {
      const Math::SpatialVector<Real> gradient = Grad(c).getValue(p);
      const Math::SpatialVector<Real> velocity = a.getValue(p);
      const Real square = Math::dot(velocity, velocity);
      const Real k = Copos::Transport::crosswindDiffusivity(scheme.crosswind,
        getResidual(p, gradient), getSize(p), std::sqrt(Math::dot(gradient, gradient)),
        diffusivity);
      Math::SpatialMatrix<Real> tensor(D, D);
      for (int i = 0; i < D; ++i)
      {
        for (int j = 0; j < D; ++j)
        {
          const Real along = square > 0 ? velocity(i) * velocity(j) / square : 0;
          tensor(i, j) = k * ((i == j ? 1 : 0) - along);
        }
      }
      return tensor;
    }

    /// @brief The terms of the time derivative in the unknown.
    auto inertia() const
    {
      return (1 / dt) * exact(Integral(u, q)) +
        (1 / dt) * exact(Integral(getStreamlineParameter() * u, Dot(a, Grad(q))));
    }

    auto stiffness() const
    {
      const auto rate = [this](bool skew) {
        return function([this, skew](const Point& p) {
          return sink + (skew ? Div(a).getValue(p) / 2 : 0);
        });
      };
      const auto diffusion =
        MatrixFunction(size_t(D), size_t(D), [this](const Point& p) {
          auto tensor = getCrosswind(p);
          for (int i = 0; i < D; ++i)
            tensor(i, i) += diffusivity;
          return tensor;
        });
      return exact(Integral(Dot(a, Grad(u)) + rate(scheme.skew) * u, q)) +
        exact(Integral(getStreamlineParameter() *
            (Dot(a, Grad(u)) + rate(scheme.skewInResidual) * u),
          Dot(a, Grad(q)))) +
        exact(Integral(diffusion * Grad(u), Grad(q)));
    }

    /// @brief Value imposed at the new time on the given faces, all by default.
    auto impose(const Field& value, const FlatSet<Attribute>& faces = {})
    {
      DirichletBC condition(
        u, function([this, value](const Point& p) { return value(p, time + dt); }));
      condition.on(faces);
      return condition;
    }

    /// @brief One step. The diffusive flux is zero where nothing is imposed.
    template <class... Condition>
    void step(const Condition&... conditions)
    {
      const auto data = [this](bool skew) {
        return function([this, skew](const Point& p) {
          const Real shift = skew && scheme.shifted ? inflow : 0;
          return c.getValue(p) / dt + source(p, time + dt) +
            Div(a).getValue(p) * shift / 2;
        });
      };
      // The parameter declares no order, so the library would take one point.
      auto load = Integral(
        getStreamlineParameter() * data(scheme.skewInResidual), Dot(a, Grad(q)));
      if (scheme.exactLoad)
        load.setOrder(FormOrder);
      Problem problem(u, q);
      problem =
        ((stiffness() + inertia() - exact(Integral(data(scheme.skew), q)) - load) +
          ... + conditions);
      Solver::SparseLU(problem).solve();
      cOld = c;
      c = u.getSolution();
      time += dt;
    }

    void start(const Field& value)
    {
      c = [&](const Point& p) { return value(p, time); };
      cOld = [&](const Point& p) { return value(p, time - dt); };
    }

    Real getError(const Field& value) const
    {
      return std::sqrt(integrate(mesh, ErrorOrder, [&](const IntegrationPoint& ip) {
        return std::pow(c.getValue(ip) - value(ip.getPoint(), time), 2);
      }));
    }

    Real getLargestError(const Field& value) const
    {
      GridFunction<ScalarFES, Math::Vector<Real>> difference{vh};
      difference = [&](const Point& p) { return value(p, time); };
      difference -= c;
      return Copos::Benchmarks::getLargest(difference.getData());
    }

    Real getMass() const
    {
      return integrate(
        mesh, ErrorOrder, [&](const IntegrationPoint& ip) { return c.getValue(ip); });
    }
  };

  /// @brief Vector function from a callable that gives one component at a point.
  template <int D, class Component>
  auto makeVector(const Component& component)
  {
    return VectorFunction(size_t(D), [component](const Point& p) {
      Math::SpatialVector<Real> value(D);
      for (int i = 0; i < D; ++i)
        value(i) = component(p, i);
      return value;
    });
  }

  TEST(Copos_ScalarTransport, Coefficients)
  {
    // The rates of the four terms are 2, 4, 5 and 6, and 4 + 16 + 25 + 36 = 81.
    EXPECT_NEAR(Copos::Transport::supgParameter(0.5, 1, 0.3125, 6, 1), 1.0 / 9, Rounding);
    // 0.7 * 4 * 0.5 / (2 * 2) = 0.35, less the diffusion already present.
    const auto crosswind = [](Real gradientNorm, Real diffusivity) {
      return Copos::Transport::crosswindDiffusivity(
        0.7, -4, 0.5, gradientNorm, diffusivity);
    };
    EXPECT_NEAR(crosswind(2, 0.1), 0.25, Rounding);
    EXPECT_EQ(crosswind(2, 0.4), 0);
    EXPECT_EQ(crosswind(0, 0.1), 0);
  }

  /// @brief Smooth solution c_in + T(t) S(x) in a smooth velocity.
  template <int D>
  struct Smooth
  {
    Real diffusivity, sink, inflow;
    bool steady = false;

    /// @brief Sign of the last velocity component; in the plane -1 gives div a = 0.
    Real twist = 1;

    Real getAmplitude(Real t) const
    {
      return steady ? 1 : 1 + std::sin(3 * t) / 2;
    }

    Real getRate(Real t) const
    {
      return steady ? 0 : 3 * std::cos(3 * t) / 2;
    }

    static Real getAngle(const Point& p, int i)
    {
      return 2 * p(i) + 0.3 + 0.5 * i;
    }

    /// @brief S, or its derivative along one axis.
    static Real getShape(const Point& p, int axis = -1)
    {
      Real value = 1;
      for (int i = 0; i < D; ++i)
      {
        const Real angle = getAngle(p, i);
        value *= i == axis ? 2 * std::cos(angle) : std::sin(angle);
      }
      return value;
    }

    /// @brief Positive components: the fluid enters where a coordinate is zero.
    Real getVelocity(const Point& p, int i) const
    {
      Real vortex = i == D - 1 ? twist : 1;
      for (int j = 0; j < D; ++j)
        vortex *= j == i ? std::sin(getAngle(p, j)) : std::cos(getAngle(p, j));
      return 1 - 0.2 * i + vortex / 2;
    }

    Real getDivergence(const Point& p) const
    {
      Real value = D - 1 + twist;
      for (int j = 0; j < D; ++j)
        value *= std::cos(getAngle(p, j));
      return value;
    }

    Real operator()(const Point& p, Real t) const
    {
      return inflow + getAmplitude(t) * getShape(p);
    }

    Real getSource(const Point& p, Real t) const
    {
      // Each second derivative of S is -4 S.
      Real transport =
        (getDivergence(p) / 2 + sink + 4 * D * diffusivity) * getShape(p);
      for (int i = 0; i < D; ++i)
        transport += getVelocity(p, i) * getShape(p, i);
      return getRate(t) * getShape(p) + getAmplitude(t) * transport + sink * inflow;
    }

    void prepare(Transport<D>& problem) const
    {
      problem.a =
        makeVector<D>([*this](const Point& p, int i) { return getVelocity(p, i); });
      problem.diffusivity = diffusivity;
      problem.sink = sink;
      problem.inflow = inflow;
      problem.source = [*this](const Point& p, Real t) { return getSource(p, t); };
      problem.start(*this);
    }
  };

  /// @brief Error at t = 1/2 with the crosswind term active.
  template <int D>
  Real solveSmooth(size_t n, size_t steps)
  {
    const Smooth<D> solution{0.05, 0.4, 0.7};
    Transport<D> problem{n};
    problem.dt = 0.5 / steps;
    solution.prepare(problem);
    for (size_t i = 0; i < steps; ++i)
      problem.step(problem.impose(solution));
    return problem.getError(solution);
  }

  TEST(Copos_ScalarTransport, SecondOrderInSpace)
  {
    // The step is proportional to h^2, so the first order in time shows as two.
    for (Real order : getOrders("plane",
           {solveSmooth<2>(8, 4), solveSmooth<2>(16, 16), solveSmooth<2>(32, 64)}))
      EXPECT_GT(order, 1.8);
    for (Real order : getOrders("space", {solveSmooth<3>(4, 2), solveSmooth<3>(8, 8)}))
      EXPECT_GT(order, 1.8);
  }

  /// @brief Orders of a steady solution with almost no diffusion.
  std::vector<Real> solveSteady(const std::string& name, bool skewInResidual, Real twist)
  {
    std::vector<Real> errors;
    for (size_t n : {16, 32, 64})
    {
      const Smooth<2> solution{1e-8, 0, 0.7, true, twist};
      Transport<2> problem{n};
      problem.dt = 1e6;
      problem.scheme.skewInResidual = skewInResidual;
      solution.prepare(problem);
      problem.step(problem.impose(solution, {getFace(0, false), getFace(1, false)}));
      errors.push_back(problem.getError(solution));
    }
    return getOrders(name, errors);
  }

  TEST(Copos_ScalarTransport, SkewTermInTheResidualGivesTheSecondOrder)
  {
    for (Real order : solveSteady("steady", true, 1))
      EXPECT_GT(order, 1.9);
    // Without it the streamline term leaves tau div(a) (c - c_in) / 2, of size h.
    EXPECT_LT(solveSteady("steady, control", false, 1).back(), 1.2);
    // The divergence of the interpolant of a solenoidal field is itself of size h.
    for (Real order : solveSteady("steady, solenoidal, control", false, -1))
      EXPECT_GT(order, 1.9);
  }

  /**
   * @brief Largest nodal error of c_in + T(t) S(x) with S affine.
   *
   * The velocity is affine too, of divergence 1.1, so the strong residual is
   * zero at every point and the space error with it, whatever the parameters.
   */
  Real solveAffine(size_t steps, bool steady, bool skewInResidual = true)
  {
    const auto amplitude = [=](Real t) { return steady ? 1 : std::cos(2 * t); };
    const auto rate = [=](Real t) { return steady ? 0 : -2 * std::sin(2 * t); };
    const auto shape = [](const Point& p) { return 0.5 + 1.5 * p(0) - 0.8 * p(1); };
    const auto velocity = [](const Point& p, int i) {
      return i == 0 ? 0.6 + 0.8 * p(0) - 0.5 * p(1) : -0.2 + 0.4 * p(0) + 0.3 * p(1);
    };
    constexpr Real sink = 0.4, inflow = 0.7;
    Transport<2> problem{6};
    problem.dt = 0.5 / steps;
    problem.diffusivity = 0.2;
    problem.sink = sink;
    problem.inflow = inflow;
    problem.scheme.skewInResidual = skewInResidual;
    problem.a = makeVector<2>(velocity);
    problem.source = [=](const Point& p, Real t) {
      const Real advection = 1.5 * velocity(p, 0) - 0.8 * velocity(p, 1);
      return rate(t) * shape(p) +
        amplitude(t) * (advection + (1.1 / 2 + sink) * shape(p)) + sink * inflow;
    };
    const auto solution = [=](const Point& p, Real t) {
      return inflow + amplitude(t) * shape(p);
    };
    problem.start(solution);
    for (size_t i = 0; i < steps; ++i)
      problem.step(problem.impose(solution));
    return problem.getLargestError(solution);
  }

  TEST(Copos_ScalarTransport, AffineStateIsExact)
  {
    const Real whole = solveAffine(4, true);
    const Real control = solveAffine(4, true, false);
    std::cout << "affine: error " << whole << ", control " << control << std::endl;
    EXPECT_LT(whole, Rounding);
    EXPECT_GT(control, 1e-3);
  }

  TEST(Copos_ScalarTransport, FirstOrderInTime)
  {
    for (Real order : getOrders("time",
           {solveAffine(20, false), solveAffine(40, false), solveAffine(80, false)}))
      EXPECT_NEAR(order, 1, 0.05);
  }

  /// @brief Largest departure from c = c_in after a few steps.
  Real solveConstant(const Scheme& scheme)
  {
    Transport<2> problem{8};
    Smooth<2>{0.01, 0, 0.7}.prepare(problem);
    problem.source = [](const Point&, Real) { return 0; };
    problem.dt = 0.1;
    problem.scheme = scheme;
    const auto constant = [](const Point&, Real) { return 0.7; };
    problem.start(constant);
    for (int i = 0; i < 5; ++i)
      problem.step(problem.impose(constant, {getFace(0, false)}));
    return problem.getLargestError(constant);
  }

  TEST(Copos_ScalarTransport, InflowValueIsPreserved)
  {
    const Real whole = solveConstant({});
    const Real control = solveConstant({.shifted = false});
    const Real inferred = solveConstant({.exactLoad = false});
    std::cout << "constant: error " << whole << ", control " << control
              << ", inferred order of the load " << inferred << std::endl;
    EXPECT_LT(whole, Rounding);
    // The term vanishes at c = c_in, so its place in the residual is not seen here.
    EXPECT_LT(solveConstant({.skewInResidual = false}), Rounding);
    EXPECT_GT(control, 1e-2);
    EXPECT_GT(inferred, 1e-5);
  }

  /// @brief Mass balance of one step with no diffusive flux, over the mass.
  struct Balance
  {
    Real defect; ///< d/dt int c + int_Gamma (a.n) c + k int c - int f.
    Real predicted; ///< int div(a) (c + c_in) / 2.
  };

  template <class Velocity>
  Balance balanceMass(size_t n, const Velocity& velocity)
  {
    const Smooth<2> solution{0.01, 0.4, 0.7};
    Transport<2> problem{n};
    problem.dt = 0.05;
    solution.prepare(problem);
    problem.a = makeVector<2>(velocity);
    problem.step();
    const Real old = problem.getMass();
    problem.step();
    const Real mass = problem.getMass();

    // The test functions add up to one.
    const BoundaryNormal normal(problem.mesh);
    LinearForm flux(problem.q);
    flux = exact(BoundaryIntegral(Dot(problem.a, normal) * problem.c, problem.q));
    flux.assemble();
    const auto integral = [&](const auto& f) {
      return integrate(problem.mesh, FormOrder, f);
    };
    const Real source = integral([&](const IntegrationPoint& ip) {
      return problem.source(ip.getPoint(), problem.time);
    });
    const Real predicted = integral([&](const IntegrationPoint& ip) {
      return Div(problem.a).getValue(ip) * (problem.c.getValue(ip) + problem.inflow) / 2;
    });
    const Real defect =
      (mass - old) / problem.dt + flux.getVector().sum() + problem.sink * mass - source;
    return {defect / mass, predicted / mass};
  }

  TEST(Copos_ScalarTransport, MassBalance)
  {
    // The affine velocity keeps its zero divergence in the discrete space.
    const Real closed = balanceMass(8, [](const Point& p, int i) {
      return i == 0 ? 0.6 - p(1) : p(0) - 0.3;
    }).defect;
    std::cout << "mass: defect " << closed << std::endl;
    EXPECT_LT(std::abs(closed), MassTolerance);

    // The curl of sin(3x + 0.2) sin(2y + 0.4): its interpolant has a divergence.
    const auto vortex = [](const Point& p, int i) {
      const Real x = 3 * p(0) + 0.2, y = 2 * p(1) + 0.4;
      return i == 0 ? 2 * std::sin(x) * std::cos(y) : -3 * std::cos(x) * std::sin(y);
    };
    std::vector<Real> defects;
    for (size_t n : {8, 16, 32})
    {
      const Balance open = balanceMass(n, vortex);
      EXPECT_NEAR(open.defect, open.predicted, MassTolerance);
      defects.push_back(std::abs(open.defect));
    }
    for (Real order : getOrders("mass, interpolated velocity", defects))
      EXPECT_GT(order, 1.8);
  }

  /**
   * @brief Largest ratio of the L2 norms of c^{n+1} and c^n over every c^n.
   *
   * The normal velocity is zero at the boundary nodes and nothing is imposed.
   */
  template <class Velocity>
  Real getAmplification(size_t n, const Velocity& velocity, Real dt, const Scheme& scheme)
  {
    Transport<2> problem{n};
    problem.dt = dt;
    problem.scheme = scheme;
    problem.a = makeVector<2>([&](const Point& p, int i) {
      const bool wall = std::min(p(i), 1 - p(i)) < 0.5 / n;
      return wall ? 0 : velocity(p, i);
    });
    problem.start([](const Point&, Real) { return 0; });
    const auto assemble = [&](const auto& form) {
      BilinearForm matrix(problem.u, problem.q);
      matrix = form;
      matrix.assemble();
      return Eigen::MatrixXd(matrix.getOperator());
    };
    const Eigen::MatrixXd history = assemble(problem.inertia());
    const Eigen::MatrixXd system = history + assemble(problem.stiffness());
    const Eigen::LLT<Eigen::MatrixXd> mass(
      assemble(exact(Integral(problem.u, problem.q))));
    const Eigen::MatrixXd propagator = system.partialPivLu().solve(history);
    // With the mass matrix L L^T the norm of c in L2 is that of L^T c.
    const Eigen::MatrixXd scaled =
      mass.matrixU() * mass.matrixL().solve(propagator.transpose()).transpose();
    // Eigen does not decompose a matrix that is not finite, and does not tell.
    if (!scaled.allFinite())
      return std::numeric_limits<Real>::quiet_NaN();
    return scaled.jacobiSvd().singularValues()(0);
  }

  /**
   * @brief The energy decays when the skew term stays out of the strong residual.
   *
   * With v = c^{n+1}, r = c^{n+1} - c^n and g = a.grad c^{n+1} the step leaves
   * |r|^2/2 + sum_K int_K (tau r g + dt tau g^2), and tau <= dt/2 gives
   * |tau r g| <= r^2/2 + dt tau g^2/4. The skew term in the residual adds
   * dt tau div(a) c g/2, which nothing bounds: a rough velocity can feed energy.
   */
  TEST(Copos_ScalarTransport, EnergyDecays)
  {
    constexpr Scheme bounded{.skewInResidual = false};
    constexpr Scheme whole{};
    constexpr Scheme control{.skew = false, .skewInResidual = false};

    const auto smooth = [pi = Math::Constants::pi()](const Point& p, int i) {
      return i == 0 ? std::sin(pi * p(0)) * (0.3 + p(1))
                    : std::sin(pi * p(1)) * (p(0) - 0.8);
    };
    for (Real dt : {0.05, 0.2, 1.0, 5.0})
    {
      const std::array ratios{getAmplification(8, smooth, dt, bounded),
        getAmplification(8, smooth, dt, whole), getAmplification(8, smooth, dt, control)};
      std::cout << "energy, dt " << dt << ": " << ratios[0] << ", whole residual "
                << ratios[1] << ", control " << ratios[2] << std::endl;
      EXPECT_LT(ratios[0], 1 + Rounding);
      EXPECT_LT(ratios[1], 1 + Rounding);
      EXPECT_GT(ratios[2], 1.1);
    }

    std::array<Real, 2> worst{};
    for (int sample = 0; sample < 300; ++sample)
    {
      // Unrelated values at the nodes, up to a hundred cells per step.
      const auto rough = [sample](const Point& p, int i) {
        return 25 * std::sin(1000 * std::sin(13 * p(0) + 78 * p(1) + 5 * i + sample));
      };
      worst[0] = Maximum{}(worst[0], getAmplification(4, rough, 1, bounded));
      worst[1] = Maximum{}(worst[1], getAmplification(4, rough, 1, whole));
    }
    std::cout << "energy, rough velocities: " << worst[0] << ", whole residual "
              << worst[1] << std::endl;
    EXPECT_LT(worst[0], 1 + Rounding);
    EXPECT_GT(worst[1], 1);
  }

  // Without this a scheme that divides by zero would look stable.
  TEST(Copos_ScalarTransport, NormThatIsNotANumberFails)
  {
    const Real undefined = std::numeric_limits<Real>::quiet_NaN();
    const auto velocity = [&](const Point&, int) { return undefined; };
    const Real ratio = getAmplification(4, velocity, 1, {.skewInResidual = false});
    EXPECT_FALSE(Maximum{}(0, ratio) < 1 + Rounding);
    EXPECT_FALSE(Maximum{}(ratio, 0) > 1);
    EXPECT_FALSE(Copos::Benchmarks::getLargest(Math::Vector<Real>{{undefined, 0}}) < 1);
    EXPECT_FALSE(Copos::Benchmarks::getLargest(Math::Vector<Real>{{0, undefined}}) < 1);
  }

  /// @brief Overshoot and undershoot of a front carried across the mesh.
  std::array<Real, 2> solveFront(Real crosswind)
  {
    Transport<2> problem{20};
    problem.dt = 0.05;
    problem.diffusivity = 1e-6;
    problem.scheme.crosswind = crosswind;
    problem.a = makeVector<2>(
      [](const Point&, int i) { return i == 0 ? std::cos(0.5) : std::sin(0.5); });
    // The jump is between two nodes of the side x = 0.
    const auto front = [](const Point& p, Real) {
      return p(0) < 1e-6 && p(1) > 0.175 ? 1 : 0;
    };
    problem.start(front);
    // Three times the unit length over the speed: the state is steady.
    for (int i = 0; i < 60; ++i)
      problem.step(problem.impose(front, {getFace(0, false), getFace(1, false)}));
    const auto& values = problem.c.getData();
    const Real over = values.maxCoeff<Eigen::PropagateNaN>() - 1;
    const Real under = -values.minCoeff<Eigen::PropagateNaN>();
    std::cout << "front, C = " << crosswind << ": overshoot " << over << ", undershoot "
              << under << std::endl;
    return {over, under};
  }

  TEST(Copos_ScalarTransport, CrosswindDampsASteepFront)
  {
    const auto [over, under] = solveFront(0);
    const auto [dampedOver, dampedUnder] = solveFront(CrosswindConstant);
    EXPECT_LT(dampedOver, over / 5);
    EXPECT_LT(dampedUnder, 0.7 * under);
  }

  TEST(Copos_ScalarTransport, CrosswindVanishesWithTheResidual)
  {
    std::vector<Real> fluxes;
    Real along = 0;
    for (size_t n : {8, 16, 32})
    {
      const Smooth<2> solution{1e-8, 0.4, 0.7};
      Transport<2> problem{n};
      problem.dt = 1.0 / (n * n);
      solution.prepare(problem);
      for (int i = 0; i < 2; ++i)
        problem.step(problem.impose(solution));
      const auto getSquare = [&](const IntegrationPoint& ip) {
        const Math::SpatialVector<Real> gradient = Grad(problem.c).getValue(ip);
        const Math::SpatialVector<Real> flux =
          problem.getCrosswind(ip.getPoint()) * gradient;
        along = Maximum{}(along, std::abs(Math::dot(flux, problem.a.getValue(ip))));
        return Math::dot(flux, flux);
      };
      fluxes.push_back(std::sqrt(integrate(problem.mesh, ErrorOrder, getSquare)));
    }
    for (Real order : getOrders("crosswind flux", fluxes))
      EXPECT_GT(order, 1.9);
    // An isotropic diffusivity has the same order; only this tells them apart.
    std::cout << "crosswind flux along the velocity: " << along << std::endl;
    EXPECT_LT(along, Rounding);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

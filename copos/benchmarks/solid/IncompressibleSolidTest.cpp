/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file IncompressibleSolidTest.cpp
 * @brief Order, tangent and law of the incompressible solid of the wall programs.
 *
 * The exact deformation is a shear along x after which comes one along y, so it is large
 * and keeps the volume exactly:
 * @f[
 *   x = X + A \sin \pi Y, \qquad y = Y + B \sin \pi x, \qquad
 *   p = p_0 \cos \pi X \cos \pi Y .
 * @f]
 * With @f$ P = \mu (F - F^{-T}) + p F^{-T} @f$ and @f$ \nabla \cdot F^{-T} = 0 @f$ the body
 * force is @f$ -\mu \Delta x - F^{-T} \nabla p @f$. The stress is imposed on the face
 * X = 1 and the displacement on the others.
 *
 * - Taylor-Hood has the order K + 1 in the displacement (L2), K in its gradient and K in
 *   the pressure. P1/P1 with the term of Brezzi and Pitkaranta has 2, 1 and at least 1.
 *   The controls are Taylor-Hood with that term, whose order falls to that of P1/P1, and
 *   P1/P1 without it, whose pressure is lost.
 * - The tangent of the form, with a follower pressure, is the difference of its residual.
 *   The control is the tangent of a state a tenth away.
 * - The Guccione law is the derivative of its energy, which is the one written with the
 *   components of the strain along any axes across the fiber.
 *
 * The meshes of ctest are coarse; DISABLED_ goes to finer ones and to three dimensions.
 */
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Variational.h>

#include "../Box.h"
#include "Copos/Run/JacobianCheck.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/Guccione.h"
#include "Copos/Solid/Penalized.h"
#include "SolidBenchmarks.h"
#include "StaticSolid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Copos::Benchmarks::getFace;
using Copos::Benchmarks::StaticSolid;
using Copos::Solid::IncompressibleParameters;

namespace
{
  using Matrix = Math::SpatialMatrix<Real>;
  using Vector = Math::SpatialVector<Real>;

  constexpr Real Pi = std::numbers::pi;
  constexpr Real Mu = 3.0;

  /// @brief Exact solution of the file. The third axis, if any, does not move.
  struct Shears
  {
    static constexpr Real A = 0.15, B = 0.1, PressureScale = 2.0;

    size_t dimension;

    Real getX(const Point& r) const
    {
      return r.x() + A * std::sin(Pi * r.y());
    }

    Vector getDisplacement(const Point& r) const
    {
      Vector u = Vector::Zero(dimension);
      u(0) = A * std::sin(Pi * r.y());
      u(1) = B * std::sin(Pi * getX(r));
      return u;
    }

    Matrix getGradient(const Point& r) const
    {
      const Real a = A * Pi * std::cos(Pi * r.y());
      const Real b = B * Pi * std::cos(Pi * getX(r));
      Matrix H(dimension, dimension);
      H.setZero();
      H(0, 1) = a;
      H(1, 0) = b;
      H(1, 1) = a * b;
      return H;
    }

    Real getPressure(const Point& r) const
    {
      return PressureScale * std::cos(Pi * r.x()) * std::cos(Pi * r.y());
    }

    /// @brief Inverse of F, transposed.
    Matrix getCofactor(const Point& r) const
    {
      Matrix F = getGradient(r);
      for (std::uint8_t i = 0; i < dimension; ++i)
        F(i, i) += 1.0;
      return F.inverse().transpose();
    }

    Vector getForce(const Point& r) const
    {
      const Real a = A * Pi * std::cos(Pi * r.y());
      const Real x = getX(r);
      Vector force = Vector::Zero(dimension);
      const Real curvature = -A * Pi * Pi * std::sin(Pi * r.y());
      force(0) = -Mu * curvature;
      force(1) = -Mu * B *
        (Pi * std::cos(Pi * x) * curvature - Pi * Pi * std::sin(Pi * x) * (1 + a * a));
      Vector slope = Vector::Zero(dimension);
      slope(0) = -PressureScale * Pi * std::sin(Pi * r.x()) * std::cos(Pi * r.y());
      slope(1) = -PressureScale * Pi * std::cos(Pi * r.x()) * std::sin(Pi * r.y());
      force -= getCofactor(r) * slope;
      return force;
    }

    /// @brief Force per reference area on a face with the outward normal N.
    Vector getTraction(const Point& r, const Vector& N) const
    {
      const Matrix G = getCofactor(r);
      Matrix P = Mu * getGradient(r) + (getPressure(r) - Mu) * G;
      for (std::uint8_t i = 0; i < dimension; ++i)
        P(i, i) += Mu;
      return P * N;
    }
  };

  /// @brief Errors of the displacement, its gradient and the pressure.
  using Errors = std::array<Real, 3>;

  /**
   * @brief Solves the exact solution of the file on a box.
   * @tparam K Degree of the displacement.
   * @tparam L Degree of the pressure.
   * @tparam D Dimension.
   * @param[in] n Cells along each side.
   * @param[in] scale Parameter tau over h^2 / mu.
   * @return Errors in the norm of L2.
   */
  template <size_t K, size_t L, int D>
  Errors solve(size_t n, Real scale)
  {
    const auto mesh = Copos::Benchmarks::makeUnitBox<D>(n);
    const size_t dimension = D;
    const Shears exact{dimension};
    IncompressibleParameters parameters;
    parameters.stabilization = scale / (Mu * Real(n * n));
    StaticSolid<K, L> solid(mesh, Rodin::Solid::NeoHookean(0.0, Mu), parameters);

    auto& w = solid.getTest();
    const size_t order = 2 * K + 4;
    const VectorFunction force(
      dimension, [&exact](const Point& r) { return exact.getForce(r); });
    const BoundaryNormal normal(mesh);
    const VectorFunction traction(dimension, [&exact, &normal](const Point& r) {
      return exact.getTraction(r, normal.getValue(r));
    });
    auto body = Integral(force, w);
    body.setOrder(order);
    auto stress = BoundaryIntegral(traction, w);
    stress.over(getFace(0, true)).setOrder(order);
    FlatSet<Attribute> walls;
    for (int axis = 0; axis < D; ++axis)
      walls.insert({getFace(axis, false), getFace(axis, true)});
    walls.erase(getFace(0, true));
    const VectorFunction zero(
      dimension, [dimension](const Point&) { return Vector(Vector::Zero(dimension)); });
    solid.getProblem() -= body;
    solid.getProblem() -= stress;
    solid.getProblem() += DirichletBC(solid.getCorrection(), zero).on(walls);

    // Newton keeps the values on the walls, so it starts from the exact ones there.
    auto& u = solid.getDisplacement();
    u = VectorFunction(
      dimension, [&exact](const Point& r) { return exact.getDisplacement(r); });
    solid.getSolver().solve();

    const auto& p = solid.getPressure();
    const auto gradient = Jacobian(u);
    Errors errors{};
    Copos::Benchmarks::visitQuadrature(
      mesh, order, [&](const IntegrationPoint& ip, Real weight) {
        const Point& r = ip.getPoint();
        errors[0] += weight * (u.getValue(ip) - exact.getDisplacement(r)).squaredNorm();
        const Matrix slope = gradient.getValue(ip) - exact.getGradient(r);
        errors[1] += weight * slope.dot(slope);
        errors[2] += weight * std::pow(p.getValue(ip) - exact.getPressure(r), 2);
      });
    for (Real& error : errors)
      error = std::sqrt(error);
    return errors;
  }

  /**
   * @brief Observed orders between the two finest meshes.
   * @param[in] name Name in the output.
   * @param[in] first Cells along a side of the first mesh.
   * @param[in] count Number of meshes, each one twice as fine.
   * @param[in] scale See @ref solve.
   */
  template <size_t K, size_t L, int D = 2>
  Errors getOrders(const std::string& name, size_t first, size_t count, Real scale)
  {
    std::array<std::vector<Real>, 3> errors;
    for (size_t level = 0; level < count; ++level)
    {
      const Errors values = solve<K, L, D>(first << level, scale);
      for (size_t i = 0; i < 3; ++i)
        errors[i].push_back(values[i]);
    }
    Errors orders{};
    constexpr std::array Names{" u L2", " grad u L2", " p L2"};
    for (size_t i = 0; i < 3; ++i)
      orders[i] = Copos::Benchmarks::getOrders(name + Names[i], errors[i]).back();
    return orders;
  }

  constexpr Real Slack = 0.15; // of an order on these meshes
  constexpr Real Stabilization = 0.1;

  TEST(Copos_IncompressibleSolid, TaylorHoodHasTheOrderOfItsDegree)
  {
    const Errors p2p1 = getOrders<2, 1>("P2/P1", 8, 3, 0);
    EXPECT_GT(p2p1[0], 3 - Slack);
    EXPECT_GT(p2p1[1], 2 - Slack);
    EXPECT_GT(p2p1[2], 2 - Slack);
    // Four cells are too few for this pair: its order is still 3.7 there.
    const Errors p3p2 = getOrders<3, 2>("P3/P2", 8, 3, 0);
    EXPECT_GT(p3p2[0], 4 - Slack);
    EXPECT_GT(p3p2[1], 3 - Slack);
    EXPECT_GT(p3p2[2], 3 - Slack);
  }

  TEST(Copos_IncompressibleSolid, StabilizedLinearPairHasOrderTwo)
  {
    const Errors p1p1 = getOrders<1, 1>("P1/P1", 16, 2, Stabilization);
    EXPECT_GT(p1p1[0], 2 - Slack);
    EXPECT_GT(p1p1[1], 1 - Slack);
    EXPECT_GT(p1p1[2], 1 - Slack);
    // Control: with the same term Taylor-Hood falls to that order.
    const Errors spoiled = getOrders<2, 1>("P2/P1 with tau", 8, 2, Stabilization);
    EXPECT_LT(spoiled[0], 3 - Slack);
    // Control: without it the pressure of P1/P1 is lost.
    const Real with = solve<1, 1, 2>(16, Stabilization)[2];
    const Real without = solve<1, 1, 2>(16, 1e-8)[2];
    std::cout << "P1/P1 p L2: error " << with << " with tau, " << without << " without\n";
    EXPECT_GT(without, 10 * with);
  }

  TEST(Copos_IncompressibleSolid, DISABLED_FineMeshes)
  {
    getOrders<1, 1>("P1/P1", 8, 5, Stabilization);
    getOrders<2, 1>("P2/P1", 4, 5, 0);
    getOrders<3, 2>("P3/P2", 4, 4, 0);
    getOrders<1, 1, 3>("P1/P1 3D", 4, 3, Stabilization);
    getOrders<2, 1, 3>("P2/P1 3D", 2, 3, 0);
  }

  /// @brief Largest entry of a tensor.
  Real getSize(const Matrix& tensor)
  {
    return std::sqrt(tensor.dot(tensor));
  }

  /**
   * @brief Prepares a law at a displacement gradient, with a fiber.
   * @param[in,out] law Law.
   * @param[in] position Any point of a mesh.
   * @param[in] gradient Gradient of the displacement.
   * @param[in] fiber Direction of the fiber.
   */
  template <class Law>
  void bind(Law& law, const Point& position, const Matrix& gradient, const Vector& fiber)
  {
    Rodin::Solid::KinematicState state(3);
    state.setDisplacementGradient(gradient);
    Rodin::Solid::ConstitutivePoint point(position, state);
    point.set<Rodin::Solid::Tags::FiberDirection>(fiber);
    law.setConstitutivePoint(point);
  }

  TEST(Copos_IncompressibleSolid, GuccioneDerivesFromTheEnergyOfItsComponents)
  {
    using Copos::Solid::Guccione;
    const auto mesh = Copos::Benchmarks::makeUnitBox<3>(1);
    const Point position(*mesh.getCell(0), Vector{{0.2, 0.3, 0.1}});
    constexpr Guccione::Parameters Muscle{2.0, 8.0, 2.0, 4.0};
    Guccione law(Muscle);

    // Any axes, the fiber first.
    Eigen::Matrix3d axes;
    axes << 1, 2, 3, -1, 1, 0.5, 2, 0, 1;
    axes = Eigen::HouseholderQR<Eigen::Matrix3d>(axes).householderQ();
    Vector fiber(3);
    Matrix H(3, 3), dF(3, 3);
    for (std::uint8_t i = 0; i < 3; ++i)
    {
      fiber(i) = axes(i, 0);
      for (std::uint8_t j = 0; j < 3; ++j)
      {
        H(i, j) = 0.12 * (1 + i) - 0.09 * j * j;
        dF(i, j) = 0.4 - 0.1 * i + 0.2 * j * i;
      }
    }
    bind(law, position, H, fiber);
    Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        F(i, j) += H(i, j);
    const Eigen::Matrix3d E =
      0.5 * axes.transpose() * (F.transpose() * F - Eigen::Matrix3d::Identity()) * axes;
    const Real Q = Muscle.bf * E(0, 0) * E(0, 0) +
      Muscle.bt * (E(1, 1) * E(1, 1) + E(2, 2) * E(2, 2) + 2 * E(1, 2) * E(1, 2)) +
      2 * Muscle.bfs * (E(0, 1) * E(0, 1) + E(0, 2) * E(0, 2));
    const Real energy = 0.5 * Muscle.C * (std::exp(Q) - 1);
    EXPECT_NEAR(law.getStrainEnergyDensity(), energy, 1e-12 * energy);

    Matrix stress, tangent;
    law.getFirstPiolaKirchhoffStress(stress);
    law.getMaterialTangent(tangent, dF);
    constexpr Real Step = 1e-5;
    Matrix after, before;
    bind(law, position, Matrix(H + Step * dF), fiber);
    const Real energyAfter = law.getStrainEnergyDensity();
    law.getFirstPiolaKirchhoffStress(after);
    bind(law, position, Matrix(H - Step * dF), fiber);
    const Real energyBefore = law.getStrainEnergyDensity();
    law.getFirstPiolaKirchhoffStress(before);
    const Real work = (energyAfter - energyBefore) / (2 * Step);
    EXPECT_NEAR(work, stress.dot(dF), 1e-7 * std::abs(work));
    const Matrix difference = (0.5 / Step) * (after - before);
    EXPECT_LT(getSize(difference - tangent), 1e-7 * getSize(tangent));

    // Control: along another fiber the energy is not that one.
    bind(law, position, H, Vector{{1, 0, 0}});
    EXPECT_GT(std::abs(law.getStrainEnergyDensity() - energy), 1e-2 * energy);
  }

  /**
   * @brief Compares the tangent of a loaded block with differences of its residual.
   * @tparam K Degree of the displacement. That of the pressure is one less.
   */
  template <size_t K, class Law>
  void checkTangent(const Law& law, size_t dimension)
  {
    const auto check = [&]<int D>(std::integral_constant<int, D>) {
      const auto mesh = Copos::Benchmarks::makeUnitBox<D>(2);
      IncompressibleParameters parameters;
      parameters.compressibility = 0.01;
      parameters.stabilization = 0.02;
      StaticSolid<K, K - 1> solid(mesh, law, parameters);
      auto& u = solid.getDisplacement();
      Real load = 0;
      Rodin::Solid::FollowerPressureForce force(load, solid.getTest(), u);
      Rodin::Solid::FollowerPressureTangent tangent(
        load, solid.getCorrection(), solid.getTest(), u);
      force.over(getFace(0, true));
      tangent.over(getFace(0, true));
      const VectorFunction zero(
        dimension, [dimension](const Point&) { return Vector(Vector::Zero(dimension)); });
      solid.getProblem() += tangent;
      solid.getProblem() += force;
      solid.getProblem() +=
        DirichletBC(solid.getCorrection(), zero).on(getFace(0, false));
      // PETSc prepares the solver in its first solve, here of a solid at rest.
      auto& solver = solid.getSolver();
      solver.solve();
      const Shears state{dimension};
      u = VectorFunction(
        dimension, [&state](const Point& r) { return state.getDisplacement(r); });
      solid.getPressure() = [](const Point& r) { return 0.4 + 0.3 * r.x() - r.y(); };
      solver.restart();
      load = 1.5;
      const auto [error, control] =
        Copos::Run::compareJacobian(solver.getHandle(), solver.getState());
      std::cout << "Tangent of P" << K << "/P" << K - 1 << " in " << D
                << "D: relative error " << error << ", control " << control << '\n';
      EXPECT_LT(error, 1e-8);
      EXPECT_GT(control, 1e-2);
    };
    if (dimension == 2)
      check(std::integral_constant<int, 2>{});
    else
      check(std::integral_constant<int, 3>{});
  }

  TEST(Copos_IncompressibleSolid, TangentIsTheDifferenceOfTheResidual)
  {
    checkTangent<2>(Rodin::Solid::NeoHookean(0.0, Mu), 2);
    checkTangent<2>(Rodin::Solid::NeoHookean(0.0, Mu), 3);
    const Copos::Solid::Guccione muscle({2.0, 8.0, 2.0, 4.0});
    checkTangent<3>(muscle, 3);
    checkTangent<2>(Copos::Solid::Penalized(muscle, 50.0), 3);
    checkTangent<2>(Copos::Benchmarks::IsochoricNeoHookean(Mu, 2 * Mu), 2);
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    Copos::Run::setDirectSolver();
    return RUN_ALL_TESTS();
  });
}

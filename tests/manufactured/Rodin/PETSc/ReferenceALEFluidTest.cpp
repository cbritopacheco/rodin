/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Contracts of the reference ALE fluid and of its monolithic coupling.
 *
 * - The pointwise and assembled tangents match central differences of the
 *   residual in every direction, in two and three dimensions.
 * - The discrete kinetic energy balance holds to roundoff for an arbitrary mesh
 *   motion, which requires the geometric conservation law.
 * - The mesh step factors reproduce old volumes and the volume change rate.
 * - The hydrostatic deflection of a wall does not depend on the time step and
 *   equals that of the solid alone under the same pressure.
 */

#include <cmath>
#include <functional>
#include <random>

#include <gtest/gtest.h>

#include <petsc.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "MeshStepGeometry.h"
#include "ReferenceALEFluid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples;

namespace
{
  constexpr Real Density = 1.3;
  constexpr Real Viscosity = 0.07;
  constexpr Real TimeStep = 0.05;

  /// @brief Central difference step balancing O(h^2) truncation and roundoff.
  constexpr Real DifferenceStep = 1e-5;

  /// @brief Relative bound for central differences of smooth residuals.
  constexpr Real DifferenceTolerance = 1e-7;

  /// @brief Carreau--Yasuda law with exponents that make every term active.
  ALE::ViscosityLaw::Value getShearThinningViscosity(Real squaredShear)
  {
    constexpr Real infinite = 0.03;
    constexpr Real drop = 0.4;
    constexpr Real relaxation = 1.7;
    constexpr Real yasuda = 1.25;
    constexpr Real power = (0.22 - 1) / yasuda;
    const Real x = std::pow(relaxation * relaxation * squaredShear, yasuda / 2);
    return {infinite + drop * std::pow(1 + x, power),
      drop * power * std::pow(1 + x, power - 1) * x * yasuda / (2 * squaredShear)};
  }

  template <int D>
  void checkPointwiseTangent(const ALE::ViscosityLaw& law)
  {
    using Kernel = ALE::ReferenceFluidKernel<D>;
    using Vector = typename Kernel::Vector;
    using Matrix = typename Kernel::Matrix;

    // Eigen's Random is seeded by the C library.
    std::srand(17);
    typename Kernel::Input in;
    in.gradU = Matrix::Random();
    in.gradD = Real(0.3) * Matrix::Random();
    in.gradDOld = Real(0.3) * Matrix::Random();
    in.u = Vector::Random();
    in.uOld = Vector::Random();
    in.increment = Real(0.1) * Vector::Random();
    in.p = 0.8;

    const Vector value = Vector::Random();
    const Matrix gradient = Matrix::Random();
    constexpr Real h = DifferenceStep;

    const auto check = [&](const auto& perturb, const auto& exact) {
      auto plus = in;
      auto minus = in;
      perturb(plus, h);
      perturb(minus, -h);
      const auto a = Kernel(Density, law, TimeStep, plus).getResidual();
      const auto b = Kernel(Density, law, TimeStep, minus).getResidual();
      const Vector source = (a.source - b.source) / (2 * h);
      const Matrix stress = (a.stress - b.stress) / (2 * h);
      const Real mass = (a.mass - b.mass) / (2 * h);
      EXPECT_LT(
        (source - exact.source).norm(), DifferenceTolerance * (1 + exact.source.norm()));
      EXPECT_LT(
        (stress - exact.stress).norm(), DifferenceTolerance * (1 + exact.stress.norm()));
      EXPECT_NEAR(mass, exact.mass, DifferenceTolerance * (1 + std::abs(exact.mass)));
    };

    const Kernel kernel(Density, law, TimeStep, in);
    check(
      [&](auto& x, Real s) {
        x.u += s * value;
        x.gradU += s * gradient;
      },
      kernel.getVelocityTangent(value, gradient));
    check([&](auto& x, Real s) { x.p += s; }, kernel.getPressureTangent(1));
    check(
      [&](auto& x, Real s) {
        x.increment += s * value;
        x.gradD += s * gradient;
      },
      kernel.getDisplacementTangent(value, gradient));
  }

  template <int D>
  Mesh<Context::Local> makeUnitMesh()
  {
    Mesh<Context::Local> mesh;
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

  /// @brief Product of one-dimensional bubbles, zero on the boundary.
  template <int D>
  Real bubble(const Point& x)
  {
    Real b = 1;
    for (int i = 0; i < D; ++i)
      b *= 4 * x(i) * (1 - x(i));
    return b;
  }

  template <int D, size_t DisplacementOrder>
  struct FluidFixture
  {
    Mesh<Context::Local> mesh = makeUnitMesh<D>();
    H1<2, Math::SpatialVector<Real>, Mesh<Context::Local>> uh{
      std::integral_constant<size_t, 2>{}, mesh, D};
    H1<1, Real, Mesh<Context::Local>> ph{std::integral_constant<size_t, 1>{}, mesh};
    H1<DisplacementOrder, Math::SpatialVector<Real>, Mesh<Context::Local>> dh{
      std::integral_constant<size_t, DisplacementOrder>{}, mesh, D};

    PETSc::Variational::GridFunction<decltype(uh)> u{uh};
    PETSc::Variational::GridFunction<decltype(uh)> uOld{uh};
    PETSc::Variational::GridFunction<decltype(ph)> p{ph};
    PETSc::Variational::GridFunction<decltype(dh)> d{dh};
    PETSc::Variational::GridFunction<decltype(dh)> dOld{dh};

    explicit FluidFixture(bool closed)
    {
      const auto wave = [closed](Real a, Real b, Real scale) {
        return VectorFunction(size_t(D), [=](const Point& x) {
          Math::SpatialVector<Real> value(D);
          for (int i = 0; i < D; ++i)
          {
            value(i) = scale *
              std::sin(a * x(i) + b * x((i + 1) % D) + Real(i) + Real(0.3)) *
              (closed ? bubble<D>(x) : 1);
          }
          return value;
        });
      };
      const auto motion = [](Real a, Real b, Real scale) {
        return VectorFunction(size_t(D), [=](const Point& x) {
          Math::SpatialVector<Real> value(D);
          for (int i = 0; i < D; ++i)
            value(i) = scale * std::cos(a * x(i) - b * x((i + 1) % D) + Real(i));
          return value;
        });
      };
      u = wave(2.1, 1.3, 1.0);
      uOld = wave(1.2, 2.3, 0.7);
      d = motion(2.0, 1.5, 0.08);
      dOld = motion(1.1, 2.4, 0.05);
      p = [](const Point& x) { return std::sin(2 * x(0) + x(1)); };
    }

    auto getState(Real viscosity) const
    {
      return ALE::ReferenceFluidState{std::cref(u), std::cref(uOld), std::cref(p),
        std::cref(d), std::cref(dOld), Density, viscosity, TimeStep};
    }
  };

  /**
   * @brief Compares one assembled block with central differences.
   * @param fixture Discrete fields.
   * @param field Perturbed unknown.
   * @param state Coefficients of the perturbed unknown.
   * @param v Test function of the row.
   */
  template <class Fixture, class State, class Test>
  void checkAssembledTangent(
    Fixture& fixture, ALE::Field field, State& state, const Test& v)
  {
    const auto fluid = fixture.getState(Viscosity);
    PETSc::Variational::TrialFunction du(state.getFiniteElementSpace());

    PETSc::Variational::BilinearForm a(du, v);
    a = ALE::ReferenceFluidTangent(fluid, field, du, v);
    a.assemble();

    PETSc::Variational::LinearForm l(v);
    l = ALE::ReferenceFluidResidual(fluid, v);

    ::Vec direction, base, plus, minus, exact;
    VecDuplicate(state.getData(), &direction);
    VecDuplicate(state.getData(), &base);
    VecCopy(state.getData(), base);
    PetscInt size = 0;
    VecGetSize(direction, &size);
    std::mt19937 generator(5);
    std::uniform_real_distribution<Real> uniform(-1, 1);
    for (PetscInt i = 0; i < size; ++i)
      VecSetValue(direction, i, uniform(generator), INSERT_VALUES);
    VecAssemblyBegin(direction);
    VecAssemblyEnd(direction);

    const auto residual = [&](Real s, ::Vec& out) {
      ::Vec x;
      VecDuplicate(base, &x);
      VecWAXPY(x, s, direction, base);
      state.setData(x);
      VecDestroy(&x);
      l.assemble();
      VecDuplicate(l.getVector(), &out);
      VecCopy(l.getVector(), out);
    };
    // The perturbation moves nodes by at most this fraction of the cell size.
    constexpr Real h = 1e-6;
    residual(h, plus);
    residual(-h, minus);
    state.setData(base);

    VecDuplicate(plus, &exact);
    MatMult(a.getOperator(), direction, exact);
    VecAXPY(plus, -1, minus);
    VecScale(plus, 1 / (2 * h));
    PetscReal norm = 0, error = 0;
    VecNorm(exact, NORM_2, &norm);
    VecAXPY(plus, -1, exact);
    VecNorm(plus, NORM_2, &error);
    EXPECT_GT(norm, 0);
    EXPECT_LT(error, DifferenceTolerance * norm);

    for (::Vec* x : {&direction, &base, &plus, &minus, &exact})
      VecDestroy(x);
  }

  template <int D, size_t DisplacementOrder>
  void checkAssembledTangents()
  {
    FluidFixture<D, DisplacementOrder> fixture(false);
    PETSc::Variational::TestFunction v(fixture.uh);
    PETSc::Variational::TestFunction q(fixture.ph);
    checkAssembledTangent(fixture, ALE::Field::Velocity, fixture.u, v);
    checkAssembledTangent(fixture, ALE::Field::Pressure, fixture.p, v);
    checkAssembledTangent(fixture, ALE::Field::Displacement, fixture.d, v);
    checkAssembledTangent(fixture, ALE::Field::Velocity, fixture.u, q);
    checkAssembledTangent(fixture, ALE::Field::Displacement, fixture.d, q);
  }

  /// @brief Tests the inviscid residual with the velocity itself.
  template <int D, size_t DisplacementOrder>
  void checkEnergyBalance()
  {
    FluidFixture<D, DisplacementOrder> fixture(true);
    fixture.p = 0.0;
    const auto fluid = fixture.getState(0);

    PETSc::Variational::TestFunction v(fixture.uh);
    PETSc::Variational::LinearForm l(v);
    l = ALE::ReferenceFluidResidual(fluid, v);
    l.assemble();
    PetscScalar power = 0;
    VecDot(l.getVector(), fixture.u.getData(), &power);

    Real expected = 0;
    for (auto it = fixture.mesh.getCell(); it; ++it)
    {
      const auto& qf = ALE::getReferenceFluidFormula(fluid, *it);
      const auto& quadrature = it->getQuadrature(qf);
      for (size_t q = 0; q < quadrature.getSize(); ++q)
      {
        const IntegrationPoint ip(quadrature, q);
        const auto determinant = [&](const auto& gf) {
          const auto H = Jacobian(gf).getValue(ip);
          Eigen::Matrix<Real, D, D> F;
          for (int i = 0; i < D; ++i)
          {
            for (int j = 0; j < D; ++j)
              F(i, j) = H(i, j) + (i == j ? 1 : 0);
          }
          return F.determinant();
        };
        const auto u = fixture.u.getValue(ip);
        const auto uOld = fixture.uOld.getValue(ip);
        Real now = 0, old = 0, jump = 0;
        for (int i = 0; i < D; ++i)
        {
          now += u(i) * u(i);
          old += uOld(i) * uOld(i);
          jump += (u(i) - uOld(i)) * (u(i) - uOld(i));
        }
        expected += qf.getWeight(q) * quadrature.getPoint(q).getDistortion() * Density /
          (2 * TimeStep) *
          (determinant(fixture.d) * now + determinant(fixture.dOld) * (jump - old));
      }
    }
    // Roundoff accumulated over the cells; the terms themselves are O(1).
    EXPECT_NEAR(PetscRealPart(power), expected, 1e-11 * std::abs(expected));
  }

  /**
   * @brief Checks the geometric identities of one affine mesh step.
   *
   * With @f$w(x)=Ax@f$ the divergence of the transport velocity is the trace of
   * its constant gradient, so its columns are images of the unit vectors.
   */
  template <int D>
  void checkMeshStep()
  {
    std::srand(23);
    const Eigen::Matrix<Real, D, D> A = Eigen::Matrix<Real, D, D>::Random();
    Math::SpatialMatrix<Real> gradW(D, D);
    for (int i = 0; i < D; ++i)
    {
      for (int j = 0; j < D; ++j)
        gradW(i, j) = A(i, j);
    }
    // A large step makes the defect of the uncorrected mesh velocity visible.
    constexpr Real dt = 0.3;
    const ALE::MeshStepGeometry step(gradW, dt);
    const Eigen::Matrix<Real, D, D> G = Eigen::Matrix<Real, D, D>::Identity() - dt * A;
    EXPECT_NEAR(step.getVolumeRatio(), G.determinant(), 1e-13);

    Real divergence = 0;
    for (int j = 0; j < D; ++j)
      divergence += step.getTransport(A.col(j))(j);
    EXPECT_NEAR(divergence, (1 - G.determinant()) / dt, 1e-12);
    EXPECT_GT(std::abs(A.trace() - (1 - G.determinant()) / dt), 1e-3);

    const Eigen::Matrix<Real, D, 1> g = Eigen::Matrix<Real, D, 1>::Random();
    const auto density = step.getOldGradientDensity(g);
    const Eigen::Matrix<Real, D, 1> expected =
      G.determinant() * G.inverse().transpose() * g;
    for (int i = 0; i < D; ++i)
      EXPECT_NEAR(density(i), expected(i), 1e-12);
  }

  /// @brief Clamped wall over a channel filled by a fluid at rest.
  struct Wall
  {
    static constexpr Attribute Fluid = 1;
    static constexpr Attribute Solid = 2;
    static constexpr Attribute Open = 10;
    static constexpr Attribute Clamped = 11;
    static constexpr Attribute Bottom = 12;
    static constexpr Attribute Interface = 13;

    static constexpr Real Length = 4;
    static constexpr Real Height = 1;
    static constexpr Real Thickness = 0.5;

    /// @brief Load small enough for the deflection to remain linear.
    static constexpr Real Pressure = 1e-4;

    Mesh<Context::Local> mesh;

    Wall()
    {
      constexpr size_t nx = 8;
      constexpr size_t ny = 3;
      mesh = mesh.UniformGrid(Polytope::Type::Triangle, {nx + 1, ny + 1});
      for (auto it = mesh.getVertex(); it; ++it)
      {
        auto x = mesh.getVertexCoordinates(it->getIndex());
        x(0) *= Length / nx;
        x(1) *= Thickness;
        mesh.setVertexCoordinates(it->getIndex(), x);
      }
      mesh.flush();
      mesh.getConnectivity().compute(1, 2);
      mesh.getConnectivity().compute(2, 1);
      const auto centroid = [&](const auto& polytope) {
        Math::SpatialPoint c(2);
        c.setZero();
        for (const auto vertex : polytope.getVertices())
          c += mesh.getVertexCoordinates(vertex);
        c /= static_cast<Real>(polytope.getVertices().size());
        return c;
      };
      constexpr Real eps = 1e-10;
      for (auto it = mesh.getCell(); it; ++it)
        mesh.setAttribute(it.key(), centroid(*it)(1) < Height ? Fluid : Solid);
      for (auto it = mesh.getFace(); it; ++it)
      {
        const auto c = centroid(*it);
        const bool side = c(0) < eps || c(0) > Length - eps;
        if (side)
          mesh.setAttribute(it.key(), c(1) < Height ? Open : Clamped);
        else if (c(1) < eps)
          mesh.setAttribute(it.key(), Bottom);
        else if (std::abs(c(1) - Height) < eps)
          mesh.setAttribute(it.key(), Interface);
      }
    }

    /// @brief Largest vertical displacement of the wall after a few steps.
    Real getCoupledDeflection(Real dt)
    {
      H1 uh(std::integral_constant<size_t, 2>{}, mesh, 2);
      H1 ph(std::integral_constant<size_t, 1>{}, mesh);
      PETSc::Variational::TrialFunction du(uh), deta(uh);
      PETSc::Variational::TrialFunction dp(ph);
      PETSc::Variational::TestFunction v(uh), z(uh);
      PETSc::Variational::TestFunction q(ph);
      PETSc::Variational::GridFunction u(uh), uOld(uh), eta(uh), d(uh), dOld(uh);
      PETSc::Variational::GridFunction p(ph);
      for (auto* gf : {&u, &uOld, &eta, &d, &dOld})
        *gf = Zero(2);
      p = 0.0;

      const ALE::ReferenceFluidState fluid{std::cref(u), std::cref(uOld), std::cref(p),
        std::cref(d), std::cref(dOld), Density, Viscosity, dt};
      const Solid::NeoHookean law(getLambda(), getMu());
      ALE::ReferenceFluidTangent vu(fluid, ALE::Field::Velocity, du, v);
      ALE::ReferenceFluidTangent vp(fluid, ALE::Field::Pressure, dp, v);
      ALE::ReferenceFluidTangent vd(fluid, ALE::Field::Displacement, deta, v);
      ALE::ReferenceFluidTangent qu(fluid, ALE::Field::Velocity, du, q);
      ALE::ReferenceFluidTangent qd(fluid, ALE::Field::Displacement, deta, q);
      ALE::ReferenceFluidResidual rv(fluid, v);
      ALE::ReferenceFluidResidual rq(fluid, q);
      Solid::InternalVirtualWorkTangent tangent(law, deta, v, d);
      Solid::InternalVirtualWorkResidual internal(law, v, d);
      auto n = BoundaryNormal(mesh);

      // Same weights as the monolithic examples.
      constexpr Real small = 1e-10;
      Problem fsi(du, dp, deta, v, q, z);
      fsi = vu.over(Fluid) + vp.over(Fluid) + vd.over(Fluid) + qu.over(Fluid) +
        qd.over(Fluid) + rv.over(Fluid) + rq.over(Fluid) +
        Pressure * BoundaryIntegral(Dot(v, n)).over(Open) +
        (Density / dt) * Integral(du, v).over(Solid) + tangent.over(Solid) +
        (Density / dt) * Integral(u - uOld, v).over(Solid) + internal.over(Solid) +
        (1.0 / dt) * Integral(deta, z).over(Solid) - Integral(du, z).over(Solid) +
        (1.0 / dt) * Integral(eta, z).over(Solid) - Integral(u, z).over(Solid) +
        small * Integral(Jacobian(deta), Jacobian(z)).over(Fluid) +
        small * Integral(Jacobian(eta), Jacobian(z)).over(Fluid) +
        small * Integral(dp, q).over(Solid) + small * Integral(p, q).over(Solid) +
        DirichletBC(du, -u).on(Bottom, Clamped) +
        DirichletBC(deta, -eta).on(Open, Bottom, Clamped);
      fsi.assemble();

      Solver::KSP ksp(fsi);
      ::KSPSetType(ksp.getHandle(), KSPPREONLY);
      ::PC pc;
      ::KSPGetPC(ksp.getHandle(), &pc);
      ::PCSetType(pc, PCLU);
      ::PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
      Solver::SNES snes(ksp);
      // The residual scales with the load and stagnates at about 1e-14.
      snes.setTolerances(1e-8 * Pressure, 1e-9, 1e-14, 20, 1000);
      snes.setStateUpdate([&](const PETSc::Math::Vector& x) {
        u.setData(x, fsi.getFieldOffset(0, u.getData()));
        p.setData(x, fsi.getFieldOffset(1, p.getData()));
        eta.setData(x, fsi.getFieldOffset(2, eta.getData()));
        d = dOld + eta;
      });

      // The implicit Euler scheme damps the transient; both steps are far
      // above the slowest period, so this many reach the steady state.
      constexpr size_t steps = 25;
      for (size_t i = 0; i < steps; ++i)
      {
        snes.solve();
        EXPECT_TRUE(snes.converged());
        uOld.setData(u.getData());
        dOld.setData(d.getData());
      }
      return d.max();
    }

    /// @brief Deflection of the solid alone under the hydrostatic load.
    Real getSolidDeflection()
    {
      H1 dh(std::integral_constant<size_t, 2>{}, mesh, 2);
      PETSc::Variational::TrialFunction w(dh);
      PETSc::Variational::TestFunction z(dh);
      PETSc::Variational::GridFunction zero(dh);
      zero = Zero(2);
      const Solid::NeoHookean law(getLambda(), getMu());
      Solid::InternalVirtualWorkTangent tangent(law, w, z, zero);
      VectorFunction load{Zero(), RealFunction(Pressure)};
      // Removes the null rows of the fluid without stiffening the wall.
      constexpr Real small = 1e-10;
      Problem solid(w, z);
      solid = tangent.over(Solid) + small * Integral(w, z).over(Fluid) -
        FaceIntegral(load, z).over(Interface) + DirichletBC(w, Zero(2)).on(Clamped);
      solid.assemble();
      Solver::KSP ksp(solid);
      ::KSPSetType(ksp.getHandle(), KSPPREONLY);
      ::PC pc;
      ::KSPGetPC(ksp.getHandle(), &pc);
      ::PCSetType(pc, PCLU);
      ksp.solve();
      return w.getSolution().max();
    }

    static constexpr Real getLambda()
    {
      return 115;
    }

    static constexpr Real getMu()
    {
      return 77;
    }
  };

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, PointwiseTangent2D)
  {
    checkPointwiseTangent<2>(Viscosity);
    checkPointwiseTangent<2>(ALE::ViscosityLaw(getShearThinningViscosity));
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, PointwiseTangent3D)
  {
    checkPointwiseTangent<3>(Viscosity);
    checkPointwiseTangent<3>(ALE::ViscosityLaw(getShearThinningViscosity));
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, AssembledTangentP2P1P1Triangle)
  {
    checkAssembledTangents<2, 1>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, AssembledTangentP2P1P2Triangle)
  {
    checkAssembledTangents<2, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, AssembledTangentP2P1P1Tetrahedron)
  {
    checkAssembledTangents<3, 1>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, EnergyBalanceTriangle)
  {
    checkEnergyBalance<2, 1>();
    checkEnergyBalance<2, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, EnergyBalanceTetrahedron)
  {
    checkEnergyBalance<3, 1>();
    checkEnergyBalance<3, 2>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, MeshStepGeometry)
  {
    checkMeshStep<2>();
    checkMeshStep<3>();
  }

  TEST(Rodin_Manufactured_PETSc_ReferenceALEFluid, HydrostaticDeflection)
  {
    Wall wall;
    const Real coarse = wall.getCoupledDeflection(10);
    const Real fine = wall.getCoupledDeflection(1);
    const Real solid = wall.getSolidDeflection();
    EXPECT_GT(solid, 0);
    EXPECT_NEAR(coarse / fine, 1, 1e-5);
    // The geometrically nonlinear correction is of the order of the strain.
    EXPECT_NEAR(fine / solid, 1, 1e-3);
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

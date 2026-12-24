/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file MovingMeshTest.cpp
 * @brief Identities of one flow step of the coronary solvers on a moving mesh.
 *
 * A cube of tetrahedra moves with a nodal velocity @f$w@f$ during one step, its
 * boundary too.
 *
 * **Uniform flow.** The velocity @f$u=U@f$ solves the equations whatever the
 * motion of the mesh. The residual of the step of @ref OseenStep vanishes there
 * to rounding. The negative control integrates the old momentum on the old mesh
 * and takes the change of volume from the divergence at the new time,
 * @f[
 *   \tfrac{\rho}{\Delta t}(u,v)_{n+1}-\tfrac{\rho}{\Delta t}(u^n,v)_n
 *   +\rho\,(\nabla u\,(u^n-w),v)
 *   +\tfrac{\rho}{2}((\nabla\cdot u^n-2\nabla\cdot w)\,u,v).
 * @f]
 * With @f$r@f$ the volume ratio of the step,
 * @f$\int_{\Omega^n}v=\int_{\Omega^{n+1}}r\,v@f$ and
 * @f$1-r=\Delta t\,\nabla\cdot w+O(\Delta t^2)@f$: the control accelerates the
 * uniform flow by an amount of first order in @f$\Delta t@f$.
 *
 * **Flux of the wall.** The step without viscosity, tested with its solution,
 * satisfies
 * @f[
 *   a(u,u)-l(u)-\tfrac{\rho}{2}\int_\Gamma((u^n-\hat w)\cdot n)|u|^2
 *   =\tfrac{\rho}{2\Delta t}
 *   \left(\|u\|^2_{n+1}-\|u^n\|^2_n+\|u-u^n\|^2_n\right).
 * @f]
 * The boundary term is the one of the moving interfaces, with the velocity
 * @f$\hat w@f$ of @ref meshTransport. The negative control uses the nodal
 * velocity @f$w@f$, which leaves a power of first order in @f$\Delta t@f$.
 *
 * **Robin pair.** The two sides of
 * @f$\int_\Gamma\frac{\alpha}{J}(u-w)\cdot v@f$ cancel at @f$u=w@f$ for an affine
 * @f$w@f$. The stretch @f$J@f$ of a face is a callable, which has no known
 * degree. The negative control does not state the order of the forms: the
 * reaction is then integrated with degree two and the load with degree one.
 *
 * **Traction of a pressure.** A fluid at rest under a uniform pressure stays at
 * rest when the wall answers with the traction @f$T@f$ of
 * @ref setPressureTraction, since
 * @f$\int_\Gamma\frac1J\,T\cdot v=\int_\Gamma p\,n\cdot v@f$. The negative
 * control averages @f$p\,n@f$ at the nodes, which spreads the jumps of the normal
 * over the faces.
 */

#include <cmath>
#include <iostream>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples;

namespace
{
  constexpr size_t D = 3;
  constexpr Real Density = 1.3;

  /// @brief Step of the tests; the controls halve it once.
  constexpr Real TimeStep = 0.02;

  /// @brief Distance of the observed orders of the controls from one.
  constexpr Real OrderTolerance = 0.1;

  /// @brief Exact for the cubic products of P1 fields.
  constexpr size_t ExactOrder = 3;

  /// @brief Bound of the identities, relative to the terms that cancel.
  constexpr Real Rounding = 1e-12;

  /// @brief Writes the defects of a test: the exact one, then its controls.
  template <class... Values>
  void record(Values... values)
  {
    (std::cout << ... << (" " + ::testing::PrintToString(values))) << '\n';
  }

  template <class Integrand>
  auto exact(Integrand integral)
  {
    integral.setOrder(ExactOrder);
    return integral;
  }

  auto wave(Real scale, Real a, Real b)
  {
    return VectorFunction(D, [=](const Point& x) {
      Math::SpatialVector<Real> value(D);
      for (size_t i = 0; i < D; ++i)
        value(i) = scale * std::sin(a * x(i) + b * x((i + 1) % D) + 0.4 * Real(i));
      return value;
    });
  }

  /// @brief Cube that takes one step with a given nodal velocity.
  struct MovingCube
  {
    using MeshType = Mesh<Context::Local>;
    using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using ScalarFES = H1<1, Real, MeshType>;
    using VectorField = PETSc::Variational::GridFunction<VectorFES>;
    using ScalarField = PETSc::Variational::GridFunction<ScalarFES>;

    static MeshType makeMesh()
    {
      MeshType mesh;
      mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {5, 5, 5});
      mesh.scale(1.0 / 4.0);
      for (size_t d = 0; d <= mesh.getDimension(); ++d)
      {
        for (size_t dp = 0; dp <= mesh.getDimension(); ++dp)
          mesh.getConnectivity().compute(d, dp);
      }
      return mesh;
    }

    MeshType mesh = makeMesh();
    VectorFES uh{std::integral_constant<size_t, 1>{}, mesh, D};
    ScalarFES ph{std::integral_constant<size_t, 1>{}, mesh};
    VectorField w{uh};
    Real timeStep;

    /// @brief Area of each face before the motion.
    std::vector<Real> referenceArea;

    explicit MovingCube(Real dt)
      : timeStep(dt)
    {
      w = wave(0.6, 2.1, 1.7);
      for (auto face = mesh.getFace(); face; ++face)
        referenceArea.push_back(face->getMeasure());
    }

    /// @brief Reference area of a face per unit of current area.
    auto getInverseStretch() const
    {
      return RealFunction([this](const Point& x) {
        const auto& face = x.getPolytope();
        return referenceArea[face.getIndex()] / face.getMeasure();
      });
    }

    void move()
    {
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        Math::SpatialPoint x = mesh.getVertexCoordinates(i);
        for (size_t c = 0; c < D; ++c)
          x(c) += timeStep * std::as_const(w)[uh.getGlobalIndex({0, i}, c)];
        mesh.setVertexCoordinates(i, x);
      }
      std::as_const(w).flush();
      mesh.flush();
    }

    /// @brief Integral of a scalar function on the current mesh.
    template <class Function>
    Real integrate(const Function& f)
    {
      PETSc::Variational::TestFunction q(ph);
      PETSc::Variational::LinearForm form(q);
      form = exact(Integral(f, q));
      form.assemble();
      PetscScalar sum = 0;
      VecSum(form.getVector(), &sum);
      return PetscRealPart(sum);
    }
  };

  /// @brief Returns @f$Ax-b@f$; the caller destroys it.
  ::Vec getResidual(::Mat a, ::Vec b, const MovingCube::VectorField& x)
  {
    ::Vec residual = PETSC_NULLPTR;
    VecDuplicate(b, &residual);
    MatMult(a, x.getData(), residual);
    VecAXPY(residual, -1, b);
    return residual;
  }

  /// @brief Largest entry of a force divided by the lumped mass of its node.
  Real getAcceleration(MovingCube& cube, ::Vec force)
  {
    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::LinearForm mass(v);
    mass = Density * Integral(VectorFunction(1, 1, 1), v);
    mass.assemble();
    VecPointwiseDivide(force, force, mass.getVector());
    PetscReal norm = 0;
    VecNorm(force, NORM_INFINITY, &norm);
    return norm;
  }

  /// @brief Acceleration that the step of the solvers gives to a uniform flow.
  Real getUniformFlowDefect(Real timeStep)
  {
    MovingCube cube(timeStep);
    MovingCube::VectorField uniform(cube.uh);
    uniform = VectorFunction(0.8, -0.5, 0.3);
    MovingCube::ScalarField pressure(cube.ph);
    pressure = 0.0;

    Heart::SplitSubscalesParameters parameters;
    parameters.density = Density;
    parameters.timeStep = timeStep;
    parameters.viscosity = [](Real) { return 0.07; };
    Heart::SplitSubscales<MovingCube::VectorField, MovingCube::ScalarField,
      MovingCube::VectorField>
      subscales(parameters, cube.ph, cube.uh);

    // The subscales of a uniform flow stay at rest.
    cube.move();
    subscales.setTransport(uniform, cube.w);
    subscales.advance(uniform, uniform, pressure, cube.w);

    const Heart::OseenStep step(uniform, cube.w, subscales);
    PETSc::Variational::TrialFunction u(cube.uh);
    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::BilinearForm a(u, v);
    PETSc::Variational::LinearForm l(v);
    a = Heart::FlowBilinearIntegrator(step, u, v);
    l = Heart::FlowLinearIntegrator(step, v);
    a.assemble();
    l.assemble();
    ::Vec residual = getResidual(a.getOperator(), l.getVector(), uniform);
    const Real defect = getAcceleration(cube, residual);
    VecDestroy(&residual);
    return defect;
  }

  /// @brief The same with the divergence of the mesh velocity at the new time.
  Real getNewDivergenceDefect(Real timeStep)
  {
    MovingCube cube(timeStep);
    MovingCube::VectorField uniform(cube.uh);
    uniform = VectorFunction(0.8, -0.5, 0.3);

    PETSc::Variational::TrialFunction u(cube.uh);
    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::BilinearForm a(u, v);
    PETSc::Variational::LinearForm l(v);
    a = (Density / timeStep) * exact(Integral(u, v)) +
      Density * exact(Integral(Mult(Jacobian(u), uniform - cube.w), v)) +
      0.5 * Density *
        exact(Integral((Div(uniform) - 2.0 * Div(cube.w)) * Dot(u, v)));
    l = (Density / timeStep) * exact(Integral(uniform, v));
    l.assemble();
    cube.move();
    a.assemble();
    ::Vec residual = getResidual(a.getOperator(), l.getVector(), uniform);
    const Real defect = getAcceleration(cube, residual);
    VecDestroy(&residual);
    return defect;
  }

  TEST(Copos_MovingMesh, UniformFlow)
  {
    // Relative to the inertia of the flow, of order one over the step.
    const Real defect = getUniformFlowDefect(TimeStep);
    EXPECT_LT(defect, Rounding / TimeStep);
    const Real coarse = getNewDivergenceDefect(TimeStep);
    const Real fine = getNewDivergenceDefect(TimeStep / 2);
    EXPECT_GT(fine, 1e-2);
    EXPECT_NEAR(std::log2(coarse / fine), 1, OrderTolerance);
    record(defect, coarse, fine);
  }

  /**
   * @brief Defect of the energy balance of a step, relative to its power.
   * @param[in] averaged Whether the wall moves with @ref meshTransport.
   */
  Real getEnergyDefect(Real timeStep, bool averaged)
  {
    MovingCube cube(timeStep);
    MovingCube::VectorField velocity(cube.uh);
    MovingCube::VectorField velocityOld(cube.uh);
    velocity = wave(1.0, 2.1, 1.3);
    velocityOld = wave(0.7, 1.2, 2.3);
    const auto increment = velocity - velocityOld;
    const Real energyOld = cube.integrate(Dot(velocityOld, velocityOld)) -
      cube.integrate(Dot(increment, increment));
    cube.move();
    const Real energy = cube.integrate(Dot(velocity, velocity));

    const Heart::GalerkinStep step(
      velocityOld, cube.w, Density, timeStep, [](Real) { return Real(0); });
    const auto normal = BoundaryNormal(cube.mesh);
    const auto transport = Copos::Flow::meshTransport(cube.w, timeStep);
    PETSc::Variational::TrialFunction u(cube.uh);
    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::BilinearForm a(u, v);
    PETSc::Variational::LinearForm l(v);
    const auto flow = Heart::FlowBilinearIntegrator(step, u, v);
    if (averaged)
    {
      a = flow -
        0.5 * Density *
          exact(BoundaryIntegral(Dot(velocityOld - transport, normal) * Dot(u, v)));
    }
    else
    {
      a = flow -
        0.5 * Density *
          exact(BoundaryIntegral(Dot(velocityOld - cube.w, normal) * Dot(u, v)));
    }
    l = Heart::FlowLinearIntegrator(step, v);
    a.assemble();
    l.assemble();
    ::Vec residual = getResidual(a.getOperator(), l.getVector(), velocity);
    PetscScalar power = 0;
    VecDot(residual, velocity.getData(), &power);
    VecDestroy(&residual);
    const Real expected = Density * (energy - energyOld) / (2 * timeStep);
    return std::abs(PetscRealPart(power) - expected) / (Density * energy);
  }

  TEST(Copos_MovingMesh, WallFlux)
  {
    const Real defect = getEnergyDefect(TimeStep, true);
    EXPECT_LT(defect, Rounding / TimeStep);
    const Real coarse = getEnergyDefect(TimeStep, false);
    const Real fine = getEnergyDefect(TimeStep / 2, false);
    EXPECT_GT(fine, 1e-3);
    EXPECT_NEAR(std::log2(coarse / fine), 1, OrderTolerance);
    record(defect, coarse, fine);
  }

  TEST(Copos_MovingMesh, RobinPair)
  {
    MovingCube cube(TimeStep);
    cube.move();
    const auto inverseStretch = cube.getInverseStretch();
    MovingCube::VectorField wall(cube.uh);
    wall = VectorFunction(D, [](const Point& x) {
      return Math::SpatialVector<Real>{
        {1 + x(0) - 2 * x(1), 0.5 - x(2) + x(0), 3 * x(1) - x(2)}};
    });

    PETSc::Variational::TrialFunction u(cube.uh);
    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::BilinearForm a(u, v);
    PETSc::Variational::LinearForm l(v);
    const auto reaction = BoundaryIntegral(inverseStretch * Dot(u, v));
    const auto load = BoundaryIntegral(inverseStretch * wall, v);
    const auto getDefect = [&] {
      a.assemble();
      l.assemble();
      ::Vec residual = getResidual(a.getOperator(), l.getVector(), wall);
      PetscReal norm = 0, scale = 0;
      VecNorm(residual, NORM_INFINITY, &norm);
      VecNorm(l.getVector(), NORM_INFINITY, &scale);
      VecDestroy(&residual);
      return norm / scale;
    };

    a = exact(reaction);
    l = exact(load);
    const Real defect = getDefect();
    EXPECT_LT(defect, Rounding);

    a = reaction;
    l = load;
    const Real control = getDefect();
    EXPECT_GT(control, 1e-2);
    record(defect, control);
  }

  TEST(Copos_MovingMesh, PressureTraction)
  {
    constexpr Real Pressure = 1e4;
    constexpr Attribute Interface = 2;
    MovingCube cube(TimeStep);
    cube.move();
    for (auto face = cube.mesh.getBoundary(); face; ++face)
      cube.mesh.setAttribute({D - 1, face->getIndex()}, Interface);
    const auto inverseStretch = cube.getInverseStretch();
    const auto normal = BoundaryNormal(cube.mesh);
    MovingCube::VectorField traction(cube.uh);

    PETSc::Variational::TestFunction v(cube.uh);
    PETSc::Variational::LinearForm load(v), pressureLoad(v), weight(v);
    load = exact(BoundaryIntegral(inverseStretch * traction, v));
    pressureLoad = exact(BoundaryIntegral(Pressure * normal, v));
    weight = exact(BoundaryIntegral(inverseStretch * VectorFunction(1, 1, 1), v));
    pressureLoad.assemble();
    weight.assemble();
    const auto getDefect = [&] {
      load.assemble();
      VecAXPY(load.getVector(), -1, pressureLoad.getVector());
      PetscReal norm = 0, scale = 0;
      VecNorm(load.getVector(), NORM_INFINITY, &norm);
      VecNorm(pressureLoad.getVector(), NORM_INFINITY, &scale);
      return norm / scale;
    };

    Copos::Flow::setPressureTraction(
      traction, Pressure, normal, inverseStretch, Interface);
    const Real defect = getDefect();
    EXPECT_LT(defect, 1e-10);

    // PETSc sets the quotients of the inner nodes, 0 / 0, to zero.
    VecPointwiseDivide(traction.getData(), pressureLoad.getVector(), weight.getVector());
    const Real control = getDefect();
    EXPECT_GT(control, 0.05);
    record(defect, control);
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

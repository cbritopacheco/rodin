/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file SubscaleRecursionTest.cpp
 * @brief The dynamic subscale of @ref SplitSubscales on any number of processes.
 *
 * The velocity subscale of a cell obeys, with
 * @f$R=\nabla u^{n+1}\,(u^n-w)-\Pi[\cdot]@f$ the orthogonal part of the
 * convection,
 * @f[
 *   \tilde u^{n+1}=\tau\rho\left(\tilde u^n/\Delta t-\bar R\right).
 * @f]
 *
 * **Exact recursion.** Under a uniform transport the convection of a linear
 * velocity is uniform. The first subscale of a fluid at rest is its full
 * response, @f$\tilde u^1=-\tau_0\rho\bar R@f$. Transported by itself, the linear
 * velocity has a linear convection, which its projection reproduces: the next
 * subscales decay geometrically,
 * @f$\tilde u^{n+1}=(\tau\rho/\Delta t)\,\tilde u^n@f$. A recursion without
 * memory would give zero from the second step on.
 *
 * **Partition.** The subscales and the three projections of a general flow with
 * a mesh velocity agree on the distributed mesh, cell by cell and with its
 * ghosts, with the ones that every process computes alone on the whole mesh.
 *
 * **Storage.** @f$R@f$ is orthogonal to the finite element space. With one
 * parameter @f$\tau@f$ on the mesh, a subscale stored as its projection onto that
 * space would be zero, however large its means on the cells are. This is the
 * negative control of the storage per cell.
 *
 * Run it on one and on two processes:
 *
 *   mpiexec -n 2 SubscaleRecursionTest
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Geometry/BalancedCompactPartitioner.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "../Maximum.h"
#include "Copos/Flow/SplitSubscales.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples;

namespace
{
  constexpr size_t D = 3;
  constexpr Real Density = 1.3;
  constexpr Real TimeStep = 0.05;

  /**
   * @brief Relative bound of the identities.
   *
   * An error of the projections enters the subscales directly, so main solves
   * them to rounding.
   */
  constexpr Real Tolerance = 1e-11;

  /// @brief Context owned by main; the distributed meshes borrow it.
  const Context::MPI* context = nullptr;

  Mesh<Context::Local> makeLocalMesh()
  {
    Mesh<Context::Local> mesh;
    mesh = mesh.UniformGrid(Polytope::Type::Tetrahedron, {5, 5, 5});
    mesh.scale(1.0 / 4.0);
    auto& connectivity = mesh.getConnectivity();
    connectivity.compute(D, D);
    connectivity.compute(D, 0);
    connectivity.compute(D, D - 1);
    connectivity.compute(D - 1, D);
    connectivity.compute(D - 1, 0);
    connectivity.compute(D - 1, 1);
    connectivity.compute(1, 0);
    return mesh;
  }

  Mesh<Context::MPI> makeDistributedMesh()
  {
    const auto& world = context->getCommunicator();
    Sharder<Context::MPI> sharder(*context);
    if (world.rank() == 0)
    {
      auto mesh = makeLocalMesh();
      BalancedCompactPartitioner partitioner(mesh);
      partitioner.partition(static_cast<size_t>(world.size()));
      sharder.shard(partitioner);
      sharder.scatter(0);
    }
    return sharder.gather(0);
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

  /// @brief Fields and subscales on one mesh, whole or distributed.
  template <class MeshType>
  struct Flow
  {
    using VectorFES = H1<1, Math::SpatialVector<Real>, MeshType>;
    using ScalarFES = H1<1, Real, MeshType>;
    using VectorField = PETSc::Variational::GridFunction<VectorFES>;
    using ScalarField = PETSc::Variational::GridFunction<ScalarFES>;
    using Subscales = Heart::SplitSubscales<VectorField, ScalarField, VectorField>;

    static Heart::SplitSubscalesParameters getParameters()
    {
      Heart::SplitSubscalesParameters parameters;
      parameters.density = Density;
      parameters.timeStep = TimeStep;
      parameters.pressureScale = 1;
      parameters.viscosity = [](Real) { return 0.07; };
      return parameters;
    }

    MeshType mesh;
    VectorFES uh{std::integral_constant<size_t, 1>{}, mesh, D};
    ScalarFES ph{std::integral_constant<size_t, 1>{}, mesh};
    VectorField u{uh};
    VectorField uOld{uh};
    VectorField w{uh};
    ScalarField p{ph};
    Subscales subscales{getParameters(), ph, uh};

    explicit Flow(MeshType&& source)
      : mesh(std::move(source))
    {
      p = 0.0;
      w = VectorFunction(0.0, 0.0, 0.0);
    }

    void advance()
    {
      subscales.setTransport(uOld, w);
      subscales.advance(uOld, u, p, w);
    }

    /// @brief A flow whose velocity, pressure and mesh velocity all vary.
    void setGeneralStep(int step)
    {
      const Real t = TimeStep * step;
      uOld = wave(1 + t, 1.2, 2.3);
      u = wave(1 + t + TimeStep, 2.1, 1.3);
      w = wave(0.6 - t, 1.7, 0.9);
      p = [t](const Point& x) { return std::sin(2 * x(0) + x(1) + t * x(2)); };
    }
  };

  /// @brief Checks a relative defect and writes it once.
  void expectRounding(const char* name, Real defect)
  {
    EXPECT_LT(defect, Tolerance) << name;
    if (context->getCommunicator().rank() == 0)
      std::cout << name << ' ' << defect << '\n';
  }

  using Copos::Benchmarks::Maximum;

  /// @brief Largest value of a function of the local cells, on all processes.
  template <class MeshType, class Function>
  Real getMaximum(const MeshType& mesh, const Function& f)
  {
    Real value = 0;
    for (auto cell = mesh.getCell(); cell; ++cell)
      value = Maximum{}(value, static_cast<Real>(f(*cell)));
    return boost::mpi::all_reduce(context->getCommunicator(), value, Maximum{});
  }

  // One cell of one process is enough to fail a test.
  TEST(Copos_SubscaleRecursion, CellThatIsNotANumberFails)
  {
    const auto mesh = makeDistributedMesh();
    const bool last =
      context->getCommunicator().rank() == context->getCommunicator().size() - 1;
    const Real maximum = getMaximum(mesh, [&](const Polytope& cell) {
      return last && cell.getIndex() == 1 ? std::numeric_limits<Real>::quiet_NaN() : 0;
    });
    EXPECT_FALSE(maximum < Tolerance);
    EXPECT_FALSE(maximum > 0);
  }

  TEST(Copos_SubscaleRecursion, ExactRecursion)
  {
    constexpr int Steps = 5;
    Flow flow(makeDistributedMesh());
    const auto& subscales = flow.subscales;
    flow.uOld = VectorFunction(1.0, 1.0, 1.0);
    flow.u = VectorFunction(D, [](const Point& x) {
      return Math::SpatialVector<Real>{{x(0), 2 * x(0), 3 * x(0)}};
    });
    flow.subscales.setTransport(flow.uOld, flow.w);
    const Real response = Density * subscales.getConvectionParameter(0);
    flow.advance();
    // The linear velocity transports itself from the second step on.
    flow.uOld.setData(flow.u.getData());
    for (int n = 1; n < Steps; ++n)
      flow.advance();

    const Real error = getMaximum(flow.mesh, [&](const Polytope& cell) {
      const Real decay =
        std::pow(subscales.getConvectionParameter(cell.getIndex()) * Density / TimeStep,
          Steps - 1);
      Real value = 0;
      for (size_t c = 0; c < D; ++c)
      {
        const Real exact = -response * static_cast<Real>(c + 1) * decay;
        value = Maximum{}(
          value, std::abs(subscales.getSubscale(cell.getIndex())[c] / exact - 1));
      }
      return value;
    });
    expectRounding("recursion", error);
  }

  TEST(Copos_SubscaleRecursion, Partition)
  {
    Flow flow(makeDistributedMesh());
    Flow whole(makeLocalMesh());
    for (int step = 0; step < 3; ++step)
    {
      flow.setGeneralStep(step);
      whole.setGeneralStep(step);
      flow.advance();
      whole.advance();
    }
    const auto& map = flow.mesh.getShard().getPolytopeMap(D).left;
    const auto compare = [&](const auto& evaluate) {
      Real scale = 0;
      const Real error = getMaximum(flow.mesh, [&](const Polytope& cell) {
        const auto twin = whole.mesh.getCell(map.at(cell.getIndex()));
        const auto actual = evaluate(flow, cell);
        const auto expected = evaluate(whole, *twin);
        scale = Maximum{}(scale, expected.norm());
        return (actual - expected).norm();
      });
      EXPECT_GT(scale, 0);
      return error / scale;
    };
    // The centroid sees every vertex of the cell, ghosts included.
    const auto atCentroid = [](const auto& field, const Polytope& cell) {
      const auto& qf = QF::QuadratureFormula::get(1, cell.getGeometry());
      return field.getValue(IntegrationPoint(cell.getQuadrature(qf), 0));
    };
    const auto toVector = [](const auto& value) {
      return Math::Vector<Real>{{value(0), value(1), value(2)}};
    };
    expectRounding("subscale", compare([](const auto& f, const Polytope& cell) {
      const auto& value = f.subscales.getSubscale(cell.getIndex());
      return Math::Vector<Real>{{value[0], value[1], value[2]}};
    }));
    expectRounding("convection", compare([&](const auto& f, const Polytope& cell) {
      return toVector(atCentroid(f.subscales.getConvection(), cell));
    }));
    expectRounding("divergence", compare([&](const auto& f, const Polytope& cell) {
      return Math::Vector<Real>{{atCentroid(f.subscales.getDivergence(), cell)}};
    }));
    expectRounding("pressure", compare([&](const auto& f, const Polytope& cell) {
      return toVector(atCentroid(f.subscales.getPressureGradient(), cell));
    }));
  }

  TEST(Copos_SubscaleRecursion, Storage)
  {
    Flow flow(makeDistributedMesh());
    const auto& subscales = flow.subscales;
    // The mesh follows the fluid up to a uniform transport.
    flow.u = wave(1.0, 2.1, 1.3);
    flow.uOld.setData(flow.u.getData());
    flow.w = flow.u - VectorFunction(1.0, 1.0, 1.0);
    flow.advance();

    // Its cells are equal, so the parameter is the same in all of them.
    const Real tau = subscales.getConvectionParameter(0);
    EXPECT_LT(getMaximum(flow.mesh,
                [&](const Polytope& cell) {
                  return std::abs(
                    subscales.getConvectionParameter(cell.getIndex()) / tau - 1);
                }),
      1e-12);

    PETSc::Variational::TestFunction v(flow.uh);
    PETSc::Variational::LinearForm convection(v), residual(v);
    const auto acceleration = Mult(Jacobian(flow.u), flow.u - flow.w);
    convection = Integral(acceleration, v);
    residual = Integral(acceleration - subscales.getConvection(), v);
    convection.assemble();
    residual.assemble();
    PetscReal scale = 0, projected = 0;
    VecNorm(convection.getVector(), NORM_2, &scale);
    VecNorm(residual.getVector(), NORM_2, &projected);
    expectRounding("projected subscale", projected / scale);

    // The recursion keeps the means: its second step adds the one of R.
    const Real decay = tau * Density / TimeStep;
    std::vector<std::array<Real, 3>> before;
    for (auto cell = flow.mesh.getCell(); cell; ++cell)
      before.push_back(subscales.getSubscale(cell->getIndex()));
    flow.advance();
    const Real mean = getMaximum(flow.mesh, [&](const Polytope& cell) {
      const Index k = cell.getIndex();
      return std::abs(subscales.getSubscale(k)[0] - decay * before[k][0]) /
        (tau * Density);
    });
    EXPECT_GT(mean, 0.1);
    if (context->getCommunicator().rank() == 0)
      std::cout << "mean on a cell " << mean << '\n';
  }
}

int main(int argc, char** argv)
{
  const boost::mpi::environment environment(argc, argv);
  const boost::mpi::communicator world;
  const Context::MPI mpi(environment, world);
  context = &mpi;
  ::testing::InitGoogleTest(&argc, argv);
  PetscErrorCode ierr = PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  if (ierr != PETSC_SUCCESS)
    return 1;
  ierr = PetscOptionsSetValue(PETSC_NULLPTR, "-split_subscales_ksp_rtol", "1e-14");
  if (ierr != PETSC_SUCCESS)
    return 1;
  const int result = RUN_ALL_TESTS();
  ierr = PetscFinalize();
  return ierr == PETSC_SUCCESS ? result : 1;
}

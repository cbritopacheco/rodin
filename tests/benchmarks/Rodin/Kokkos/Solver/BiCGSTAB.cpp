/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file
 * @brief Wall-time benchmark of the device BiCGSTAB solver on a fixed system.
 *
 * The system is assembled before timing and each solve starts from zero. The
 * counters solver_iterations and relative_residual compare the numerics of two
 * versions.
 */
#include <benchmark/benchmark.h>

#include <Rodin/Geometry.h>
#include <Rodin/Kokkos.h>
#include <Rodin/Kokkos/Solver.h>
#include <Rodin/Variational.h>

#include "unit/Rodin/Kokkos/TestContext.h"

namespace Rodin::Tests::Benchmarks
{
  /// @brief Whether a solve failed, which fails the process.
  bool biCGSTABFailed = false;

  /**
   * @brief Times the solve of a reaction-diffusion system.
   * @param state Benchmark state, whose first range is the vertex count per axis.
   */
  void reactionDiffusion(benchmark::State& state)
  {
    using namespace Rodin::Variational;
    using BenchmarkContext = Rodin::Tests::Unit::TestContext;
    const size_t n = state.range(0);
    auto source = Geometry::Mesh<Context::Local>::UniformGrid(
      Geometry::Polytope::Type::Tetrahedron, {n, n, n});
    source.scale(Real(1) / Real(n - 1));
    const Geometry::Mesh<BenchmarkContext> mesh(BenchmarkContext{}, source);
    P1 space(mesh);
    TrialFunction u(space);
    TestFunction v(space);
    Problem problem(u, v);
    problem = Integral(Grad(u), Grad(v)) + Integral(u, v) - Integral(RealFunction(1), v);
    problem.assemble();
    auto& system = problem.getLinearSystem();
    // A load varying between the vertices excites every scale of the operator.
    Math::Vector<Real> load(static_cast<Eigen::Index>(space.getSize()));
    for (Eigen::Index i = 0; i < load.size(); ++i)
      load(i) = std::sin(Real(0.7) * i);
    system.getVector().upload(load);
    Solver::BiCGSTAB solver(problem);
    solver.setTolerance(1e-10).setMaxIterations(2000);
    for (auto _ : state)
    {
      system.getSolution().setZero();
      solver.solve(system);
      ::Kokkos::fence("Rodin benchmark solve");
      if (!solver.success())
      {
        biCGSTABFailed = true;
        state.SkipWithError("BiCGSTAB did not converge");
        break;
      }
    }
    state.counters["solver_iterations"] =
      static_cast<double>(solver.getIterationNumber());
    state.counters["relative_residual"] = solver.getError();
    state.counters["dofs"] = static_cast<double>(space.getSize());
  }

  BENCHMARK(reactionDiffusion)
    ->Name("Kokkos/BiCGSTAB/ReactionDiffusion/P1/Tetrahedron")
    ->Arg(17)
    ->Arg(33)
    ->Arg(49)
    ->UseRealTime()
    ->Unit(benchmark::kMillisecond);
}

/**
 * @brief Runs the benchmarks within the lifetime of the Kokkos runtime.
 * @param argc Number of command-line arguments.
 * @param argv Command-line argument array.
 * @return Zero when every solve converged.
 */
int main(int argc, char** argv)
{
  int status = 0;
  {
    ::Kokkos::ScopeGuard runtime(argc, argv);
    benchmark::Initialize(&argc, argv);
    if (benchmark::ReportUnrecognizedArguments(argc, argv))
      return 1;
    benchmark::RunSpecifiedBenchmarks();
    benchmark::Shutdown();
    status = Rodin::Tests::Benchmarks::biCGSTABFailed ? 1 : 0;
  }
  Rodin::Tests::Unit::exitTestProcess(status);
}

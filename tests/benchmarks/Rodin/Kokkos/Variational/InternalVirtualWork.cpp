/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file
 * @brief Wall-time benchmarks of the device hyperelastic tangents and residuals.
 *
 * Meshes, spaces, quadrature tables and entry buffers are prepared before
 * timing, and each iteration ends with a fence. The counter entry_norm is the
 * norm of the result, to compare the numerics of two versions.
 */
#include <benchmark/benchmark.h>

#include <cmath>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/Kokkos.h>
#include <Rodin/Solid.h>
#include <Rodin/Variational.h>

#include "unit/Rodin/Kokkos/TestContext.h"

namespace Rodin::Tests::Benchmarks
{
  using namespace Rodin::Variational;
  using BenchmarkContext = Rodin::Tests::Unit::TestContext;
  using BenchmarkMemorySpace = Rodin::Tests::Unit::TestMemorySpace;
  using DeviceMesh = Geometry::Mesh<BenchmarkContext>;
  using HostMesh = Geometry::Mesh<Context::Local>;
  using Polytope = Geometry::Polytope;
  using DeviceValues = ::Kokkos::View<Real*, BenchmarkMemorySpace>;
  using DeviceIndices = ::Kokkos::View<Index*, BenchmarkMemorySpace>;

  /// @brief Whether a case failed its numerical check, which fails the process.
  bool internalVirtualWorkFailed = false;

  /// @brief Timed operation.
  enum class Operation
  {
    /// Local matrices of every cell.
    IntegrateTangent,
    /// Repeated assembly of the global matrix.
    AssembleTangent,
    /// Local vectors of every cell.
    IntegrateResidual
  };

  /// @brief Squares the entries of a device array.
  struct SquaredNorm
  {
    /// @brief Device array.
    DeviceValues values;

    /// @param i Entry index. @param sum Accumulator.
    KOKKOS_INLINE_FUNCTION void operator()(size_t i, Real& sum) const
    {
      sum += values(i) * values(i);
    }
  };

  /**
   * @brief Norm of a device array.
   * @param values Device array.
   * @return Euclidean norm.
   */
  Real getNorm(const DeviceValues& values)
  {
    Real sum = 0;
    ::Kokkos::parallel_reduce("Rodin benchmark norm",
      ::Kokkos::RangePolicy<Rodin::Tests::Unit::TestExecutionSpace>(0, values.extent(0)),
      SquaredNorm{values}, sum);
    return std::sqrt(sum);
  }

  /**
   * @brief Uniform mesh of the unit box, with the incidences of the H1 spaces.
   * @param geometry Cell geometry.
   * @param n Number of vertices along each axis.
   * @return Host mesh.
   */
  HostMesh makeMesh(Polytope::Type geometry, size_t n)
  {
    const size_t d = Polytope::Traits(geometry).getDimension();
    auto mesh = HostMesh::UniformGrid(geometry, Array<size_t>::Constant(d, n));
    mesh.scale(Real(1) / Real(n - 1));
    for (size_t k = d; k > 0; --k)
      mesh.getConnectivity().compute(k, k - 1);
    mesh.getConnectivity().compute(d - 1, d);
    return mesh;
  }

  /**
   * @brief Times an operation on the internal virtual work.
   * @tparam Degree Degree of the displacement, trial and test spaces.
   * @tparam Law Hyperelastic law.
   * @param state Benchmark state, whose first range is the vertex count per axis.
   * @param law Hyperelastic law.
   * @param geometry Cell geometry.
   * @param operation Timed operation.
   */
  template <size_t Degree, class Law>
  void internalVirtualWork(
    benchmark::State& state, const Law& law, Polytope::Type geometry, Operation operation)
  {
    const auto source = makeMesh(geometry, state.range(0));
    const DeviceMesh mesh(BenchmarkContext{}, source);
    const size_t d = mesh.getSpaceDimension();
    const auto space = [&] {
      if constexpr (Degree == 1)
        return P1(mesh, d);
      else
        return H1(std::integral_constant<size_t, Degree>{}, mesh, d);
    }();
    GridFunction displacement(space);
    Math::Vector<Real> coefficients(static_cast<Eigen::Index>(space.getSize()));
    for (Eigen::Index i = 0; i < coefficients.size(); ++i)
      coefficients(i) = Real(0.01) / state.range(0) * std::sin(Real(0.7) * i);
    displacement.getData().upload(coefficients);
    TrialFunction u(space);
    TestFunction v(space);
    const auto work = Solid::InternalVirtualWork(law, displacement);

    // A run prepares its operation, times it and returns the norm of its entries.
    const auto run = [&](const auto& compute, const auto& getEntries) {
      compute();
      ::Kokkos::fence("Rodin benchmark warm-up");
      const Real expected = getNorm(getEntries());
      for (auto _ : state)
      {
        compute();
        ::Kokkos::fence("Rodin benchmark operation");
      }
      const Real norm = getNorm(getEntries());
      if (!std::isfinite(norm) || norm == 0 || norm != expected)
      {
        internalVirtualWorkFailed = true;
        state.SkipWithError("The entries vanish, are not finite or are not repeatable");
      }
      state.counters["entry_norm"] = norm;
    };

    if (operation == Operation::AssembleTangent)
    {
      BilinearForm form(u, v);
      form = work.Tangent(u, v);
      run([&] { form.assemble(); }, [&] { return form.getOperator().getValues(); });
    }
    else if (operation == Operation::IntegrateTangent)
    {
      auto tangent = work.Tangent(u, v);
      const DeviceValues values("Rodin benchmark tangent", tangent.prepare(false));
      run([&] { tangent.fill(values, 0, 1, false, DeviceIndices(), DeviceIndices()); },
        [&] { return values; });
    }
    else
    {
      auto residual = work.Residual(v);
      const DeviceValues values("Rodin benchmark residual", residual.prepare());
      run([&] { residual.fill(values, 0, 1, false, DeviceIndices()); },
        [&] { return values; });
    }
    state.counters["cells"] = static_cast<double>(mesh.getCellCount());
    state.counters["dofs"] = static_cast<double>(space.getSize());
  }

  /**
   * @brief Registers the operations of a law on a space.
   * @tparam Degree Degree of the spaces.
   * @tparam Law Hyperelastic law.
   * @param law Hyperelastic law.
   * @param name Name of the law.
   * @param geometry Cell geometry.
   * @param shape Name of the geometry.
   * @param n Number of vertices along each axis.
   */
  template <size_t Degree, class Law>
  void registerCases(const Law& law, const std::string& name, Polytope::Type geometry,
    const std::string& shape, size_t n)
  {
    for (const auto& [operation, label] :
      {std::pair{Operation::IntegrateTangent, "Tangent/Integrate"},
        std::pair{Operation::AssembleTangent, "Tangent/Assemble"},
        std::pair{Operation::IntegrateResidual, "Residual/Integrate"}})
    {
      benchmark::RegisterBenchmark("Kokkos/InternalVirtualWork/" + std::string(label) +
          "/" + name + "/P" + std::to_string(Degree) + "/" + shape,
        [law, geometry, operation](benchmark::State& state) {
          internalVirtualWork<Degree>(state, law, geometry, operation);
        })
        ->Arg(static_cast<int64_t>(n))
        ->UseRealTime()
        ->Unit(benchmark::kMillisecond);
    }
  }

  /**
   * @brief Registers every space of a law.
   * @tparam Law Hyperelastic law.
   * @param law Hyperelastic law.
   * @param name Name of the law.
   */
  template <class Law>
  void registerLaw(const Law& law, const std::string& name)
  {
    registerCases<1>(law, name, Polytope::Type::Tetrahedron, "Tetrahedron", 21);
    registerCases<2>(law, name, Polytope::Type::Tetrahedron, "Tetrahedron", 9);
    registerCases<1>(law, name, Polytope::Type::Hexahedron, "Hexahedron", 21);
    registerCases<2>(law, name, Polytope::Type::Hexahedron, "Hexahedron", 7);
  }
}

/**
 * @brief Runs the benchmarks within the lifetime of the Kokkos runtime.
 * @param argc Number of command-line arguments.
 * @param argv Command-line argument array.
 * @return Zero when every numerical check passed.
 */
int main(int argc, char** argv)
{
  namespace Benchmarks = Rodin::Tests::Benchmarks;
  int status = 0;
  {
    ::Kokkos::ScopeGuard runtime(argc, argv);
    benchmark::Initialize(&argc, argv);
    if (benchmark::ReportUnrecognizedArguments(argc, argv))
      return 1;
    Benchmarks::registerLaw(Rodin::Solid::NeoHookean(1.2, 0.8), "NeoHookean");
    Benchmarks::registerLaw(Rodin::Solid::MooneyRivlin(0.3, 0.1, 2.5), "MooneyRivlin");
    benchmark::RunSpecifiedBenchmarks();
    benchmark::Shutdown();
    status = Benchmarks::internalVirtualWorkFailed ? 1 : 0;
  }
  Rodin::Tests::Unit::exitTestProcess(status);
}

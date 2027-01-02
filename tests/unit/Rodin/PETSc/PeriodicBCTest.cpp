/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/** @file @brief Periodic problems of the PETSc assemblers against the Eigen solution. */
#include <gtest/gtest.h>
#include <petsc.h>
#include <array>
#include <cmath>
#include <functional>
#include <vector>
#include <Rodin/Geometry.h>
#include <Rodin/Solver/SparseLU.h>
#include <Rodin/Variational.h>
#include <Rodin/PETSc.h>
#ifdef RODIN_USE_MPI
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>
#include <Rodin/Geometry/BalancedCompactPartitioner.h>
#include <Rodin/MPI/Context/MPI.h>
#include <Rodin/MPI/Geometry/Mesh.h>
#include <Rodin/MPI/Geometry/Sharder.h>
#include <Rodin/MPI/Variational/P1.h>
#endif

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief Number of nodes on each side of the unit square.
  constexpr size_t Side = 7;

  /// @brief Triangulated unit square.
  LocalMesh getSquare()
  {
    auto mesh = LocalMesh::UniformGrid(Polytope::Type::Triangle, {Side, Side});
    mesh.scale(Real(1) / Real(Side - 1));
    mesh.getConnectivity().compute(2, 2);
    mesh.getConnectivity().compute(2, 0);
    return mesh;
  }

  /// @brief Degree of freedom of each node of the grid, row by row; collective.
  template <class Space>
  std::vector<Index> getNodes(const Space& space, MPI_Comm communicator)
  {
    std::vector<Index> nodes(Side * Side, 0);
    for (auto it = space.getMesh().getVertex(); it; ++it)
    {
      const auto x = it->getCoordinates();
      nodes[std::lround(x(1) * (Side - 1)) * Side + std::lround(x(0) * (Side - 1))] =
        space.getDOFs(0, it->getIndex())[0];
    }
    MPI_Allreduce(MPI_IN_PLACE, nodes.data(), static_cast<int>(nodes.size()),
      MPI_UNSIGNED_LONG, MPI_MAX, communicator);
    return nodes;
  }

  /// @brief Identifies the last column and the last row of nodes with the first ones.
  IndexMap<IndexSet> getPairs(const std::vector<Index>& nodes)
  {
    IndexMap<IndexSet> pairs;
    for (size_t k = 0; k < nodes.size(); ++k)
    {
      const size_t master = (k / Side) % (Side - 1) * Side + (k % Side) % (Side - 1);
      if (master != k)
        pairs[nodes[k]].insert(nodes[master]);
    }
    return pairs;
  }

  /// @brief Load whose values are not periodic.
  template <class Scalar = PetscScalar>
  auto getLoad()
  {
    const auto load = [](const Point& x) { return Scalar(x.x() * x.x() + 3 * x.y()); };
    if constexpr (std::is_same_v<Scalar, Complex>)
      return ComplexFunction(load);
    else
      return RealFunction(load);
  }

  /// @brief Problem of a periodic field.
  template <class U, class V>
  auto getBody(const U& u, const V& v, const IndexMap<IndexSet>& pairs)
  {
    return Integral(Grad(u), Grad(v)) + Integral(u, v) - Integral(getLoad(), v) +
      PeriodicBC(u, pairs);
  }

  /// @brief Problem of a free field coupled to a periodic one.
  template <class U, class P, class V, class Q>
  auto getBody(
    const U& u, const P& p, const V& v, const Q& q, const IndexMap<IndexSet>& pairs)
  {
    return getBody(p, q, pairs) + Integral(Grad(u), Grad(v)) + Integral(u, v) -
      Integral(p, v) + Integral(u, q) - Integral(getLoad(), v);
  }

  /// @brief Solves a system and compares some rows of the solution; collective.
  template <class Expected>
  void checkSolution(PETSc::Math::LinearSystem& system, const std::vector<PetscInt>& rows,
    const Expected& expected)
  {
    ::KSP ksp;
    ASSERT_EQ(KSPCreate(system.getCommunicator(), &ksp), PETSC_SUCCESS);
    KSPSetOperators(ksp, system.getOperator(), system.getOperator());
    KSPSetTolerances(ksp, 1e-14, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
    KSPGMRESSetRestart(ksp, 2 * Side * Side);
    ASSERT_EQ(KSPSolve(ksp, system.getVector(), system.getSolution()), PETSC_SUCCESS);
    KSPDestroy(&ksp);
    PetscInt begin, end;
    VecGetOwnershipRange(system.getSolution(), &begin, &end);
    for (size_t k = 0; k < rows.size(); ++k)
    {
      if (rows[k] < begin || end <= rows[k])
        continue;
      PetscScalar value;
      VecGetValues(system.getSolution(), 1, &rows[k], &value);
      EXPECT_LT(PetscAbsScalar(value - expected[k]), 1e-10);
    }
  }

  /// @brief A periodic field has the values of the Eigen solution; collective.
  template <template <class, class> class Backend, class Space>
  void checkField(const Space& space, MPI_Comm communicator)
  {
    const auto mesh = getSquare();
    P1<PetscScalar> reference(mesh);
    const auto expected = getNodes(reference, PETSC_COMM_SELF);
    TrialFunction w(reference);
    TestFunction z(reference);
    Problem problem(w, z);
    problem = getBody(w, z, getPairs(expected));
    Solver::SparseLU(problem).solve();

    const auto nodes = getNodes(space, communicator);
    PETSc::Variational::TrialFunction u(space);
    PETSc::Variational::TestFunction v(space);
    using System = PETSc::Math::LinearSystem;
    using ProblemType = Problem<System, decltype(u), decltype(v)>;
    using Body = typename ProblemType::ProblemBodyType;
    Body body = getBody(u, v, getPairs(nodes));
    Assembly::ProblemAssemblyInput<Body, decltype(u), decltype(v)> input(body, u, v);
    System system(communicator);
    Backend<System, ProblemType>().execute(system, input);

    std::vector<PetscInt> rows;
    std::vector<PetscScalar> values;
    for (size_t k = 0; k < nodes.size(); ++k)
    {
      rows.push_back(static_cast<PetscInt>(nodes[k]));
      values.push_back(w.getSolution().getData()[expected[k]]);
    }
    checkSolution(system, rows, values);
  }

  /// @brief A periodic second field has the values of the Eigen solution; collective.
  template <template <class, class> class Backend, class Space>
  void checkSecondField(const Space& space, MPI_Comm communicator,
    const PETSc::Assembly::FieldLayout& rowOf = {})
  {
    const auto mesh = getSquare();
    P1<PetscScalar> reference(mesh);
    const auto expected = getNodes(reference, PETSC_COMM_SELF);
    TrialFunction w(reference), r(reference);
    TestFunction z(reference), s(reference);
    Problem problem(w, r, z, s);
    problem = getBody(w, r, z, s, getPairs(expected));
    Solver::SparseLU(problem).solve();

    const auto nodes = getNodes(space, communicator);
    PETSc::Variational::TrialFunction u(space), p(space);
    PETSc::Variational::TestFunction v(space), q(space);
    using System = PETSc::Math::LinearSystem;
    using ProblemType =
      Problem<System, decltype(u), decltype(p), decltype(v), decltype(q)>;
    using Body = typename ProblemType::ProblemBodyType;
    Body body = getBody(u, p, v, q, getPairs(nodes));
    constexpr size_t size = Side * Side;
    Tuple<std::reference_wrapper<decltype(u)>, std::reference_wrapper<decltype(p)>>
      trials(std::ref(u), std::ref(p));
    Tuple<std::reference_wrapper<decltype(v)>, std::reference_wrapper<decltype(q)>> tests(
      std::ref(v), std::ref(q));
    std::array<size_t, 2> offsets{0, size};
    boost::bimap<FormLanguage::Base::UUID, size_t> trialMap, testMap;
    trialMap.insert({u.getUUID(), 0});
    trialMap.insert({p.getUUID(), 1});
    testMap.insert({v.getUUID(), 0});
    testMap.insert({q.getUUID(), 1});
    Assembly::ProblemAssemblyInput<Body, decltype(u), decltype(p), decltype(v),
      decltype(q)>
      input(body, trials, tests, offsets, offsets, trialMap, testMap, 2 * size, 2 * size);
    System system(communicator);
    Backend<System, ProblemType>().execute(system, input);

    std::vector<PetscInt> rows;
    std::vector<PetscScalar> values;
    for (size_t k = 0; k < nodes.size(); ++k)
    {
      rows.push_back(rowOf(static_cast<PetscInt>(nodes[k])));
      values.push_back(w.getSolution().getData()[expected[k]]);
      rows.push_back(rowOf(static_cast<PetscInt>(size + nodes[k])));
      values.push_back(r.getSolution().getData()[expected[k]]);
    }
    checkSolution(system, rows, values);
  }

  /// @brief Checks both problems with an assembler of a local mesh.
  template <template <class, class> class Backend>
  void checkLocal()
  {
    const auto mesh = getSquare();
    P1<PetscScalar> space(mesh);
    checkField<Backend>(space, PETSC_COMM_SELF);
    checkSecondField<Backend>(space, PETSC_COMM_SELF);
  }
}

/// @brief The sequential assembler applies the periodic conditions.
TEST(PETSc_PeriodicBC, Sequential)
{
  checkLocal<PETSc::Assembly::Sequential>();
}

#ifdef RODIN_USE_OPENMP
/// @brief The OpenMP assembler applies the periodic conditions.
TEST(PETSc_PeriodicBC, OpenMP)
{
  checkLocal<PETSc::Assembly::OpenMP>();
}
#endif

#ifdef RODIN_USE_MPI
/// @brief The MPI assembler applies the conditions, whose masters may be of other processes.
TEST(PETSc_PeriodicBC, MPI)
{
  boost::mpi::environment environment;
  boost::mpi::communicator world;
  Context::MPI context(environment, world);
  Sharder<Context::MPI> sharder(context);
  if (world.rank() == 0)
  {
    const auto square = getSquare();
    BalancedCompactPartitioner partitioner(square);
    partitioner.partition(static_cast<size_t>(world.size()));
    sharder.shard(partitioner);
    sharder.scatter(0);
  }
  const auto mesh = sharder.gather(0);
  P1<PetscScalar, Mesh<Context::MPI>> space(mesh);
  checkField<Assembly::MPI>(space, PETSC_COMM_WORLD);
  size_t begin, end;
  space.getOwnershipRange(begin, end);
  const PetscInt first = static_cast<PetscInt>(begin);
  const PetscInt count = static_cast<PetscInt>(end - begin);
  checkSecondField<Assembly::MPI>(space, PETSC_COMM_WORLD,
    PETSc::Assembly::FieldLayout(
      PETSC_COMM_WORLD, {{0, first, count}, {Side * Side, first, count}}));
}
#endif

int main(int argc, char** argv)
{
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  ::testing::InitGoogleTest(&argc, argv);
  const int result = RUN_ALL_TESTS();
  PetscFinalize();
  return result;
}

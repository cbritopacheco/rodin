/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file
 * @brief Tests of the addition of element matrices in place.
 *
 * MatSetValues() gives the reference. All the comparisons are exact.
 */
#include <gtest/gtest.h>

#include <petsc.h>

#ifdef RODIN_USE_OPENMP
#include <omp.h>
#endif

#include <random>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/PETSc/Assembly/MatrixWriter.h>
#include <Rodin/Variational.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using PETSc::Assembly::MatrixWriter;

namespace
{
  /// @brief Element matrix with its rows and columns.
  struct Element
  {
      std::vector<PetscInt> rows, columns;
      std::vector<PetscScalar> values;
  };

  /// @brief Random elements, with columns out of order and columns repeated.
  std::vector<Element> makeElements(PetscInt size, size_t count, unsigned seed)
  {
    std::mt19937 random(seed);
    std::uniform_int_distribution<PetscInt> index(0, size - 1);
    std::uniform_real_distribution<double> value(-1, 1);
    std::vector<Element> elements(count);
    for (auto& e : elements)
    {
      for (int k = 0; k < 6; ++k)
        e.rows.push_back(index(random));
      for (int k = 0; k < 9; ++k)
        e.columns.push_back(index(random));
      e.columns.push_back(e.columns.front());
      for (size_t k = 0; k < e.rows.size() * e.columns.size(); ++k)
        e.values.push_back(value(random));
    }
    return elements;
  }

  void assemble(::Mat matrix, const std::vector<Element>& elements, bool inPlace)
  {
    if (inPlace)
    {
      MatrixWriter writer(matrix);
      ASSERT_TRUE(writer.isDirect());
      for (const auto& e : elements)
        writer.add(e.rows, e.columns, e.values.data());
    }
    else
    {
      for (const auto& e : elements)
      {
        MatSetValues(matrix, static_cast<PetscInt>(e.rows.size()), e.rows.data(),
          static_cast<PetscInt>(e.columns.size()), e.columns.data(), e.values.data(),
          ADD_VALUES);
      }
    }
    MatAssemblyBegin(matrix, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(matrix, MAT_FINAL_ASSEMBLY);
  }

  ::Mat makeMatrix(PetscInt size)
  {
    ::Mat matrix;
    MatCreateSeqAIJ(PETSC_COMM_SELF, size, size, size, nullptr, &matrix);
    MatSetOption(matrix, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
    return matrix;
  }

  /// @brief Assembles the elements in both ways over the pattern of the first ones.
  void compare(PetscInt size, const std::vector<Element>& pattern,
    const std::vector<Element>& elements)
  {
    ::Mat expected = makeMatrix(size);
    ::Mat actual = makeMatrix(size);
    assemble(expected, pattern, false);
    assemble(actual, pattern, false);
    MatZeroEntries(expected);
    MatZeroEntries(actual);
    assemble(expected, elements, false);
    assemble(actual, elements, true);
    PetscBool equal = PETSC_FALSE;
    MatEqual(expected, actual, &equal);
    EXPECT_TRUE(equal);
    MatDestroy(&expected);
    MatDestroy(&actual);
  }

  /// @brief Assembles a problem of two fields and returns a copy of its operator.
  ::Mat assembleStokes(const LocalMesh& mesh, int threads, int times)
  {
#ifdef RODIN_USE_OPENMP
    omp_set_num_threads(threads);
#else
    (void)threads;
#endif
    H1 velocitySpace(std::integral_constant<size_t, 2>{}, mesh, mesh.getSpaceDimension());
    P1<PetscScalar> pressureSpace(mesh);
    PETSc::Variational::TrialFunction u(velocitySpace);
    PETSc::Variational::TrialFunction p(pressureSpace);
    PETSc::Variational::TestFunction v(velocitySpace);
    PETSc::Variational::TestFunction q(pressureSpace);
    Problem problem(u, p, v, q);
    problem = Integral(Jacobian(u), Jacobian(v)) + Integral(u, v) - Integral(p, Div(v)) +
      Integral(Div(u), q) + DirichletBC(u, VectorFunction{Real(1), Real(2)});
    for (int k = 0; k < times; ++k)
      problem.assemble();
    ::Mat copy;
    MatDuplicate(problem.getLinearSystem().getOperator(), MAT_COPY_VALUES, &copy);
    return copy;
  }
}

/// @brief The sum of repeated entries has the bits of MatSetValues().
TEST(PETSc_MatrixWriter, SamePattern)
{
  const auto elements = makeElements(200, 300, 1);
  compare(200, elements, elements);
}

/// @brief Few columns in dense rows, which are found by bisection.
TEST(PETSc_MatrixWriter, LongRows)
{
  const auto elements = makeElements(900, 4000, 2);
  compare(900, elements, elements);
}

/// @brief The entries out of the pattern reach the matrix through PETSc.
TEST(PETSc_MatrixWriter, NewEntries)
{
  const auto pattern = makeElements(200, 60, 3);
  auto elements = makeElements(200, 60, 4);
  elements.insert(elements.end(), pattern.begin(), pattern.end());
  compare(200, pattern, elements);
}

/// @brief The first assembly of an operator goes through MatSetValues().
TEST(PETSc_MatrixWriter, FirstAssembly)
{
  ::Mat matrix = makeMatrix(20);
  {
    MatrixWriter writer(matrix);
    EXPECT_FALSE(writer.isDirect());
  }
  MatDestroy(&matrix);
}

/// @brief The operator has the same bits for any number of threads and assemblies.
TEST(PETSc_MatrixWriter, ThreadsAndRepetitions)
{
  auto mesh = LocalMesh::UniformGrid(Polytope::Type::Triangle, {7, 6});
  mesh.getConnectivity().compute(1, 2);
  mesh.getConnectivity().compute(1, 0);
  ::Mat expected = assembleStokes(mesh, 1, 1);
  for (int threads : {1, 2, 3})
  {
    for (int times : {1, 3})
    {
      ::Mat actual = assembleStokes(mesh, threads, times);
      PetscBool equal = PETSC_FALSE;
      MatEqual(expected, actual, &equal);
      EXPECT_TRUE(equal) << threads << " threads, " << times << " assemblies";
      MatDestroy(&actual);
    }
  }
  MatDestroy(&expected);
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  const int result = RUN_ALL_TESTS();
  PetscFinalize();
  return result;
}

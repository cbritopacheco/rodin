/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file JacobianCheckTest.cpp
 * @brief Checks the comparison of a tangent with differences of its residual.
 *
 * The residual is F_i(x) = c x_i^3 + x_i - x_{i+1}, with the last unknown prescribed.
 * The controls are a tangent with an error of a thousandth and a linear residual, where
 * the comparison cannot see a tangent of another state.
 */
#include <gtest/gtest.h>

#include <stdexcept>

#include <petscsnes.h>

#include "Copos/Run/JacobianCheck.h"
#include "Copos/Run/Program.h"

using namespace Rodin;

namespace
{
  /// Coefficients of the residual and of its tangent.
  struct Data
  {
      PetscReal cubic = 2; ///< c
      PetscReal error = 0; ///< Relative error of the derivative of the cube.
  };

  constexpr PetscInt Size = 12;

  PetscErrorCode getResidual(::SNES, ::Vec x, ::Vec f, void* context)
  {
    const auto& data = *static_cast<const Data*>(context);
    const PetscScalar* u = nullptr;
    PetscScalar* r = nullptr;
    PetscCall(VecGetArrayRead(x, &u));
    PetscCall(VecGetArray(f, &r));
    for (PetscInt i = 0; i + 1 < Size; ++i)
      r[i] = data.cubic * u[i] * u[i] * u[i] + u[i] - u[i + 1];
    r[Size - 1] = u[Size - 1] - 1;
    PetscCall(VecRestoreArray(f, &r));
    PetscCall(VecRestoreArrayRead(x, &u));
    return PETSC_SUCCESS;
  }

  PetscErrorCode getTangent(::SNES, ::Vec x, ::Mat a, ::Mat, void* context)
  {
    const auto& data = *static_cast<const Data*>(context);
    const PetscScalar* u = nullptr;
    PetscCall(VecGetArrayRead(x, &u));
    PetscCall(MatZeroEntries(a));
    for (PetscInt i = 0; i + 1 < Size; ++i)
    {
      PetscCall(MatSetValue(
        a, i, i, 3 * data.cubic * (1 + data.error) * u[i] * u[i] + 1, INSERT_VALUES));
      PetscCall(MatSetValue(a, i, i + 1, -1, INSERT_VALUES));
    }
    PetscCall(MatSetValue(a, Size - 1, Size - 1, 1, INSERT_VALUES));
    PetscCall(VecRestoreArrayRead(x, &u));
    PetscCall(MatAssemblyBegin(a, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(a, MAT_FINAL_ASSEMBLY));
    return PETSC_SUCCESS;
  }

  /// @brief Solver of the system of this file and one of its states.
  class System
  {
    public:
      explicit System(const Data& data)
        : m_data(data)
      {
        using Copos::Run::checkPETSc;
        checkPETSc(VecCreateSeq(PETSC_COMM_SELF, Size, &m_x));
        checkPETSc(VecDuplicate(m_x, &m_f));
        checkPETSc(MatCreateSeqAIJ(PETSC_COMM_SELF, Size, Size, 2, nullptr, &m_a));
        checkPETSc(SNESCreate(PETSC_COMM_SELF, &m_snes));
        checkPETSc(SNESSetFunction(m_snes, m_f, getResidual, &m_data));
        checkPETSc(SNESSetJacobian(m_snes, m_a, m_a, getTangent, &m_data));
        for (PetscInt i = 0; i < Size; ++i)
          checkPETSc(VecSetValue(m_x, i, 1 + 0.1 * i, INSERT_VALUES));
        checkPETSc(VecAssemblyBegin(m_x));
        checkPETSc(VecAssemblyEnd(m_x));
      }

      System(const System&) = delete;
      System& operator=(const System&) = delete;

      ~System()
      {
        SNESDestroy(&m_snes);
        MatDestroy(&m_a);
        VecDestroy(&m_f);
        VecDestroy(&m_x);
      }

      ::SNES getSolver() const
      {
        return m_snes;
      }

      ::Vec getState() const
      {
        return m_x;
      }

    private:
      Data m_data;
      ::SNES m_snes = nullptr;
      ::Mat m_a = nullptr;
      ::Vec m_f = nullptr;
      ::Vec m_x = nullptr;
  };

  TEST(COPOS_Run_JacobianCheck, ExactTangentPasses)
  {
    const System system(Data{});
    const auto errors =
      Copos::Run::compareJacobian(system.getSolver(), system.getState());
    EXPECT_LT(errors.tangent, 1e-9);
    EXPECT_GT(errors.control, 1e-2);
    EXPECT_NO_THROW(Copos::Run::checkJacobian(system.getSolver(), system.getState()));
  }

  TEST(COPOS_Run_JacobianCheck, TangentWithAnErrorStops)
  {
    const System system(Data{.error = 1e-3});
    const auto errors =
      Copos::Run::compareJacobian(system.getSolver(), system.getState());
    EXPECT_GT(errors.tangent, 1e-4);
    EXPECT_LT(errors.tangent, 1e-2);
    EXPECT_THROW(Copos::Run::checkJacobian(system.getSolver(), system.getState()),
      std::runtime_error);
  }

  TEST(COPOS_Run_JacobianCheck, LinearResidualIsNotEnough)
  {
    const System system(Data{.cubic = 0});
    EXPECT_THROW(Copos::Run::checkJacobian(system.getSolver(), system.getState()),
      std::runtime_error);
  }

  TEST(COPOS_Run_JacobianCheck, StateOfZerosStops)
  {
    const System system(Data{});
    ASSERT_EQ(VecZeroEntries(system.getState()), PETSC_SUCCESS);
    EXPECT_THROW(Copos::Run::checkJacobian(system.getSolver(), system.getState()),
      std::runtime_error);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] { return RUN_ALL_TESTS(); });
}

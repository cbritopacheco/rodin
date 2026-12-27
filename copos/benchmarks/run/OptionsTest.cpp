/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file OptionsTest.cpp
 * @brief Checks how the programs read their options.
 *
 * A value outside its interval has to stop the program. The control is the same
 * value inside a wider interval.
 */
#include <gtest/gtest.h>

#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

using namespace Rodin;

namespace
{
  /**
   * @brief Writes an option as the command line would.
   * @param[in] name Name of the option.
   * @param[in] value Its text.
   */
  void give(const char* name, const char* value)
  {
    ASSERT_EQ(PetscOptionsSetValue(PETSC_NULLPTR, name, value), PETSC_SUCCESS);
  }

  TEST(COPOS_Run_Options, AbsentOptionKeepsTheDefault)
  {
    Real real = 1.5;
    size_t count = 7;
    int integer = -3;
    bool flag = true;
    std::string text = "default";
    EXPECT_FALSE(Copos::Run::readOption("-t_absent", real, 0, 1));
    EXPECT_FALSE(Copos::Run::readOption("-t_absent", count));
    EXPECT_FALSE(Copos::Run::readOption("-t_absent", integer));
    EXPECT_FALSE(Copos::Run::readOption("-t_absent", flag));
    EXPECT_FALSE(Copos::Run::readOption("-t_absent", text));
    EXPECT_EQ(real, 1.5);
    EXPECT_EQ(count, 7);
    EXPECT_EQ(integer, -3);
    EXPECT_TRUE(flag);
    EXPECT_EQ(text, "default");
  }

  TEST(COPOS_Run_Options, GivenOptionReplacesTheDefault)
  {
    give("-t_real", "2.5e-3");
    give("-t_count", "12");
    give("-t_integer", "-12");
    give("-t_flag", "false");
    give("-t_switch", "");
    give("-t_text", "folder/name.mesh");
    Real real = 0;
    size_t count = 0;
    int integer = 0;
    bool flag = true;
    bool bare = false;
    std::string text;
    EXPECT_TRUE(Copos::Run::readOption("-t_real", real));
    EXPECT_TRUE(Copos::Run::readOption("-t_count", count));
    EXPECT_TRUE(Copos::Run::readOption("-t_integer", integer));
    EXPECT_TRUE(Copos::Run::readOption("-t_flag", flag));
    EXPECT_TRUE(Copos::Run::readOption("-t_switch", bare));
    EXPECT_TRUE(Copos::Run::readOption("-t_text", text));
    EXPECT_EQ(real, 2.5e-3);
    EXPECT_EQ(count, 12);
    EXPECT_EQ(integer, -12);
    EXPECT_FALSE(flag);
    EXPECT_TRUE(bare);
    EXPECT_EQ(text, "folder/name.mesh");
  }

  TEST(COPOS_Run_Options, ValueOutsideItsIntervalStops)
  {
    give("-t_step", "-0.1");
    Real step = 1;
    EXPECT_THROW(Copos::Run::readOption("-t_step", step, 0), std::invalid_argument);
    EXPECT_THROW(Copos::Run::readOption("-t_step", step, -9, -1), std::invalid_argument);
    EXPECT_EQ(step, 1);
    EXPECT_TRUE(Copos::Run::readOption("-t_step", step, -1, 1));
    EXPECT_EQ(step, -0.1);

    // A type without sign would wrap to a huge number.
    give("-t_steps", "-4");
    size_t steps = 3;
    EXPECT_THROW(Copos::Run::readOption("-t_steps", steps), std::invalid_argument);
    EXPECT_EQ(steps, 3);
    int offset = 0;
    EXPECT_TRUE(Copos::Run::readOption("-t_steps", offset));
    EXPECT_EQ(offset, -4);
    EXPECT_THROW(Copos::Run::readOption("-t_steps", offset, 1), std::invalid_argument);
  }

  TEST(COPOS_Run_Options, TextInPlaceOfANumberStops)
  {
    // PETSc writes its own message and would leave a zero.
    give("-t_word", "fast");
    Real step = 1;
    size_t count = 3;
    bool flag = true;
    EXPECT_THROW(Copos::Run::readOption("-t_word", step), std::invalid_argument);
    EXPECT_THROW(Copos::Run::readOption("-t_word", count), std::invalid_argument);
    EXPECT_THROW(Copos::Run::readOption("-t_word", flag), std::invalid_argument);
    EXPECT_EQ(step, 1);
    EXPECT_EQ(count, 3);
    EXPECT_TRUE(flag);
  }

  TEST(COPOS_Run_Options, NaNIsOutsideEveryInterval)
  {
    EXPECT_THROW(
      Copos::Run::checkOption<Real>("-t_nan", std::numeric_limits<Real>::quiet_NaN(),
        -std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity()),
      std::invalid_argument);
  }

  TEST(COPOS_Run_Options, UnreadOptionsAreFound)
  {
    give("-t_misspelled", "1");
    give("-t_right", "1");
    Copos::Run::setDefaultOption("-t_of_the_code", "1");
    int value = 0;
    Copos::Run::readOption("-t_right", value);
    const std::string unread = Copos::Run::getUnreadOptions([](const std::string& name) {
      return name.starts_with("t_") && !Copos::Run::getDefaultOptions().contains(name);
    });
    EXPECT_NE(unread.find(" -t_misspelled"), std::string::npos) << unread;
    EXPECT_EQ(unread.find("-t_right"), std::string::npos) << unread;
    EXPECT_EQ(unread.find("-t_of_the_code"), std::string::npos) << unread;
    EXPECT_THROW(Copos::Run::requireAllRead("t_miss"), std::invalid_argument);
    EXPECT_NO_THROW(Copos::Run::requireAllRead("t_right"));
  }

  TEST(COPOS_Run_Options, NumberOfStepsFollowsTheTimeStep)
  {
    // Three beats of 0.85 s.
    const auto getSteps = [](const std::string& dtName, const std::string& countName) {
      Real dt = 1.0e-3;
      size_t count = 2550;
      Copos::Run::readTimeSteps(dtName, countName, dt, count);
      return std::pair{dt, count};
    };
    give("-t_half", "5e-4");
    give("-t_steps", "10");
    give("-t_long", "100");
    using Steps = std::pair<Real, size_t>;
    EXPECT_EQ(getSteps("-t_absent", "-t_absent"), Steps(1.0e-3, 2550));
    EXPECT_EQ(getSteps("-t_half", "-t_absent"), Steps(5.0e-4, 5100));
    EXPECT_EQ(getSteps("-t_absent", "-t_steps"), Steps(1.0e-3, 10));
    EXPECT_EQ(getSteps("-t_half", "-t_steps"), Steps(5.0e-4, 10));
    EXPECT_EQ(getSteps("-t_long", "-t_absent"), Steps(100.0, 1));
  }

  TEST(COPOS_Run_Options, ReferenceBlasIsRecognized)
  {
    const std::string lib = "/usr/lib/x86_64-linux-gnu/";
    EXPECT_TRUE(Copos::Run::isReferenceBlas(lib + "blas/libblas.so.3.12.0"));
    EXPECT_TRUE(Copos::Run::isReferenceBlas("/opt/petsc/lib/libpetsc.so.3.26.0"));
    EXPECT_FALSE(Copos::Run::isReferenceBlas(lib + "openblas-pthread/libblas.so.3"));
    EXPECT_FALSE(Copos::Run::isReferenceBlas("/opt/mkl/lib/libmkl_rt.so.2"));
    EXPECT_FALSE(Copos::Run::isReferenceBlas(""));
  }

  TEST(COPOS_Run_Options, DefaultYieldsToTheCommandLine)
  {
    give("-t_ksp_type", "gmres");
    Copos::Run::setDefaultOption("-t_ksp_type", "cg");
    Copos::Run::setDefaultOption("-t_pc_type", "jacobi");
    std::string ksp;
    std::string pc;
    EXPECT_TRUE(Copos::Run::readOption("-t_ksp_type", ksp));
    EXPECT_TRUE(Copos::Run::readOption("-t_pc_type", pc));
    EXPECT_EQ(ksp, "gmres");
    EXPECT_EQ(pc, "jacobi");
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  // "-fail" is the control of the exit code: see CMakeLists.txt.
  return Copos::Run::program(argc, argv, [] {
    bool fail = false;
    Copos::Run::readOption("-fail", fail);
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (fail && rank == 0)
      throw std::runtime_error("this error is on purpose");
    MPI_Barrier(PETSC_COMM_WORLD);
    return RUN_ALL_TESTS();
  });
}

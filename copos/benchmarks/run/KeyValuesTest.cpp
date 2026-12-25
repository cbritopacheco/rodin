/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file KeyValuesTest.cpp
 * @brief Checks the arguments key=value of the programs.
 *
 * A mistyped key and a value that is not a number have to stop the program. The
 * control of each one is the same argument written well.
 */
#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

#include "Copos/Run/KeyValues.h"

namespace
{
  /**
   * @brief Gives the arguments of a command line.
   * @param[in] arguments Arguments after the name of the program.
   * @return Their keys and values.
   */
  Copos::Run::KeyValues given(std::vector<std::string> arguments)
  {
    std::string program = "program";
    std::vector<char*> pointers{program.data()};
    for (std::string& argument : arguments)
      pointers.push_back(argument.data());
    return Copos::Run::KeyValues(static_cast<int>(pointers.size()), pointers.data());
  }

  TEST(COPOS_Run_KeyValues, ReadsEachType)
  {
    auto keys = given({"real=2.5e-3", "count=12", "flag=0", "path=folder/a b.mesh"});
    double real = 0;
    size_t count = 0;
    bool flag = true;
    std::string path;
    size_t absent = 7;
    keys.read("real", real);
    keys.read("count", count);
    keys.read("flag", flag);
    keys.read("path", path);
    keys.read("absent", absent);
    EXPECT_EQ(real, 2.5e-3);
    EXPECT_EQ(count, 12u);
    EXPECT_FALSE(flag);
    EXPECT_EQ(path, "folder/a b.mesh");
    EXPECT_EQ(absent, 7u);
    EXPECT_NO_THROW(keys.finish());
  }

  TEST(COPOS_Run_KeyValues, MistypedKeyStops)
  {
    size_t steps = 0;
    auto wrong = given({"stesp=3"});
    wrong.read("steps", steps);
    EXPECT_THROW(wrong.finish(), std::invalid_argument);
    auto right = given({"steps=3"});
    right.read("steps", steps);
    EXPECT_NO_THROW(right.finish());
  }

  TEST(COPOS_Run_KeyValues, ValueThatIsNotANumberStops)
  {
    size_t steps = 0;
    for (const char* wrong :
      {"steps=", "steps=many", "steps=3x", "steps=2.5", "steps=-3"})
      EXPECT_THROW(given({wrong}).read("steps", steps), std::invalid_argument) << wrong;
    EXPECT_NO_THROW(given({"steps=3"}).read("steps", steps));
    EXPECT_EQ(steps, 3u);
  }

  TEST(COPOS_Run_KeyValues, OptionsOfTheLibrariesAreNotKeys)
  {
    EXPECT_NO_THROW(given({"--kokkos-num-threads=1", "-ksp_type", "gmres"}).finish());
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file SettingsTest.cpp
 * @brief Checks the settings name=value of the programs.
 *
 * A mistyped name and a value that is not a number have to stop the program. The
 * control of each one is the same argument written well.
 */
#include <gtest/gtest.h>

#include <array>
#include <stdexcept>
#include <string>
#include <vector>

#include "Copos/Run/Settings.h"

namespace
{
  /**
   * @brief Gives the arguments of a command line.
   * @param[in] arguments Arguments after the name of the program.
   * @return Their settings.
   */
  Copos::Run::Settings given(std::vector<std::string> arguments)
  {
    std::string program = "program";
    std::vector<char*> pointers{program.data()};
    for (std::string& argument : arguments)
      pointers.push_back(argument.data());
    return Copos::Run::Settings(static_cast<int>(pointers.size()), pointers.data());
  }

  TEST(COPOS_Run_Settings, ReadsEachType)
  {
    const auto settings =
      given({"real=2.5e-3", "count=12", "flag=0", "path=folder/a b.mesh"});
    EXPECT_EQ(settings.get("real", 0.0), 2.5e-3);
    EXPECT_EQ(settings.get("count", size_t(0)), 12u);
    EXPECT_FALSE(settings.get("flag", true));
    EXPECT_EQ(settings.get("path", ""), "folder/a b.mesh");
    EXPECT_EQ(settings.get("absent", 7), 7);
    EXPECT_TRUE(settings.has("real"));
    EXPECT_FALSE(settings.has("absent"));
  }

  TEST(COPOS_Run_Settings, MistypedNameStops)
  {
    const auto wrong = given({"stesp=3"}), right = given({"steps=3"});
    EXPECT_THROW(wrong.requireKnown({"steps"}), std::invalid_argument);
    EXPECT_NO_THROW(right.requireKnown({"steps"}));
    EXPECT_THROW(right.requireAllRead(), std::invalid_argument);
    EXPECT_EQ(right.get("steps", 0), 3);
    EXPECT_NO_THROW(right.requireAllRead());
  }

  TEST(COPOS_Run_Settings, AskedSettingWithDashesStops)
  {
    const auto settings = given({"--steps=3"});
    EXPECT_NO_THROW(settings.requireAllRead());
    EXPECT_FALSE(settings.has("steps"));
    EXPECT_THROW(settings.requireAllRead(), std::invalid_argument);
  }

  TEST(COPOS_Run_Settings, WrongSettingEndsTheProgram)
  {
    EXPECT_EQ(Copos::Run::readOrExit([] { return 3; }), 3);
    EXPECT_EXIT(
      Copos::Run::readOrExit([] { return given({"steps=many"}).get("steps", 0); }),
      ::testing::ExitedWithCode(EXIT_FAILURE), "steps=many is not a valid value");
  }

  TEST(COPOS_Run_Settings, SettingWithDashesStops)
  {
    for (const char* wrong : {"--steps=3", "-steps=3", "-steps"})
      EXPECT_THROW(given({wrong}).requireKnown({"steps"}), std::invalid_argument)
        << wrong;
    EXPECT_NO_THROW(given({"-", "-ksp_type", "gmres"}).requireKnown({"steps"}));
  }

  TEST(COPOS_Run_Settings, ValueThatIsNotANumberStops)
  {
    for (const char* wrong :
      {"steps=", "steps=many", "steps=3x", "steps=2.5", "steps=-3"})
      EXPECT_THROW(given({wrong}).get("steps", size_t(0)), std::invalid_argument)
        << wrong;
  }

  TEST(COPOS_Run_Settings, ReadKeepsTheDefault)
  {
    const auto settings = given({"steps=3"});
    size_t steps = 1, cycles = 2;
    settings.read("steps", steps);
    settings.read("cycles", cycles);
    EXPECT_EQ(steps, 3u);
    EXPECT_EQ(cycles, 2u);
  }

  TEST(COPOS_Run_Settings, WordThatIsNotInTheListStops)
  {
    const auto settings = given({"solver=schur", "stab=none"});
    EXPECT_EQ(settings.choose("solver", {"jacobi", "schur"}), "schur");
    EXPECT_EQ(settings.choose("assembly", {"fused", "generic"}), "fused");
    EXPECT_THROW(settings.choose("stab", {"asgs", "split"}), std::invalid_argument);
  }

  TEST(COPOS_Run_Settings, ReadsListsOfNumbers)
  {
    const auto settings = given({"region=1,-2.5,3,4", "apex=1,2", "modes=0.05,0.001"});
    std::array<double, 4> region{0, 0, 0, -1}, sphere = region;
    settings.readNumbers("region", "x,y,z,r", region);
    settings.readNumbers("sphere", "x,y,z,r", sphere);
    EXPECT_EQ(region, (std::array<double, 4>{1, -2.5, 3, 4}));
    EXPECT_EQ(sphere, (std::array<double, 4>{0, 0, 0, -1}));
    EXPECT_THROW(settings.readNumbers("apex", "x,y,z,r", region), std::invalid_argument);
    EXPECT_EQ(settings.getNumbers("modes"), (std::vector<double>{0.05, 0.001}));
    EXPECT_TRUE(settings.getNumbers("none").empty());
    EXPECT_THROW(given({"modes=1,two"}).getNumbers("modes"), std::invalid_argument);
  }

  TEST(COPOS_Run_Settings, OtherArgumentsAreNotSettings)
  {
    const auto settings = given({"healthy", "--kokkos-num-threads=1", "steps=3"});
    EXPECT_EQ(settings.getOthers(),
      (std::vector<std::string>{"healthy", "--kokkos-num-threads=1"}));
    EXPECT_NO_THROW(settings.requireKnown({"steps"}));
  }
}

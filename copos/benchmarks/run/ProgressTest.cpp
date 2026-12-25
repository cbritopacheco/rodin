/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ProgressTest.cpp
 * @brief The mark of the progress: empty where nobody looks, a heart that fills from
 *        its tip, and whole at the end and not before.
 */
#include <cstddef>
#include <string>

#include <gtest/gtest.h>

#include "Copos/Run/Progress.h"

namespace
{
  using Copos::Run::progress;
  using Copos::Run::ProgressStyle;

  constexpr ProgressStyle Dots{.shown = true, .unicode = true, .colors = false};
  constexpr ProgressStyle Plain{.shown = true, .unicode = false, .colors = false};
  constexpr std::size_t Steps = 850;
  constexpr std::size_t HeartBytes = 12; ///< Four characters of three bytes.
  constexpr int HeartDots = 20;

  /// @brief Returns the number of dots of the heart of a mark without colours.
  int countDots(const std::string& mark)
  {
    int dots = 0;
    for (std::size_t i = 0; i < HeartBytes; i += 3)
    {
      const unsigned bits = (static_cast<unsigned char>(mark[i + 1]) & 0x03) << 6 |
        (static_cast<unsigned char>(mark[i + 2]) & 0x3F);
      for (unsigned bit = 1; bit < 256; bit <<= 1)
        dots += (bits & bit) != 0;
    }
    return dots;
  }
}

TEST(ProgressTest, IsEmptyWhereItIsNotShown)
{
  EXPECT_TRUE(progress(3, 10, ProgressStyle{}).empty());
  EXPECT_TRUE(progress(3, 0, Dots).empty());
}

TEST(ProgressTest, HeartIsWholeOnlyAtTheEnd)
{
  EXPECT_EQ(progress(Steps, Steps, Dots), "⠺⢷⡾⠗ 100 %  ");
  EXPECT_EQ(progress(Steps + 7, Steps, Dots), progress(Steps, Steps, Dots));
  EXPECT_EQ(progress(0, Steps, Dots), "⠀⠀⠀⠀   0 %  ");
  EXPECT_LT(countDots(progress(Steps - 1, Steps, Dots)), HeartDots);
  EXPECT_EQ(progress(Steps - 1, Steps, Dots).substr(HeartBytes), "  99 %  ");
}

TEST(ProgressTest, HeartFillsFromItsTip)
{
  // The first twentieth lights the tip: the lowest dot of the second character.
  EXPECT_EQ(progress(Steps / HeartDots + 3, Steps, Dots).substr(3, 3), "⢀");
  // The flake that falls adds one dot at most to those of the blood.
  for (std::size_t step = 0; step <= Steps; ++step)
  {
    const int blood = static_cast<int>(step * HeartDots / Steps);
    const int dots = countDots(progress(step, Steps, Dots));
    EXPECT_GE(dots, blood) << "step " << step;
    EXPECT_LE(dots, blood + 1) << "step " << step;
  }
}

TEST(ProgressTest, FlakeFallsWhileTheRunGoes)
{
  // One dot, in the first three rows of the heart, and one row lower at each step.
  EXPECT_EQ(progress(1, Steps, Dots).substr(0, HeartBytes), "⠀⠂⠀⠀");
  EXPECT_EQ(progress(2, Steps, Dots).substr(0, HeartBytes), "⠀⠄⠀⠀");
  EXPECT_EQ(progress(3, Steps, Dots).substr(0, HeartBytes), "⠀⠀⠈⠀");
  EXPECT_EQ(countDots(progress(0, Steps, Dots)), 0);
  EXPECT_EQ(countDots(progress(Steps, Steps, Dots)), HeartDots);
}

TEST(ProgressTest, HasTheSameWidthInEveryStep)
{
  const std::size_t dots = progress(0, Steps, Dots).size();
  const std::size_t plain = progress(0, Steps, Plain).size();
  for (std::size_t step = 0; step <= Steps; ++step)
  {
    EXPECT_EQ(progress(step, Steps, Dots).size(), dots);
    EXPECT_EQ(progress(step, Steps, Plain).size(), plain);
  }
}

TEST(ProgressTest, BarStandsForTheHeartWithoutUnicode)
{
  EXPECT_EQ(progress(0, Steps, Plain), "[........]   0 %  ");
  EXPECT_EQ(progress(Steps / 2, Steps, Plain), "[####....]  50 %  ");
  EXPECT_EQ(progress(Steps, Steps, Plain), "[########] 100 %  ");
}

TEST(ProgressTest, ColoursWrapTheMarkAndEndBeforeTheText)
{
  const ProgressStyle some{.shown = true, .unicode = true, .colors = true};
  const std::string mark = progress(Steps, Steps, some);
  EXPECT_EQ(mark, "\033[38;5;117m⠺⢷⡾⠗ \033[38;5;152m100 %\033[0m  ");
  const ProgressStyle all{.shown = true, .unicode = true, .colors = true, .allColors = true};
  EXPECT_EQ(progress(Steps, Steps, all).rfind("\033[38;2;112;211;231m", 0), 0u);
}

TEST(ProgressTest, PartOfTheTimeIsBounded)
{
  EXPECT_EQ(progress(0.5, Plain), "[####....]  50 %  ");
  EXPECT_EQ(progress(-1.0, Plain), progress(0.0, Plain));
  EXPECT_EQ(progress(2.0, Dots), "⠺⢷⡾⠗ 100 %  ");
}

TEST(ProgressTest, TickWritesNothingAwayFromATerminal)
{
  // The tests run with their output in a pipe or a file.
  testing::internal::CaptureStdout();
  Copos::Run::tick(3, 10);
  EXPECT_TRUE(testing::internal::GetCapturedStdout().empty());
}

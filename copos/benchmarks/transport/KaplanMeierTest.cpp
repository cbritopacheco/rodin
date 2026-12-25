/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file KaplanMeierTest.cpp
 * @brief The Kaplan-Meier estimate against tables with a known answer.
 *
 * The table is the usual example of the method: 21 times of which 12 are
 * censored (Freireich et al., Blood 21, 1963). Its fractions are products of
 * n/(n + 1) and its half-life is 23. The control counts a censored member as one
 * that left: its half-life is 16.
 */

#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "Copos/Transport/KaplanMeier.h"

using Copos::Transport::KaplanMeier;
using Rodin::Real;

namespace
{
  constexpr Real RoundOff = 1e-14;

  using Sample = std::vector<KaplanMeier::Member>;

  /// @brief The table, in disorder. The censored times 6 and 10 are also those of
  ///        exits, and one exit at 6 has the rounding of a difference of times.
  const Sample Table = {{35, true}, {6, true}, {6, false}, {6 + 1e-14, false}, {6, false},
    {7, false}, {9, true}, {10, true}, {10, false}, {11, true}, {13, false}, {16, false},
    {17, true}, {19, true}, {20, true}, {22, false}, {23, false}, {25, true}, {32, true},
    {32, true}, {34, true}};
}

TEST(KaplanMeier, ReproducesTheTable)
{
  const KaplanMeier remaining(Table);
  EXPECT_EQ(remaining(5.9), 1);
  Real exact = 18.0 / 21.0;
  EXPECT_NEAR(remaining(6), exact, RoundOff);
  EXPECT_NEAR(remaining(7), exact *= 16.0 / 17.0, RoundOff);
  EXPECT_NEAR(remaining(9.5), exact, RoundOff);
  EXPECT_NEAR(remaining(10), exact *= 14.0 / 15.0, RoundOff);
  EXPECT_NEAR(remaining(13), exact *= 11.0 / 12.0, RoundOff);
  EXPECT_NEAR(remaining(16), exact *= 10.0 / 11.0, RoundOff);
  EXPECT_NEAR(remaining(22), exact *= 6.0 / 7.0, RoundOff);
  EXPECT_NEAR(remaining(23), exact *= 5.0 / 6.0, RoundOff);
  EXPECT_NEAR(remaining(100), exact, RoundOff);
  EXPECT_EQ(remaining.getQuantile(0.5), 23);
  EXPECT_EQ(remaining.getLastTime(), 35);
}

TEST(KaplanMeier, ControlCountsTheCensoredAsGone)
{
  Sample gone = Table;
  for (auto& [time, censored] : gone)
    censored = false;
  const KaplanMeier remaining(gone);
  EXPECT_NEAR(remaining(23), 5.0 / 21.0, RoundOff);
  EXPECT_EQ(remaining.getQuantile(0.5), 16);
}

// Half of n equal steps is a product that rounds to a little more than 1/2 for
// some n.
TEST(KaplanMeier, FindsTheHalfWithoutCensoring)
{
  for (size_t half = 1; half < 100; ++half)
  {
    Sample sample;
    for (size_t i = 1; i <= 2 * half; ++i)
      sample.emplace_back(Real(i), false);
    EXPECT_EQ(KaplanMeier(sample).getQuantile(0.5), Real(half));
  }
}

TEST(KaplanMeier, HasNoHalfLifeIfNothingLeaves)
{
  const KaplanMeier remaining(Sample{{1, true}, {2, true}});
  EXPECT_EQ(remaining(3), 1);
  EXPECT_TRUE(std::isnan(remaining.getQuantile(0.5)));
}

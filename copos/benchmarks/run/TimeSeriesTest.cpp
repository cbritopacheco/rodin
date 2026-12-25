/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TimeSeriesTest.cpp
 * @brief The measured signals of the programs: linear between their samples, repeated
 *        with their period, and refused when the file has no order in time.
 */
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "Copos/Run/TimeSeries.h"

namespace
{
  /// @brief Writes a file, reads it as a signal and deletes it.
  Copos::Run::TimeSeries read(const std::string& text)
  {
    const std::string path = "TimeSeriesTest.dat";
    std::ofstream(path) << text;
    try
    {
      const auto series = Copos::Run::readTimeSeries(path);
      std::remove(path.c_str());
      return series;
    }
    catch (...)
    {
      std::remove(path.c_str());
      throw;
    }
  }

  // Uneven samples: the mean of the values is 2, and that of the signal is 2.75.
  const std::string Signal = "# time value\n\n1 0\n2 4\n5 2\n";
}

TEST(TimeSeries, IsLinearBetweenSamples)
{
  const auto series = read(Signal);
  EXPECT_DOUBLE_EQ(series(1.25), 1.0);
  EXPECT_DOUBLE_EQ(series(2.0), 4.0);
  EXPECT_DOUBLE_EQ(series(3.5), 3.0);
}

TEST(TimeSeries, RepeatsWithItsPeriod)
{
  const auto series = read(Signal);
  EXPECT_DOUBLE_EQ(series.getPeriod(), 4.0);
  for (const Rodin::Real t : {1.25, 2.5, 4.75})
  {
    EXPECT_NEAR(series(t + 12.0), series(t), 1.0e-14);
    EXPECT_NEAR(series(t - 8.0), series(t), 1.0e-14);
  }
}

TEST(TimeSeries, MeanIsThatOfTheSignal)
{
  EXPECT_DOUBLE_EQ(read(Signal).getMean(), 2.75);
}

TEST(TimeSeries, RefusesABadFile)
{
  EXPECT_THROW(read("0 1\n0 2\n"), std::runtime_error);
  EXPECT_THROW(read("0 1\n1 x\n"), std::runtime_error);
  EXPECT_THROW(read("0 1\n"), std::runtime_error);
  EXPECT_THROW(Copos::Run::readTimeSeries("no such file"), std::runtime_error);
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

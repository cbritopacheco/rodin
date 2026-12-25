/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TimeSeries.h
 * @brief A measured signal, read from a text file.
 */
#ifndef COPOS_RUN_TIMESERIES_H
#define COPOS_RUN_TIMESERIES_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Rodin/Types.h>

namespace Copos::Run
{
  /// @brief Samples of a signal over one period, linear between them.
  struct TimeSeries
  {
    std::vector<Rodin::Real> time;  ///< Strictly increasing, two samples at least.
    std::vector<Rodin::Real> value; ///< Signal at each time.

    /// @brief Length of the record, which is the period of the signal.
    /// @return Last time minus first time.
    Rodin::Real getPeriod() const
    {
      return time.back() - time.front();
    }

    /// @brief The signal, repeated with its period.
    /// @param[in] t Any time.
    /// @return Value at that time, linear between the samples.
    Rodin::Real operator()(Rodin::Real t) const
    {
      const Rodin::Real elapsed = t - time.front();
      const Rodin::Real x =
        time.front() + (elapsed - getPeriod() * std::floor(elapsed / getPeriod()));
      // By rounding x can leave the record at both ends.
      const auto next =
        std::upper_bound(time.begin() + 1, time.end() - 1, x) - time.begin();
      const Rodin::Real weight =
        std::clamp((x - time[next - 1]) / (time[next] - time[next - 1]), 0.0, 1.0);
      return (1.0 - weight) * value[next - 1] + weight * value[next];
    }

    /// @brief Mean of the signal, and not of the samples: they may be uneven.
    /// @return Integral over the period divided by the period.
    Rodin::Real getMean() const
    {
      Rodin::Real integral = 0.0;
      for (std::size_t i = 0; i + 1 < time.size(); ++i)
        integral += 0.5 * (value[i] + value[i + 1]) * (time[i + 1] - time[i]);
      return integral / getPeriod();
    }
  };

  /**
   * @brief Reads a signal from two columns, time and value.
   *
   * Empty lines and lines that begin with `#` are skipped.
   *
   * @param[in] path Name of the file.
   * @return The signal.
   */
  inline TimeSeries readTimeSeries(const std::string& path)
  {
    std::ifstream file(path);
    if (!file)
      throw std::runtime_error("Failed to open " + path);

    TimeSeries series;
    std::string line;
    while (std::getline(file, line))
    {
      const auto first = line.find_first_not_of(" \t\r\n");
      if (first == std::string::npos || line[first] == '#')
        continue;
      std::istringstream row(line);
      Rodin::Real time = 0.0;
      Rodin::Real value = 0.0;
      if (!(row >> time >> value))
        throw std::runtime_error("Malformed line in " + path + ": " + line);
      if (!series.time.empty() && !(time > series.time.back()))
        throw std::runtime_error("Non-increasing time column in " + path);
      series.time.push_back(time);
      series.value.push_back(value);
    }
    if (series.time.size() < 2)
      throw std::runtime_error("Fewer than two samples in " + path);
    return series;
  }
}

#endif

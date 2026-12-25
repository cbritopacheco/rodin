/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Progress.h
 * @brief Mark of the progress of a run: the heart of COPOS, which fills as the run goes.
 *
 * A program writes the mark at the start of the line of each step:
 *
 * @code
 *   std::cout << Copos::Run::progress(step, steps) << "Step " << step << ...
 * @endcode
 *
 * The mark is a heart of dots, four characters wide, and the part of the run that is
 * done. The flakes fall into the heart as the blood enters it, and it fills from its
 * tip. In a file or a pipe the mark is empty, so that what other programs read does not
 * change; the variable `COPOS_PROGRESS` asks for it everywhere (`1`) or nowhere (`0`).
 * A program that writes a line only every so many steps calls `tick(step, steps)` at the
 * others, and on a terminal the heart goes on filling in place.
 */
#ifndef COPOS_RUN_PROGRESS_H
#define COPOS_RUN_PROGRESS_H

#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>

#include <unistd.h>

namespace Copos::Run
{
  /// @brief How the mark of the progress is written.
  struct ProgressStyle
  {
    bool shown = false;   ///< An empty mark otherwise.
    bool unicode = false; ///< The heart of dots, and a bar otherwise.
    bool colors = false;
    bool allColors = false; ///< Any colour, and not only the 256 of the table.
    bool live = false;      ///< A terminal, where a mark can be drawn over.

    /**
     * @brief Returns the style that suits the standard output of the program.
     *
     * A terminal shows the mark, and a file or a pipe does not; `COPOS_PROGRESS` set to
     * `1` or to `0` decides for both. The dots need a locale in UTF-8, and the colours a
     * terminal without `NO_COLOR`.
     */
    static ProgressStyle ofStandardOutput()
    {
      const auto get = [](const char* name) -> std::string_view {
        const char* value = std::getenv(name);
        return value ? value : "";
      };
      const bool isTerminal = isatty(STDOUT_FILENO) && get("TERM") != "dumb";
      const std::string_view asked = get("COPOS_PROGRESS");
      std::string_view locale = get("LC_ALL");
      if (locale.empty())
        locale = get("LC_CTYPE");
      if (locale.empty())
        locale = get("LANG");
      ProgressStyle style;
      style.shown = asked == "1" || (asked != "0" && isTerminal);
      style.unicode = locale.find("UTF-8") != std::string_view::npos ||
        locale.find("utf8") != std::string_view::npos;
      style.colors = isTerminal && get("NO_COLOR").empty();
      const std::string_view depth = get("COLORTERM");
      style.allColors = depth == "truecolor" || depth == "24bit";
      style.live = isTerminal;
      return style;
    }
  };

  /**
   * @brief Returns the mark of a run that has done some of its steps.
   *
   * The heart has 20 dots in four rows. They light from the tip upwards and from the
   * middle of each row outwards, one for each twentieth of the run. Above the blood a
   * flake falls one row per step. Without UTF-8 a bar stands for the heart.
   *
   * @param[in] done Steps that are done.
   * @param[in] total Steps of the run.
   * @param[in] style How the mark is written.
   * @return The mark and two spaces, or an empty text when the style hides it.
   */
  inline std::string progress(std::size_t done, std::size_t total, const ProgressStyle& style)
  {
    // Row and column of the dots of the heart, in the order in which they fill.
    struct Dot
    {
      int row, column;
    };
    static constexpr std::array<Dot, 20> Heart{{
      {3, 3}, {3, 4},
      {2, 3}, {2, 4}, {2, 2}, {2, 5}, {2, 1}, {2, 6},
      {1, 3}, {1, 4}, {1, 2}, {1, 5}, {1, 1}, {1, 6}, {1, 0}, {1, 7},
      {0, 2}, {0, 5}, {0, 1}, {0, 6}}};
    static constexpr std::array<int, 4> FlakeColumns{2, 5, 1, 6};
    static constexpr int FlakeRows = 3; ///< Rows of the heart that have those columns.
    static constexpr std::size_t Characters = 4;
    // Colours of the banner: first any colour, then the closest one of the 256.
    using Color = std::array<std::string_view, 2>;
    static constexpr Color Ice{"2;112;211;231", "5;117"};
    static constexpr Color Mist{"2;156;190;206", "5;152"};

    if (!style.shown || total == 0)
      return {};
    if (done > total)
      done = total;
    const std::size_t filled = done * Heart.size() / total;
    char percent[8];
    std::snprintf(percent, sizeof(percent), "%3d %%", static_cast<int>(100 * done / total));

    std::string heart;
    if (style.unicode)
    {
      // A character of Braille has two columns of four dots: these are their bits.
      static constexpr std::array<std::array<unsigned, 2>, 4> Bits{{
        {0x01, 0x08}, {0x02, 0x10}, {0x04, 0x20}, {0x40, 0x80}}};
      std::array<unsigned, Characters> dots{};
      const auto light = [&](const Dot& dot) {
        dots[dot.column / 2] |= Bits[dot.row][dot.column % 2];
      };
      for (std::size_t i = 0; i < filled; ++i)
        light(Heart[i]);
      if (filled < Heart.size() && done > 0)
      {
        const Dot flake{static_cast<int>(done % FlakeRows),
          FlakeColumns[done / FlakeRows % FlakeColumns.size()]};
        // The flake shows only above the blood.
        if (filled == 0 || flake.row < Heart[filled - 1].row)
          light(flake);
      }
      for (const unsigned bits : dots)
      {
        // U+2800 and the bits of the dots, in UTF-8.
        heart += static_cast<char>(0xE2);
        heart += static_cast<char>(0xA0 | (bits >> 6));
        heart += static_cast<char>(0x80 | (bits & 0x3F));
      }
    }
    else
    {
      const std::size_t bars = 2 * Characters;
      const std::size_t full = filled * bars / Heart.size();
      heart = "[" + std::string(full, '#') + std::string(bars - full, '.') + "]";
    }
    if (!style.colors)
      return heart + " " + percent + "  ";
    const auto code = [&](const Color& color) {
      return "\033[38;" + std::string(color[style.allColors ? 0 : 1]) + "m";
    };
    return code(Ice) + heart + " " + code(Mist) + percent + "\033[0m  ";
  }

  /// @brief Returns the mark of a run that has done a part of its time, from 0 to 1.
  inline std::string progress(double part, const ProgressStyle& style)
  {
    constexpr std::size_t Parts = 1000;
    const double bounded = part < 0 ? 0 : part > 1 ? 1 : part;
    return progress(static_cast<std::size_t>(bounded * Parts), Parts, style);
  }

  /// @brief Returns the style of the standard output, found out once.
  inline const ProgressStyle& getProgressStyle()
  {
    static const ProgressStyle style = ProgressStyle::ofStandardOutput();
    return style;
  }

  /// @brief Returns the mark of the progress as the standard output can show it.
  inline std::string progress(std::size_t done, std::size_t total)
  {
    return progress(done, total, getProgressStyle());
  }

  /// @brief Returns the mark of a part of the time as the standard output can show it.
  inline std::string progress(double part)
  {
    return progress(part, getProgressStyle());
  }

  /**
   * @brief Draws the mark of a step that writes no line of its own.
   *
   * On a terminal the mark is drawn and the cursor returns to the start of the line, so
   * that the next text takes its place. Anywhere else nothing is written.
   *
   * @param[in] done Steps that are done.
   * @param[in] total Steps of the run.
   */
  inline void tick(std::size_t done, std::size_t total)
  {
    const ProgressStyle& style = getProgressStyle();
    if (style.shown && style.live)
      std::cout << progress(done, total, style) << '\r' << std::flush;
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Banner.cpp
 * @brief Banner of COPOS: its name under the snow, before the program starts.
 *
 * CMake adds this file to every program, so none of them has to ask for the banner. In a
 * terminal the flakes fall for about a second and pile up on the letters. In a file, or
 * in a terminal whose size is unknown, only the last picture is written, and also when the
 * program runs in the background. A narrow
 * terminal gets one line.
 *
 * It goes to the standard error, so the output of a program can still be read by another
 * one, and only from the first process of a parallel run. MPI has not started yet: the
 * number of the process comes from the variables that the launchers set.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <random>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

#include <cerrno>
#include <cstdio>
#include <cstdlib>

#include <sys/ioctl.h>
#include <unistd.h>

namespace
{
  constexpr int Width = 62;
  constexpr int Height = 11;
  constexpr int FirstRow = 3;     ///< Row of the top of the letters.
  constexpr int FirstColumn = 10; ///< Column of their left side.
  constexpr int Frames = 30;
  constexpr auto FrameTime = std::chrono::milliseconds(40);
  constexpr int FlakesPerFrame = 4;
  constexpr unsigned Seed = 2026; ///< The same snow in every run.

  /// @brief Blocks of the letters.
  constexpr std::array<std::string_view, 6> Letters{
    " ######  ######  ######   ######  ###### ",
    "##      ##    ## ##   ## ##    ## ##     ",
    "##      ##    ## ######  ##    ## ###### ",
    "##      ##    ## ##      ##    ##      ##",
    "##      ##    ## ##      ##    ##      ##",
    " ######  ######  ##       ######  ###### ",
  };

  /// @brief Colours of the letters, from the top to the bottom: snow to deep ice.
  constexpr std::array<std::string_view, 6> Shades{"\033[1;38;5;231m", "\033[1;38;5;195m",
    "\033[1;38;5;159m", "\033[1;38;5;123m", "\033[1;38;5;81m", "\033[1;38;5;39m"};
  constexpr std::string_view FlakeColor = "\033[38;5;255m";
  constexpr std::string_view HeartColor = "\033[38;5;203m";
  constexpr std::string_view TextColor = "\033[38;5;117m";
  constexpr std::string_view Reset = "\033[0m";

  /// @brief Flake in the air.
  struct Flake
  {
    int row;
    int column;
    int shape; ///< Index of its symbol.
  };

  /// @brief Where the banner is written.
  struct Terminal
  {
    bool moves = false;   ///< The cursor can go back to draw another picture.
    bool colors = false;
    bool unicode = false;
    int columns = Width;
  };

  /// @brief Returns a variable of the environment, empty when it is absent.
  std::string_view getVariable(const char* name)
  {
    const char* value = std::getenv(name);
    return value ? value : "";
  }

  /// @brief Returns whether this is the first process, or the only one.
  bool isFirstProcess()
  {
    for (const char* name :
      {"OMPI_COMM_WORLD_RANK", "PMIX_RANK", "PMI_RANK", "MV2_COMM_WORLD_RANK"})
    {
      if (const auto rank = getVariable(name); !rank.empty())
        return rank == "0";
    }
    return true;
  }

  /// @brief Finds out what the standard error can show.
  Terminal getTerminal()
  {
    Terminal terminal;
    std::string_view locale = getVariable("LC_ALL");
    if (locale.empty())
      locale = getVariable("LC_CTYPE");
    if (locale.empty())
      locale = getVariable("LANG");
    terminal.unicode = locale.find("UTF-8") != std::string_view::npos ||
      locale.find("utf8") != std::string_view::npos;

    if (isatty(STDERR_FILENO) && getVariable("TERM") != "dumb")
    {
      terminal.colors = getVariable("NO_COLOR").empty();
      winsize size{};
      if (ioctl(STDERR_FILENO, TIOCGWINSZ, &size) == 0 && size.ws_col > 0)
      {
        terminal.columns = size.ws_col;
        // A program in the background would draw over the text of the others.
        terminal.moves = size.ws_row > Height && tcgetpgrp(STDERR_FILENO) == getpgrp();
      }
    }
    return terminal;
  }

  /// @brief Returns the name of the program, empty where the system does not give it.
  std::string getProgramName()
  {
#if defined(__GLIBC__)
    return program_invocation_short_name;
#elif defined(__APPLE__)
    return getprogname();
#else
    return "";
#endif
  }

  /// @brief Returns whether a cell belongs to a letter.
  bool isLetter(int row, int column)
  {
    const int i = row - FirstRow, j = column - FirstColumn;
    return i >= 0 && i < static_cast<int>(Letters.size()) && j >= 0 &&
      j < static_cast<int>(Letters[i].size()) && Letters[i][j] == '#';
  }

  /// @brief Snow over the letters.
  class Snow
  {
    public:
      Snow()
      {
        for (auto& row : m_settled)
          row.fill(false);
      }

      /// @brief Moves the flakes one row and lets new ones in.
      void fall()
      {
        std::vector<Flake> falling;
        for (Flake flake : m_flakes)
        {
          if (flake.row + 1 == Height || isLetter(flake.row + 1, flake.column))
          {
            m_settled[flake.row][flake.column] = true;
            continue;
          }
          ++flake.row;
          const int drifted = flake.column + m_drift(m_random);
          if (drifted >= 0 && drifted < Width && !isLetter(flake.row, drifted))
            flake.column = drifted;
          falling.push_back(flake);
        }
        m_flakes = std::move(falling);
        for (int i = 0; i < FlakesPerFrame; ++i)
          m_flakes.push_back({0, m_column(m_random), m_shape(m_random)});
      }

      /**
       * @brief Draws the letters and the flakes.
       * @param[in] terminal What the terminal can show.
       * @return Text of the picture, with an end of line after each row.
       */
      std::string draw(const Terminal& terminal) const
      {
        std::array<std::array<int, Width>, Height> shapes;
        for (auto& row : shapes)
          row.fill(-1);
        for (const Flake& flake : m_flakes)
          shapes[flake.row][flake.column] = flake.shape;

        const std::array<std::string_view, 4> symbols = terminal.unicode
          ? std::array<std::string_view, 4>{"❄", "❅", "·", "•"}
          : std::array<std::string_view, 4>{"*", "+", ".", "."};
        const auto paint = [&](std::string_view color) {
          return terminal.colors ? color : std::string_view();
        };
        std::string text;
        for (int row = 0; row < Height; ++row)
        {
          for (int column = 0; column < Width; ++column)
          {
            if (isLetter(row, column))
            {
              text += paint(Shades[row - FirstRow]);
              text += terminal.unicode ? "█" : "#";
              text += paint(Reset);
            }
            else if (m_settled[row][column])
            {
              text += paint(FlakeColor);
              text += terminal.unicode ? "▄" : "_";
              text += paint(Reset);
            }
            else if (shapes[row][column] >= 0)
            {
              text += paint(FlakeColor);
              text += symbols[shapes[row][column]];
              text += paint(Reset);
            }
            else
              text += ' ';
          }
          text += '\n';
        }
        return text;
      }

    private:
      std::minstd_rand m_random{Seed};
      std::uniform_int_distribution<int> m_column{0, Width - 1};
      std::uniform_int_distribution<int> m_shape{0, 3};
      std::uniform_int_distribution<int> m_drift{-1, 1};
      std::vector<Flake> m_flakes;
      std::array<std::array<bool, Width>, Height> m_settled;
  };

  /// @brief Writes a text at once, so that the pictures do not flicker.
  void write(const std::string& text)
  {
    std::fwrite(text.data(), 1, text.size(), stderr);
    std::fflush(stderr);
  }

  /// @brief Shows the banner.
  void show()
  {
    const Terminal terminal = getTerminal();
    const auto paint = [&](std::string_view color, const std::string& text) {
      return terminal.colors ? std::string(color) + text + std::string(Reset) : text;
    };
    const std::string heart = terminal.unicode ? "♥" : "*";
    const std::string words = terminal.unicode
      ? "corazón · probabilidad · optimización · vascular"
      : "corazon - probabilidad - optimizacion - vascular";
    const std::string name = getProgramName();
    if (terminal.columns < Width)
    {
      write(paint(HeartColor, heart) + " COPOS  " + paint(TextColor, name) + "\n\n");
      return;
    }

    Snow snow;
    for (int frame = 0; frame < Frames; ++frame)
    {
      snow.fall();
      if (terminal.moves)
      {
        write((frame > 0 ? "\033[" + std::to_string(Height) + "A\r" : "") +
          snow.draw(terminal));
        std::this_thread::sleep_for(FrameTime);
      }
    }
    // The heart and the words take fifty columns.
    constexpr int WordsWidth = 50;
    const auto center = [](int width) {
      return std::string(std::max(0, (Width - width) / 2), ' ');
    };
    write((terminal.moves ? "" : snow.draw(terminal)) + "\n" + center(WordsWidth) +
      paint(HeartColor, heart) + " " + paint(TextColor, words) + "\n" +
      center(static_cast<int>(name.size())) + name + "\n\n");
  }

  /// @brief Shows the banner when the program loads, before `main`.
  struct Banner
  {
    Banner()
    {
      if (isFirstProcess())
        show();
    }
  };

  const Banner banner;
}

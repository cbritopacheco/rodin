/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Banner.cpp
 * @brief Banner of COPOS: its symbol and its name under the snow, before the program
 * starts.
 *
 * CMake adds this file to every program, so none of them has to ask for the banner. In a
 * terminal the snow falls and the heart beats for about a second. In a file, in a program
 * in the background, or in a terminal whose size is unknown, only the last picture is
 * written. A narrow terminal gets one line.
 *
 * Below it go the revision of the sources, the date, the number of processes and the
 * command, so that the log of a run says how to repeat it.
 *
 * It goes to the standard error, so the output of a program can still be read by another
 * one, and only from the first process of a parallel run. MPI has not started yet: the
 * number of the process comes from the variables that the launchers set.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <random>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <ctime>

#include <sys/ioctl.h>
#include <unistd.h>

#include "Logo.h"
#include "Revision.h"

namespace
{
  namespace Logo = Copos::Run::Logo;

  constexpr int Width = 78;
  constexpr int Height = 17; ///< The snow piles up on the last row.
  constexpr int SymbolRow = 1;
  constexpr int SymbolColumn = 2;
  constexpr int NameRow = 3;
  constexpr int NameColumn = 32; ///< Left side of the letters and of the texts.
  constexpr int NameWidth = 44;
  constexpr int WordsRow = 10;
  constexpr int ProgramRow = 13;

  constexpr int Frames = 32;
  constexpr int FramesPerBeat = 16;
  constexpr auto FrameTime = std::chrono::milliseconds(40);
  constexpr int FlakesPerFrame = 3;
  constexpr int Levels = 8; ///< Heights of the snow on the last row.
  constexpr unsigned Seed = 2026; ///< The same snow in every run.

  /// @brief Colour, also as the closest one of the terminals with 256.
  struct Color
  {
      int red, green, blue;
      int index;

      bool operator==(const Color&) const = default;
  };

  constexpr Color Night{16, 43, 65, 235};
  constexpr Color White{255, 255, 255, 231};
  constexpr Color Ice{112, 211, 231, 117};
  constexpr Color DeepIce{0, 131, 166, 31};
  constexpr Color Mist{156, 190, 206, 152};

  /// @brief What a character of the terminal shows, over the colour of the night.
  struct Cell
  {
      std::string_view symbol = " ";
      Color color = White;
  };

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
      bool moves = false; ///< The cursor can go back to draw another picture.
      bool colors = false;
      bool allColors = false; ///< Any colour, and not only the 256 of the table.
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
      const std::string_view depth = getVariable("COLORTERM");
      terminal.allColors = depth == "truecolor" || depth == "24bit";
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

  /// @brief Colour of the ventricle, which darkens twice in each beat.
  Color getBloodColor(int frame)
  {
    const auto bump = [&](double center) {
      const double x = (frame % FramesPerBeat - center) / 1.5;
      return std::exp(-x * x);
    };
    const double part = std::min(1.0, bump(4) + 0.6 * bump(9));
    const auto mix = [&](int from, int to) {
      return static_cast<int>(std::lround(from + part * (to - from)));
    };
    return {mix(Ice.red, DeepIce.red), mix(Ice.green, DeepIce.green),
      mix(Ice.blue, DeepIce.blue), part > 0.5 ? DeepIce.index : Ice.index};
  }

  /// @brief Characters of one frame.
  class Picture
  {
    public:
      explicit Picture(const Terminal& terminal)
        : m_terminal(terminal)
      {}

      /// @brief Changes a character.
      void set(int row, int column, const Cell& cell)
      {
        m_cells[row][column] = cell;
      }

      /**
       * @brief Draws one of the pictures of the logo.
       *
       * No flake shows through the holes of the drawing.
       *
       * @param[in] pixels Rows of pixels: `#` is white and `o` has the colour of the blood.
       * @param[in] row First row of characters.
       * @param[in] column First column of characters.
       * @param[in] blood Colour of the blood.
       */
      template <std::size_t Rows>
      void drawPixels(const std::array<std::string_view, Rows>& pixels, int row,
        int column, const Color& blood)
      {
        // Their index adds 1 and 2 for the pixels on top, and 4 and 8 for those below.
        static constexpr std::array<std::string_view, 16> Blocks{
          " ", "▘", "▝", "▀", "▖", "▌", "▞", "▛", "▗", "▚", "▐", "▜", "▄", "▙", "▟", "█"};
        for (std::size_t i = 0; i < Rows; i += 2)
        {
          const auto first = std::min(
            pixels[i].find_first_not_of(' '), pixels[i + 1].find_first_not_of(' '));
          const auto last = std::max(
            pixels[i].find_last_not_of(' '), pixels[i + 1].find_last_not_of(' '));
          for (std::size_t j = first / 2 * 2; j <= last; j += 2)
          {
            const std::array four{
              pixels[i][j], pixels[i][j + 1], pixels[i + 1][j], pixels[i + 1][j + 1]};
            const auto white = std::ranges::count(four, '#');
            const auto ice = std::ranges::count(four, 'o');
            std::size_t block = 0;
            for (std::size_t k = 0; k < four.size(); ++k)
              block += four[k] != ' ' ? std::size_t(1) << k : 0;
            Cell cell{Blocks[block], white >= ice ? White : blood};
            if (!m_terminal.unicode)
              cell.symbol = white + ice < 2 ? " " : white >= ice ? "#" : "o";
            set(row + static_cast<int>(i / 2), column + static_cast<int>(j / 2), cell);
          }
        }
      }

      /**
       * @brief Writes a text.
       * @param[in] text Text in UTF-8. The parts between asterisks are white.
       * @param[in] row Row.
       * @param[in] column First column.
       * @param[in] color Colour of the rest of the text.
       */
      void drawText(std::string_view text, int row, int column, const Color& color)
      {
        bool white = false;
        for (std::size_t i = 0, size = 1; i < text.size(); i += size)
        {
          size = 1;
          if (text[i] == '*')
          {
            white = !white;
            continue;
          }
          // The bytes of a character after the first one start with the bits 10.
          while (i + size < text.size() && (text[i + size] & 0xC0) == 0x80)
            ++size;
          set(row, column++, {text.substr(i, size), white ? White : color});
        }
      }

      /// @brief Returns the text of the picture, with an end of line after each row.
      std::string getText() const
      {
        std::string text;
        for (const auto& row : m_cells)
        {
          if (m_terminal.colors)
            text += getCode(Night, "48") + getCode(row.front().color, "38");
          Color color = row.front().color;
          for (const Cell& cell : row)
          {
            if (m_terminal.colors && cell.symbol != " " && cell.color != color)
            {
              color = cell.color;
              text += getCode(color, "38");
            }
            text += cell.symbol;
          }
          text += m_terminal.colors ? "\033[0m\n" : "\n";
        }
        return text;
      }

    private:
      /// @brief Returns the sequence that changes a colour: 38 the text, 48 the paper.
      std::string getCode(const Color& color, const std::string& which) const
      {
        const std::string start = "\033[" + which;
        if (!m_terminal.allColors)
          return start + ";5;" + std::to_string(color.index) + "m";
        return start + ";2;" + std::to_string(color.red) + ";" +
          std::to_string(color.green) + ";" + std::to_string(color.blue) + "m";
      }

      const Terminal& m_terminal;
      std::array<std::array<Cell, Width>, Height> m_cells;
  };

  /// @brief Snow that falls behind the logo and piles up on the last row.
  class Snow
  {
    public:
      /// @brief Moves the flakes one row and lets new ones in.
      void fall()
      {
        std::vector<Flake> falling;
        for (Flake flake : m_flakes)
        {
          if (++flake.row == Height - 1)
          {
            const int left = std::max(flake.column - 1, 0);
            const int right = std::min(flake.column + 1, Width - 1);
            for (int column = left; column <= right; ++column)
              m_levels[column] = std::min(m_levels[column] + 1, Levels);
            continue;
          }
          flake.column = std::clamp(flake.column + m_drift(m_random), 0, Width - 1);
          falling.push_back(flake);
        }
        m_flakes = std::move(falling);
        for (int i = 0; i < FlakesPerFrame; ++i)
          m_flakes.push_back({0, m_column(m_random), m_shape(m_random)});
      }

      /// @brief Draws the flakes and the snow of the last row.
      void draw(Picture& picture, bool unicode) const
      {
        static constexpr std::array<std::string_view, 4> Symbols{"❅", "❆", "·", "•"};
        static constexpr std::array<std::string_view, 4> PlainSymbols{"*", "+", ".", "."};
        static constexpr std::array<std::string_view, Levels + 1> Piles{
          " ", "▁", "▂", "▃", "▄", "▅", "▆", "▇", "█"};
        for (const Flake& flake : m_flakes)
        {
          picture.set(flake.row, flake.column,
            {(unicode ? Symbols : PlainSymbols)[flake.shape], Mist});
        }
        for (int column = 0; column < Width; ++column)
        {
          if (const int level = m_levels[column]; level > 0)
            picture.set(Height - 1, column, {unicode ? Piles[level] : "_"});
        }
      }

    private:
      std::minstd_rand m_random{Seed};
      std::uniform_int_distribution<int> m_column{0, Width - 1};
      std::uniform_int_distribution<int> m_shape{0, 3};
      std::uniform_int_distribution<int> m_drift{-1, 1};
      std::vector<Flake> m_flakes;
      std::array<int, Width> m_levels{};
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
    const std::string name = getProgramName();
    if (terminal.columns < Width)
    {
      write((terminal.unicode ? "❅ COPOS  " : "* COPOS  ") + name + "\n\n");
      return;
    }

    using Words = std::array<std::string_view, 2>;
    const Words words = terminal.unicode
      ? Words{"*co*razón · *p*robabilidad", "*o*ptimización · va*s*cular"}
      : Words{"*co*razon - *p*robabilidad", "*o*ptimizacion - va*s*cular"};
    const std::string shortName = name.substr(0, NameWidth);

    Snow snow;
    for (int frame = 0; frame < Frames; ++frame)
    {
      snow.fall();
      const bool isLast = frame + 1 == Frames;
      if (!terminal.moves && !isLast)
        continue;

      Picture picture(terminal);
      snow.draw(picture, terminal.unicode);
      picture.drawPixels(
        Logo::Symbol, SymbolRow, SymbolColumn, isLast ? Ice : getBloodColor(frame));
      picture.drawPixels(Logo::Letters, NameRow, NameColumn, White);
      picture.drawText(words[0], WordsRow, NameColumn, Mist);
      picture.drawText(words[1], WordsRow + 1, NameColumn, Mist);
      picture.drawText(shortName, ProgramRow, NameColumn, Ice);

      const bool goesBack = terminal.moves && frame > 0;
      write(
        (goesBack ? "\033[" + std::to_string(Height) + "A\r" : "") + picture.getText());
      if (terminal.moves && !isLast)
        std::this_thread::sleep_for(FrameTime);
    }
    write("\n");
  }

  /// @brief Writes an argument as a shell reads it.
  std::string quote(const std::string& argument)
  {
    if (!argument.empty() &&
      argument.find_first_of(" \t\n\"'\\$&|;<>()*?`") == argument.npos)
      return argument;
    std::string quoted = "'";
    for (const char c : argument)
      quoted += c == '\'' ? std::string("'\\''") : std::string(1, c);
    return quoted + "'";
  }

  /// @brief Writes how to repeat the run.
  void showRun(int argc, char** argv)
  {
    std::string text = std::string("Revision  ") + Revision;
    const std::time_t now = std::time(nullptr);
    std::array<char, 32> date{};
    if (std::strftime(
          date.data(), date.size(), ", %Y-%m-%d %H:%M:%S %z", std::localtime(&now)))
      text += date.data();
    for (const char* name : {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "MV2_COMM_WORLD_SIZE"})
    {
      if (const auto size = getVariable(name); !size.empty())
      {
        text += ", processes: " + std::string(size);
        break;
      }
    }
    text += "\nCommand  ";
    for (int i = 0; i < argc; ++i)
      text += " " + quote(argv[i]);
    write(text + "\n\n");
  }

  /**
   * @brief Shows the banner when the program loads, before `main`.
   *
   * The loaders of Linux and macOS pass the arguments of `main` to these functions.
   */
  [[gnu::constructor]] void start(int argc, char** argv)
  {
    if (!isFirstProcess())
      return;
    show();
    showRun(argc, argv);
  }
}

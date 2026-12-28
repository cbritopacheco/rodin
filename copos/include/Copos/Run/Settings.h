/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Settings.h
 * @brief Command line of the form name=value.
 */
#ifndef COPOS_RUN_SETTINGS_H
#define COPOS_RUN_SETTINGS_H

#include <algorithm>
#include <array>
#include <concepts>
#include <cstdlib>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace Copos::Run
{
  /**
   * @brief Settings `name=value` of a program.
   *
   * A mistyped name must stop the program. Those that read all their settings at the
   * start call `requireAllRead`; the others give the names they know to `requireKnown`.
   */
  class Settings
  {
    public:
      /**
       * @brief Keeps the arguments of the command line.
       *
       * Those that start with a dash, or have no equal sign, are not settings: they are
       * positional, or options of Kokkos and PETSc.
       *
       * @param[in] argc Number of arguments of `main`.
       * @param[in] argv Arguments of `main`.
       */
      Settings(int argc, char** argv)
      {
        for (int i = 1; i < argc; ++i)
        {
          const std::string argument = argv[i];
          const auto equal = argument.find('=');
          if (argument.starts_with('-') || equal == std::string::npos)
            m_others.push_back(argument);
          else
            m_values[argument.substr(0, equal)] = argument.substr(equal + 1);
        }
      }

      /// @brief Returns the arguments that are not settings, in their order.
      const std::vector<std::string>& getOthers() const
      {
        return m_others;
      }

      /**
       * @brief Whether a setting was given. It counts as read.
       * @param[in] name Name of the setting.
       * @return True when it has a value.
       */
      bool has(const std::string& name) const
      {
        m_read.insert(name);
        return m_values.contains(name);
      }

      /**
       * @brief Returns a setting.
       * @tparam T Type of the value.
       * @param[in] name Name of the setting.
       * @param[in] fallback Value when the setting was not given.
       * @return Value. A text that is not of its type stops the program.
       */
      template <class T>
      T get(const std::string& name, const T& fallback) const
      {
        m_read.insert(name);
        const auto it = m_values.find(name);
        if (it == m_values.end())
          return fallback;
        if constexpr (std::same_as<T, std::string>)
        {
          return it->second;
        }
        else
        {
          std::istringstream text(it->second);
          // A negative number would wrap in a type without sign.
          const bool wraps = std::unsigned_integral<T> && text.peek() == '-';
          T value{};
          if (wraps || !(text >> value) ||
            text.peek() != std::istringstream::traits_type::eof())
            throw std::invalid_argument(
              name + "=" + it->second + " is not a valid value.");
          return value;
        }
      }

      /**
       * @brief Returns a setting that is a text.
       * @param[in] name Name of the setting.
       * @param[in] fallback Value when the setting was not given.
       * @return Value.
       */
      std::string get(const std::string& name, const char* fallback) const
      {
        return get(name, std::string(fallback));
      }

      /**
       * @brief Replaces a value by the setting, when it was given.
       * @tparam T Type of the value.
       * @param[in] name Name of the setting.
       * @param[in,out] value Its default, and then the setting.
       */
      template <class T>
      void read(const std::string& name, T& value) const
      {
        value = get(name, value);
      }

      /**
       * @brief Returns a setting that is one of several words.
       * @param[in] name Name of the setting.
       * @param[in] words Words that it can be. The first one is the default.
       * @return Word given. Another one stops the program, with the list of them.
       */
      std::string choose(
        const std::string& name, std::initializer_list<const char*> words) const
      {
        const std::string given = get(name, *words.begin());
        std::string all;
        for (const char* word : words)
        {
          if (given == word)
            return given;
          all += (all.empty() ? "" : ", ") + std::string(word);
        }
        throw std::invalid_argument(name + " is one of: " + all + ".");
      }

      /**
       * @brief Returns a setting that is a list of numbers.
       * @param[in] name Name of the setting.
       * @return Numbers, which commas or spaces separate. Empty when it was not given.
       *         A text that is not a number stops the program.
       */
      std::vector<double> getNumbers(const std::string& name) const
      {
        std::string text = get(name, "");
        std::replace(text.begin(), text.end(), ',', ' ');
        std::istringstream stream(text);
        std::vector<double> numbers;
        for (double number; stream >> number;)
          numbers.push_back(number);
        if (!stream.eof())
          throw std::invalid_argument(name + "=" + get(name, "") + " is not a list.");
        return numbers;
      }

      /**
       * @brief Replaces some numbers by the setting that lists them, when it was given.
       * @tparam N How many numbers it takes.
       * @param[in] name Name of the setting.
       * @param[in] form What the numbers are, as `x,y,z,r`. Fewer stop the program.
       * @param[in,out] values Their defaults, and then the setting.
       */
      template <std::size_t N>
      void readNumbers(
        const std::string& name, const char* form, std::array<double, N>& values) const
      {
        if (!has(name))
          return;
        const std::vector<double> numbers = getNumbers(name);
        if (numbers.size() < N)
          throw std::invalid_argument(name + " is " + form + ".");
        std::copy_n(numbers.begin(), N, values.begin());
      }

      /**
       * @brief Changes a setting.
       * @param[in] name Name of the setting.
       * @param[in] value New value, as in the command line.
       */
      void set(const std::string& name, const std::string& value)
      {
        m_values[name] = value;
      }

      /**
       * @brief Stops the program when it was given an unknown setting, or one written
       *        in another form, as `--name=value`, which would be ignored.
       * @param[in] names Names that the program knows.
       */
      void requireKnown(const std::set<std::string>& names) const
      {
        for (const std::string& other : m_others)
        {
          if (!other.starts_with('-'))
            continue;
          const auto start = other.find_first_not_of('-');
          const std::string option =
            start == std::string::npos ? "" : other.substr(start);
          const std::string name = option.substr(0, option.find('='));
          if (names.contains(name))
            throw std::invalid_argument(
              "Write " + name + "=value, without dashes, in place of " + other + ".");
        }
        for (const auto& [name, value] : m_values)
          if (!names.contains(name))
            throw std::invalid_argument("Unknown setting " + name + "=" + value + ".");
      }

      /// @brief Stops the program when a setting was given and not read.
      void requireAllRead() const
      {
        requireKnown(m_read);
      }

    private:
      std::map<std::string, std::string> m_values;
      std::vector<std::string> m_others;
      mutable std::set<std::string> m_read; ///< Names read so far.
  };

  /**
   * @brief Reads the parameters of a program. When a setting is wrong it prints the
   *        reason and ends the program.
   *
   * It must be called before MPI and Kokkos start: the program ends without closing them.
   *
   * @tparam Read Type of the function.
   * @param[in] read Function that returns the parameters, and throws when one is wrong.
   * @return Parameters.
   */
  template <class Read>
  auto readOrExit(Read&& read)
  {
    try
    {
      return read();
    }
    catch (const std::exception& e)
    {
      std::cerr << e.what() << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
}

#endif

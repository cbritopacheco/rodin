/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Settings.h
 * @brief Command line of the programs that do not use PETSc.
 */
#ifndef COPOS_RUN_SETTINGS_H
#define COPOS_RUN_SETTINGS_H

#include <cstddef>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace Copos::Run
{
  /**
   * @brief Settings `name=value` of the command line, and the other arguments.
   */
  class Settings
  {
    public:
      /**
       * @brief Reads the command line.
       * @param[in] argc Number of arguments of `main`.
       * @param[in] argv Arguments of `main`.
       * @param[in] names Names that the program knows. Another name is an error.
       */
      Settings(int argc, char** argv, const std::set<std::string>& names)
      {
        for (int i = 1; i < argc; ++i)
        {
          const std::string argument = argv[i];
          const std::size_t equal = argument.find('=');
          if (equal == std::string::npos)
            m_positional.push_back(argument);
          else if (names.contains(argument.substr(0, equal)))
            m_values[argument.substr(0, equal)] = argument.substr(equal + 1);
          else
            throw std::runtime_error("Unknown setting '" + argument + "'.");
        }
      }

      /**
       * @brief Arguments without an equal sign.
       * @return Arguments in the order of the command line.
       */
      const std::vector<std::string>& getPositional() const
      {
        return m_positional;
      }

      /**
       * @brief Whether the setting was given.
       * @param[in] name Name of the setting.
       * @return True when it has a value.
       */
      bool has(const std::string& name) const
      {
        return m_values.contains(name);
      }

      /**
       * @brief Value of a setting as text.
       * @param[in] name Name of the setting.
       * @param[in] fallback Value when it was not given.
       * @return Value.
       */
      std::string str(const std::string& name, const std::string& fallback) const
      {
        const auto it = m_values.find(name);
        return it == m_values.end() ? fallback : it->second;
      }

      /**
       * @brief Value of a setting as a number.
       * @param[in] name Name of the setting.
       * @param[in] fallback Value when it was not given.
       * @return Value.
       */
      double num(const std::string& name, double fallback) const
      {
        const auto it = m_values.find(name);
        return it == m_values.end() ? fallback : std::stod(it->second);
      }

      /**
       * @brief Changes a setting.
       * @param[in] name Name of the setting.
       * @param[in] value New value.
       */
      void set(const std::string& name, const std::string& value)
      {
        m_values[name] = value;
      }

    private:
      std::map<std::string, std::string> m_values;
      std::vector<std::string> m_positional;
  };
}

#endif

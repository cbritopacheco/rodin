/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file KeyValues.h
 * @brief Command line arguments of the form key=value.
 */
#ifndef COPOS_RUN_KEYVALUES_H
#define COPOS_RUN_KEYVALUES_H

#include <concepts>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace Copos::Run
{
  /**
   * @brief Arguments key=value of a program.
   *
   * A key is taken out when it is read, so that `finish` finds the mistyped ones.
   */
  class KeyValues
  {
    public:
      /**
       * @brief Keeps the arguments key=value.
       *
       * Those that start with a dash, or have no equals sign, are options of
       * Kokkos and PETSc.
       *
       * @param[in] argc Number of arguments of `main`.
       * @param[in] argv Arguments of `main`.
       */
      KeyValues(int argc, char** argv)
      {
        for (int i = 1; i < argc; ++i)
        {
          const std::string argument = argv[i];
          const auto equals = argument.find('=');
          if (argument[0] != '-' && equals != std::string::npos)
            m_values[argument.substr(0, equals)] = argument.substr(equals + 1);
        }
      }

      /**
       * @brief Reads a value and takes its key out.
       * @tparam T Type of the value.
       * @param[in] key Key.
       * @param[in,out] value Value, kept when the key is absent.
       */
      template <class T>
      void read(const std::string& key, T& value)
      {
        const auto node = m_values.extract(key);
        if (node.empty())
          return;
        if constexpr (std::same_as<T, std::string>)
        {
          value = node.mapped();
        }
        else
        {
          std::istringstream text(node.mapped());
          // A negative number would wrap in a type without sign.
          const bool wraps = std::unsigned_integral<T> && text.peek() == '-';
          if (wraps || !(text >> value) ||
            text.peek() != std::istringstream::traits_type::eof())
            throw std::invalid_argument(
              key + "=" + node.mapped() + " is not a valid value.");
        }
      }

      /// @brief Stops the program when a key was not read.
      void finish() const
      {
        if (!m_values.empty())
          throw std::invalid_argument("Unknown key: " + m_values.begin()->first + ".");
      }

    private:
      std::map<std::string, std::string> m_values;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Options.h
 * @brief Command line options of the programs, read from the PETSc database.
 *
 * Each reader leaves its value as it was when the command line does not give the
 * option, so the default is written once, where the value is declared.
 */
#ifndef COPOS_RUN_OPTIONS_H
#define COPOS_RUN_OPTIONS_H

#include <array>
#include <cassert>
#include <concepts>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <petscsys.h>

#include <Rodin/Types.h>

namespace Copos::Run
{
  /**
   * @brief Stops the program when an option is outside its interval.
   * @tparam T Type of the value.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in] value Value given in the command line.
   * @param[in] lower Smallest admissible value.
   * @param[in] upper Largest admissible value.
   */
  template <class T>
  void checkOption(const std::string& name, T value, T lower, T upper)
  {
    // Written so that a NaN fails.
    if (value >= lower && value <= upper)
      return;
    std::ostringstream message;
    message << name << " is " << value << ", but it must be at least " << lower;
    if (upper < std::numeric_limits<T>::max())
      message << " and at most " << upper;
    message << '.';
    throw std::invalid_argument(message.str());
  }

  /**
   * @brief Reads a real number.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in,out] value Value, kept when the option is absent.
   * @param[in] lower Smallest admissible value.
   * @param[in] upper Largest admissible value.
   * @return Whether the command line gives the option.
   */
  inline bool readOption(const std::string& name, Rodin::Real& value,
    Rodin::Real lower = -std::numeric_limits<Rodin::Real>::infinity(),
    Rodin::Real upper = std::numeric_limits<Rodin::Real>::infinity())
  {
    PetscReal read = value;
    PetscBool set = PETSC_FALSE;
    const PetscErrorCode ierr =
      PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &read, &set);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    if (!set)
      return false;
    checkOption<Rodin::Real>(name, read, lower, upper);
    value = read;
    return true;
  }

  /**
   * @brief Reads an integer.
   * @tparam Integer Type of the value.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in,out] value Value, kept when the option is absent.
   * @param[in] lower Smallest admissible value. It is zero for a type without sign.
   * @param[in] upper Largest admissible value.
   * @return Whether the command line gives the option.
   */
  template <std::integral Integer>
    requires(!std::same_as<Integer, bool>)
  bool readOption(const std::string& name, Integer& value,
    std::type_identity_t<Integer> lower = std::numeric_limits<Integer>::lowest(),
    std::type_identity_t<Integer> upper = std::numeric_limits<Integer>::max())
  {
    PetscInt read = 0;
    PetscBool set = PETSC_FALSE;
    const PetscErrorCode ierr =
      PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &read, &set);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    if (!set)
      return false;
    // The conversion would wrap, so the interval is checked before.
    if (std::cmp_less(read, lower) || std::cmp_greater(read, upper))
    {
      throw std::invalid_argument(name + " is " + std::to_string(read) +
        ", but it must be from " + std::to_string(lower) + " to " +
        std::to_string(upper) + ".");
    }
    value = static_cast<Integer>(read);
    return true;
  }

  /**
   * @brief Reads a switch. The option alone, without a value, turns it on.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in,out] value Value, kept when the option is absent.
   * @return Whether the command line gives the option.
   */
  inline bool readOption(const std::string& name, bool& value)
  {
    PetscBool read = PETSC_FALSE;
    PetscBool set = PETSC_FALSE;
    const PetscErrorCode ierr =
      PetscOptionsGetBool(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &read, &set);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    if (set)
      value = read == PETSC_TRUE;
    return set == PETSC_TRUE;
  }

  /**
   * @brief Reads a text, such as a path.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in,out] value Value, kept when the option is absent.
   * @return Whether the command line gives the option.
   */
  inline bool readOption(const std::string& name, std::string& value)
  {
    std::array<char, PETSC_MAX_PATH_LEN> read{};
    PetscBool set = PETSC_FALSE;
    const PetscErrorCode ierr = PetscOptionsGetString(
      PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), read.data(), read.size(), &set);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    if (set)
      value = read.data();
    return set == PETSC_TRUE;
  }

  /**
   * @brief Stops the program when nobody has read an option, which is then misspelled.
   * @param[in] prefix Start of the names of the options of the program, without the
   * leading dash.
   */
  inline void requireAllRead(const std::string& prefix)
  {
    PetscInt count = 0;
    char** names = PETSC_NULLPTR;
    char** values = PETSC_NULLPTR;
    PetscErrorCode ierr = PetscOptionsLeftGet(PETSC_NULLPTR, &count, &names, &values);
    assert(ierr == PETSC_SUCCESS);
    std::string unknown;
    for (PetscInt i = 0; i < count; ++i)
    {
      if (std::string(names[i]).starts_with(prefix))
        unknown += std::string(" -") + names[i];
    }
    ierr = PetscOptionsLeftRestore(PETSC_NULLPTR, &count, &names, &values);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    if (!unknown.empty())
      throw std::invalid_argument("Unknown options:" + unknown + ".");
  }

  /**
   * @brief Sets an option of PETSc unless the command line already gives it.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in] value Default value.
   */
  inline void setDefaultOption(const std::string& name, const std::string& value)
  {
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr =
      PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &set);
    assert(ierr == PETSC_SUCCESS);
    if (!set)
    {
      ierr = PetscOptionsSetValue(PETSC_NULLPTR, name.c_str(), value.c_str());
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
  }

  /**
   * @brief Makes a linear solver factorize its matrix with MUMPS by default.
   *
   * It suits the coupled systems of velocity and pressure, which are indefinite.
   * MUMPS takes the right hand side and gives the solution in one process,
   * because its path for a sparse right hand side fails for distributed fields.
   *
   * @param[in] prefix Prefix of the solver, without the leading dash.
   */
  inline void setDirectSolver(const std::string& prefix = "")
  {
    const std::string name = "-" + prefix;
    setDefaultOption(name + "ksp_type", "preonly");
    setDefaultOption(name + "pc_type", "lu");
    setDefaultOption(name + "pc_factor_mat_solver_type", "mumps");
    setDefaultOption(name + "mat_mumps_icntl_20", "0");
    setDefaultOption(name + "mat_mumps_icntl_21", "0");
  }
}

#endif

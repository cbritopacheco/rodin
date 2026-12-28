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

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <petscsys.h>

#include <Rodin/Alert.h>
#include <Rodin/Types.h>

#include "Copos/Run/Blas.h"

namespace Copos::Run
{
  /**
   * @brief Checks the result of a call to PETSc.
   * @param[in] ierr Error code.
   */
  inline void checkPETSc(PetscErrorCode ierr)
  {
    if (ierr != PETSC_SUCCESS)
      throw std::runtime_error("PETSc failed with error " + std::to_string(ierr) + ".");
  }

  /**
   * @brief Stops the program when the text of an option is not a value of its type.
   *
   * PETSc returns an error and leaves the value at zero.
   *
   * @param[in] name Name of the option, with the leading dash.
   * @param[in] ierr Error code of the reader.
   */
  inline void checkRead(const std::string& name, PetscErrorCode ierr)
  {
    if (ierr != PETSC_SUCCESS)
      throw std::invalid_argument("The value of " + name + " cannot be read.");
  }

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
    checkRead(name, ierr);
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
    checkRead(name, ierr);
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
   * @brief Reads the time step and the number of steps of a run.
   *
   * The two default values fix how long the run lasts. If the command line gives only
   * the time step, the number of steps follows it, so that the run ends at the same
   * time.
   *
   * @param[in] stepName Name of the option of the time step, with the leading dash.
   * @param[in] countName Name of the option of the number of steps.
   * @param[in,out] dt Time step (s).
   * @param[in,out] count Number of steps.
   */
  inline void readTimeSteps(const std::string& stepName, const std::string& countName,
    Rodin::Real& dt, std::size_t& count)
  {
    constexpr Rodin::Real SmallestStep = 1.0e-9;
    const Rodin::Real end = static_cast<Rodin::Real>(count) * dt;
    const bool changesStep = readOption(stepName, dt, SmallestStep);
    if (!readOption(countName, count) && changesStep)
      count = std::max<std::size_t>(1, std::llround(end / dt));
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
    checkRead(name, ierr);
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
    checkRead(name, ierr);
    if (set)
      value = read.data();
    return set == PETSC_TRUE;
  }

  /**
   * @brief Finds the options that nobody has read.
   * @param[in] selects Tells whether an option, without its dash, is of interest.
   * @return Their names, each one after a space and a dash.
   */
  template <class Predicate>
  std::string getUnreadOptions(const Predicate& selects)
  {
    PetscInt count = 0;
    char** names = PETSC_NULLPTR;
    char** values = PETSC_NULLPTR;
    checkPETSc(PetscOptionsLeftGet(PETSC_NULLPTR, &count, &names, &values));
    std::string unread;
    for (PetscInt i = 0; i < count; ++i)
    {
      if (selects(std::string(names[i])))
        unread += std::string(" -") + names[i];
    }
    checkPETSc(PetscOptionsLeftRestore(PETSC_NULLPTR, &count, &names, &values));
    return unread;
  }

  /**
   * @brief Stops the program when nobody has read an option, which is then misspelled.
   * @param[in] prefix Start of the names of the options of the program, without the
   * leading dash.
   */
  inline void requireAllRead(const std::string& prefix)
  {
    const std::string unknown =
      getUnreadOptions([&](const std::string& name) { return name.starts_with(prefix); });
    if (!unknown.empty())
      throw std::invalid_argument("Unknown options:" + unknown + ".");
  }

  /// @brief Names, without the dash, of the options that the code gives.
  inline std::set<std::string>& getDefaultOptions()
  {
    static std::set<std::string> names;
    return names;
  }

  /**
   * @brief Warns of the options of the command line that nobody has read.
   *
   * Call it once per step. It acts in the second step, because the solvers read their
   * options when they solve. An option can be right and not apply to the case, or
   * belong to a solver that starts later, so the program goes on.
   */
  inline void warnUnreadOptions()
  {
    static size_t calls = 0;
    if (++calls != 2)
      return;
    // PETSc reads these ones when it finishes.
    static const std::set<std::string> late{
      "options_left", "options_view", "objects_dump", "malloc_dump", "malloc_view"};
    const std::string unread = getUnreadOptions([](const std::string& name) {
      return !getDefaultOptions().contains(name) && !late.contains(name);
    });
    if (!unread.empty())
    {
      Rodin::Alert::Warning() << "Nobody has read these options yet:" << unread
                              << ". They have no effect if they are misspelled."
                              << Rodin::Alert::Raise;
    }
  }

  /**
   * @brief Sets an option of PETSc unless the command line already gives it.
   * @param[in] name Name of the option, with the leading dash.
   * @param[in] value Default value.
   */
  inline void setDefaultOption(const std::string& name, const std::string& value)
  {
    PetscBool set = PETSC_FALSE;
    checkPETSc(PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &set));
    if (set)
      return;
    checkPETSc(PetscOptionsSetValue(PETSC_NULLPTR, name.c_str(), value.c_str()));
    getDefaultOptions().insert(name.substr(1));
  }

  /**
   * @brief Makes a linear solver factorize its matrix with MUMPS by default.
   *
   * It suits the coupled systems of velocity and pressure, which are indefinite.
   * MUMPS takes the right hand side and gives the solution in one process,
   * because its path for a sparse right hand side fails for distributed fields. A
   * slow BLAS gives a warning, see Blas.h.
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
    warnAboutReferenceBlas();
  }

  /**
   * @brief Makes a linear solver iterate with the factors of MUMPS by default.
   *
   * With the factors of its own matrix it takes one or two iterations. ReusedFactors
   * and ReusedNewton keep the factors for the next matrices, and the iterations
   * correct the difference down to rounding.
   *
   * @param[in] prefix Prefix of the solver, without the leading dash.
   */
  inline void setFactorizedSolver(const std::string& prefix = "")
  {
    const std::string name = "-" + prefix;
    setDefaultOption(name + "ksp_type", "gmres");
    setDefaultOption(name + "ksp_rtol", "1e-12");
    setDirectSolver(prefix);
  }

  /**
   * @brief Makes a linear solver use conjugate gradients with algebraic multigrid by
   *        default.
   *
   * It suits the harmonic fields, whose matrices are symmetric and positive.
   *
   * @param[in] prefix Prefix of the solver, without the leading dash.
   */
  inline void setMultigridSolver(const std::string& prefix)
  {
    const std::string name = "-" + prefix;
    setDefaultOption(name + "ksp_type", "cg");
    setDefaultOption(name + "pc_type", "gamg");
    setDefaultOption(name + "ksp_rtol", "1e-10");
  }
}

#endif

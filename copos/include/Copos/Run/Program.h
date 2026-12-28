/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Program.h
 * @brief Start and end of a program that uses PETSc.
 */
#ifndef COPOS_RUN_PROGRAM_H
#define COPOS_RUN_PROGRAM_H

#include <cstdlib>
#include <exception>
#include <iostream>
#include <stdexcept>

#include <mpi.h>
#include <petscsys.h>

namespace Copos::Run
{
  /**
   * @brief Runs the body of a program between the start and the end of PETSc.
   *
   * The objects that the body owns are destroyed before PETSc ends. An exception
   * is printed and gives a failure code. With several processes it also stops the
   * others, which would wait forever in their next collective call.
   *
   * @tparam Body Callable without arguments that returns the exit code.
   * @param[in] argc Number of arguments of `main`.
   * @param[in] argv Arguments of `main`.
   * @param[in] body Body of the program.
   * @return Exit code of the program.
   */
  template <class Body>
  int program(int argc, char** argv, const Body& body)
  {
    if (PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR) != PETSC_SUCCESS)
      return EXIT_FAILURE;
    int status = EXIT_FAILURE;
    try
    {
      status = body();
    }
    catch (const std::exception& e)
    {
      std::cerr << "Fatal error: " << e.what() << std::endl;
      int processes = 1;
      MPI_Comm_size(PETSC_COMM_WORLD, &processes);
      if (processes > 1)
        MPI_Abort(PETSC_COMM_WORLD, EXIT_FAILURE);
    }
    return PetscFinalize() == PETSC_SUCCESS ? status : EXIT_FAILURE;
  }

  /**
   * @brief Stops a program without parallel version when it has several processes.
   *
   * Without this check each process would solve the whole problem and all of them
   * would write the same files.
   */
  inline void requireOneProcess()
  {
    int processes = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &processes);
    if (processes > 1)
      throw std::runtime_error("This program runs with one process.");
  }

  /**
   * @brief Tells whether this process is the one that prints and writes the tables.
   * @return True in the first process.
   */
  inline bool isRoot()
  {
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    return rank == 0;
  }
}

#endif

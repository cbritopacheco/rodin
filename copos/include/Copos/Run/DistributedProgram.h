/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file DistributedProgram.h
 * @brief The main function of a program with one solver and several processes.
 */
#ifndef COPOS_RUN_DISTRIBUTEDPROGRAM_H
#define COPOS_RUN_DISTRIBUTEDPROGRAM_H

#include <cstdlib>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <petscsys.h>

#include <Rodin/MPI.h>

#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

namespace Copos::Run
{
  /**
   * @brief Runs a solver, by default with a direct linear solver.
   * @tparam Solver Its constructor takes the processes, and run() solves the problem
   *                or throws.
   * @param[in] argc Number of arguments of `main`.
   * @param[in] argv Arguments of `main`.
   * @return Exit code of the program.
   */
  template <class Solver>
  int runSolver(int argc, char** argv)
  {
    return program(argc, argv, [&] {
      setDirectSolver();
      boost::mpi::environment environment(argc, argv);
      const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
      Solver(Rodin::Context::MPI(environment, world)).run();
      return EXIT_SUCCESS;
    });
  }
}

#endif

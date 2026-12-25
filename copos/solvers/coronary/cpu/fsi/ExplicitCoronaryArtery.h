/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExplicitCoronaryArtery.h
 * @brief Coronary tree with P1/P1 blood and an elastic wall, solved one after the other.
 */
#ifndef COPOS_CORONARY_CPU_FSI_EXPLICITCORONARYARTERY_H
#define COPOS_CORONARY_CPU_FSI_EXPLICITCORONARYARTERY_H

#include <string>

#include "Copos/Coupling/ExplicitCoupling.h"

/**
 * @brief Runs the solver, with one process.
 * @param[in] argc Number of arguments of `main`.
 * @param[in] argv Arguments of `main`.
 * @param[in] name Start of the names of the files that it writes.
 * @param[in] scheme Coupling of the blood and the wall, unless the command line gives
 *            another one with `-coronary_coupling`.
 * @return Exit code of the program.
 */
int runExplicitCoronaryArtery(
  int argc, char** argv, const std::string& name, Copos::Coupling::Scheme scheme);

#endif

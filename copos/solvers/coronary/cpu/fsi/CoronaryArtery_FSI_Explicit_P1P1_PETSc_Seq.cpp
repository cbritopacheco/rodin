/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq.cpp
 * @brief Coronary tree with P1/P1 blood and the Robin-Robin coupling of Burman, Durst,
 *        Fernandez, Guzman and Ruz (2025).
 *
 * ExplicitCoronaryArtery.cpp has the model and the labels of the meshes, and
 * Copos/Coupling/ExplicitCoupling.h the coupling.
 */
#include "ExplicitCoronaryArtery.h"

int main(int argc, char** argv)
{
  return runExplicitCoronaryArtery(
    argc, argv, "CoronaryArtery_FSI_Explicit_P1P1", Copos::Coupling::Scheme::Robin);
}

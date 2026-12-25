/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Theta_PETSc_Seq.cpp
 * @brief Coronary tree with P1/P1 blood and the Robin-Robin coupling with an interface
 *        variable of He, Wick, Yue and Zheng (arXiv:2612.16745, 2026).
 *
 * The model is that of `CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq`, in
 * ExplicitCoronaryArtery.cpp. Here the blood receives the traction that the wall has just
 * had, and not the last one of the blood itself. A step has the same cost, one solve of
 * the wall and one of the blood, and the two velocities differ less on the interface.
 * Copos/Coupling/ExplicitCoupling.h has the equations of both couplings.
 */
#include "ExplicitCoronaryArtery.h"

int main(int argc, char** argv)
{
  return runExplicitCoronaryArtery(
    argc, argv, "CoronaryArtery_FSI_Theta", Copos::Coupling::Scheme::Theta);
}

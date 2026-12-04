/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file UPS.cpp
 * @brief Left atrial electromechanics with the stabilized
 * displacement-pressure-stress formulation.
 */
#include "Driver.h"

int main(int argc, char** argv)
{
  using namespace Rodin::Examples::Heart::AtriumShell;
  return run<Formulation::UPS>(argc, argv);
}

/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CCMLC2014_0D.cpp
 * @brief Left ventricle and its circulation with ordinary differential equations.
 *
 * Integrates the reduced model of Caruel, Chabiniok, Moireau, Lecarpentier and Chapelle
 * (2014) with two arterial compartments in series, each one a resistance and a
 * compliance, for three beats. The ventricle has the activation and the atrial pressure
 * of the coronary programs. The output is ccmlc2014_0d_cycle.csv.
 */
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>

#include "Copos/Coronary/Ventricle.h"

using namespace Copos::Coronary;
using Rodin::Real;

int main()
{
  // The waveforms, the passive energy and the tolerances are those of the coronary
  // programs.
  Ventricle::Input in =
    makeVentricleInput(Rodin::Heart::CCMLC2014::Model::WindkesselRheology::Cross);

  // Geometry / inertia
  in.rho = 1.0e3;
  in.R0 = 2.4e-2;
  in.d0 = 1.45e-2;

  // Active law parameters
  in.Es = 3.0e6;
  in.mu = 70.0;
  in.eta = 70.0;
  in.alpha = 1.5;
  in.alphaR = 0.12;
  in.k0 = 1.0e5;
  in.sigma0 = 1.25e5;

  // Windkessel
  in.Rp = 5.0e7;
  in.Cp = 6e-9;
  in.Rd = 1.0e8;
  in.Cd = 1.0e-9;

  in.mu_0 = 5.35;
  in.mu_Inf = 0.0033;
  in.lambda = 14.445;
  in.n = 0.8;
  in.m = 0.003;
  in.yasuda = 0.62;
  in.mu_plasma = 0.0032704;
  in.k_0 = 3.5678;
  in.gamma_c = 10.2754;
  in.k_Inf = 1.5352;
  in.proximalRadius = 0.0125;
  in.proximalLength = 0.35;
  in.distalRadius = 0.002;
  in.distalLength = 0.55;

  // Valve parameters
  in.Kat = 6.0e-7;
  in.Kp = 5.0e-11;
  in.Kar = 1.0e-7;
  in.cavityCapacity = 5.0e-12;

  Ventricle ventricle(in);
  initializeVentricle(ventricle, in);

  constexpr Real dt = 1e-3;
  constexpr int Steps = 2550;
  try
  {
    std::ofstream history;
    history.exceptions(std::ios::failbit | std::ios::badbit);
    history.open("ccmlc2014_0d_cycle.csv");
    writeHistoryColumns(history);
    for (int step = 0; step < Steps; ++step)
    {
      advance(ventricle, dt);
      writeHistory(history, ventricle, in);
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "Fatal error: " << e.what() << '\n';
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}

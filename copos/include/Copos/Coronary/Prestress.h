/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Prestress.h
 * @brief Balance of the wall with the pressure of the blood before the first step.
 */
#ifndef COPOS_CORONARY_PRESTRESS_H
#define COPOS_CORONARY_PRESTRESS_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include <petscsnes.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/PoroelasticArtery.h"

namespace Copos::Coronary
{
  /**
   * @brief Inflates the wall at rest up to a pressure, in increments.
   *
   * The pressure acts on the deformed inner face. The end of the inlet is clamped and
   * the ends of the outlets rest on the springs of the artery. The increments are at
   * most `prestressMaxIncrement`. One that does not converge is halved, and the program
   * stops after `prestressMaxBisections` of them.
   *
   * @tparam Law Type of the law of the wall.
   * @tparam Displacement Type of the displacement.
   * @param[in] law Law of the wall.
   * @param[in,out] displacement Displacement of the wall. It starts at zero and ends in
   *                balance with the pressure.
   * @param[in] target Pressure (Pa).
   * @param[in] artery Parameters of the increments and of the springs.
   * @param[in] prefix Prefix of the options of the nonlinear solver.
   * @param[in] report Whether this process prints the number of solves.
   * @return Pressure in balance with the wall: the target but for round-off (Pa).
   */
  template <class Law, class Displacement>
  Rodin::Real prestress(const Law& law, Displacement& displacement, Rodin::Real target,
    const PoroelasticArtery& artery, const std::string& prefix, bool report)
  {
    using namespace Rodin;
    using namespace Rodin::Variational;

    const auto& space = displacement.getFiniteElementSpace();
    PETSc::Variational::TrialFunction d(space);
    PETSc::Variational::TestFunction w(space);
    Real pressure = 0.0;

    Solid::InternalVirtualWorkTangent tangent(law, d, w, displacement);
    Solid::InternalVirtualWorkResidual internal(law, w, displacement);
    Solid::FollowerPressureTangent loadTangent(pressure, d, w, displacement);
    loadTangent.over(BoundarySolid::FSI);
    Solid::FollowerPressureForce load(pressure, w, displacement);
    load.over(BoundarySolid::FSI);
    const FlatSet<Geometry::Attribute> outlets(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());

    Problem balance(d, w);
    balance = tangent + internal + loadTangent + load +
      artery.aViscCondition * BoundaryIntegral(d, w).over(outlets) +
      artery.aViscCondition * BoundaryIntegral(displacement, w).over(outlets) +
      DirichletBC(d, VectorFunction{Zero(), Zero(), Zero()})
        .on(BoundarySolid::Inlet, BoundarySolid::FSIRing);
    balance.assemble();

    Solver::KSP linear(balance);
    Solver::SNES newton(linear);
    PetscErrorCode ierr = SNESSetOptionsPrefix(newton.getHandle(), prefix.c_str());
    assert(ierr == PETSC_SUCCESS);
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    newton.setStateUpdate(
      [&](const PETSc::Math::Vector& state) { displacement.setData(state, 0); });

    const std::size_t increments = std::max(artery.prestressSteps,
      static_cast<std::size_t>(std::ceil(target / artery.prestressMaxIncrement)));
    Real increment = target / static_cast<Real>(increments);
    Real reached = 0.0;
    Displacement balanced(displacement);
    std::size_t solves = 0, halvings = 0;

    while (reached < target * (1.0 - 1.0e-12))
    {
      pressure = std::min(reached + increment, target);
      newton.solve();
      ++solves;
      if (newton.converged())
      {
        reached = pressure;
        balanced.setData(displacement.getData());
        continue;
      }

      // Newton starts again from the last balance.
      ierr = VecCopy(balanced.getData(), balance.getLinearSystem().getSolution());
      assert(ierr == PETSC_SUCCESS);
      displacement.setData(balanced.getData());
      if (++halvings > artery.prestressMaxBisections)
        throw std::runtime_error("The prestress stopped at " + std::to_string(reached) +
          " of " + std::to_string(target) + " Pa.");
      increment *= 0.5;
    }
    (void)ierr;

    if (report)
      Alert::Info() << "Prestressed wall to " << target << " Pa in " << solves
                    << " solve(s), " << halvings << " with a halved increment"
                    << Alert::Raise;
    return reached;
  }
}

#endif

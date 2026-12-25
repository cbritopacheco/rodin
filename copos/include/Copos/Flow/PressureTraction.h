/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_COPOS_FLOW_PRESSURETRACTION_H
#define RODIN_COPOS_FLOW_PRESSURETRACTION_H

/**
 * @file PressureTraction.h
 * @brief Interface traction of a uniform pressure.
 */

#include <cassert>

#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "Copos/Run/LinearSolve.h"

namespace Copos::Flow
{
  /**
   * @brief Sets the traction whose load on an interface is the one of a pressure.
   *
   * The traction @f$T@f$ is measured per reference area. With @f$J@f$ the stretch
   * of the faces it satisfies, for every test function,
   * @f[
   *   \int_\Gamma\tfrac1J\,T\cdot v\,dS=\int_\Gamma p\,n\cdot v\,dS .
   * @f]
   * A fluid at rest under @f$p@f$ and a wall in equilibrium with its follower
   * load therefore stay in equilibrium when they start to exchange @f$T@f$. An
   * average of @f$p\,n@f$ at the nodes does not have this property, because the
   * normal jumps between the faces.
   *
   * @tparam Traction Vector grid function on the fluid mesh.
   * @tparam Normal Type of the normal.
   * @tparam InverseStretch Scalar function, constant on each face.
   * @param[out] traction Traction @f$T@f$, zero away from the interface.
   * @param[in] pressure Uniform pressure @f$p@f$.
   * @param[in] normal Outward unit normal of the fluid.
   * @param[in] inverseStretch Reference area per unit of current area, @f$1/J@f$.
   * @param[in] interface Attribute of the interface.
   */
  template <class Traction, class Normal, class InverseStretch>
  void setPressureTraction(Traction& traction, Rodin::Real pressure, const Normal& normal,
    const InverseStretch& inverseStretch, Rodin::Geometry::Attribute interface)
  {
    using namespace Rodin;
    const auto& space = traction.getFiniteElementSpace();
    PETSc::Variational::TrialFunction trace(space);
    PETSc::Variational::TestFunction test(space);
    Variational::Problem projection(trace, test);
    projection =
      Variational::BoundaryIntegral(inverseStretch * Variational::Dot(trace, test))
        .over(interface) -
      Variational::BoundaryIntegral(pressure * normal, test).over(interface);
    projection.assemble();

    // The system is singular away from the interface and consistent there.
    Solver::KSP solver(projection);
    solver.setPrefix("pressure_traction_");
    solver.setType(KSPCG);
    solver.setTolerances(1e-12, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
    ::PC preconditioner = PETSC_NULLPTR;
    PetscErrorCode ierr = KSPGetPC(solver.getHandle(), &preconditioner);
    assert(ierr == PETSC_SUCCESS);
    ierr = PCSetType(preconditioner, PCJACOBI);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    Run::solve(solver);
    traction.setData(trace.getSolution().getData());
  }
}

#endif

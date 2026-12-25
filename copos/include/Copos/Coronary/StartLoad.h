/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file StartLoad.h
 * @brief Start of a run: static load of the wall and ramp of the pressures.
 */
#ifndef COPOS_CORONARY_STARTLOAD_H
#define COPOS_CORONARY_STARTLOAD_H

#include <cstddef>
#include <stdexcept>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Run/Options.h"
#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Pressures of the artery during the first steps.
   *
   * The wall takes a part of the pressure in static equilibrium, before the first
   * step. The rest grows during some steps. Without prestress the pressures can grow
   * from zero.
   */
  struct StartLoad
  {
    using Real = Rodin::Real;

    std::size_t prestressSteps; ///< Static increments, zero without prestress.
    Real prestressFraction = 1.0; ///< Part of the pressure of the prestress.
    std::size_t prestressRampSteps = 0; ///< Time steps that add the rest.
    std::size_t rampSteps = 0; ///< Time steps from zero, without prestress.

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      Run::readOption("-coronary_prestress_steps", prestressSteps);
      Run::readOption("-coronary_prestress_fraction", prestressFraction, 0.0, 1.0);
      Run::readOption("-coronary_prestress_ramp_steps", prestressRampSteps);
      Run::readOption("-coronary_ramp_steps", rampSteps);
    }

    /**
     * @brief Returns the factor of the pressures in a time step.
     * @param[in] step Number of the step, from one.
     * @return Factor from 0 to 1. With prestress the first step has the pressure of the
     *         prestress.
     */
    Real getFactor(std::size_t step) const
    {
      using Rodin::Examples::Heart::smoothstep;
      if (prestressSteps == 0)
        return rampSteps == 0 ? Real(1) : smoothstep(Real(step) / Real(rampSteps));
      if (prestressRampSteps == 0)
        return 1.0;
      return prestressFraction +
        (1.0 - prestressFraction) *
        smoothstep(Real(step - 1) / Real(prestressRampSteps));
    }
  };

  /**
   * @brief Finds the static equilibrium of the wall under the pressure of the lumen.
   *
   * The pressure follows the normal and the area of the deformed wall. It grows in
   * equal increments, and Newton solves each of them from the one before. An increment
   * without solution throws.
   *
   * @tparam Law Type of the hyperelastic law.
   * @tparam Displacement Vector field of PETSc of degree one on the mesh of the wall.
   * @param[in] law Law of the wall.
   * @param[in] pressure Pressure of the lumen (Pa).
   * @param[in] steps Number of increments.
   * @param[in] interface Label of the inner face.
   * @param[in] clamped Labels of the faces that do not move.
   * @param[in] springs Labels of the faces on springs.
   * @param[in] stiffness Stiffness of the springs per unit of area (Pa/m).
   * @param[in,out] displacement Displacement of the wall, zero at the start.
   */
  template <class Law, class Displacement>
  void prestressWall(const Law& law, Rodin::Real pressure, std::size_t steps,
    Rodin::Geometry::Attribute interface,
    const Rodin::FlatSet<Rodin::Geometry::Attribute>& clamped,
    const Rodin::FlatSet<Rodin::Geometry::Attribute>& springs, Rodin::Real stiffness,
    Displacement& displacement)
  {
    using namespace Rodin;
    using namespace Rodin::Variational;
    const auto& space = displacement.getFiniteElementSpace();
    PETSc::Variational::TrialFunction d(space);
    PETSc::Variational::TestFunction w(space);
    Real applied = 0.0;
    Solid::InternalVirtualWorkTangent tangent(law, d, w, displacement);
    Solid::InternalVirtualWorkResidual residual(law, w, displacement);
    Solid::FollowerPressureForce load(applied, w, displacement);
    load.over(interface);
    Solid::FollowerPressureTangent loadTangent(applied, d, w, displacement);
    loadTangent.over(interface);

    const std::size_t dim = space.getMesh().getSpaceDimension();
    const VectorFunction zero(dim, [dim](const Geometry::Point&) {
      return Math::SpatialVector<Real>(Math::SpatialVector<Real>::Zero(dim));
    });
    Problem equilibrium(d, w);
    equilibrium =
      tangent + residual + loadTangent + load + DirichletBC(d, zero).on(clamped);
    if (!springs.empty())
    {
      equilibrium += stiffness * BoundaryIntegral(d, w).over(springs);
      equilibrium += stiffness * BoundaryIntegral(displacement, w).over(springs);
    }
    equilibrium.assemble();
    Solver::KSP ksp(equilibrium);
    Solver::SNES newton(ksp);
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    newton.setStateUpdate(
      [&](const PETSc::Math::Vector& state) { displacement.setData(state, 0); });

    for (std::size_t k = 1; k <= steps; ++k)
    {
      applied = Real(k) / Real(steps) * pressure;
      newton.solve();
      if (!newton.converged())
      {
        throw std::runtime_error("Newton of the prestress did not converge at " +
          std::to_string(applied) + " Pa, increment " + std::to_string(k) + " of " +
          std::to_string(steps) + ".");
      }
    }
  }
}

#endif

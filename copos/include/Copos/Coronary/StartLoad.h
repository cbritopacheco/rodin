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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

#include <petscsnes.h>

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

    std::size_t prestressSteps; ///< Least number of increments, zero without prestress.
    Real prestressFraction = 1.0; ///< Part of the pressure of the prestress.
    std::size_t prestressRampSteps = 0; ///< Time steps that add the rest.
    std::size_t rampSteps = 0; ///< Time steps from zero, without prestress.

    /// Largest increment of the prestress (Pa), and how many times it can be halved.
    Real prestressMaxIncrement = std::numeric_limits<Real>::infinity();
    std::size_t prestressMaxBisections = 10;

    /// @brief Reads the options of the command line.
    void readOptions()
    {
      Run::readOption("-coronary_prestress_steps", prestressSteps);
      Run::readOption("-coronary_prestress_fraction", prestressFraction, 0.0, 1.0);
      Run::readOption("-coronary_prestress_ramp_steps", prestressRampSteps);
      Run::readOption("-coronary_prestress_max_increment", prestressMaxIncrement, 1.0);
      Run::readOption("-coronary_prestress_max_bisections", prestressMaxBisections);
      Run::readOption("-coronary_ramp_steps", rampSteps);
    }

    /**
     * @brief Returns the part of the way from the prestress to the full pressure.
     * @param[in] step Number of the step, from one.
     * @return Factor from 0, in the first step, to 1.
     */
    Real getRamp(std::size_t step) const
    {
      return prestressRampSteps == 0
        ? Real(1)
        : Rodin::Examples::Heart::smoothstep(Real(step - 1) / Real(prestressRampSteps));
    }

    /**
     * @brief Returns the factor of the pressures in a time step.
     * @param[in] step Number of the step, from one.
     * @return Factor from 0 to 1. With prestress the first step has the pressure of the
     *         prestress.
     */
    Real getFactor(std::size_t step) const
    {
      if (prestressSteps > 0)
        return prestressFraction + (1.0 - prestressFraction) * getRamp(step);
      return rampSteps == 0
        ? Real(1)
        : Rodin::Examples::Heart::smoothstep(Real(step) / Real(rampSteps));
    }
  };

  /// @brief Faces that load and hold the wall.
  struct WallSupport
  {
    Rodin::Geometry::Attribute interface; ///< Inner face, with the pressure.
    Rodin::FlatSet<Rodin::Geometry::Attribute> clamped; ///< Faces that do not move.
    Rodin::FlatSet<Rodin::Geometry::Attribute> springs; ///< Faces on springs.
    Rodin::Real stiffness = 0.0; ///< Stiffness of the springs per unit of area (Pa/m).

    /// Faces on springs that act along the normal at rest, as the contact with the heart.
    Rodin::FlatSet<Rodin::Geometry::Attribute> contact;
    Rodin::Real contactStiffness = 0.0; ///< Stiffness of the contact (Pa/m).
  };

  /**
   * @brief Finds the static equilibrium of the wall under the pressure of the lumen.
   *
   * The pressure follows the normal and the area of the deformed wall. It grows in
   * equal increments, and Newton solves each of them from the one before. An increment
   * without solution is halved, and the program stops when that has happened too many
   * times.
   *
   * The supports must be the ones that the wall has in the first time step. With another
   * set the first step does not start from equilibrium: the force of the missing support
   * is the residual of its first solve.
   *
   * @tparam Law Type of the hyperelastic law.
   * @tparam Displacement Vector field of PETSc of degree one on the mesh of the wall.
   * @param[in] law Law of the wall.
   * @param[in] pressure Pressure of the lumen (Pa).
   * @param[in] load Number and size of the increments.
   * @param[in] support Faces that load and hold the wall.
   * @param[in,out] displacement Displacement of the wall, zero at the start.
   * @param[in] prefix Prefix of the options of the nonlinear solver.
   * @return Number of increments solved.
   */
  template <class Law, class Displacement>
  std::size_t prestressWall(const Law& law, Rodin::Real pressure, const StartLoad& load,
    const WallSupport& support, Displacement& displacement,
    const std::string& prefix = "")
  {
    using namespace Rodin;
    using namespace Rodin::Variational;
    const auto& space = displacement.getFiniteElementSpace();
    PETSc::Variational::TrialFunction d(space);
    PETSc::Variational::TestFunction w(space);
    Real applied = 0.0;
    Solid::InternalVirtualWorkTangent tangent(law, d, w, displacement);
    Solid::InternalVirtualWorkResidual residual(law, w, displacement);
    Solid::FollowerPressureForce force(applied, w, displacement);
    force.over(support.interface);
    Solid::FollowerPressureTangent forceTangent(applied, d, w, displacement);
    forceTangent.over(support.interface);

    const std::size_t dim = space.getMesh().getSpaceDimension();
    const VectorFunction zero(dim, [dim](const Geometry::Point&) {
      return Math::SpatialVector<Real>(Math::SpatialVector<Real>::Zero(dim));
    });
    Problem equilibrium(d, w);
    equilibrium = tangent + residual + forceTangent + force +
      DirichletBC(d, zero).on(support.clamped);
    if (!support.springs.empty())
    {
      equilibrium += support.stiffness * BoundaryIntegral(d, w).over(support.springs);
      equilibrium +=
        support.stiffness * BoundaryIntegral(displacement, w).over(support.springs);
    }
    if (!support.contact.empty())
    {
      // The contact is linear: its normal is the one of the wall at rest.
      constexpr std::size_t ContactOrder = 2;
      const auto normal = BoundaryNormal(space.getMesh());
      auto contactTangent = BoundaryIntegral(Dot(d, normal), Dot(w, normal));
      contactTangent.over(support.contact).setOrder(ContactOrder);
      auto contactForce = BoundaryIntegral(Dot(displacement, normal), Dot(w, normal));
      contactForce.over(support.contact).setOrder(ContactOrder);
      equilibrium += support.contactStiffness * contactTangent;
      equilibrium += support.contactStiffness * contactForce;
    }
    equilibrium.assemble();
    Solver::KSP ksp(equilibrium);
    Solver::SNES newton(ksp);
    Run::checkPETSc(SNESSetOptionsPrefix(newton.getHandle(), prefix.c_str()));
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    newton.setStateUpdate(
      [&](const PETSc::Math::Vector& state) { displacement.setData(state, 0); });

    std::size_t increments = std::max(load.prestressSteps,
      static_cast<std::size_t>(std::ceil(pressure / load.prestressMaxIncrement)));
    std::size_t done = 0, solved = 0, halvings = 0;
    Displacement balanced(displacement);
    while (done < increments)
    {
      applied = Real(done + 1) / Real(increments) * pressure;
      newton.solve();
      if (newton.converged())
      {
        ++done;
        ++solved;
        balanced.setData(displacement.getData());
        continue;
      }
      if (++halvings > load.prestressMaxBisections)
        throw std::runtime_error("The prestress of the wall stopped at " +
          std::to_string(Real(done) / Real(increments) * pressure) + " of " +
          std::to_string(pressure) + " Pa.");
      done *= 2;
      increments *= 2;
      // Newton starts again from the last equilibrium.
      Run::checkPETSc(
        VecCopy(balanced.getData(), equilibrium.getLinearSystem().getSolution()));
      displacement.setData(balanced.getData());
    }
    return solved;
  }
}

#endif

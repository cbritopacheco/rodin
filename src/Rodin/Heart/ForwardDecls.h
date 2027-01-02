/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ForwardDecls.h
 * @brief Forward declarations for the Heart module.
 */
#ifndef RODIN_HEART_FORWARDDECLS_H
#define RODIN_HEART_FORWARDDECLS_H

#include "Rodin/Types.h"
#include "Rodin/Heart/CCMLC2014/HolzapfelReducedLaw.h"
#include "Rodin/Heart/CCMLC2014/PassiveLaw.h"
#include "Rodin/Heart/PoroelasticSphere/PassiveLaw.h"

namespace Rodin::Heart
{
  namespace CCMLC2014::Solver
  {
    template <class PassiveEnergyLaw, class PassiveLaw>
    class StepperT;
  }

  /**
   * @brief Default CCMLC2014 0D ventricular model type.
   *
   * The default template arguments are declared here, and only here — an
   * alias template cannot be redeclared elsewhere with defaults.
   *
   * @tparam PassiveEnergyLaw Reduced passive energy law.
   * @tparam PassiveLaw Passive stress operator from the reduced invariants.
   */
  template <
    class PassiveEnergyLaw = HolzapfelReducedLaw<Real>,
    class PassiveLaw = CCMLC2014PassiveLaw<Real>>
  using CCMLC2014T = CCMLC2014::Solver::StepperT<PassiveEnergyLaw, PassiveLaw>;

  namespace PoroelasticSphere::Solver
  {
    template <class PassiveEnergyLaw, class PassiveLaw>
    class StepperT;
  }

  /**
   * @brief Default 0D poroelastic sphere model type.
   *
   * Spherical shell reduction of the solid-incompressible poroelastic wall
   * with the Usyk-type passive energy, the CCMLC2014 active, valve and
   * circulation laws, exponential pore storage and shear-dependent venous
   * drainage. The CCMLC2014 reduced-invariant energy remains available
   * through HolzapfelReducedLaw / PoroelasticSphere::PassiveLaw.
   *
   * @tparam PassiveEnergyLaw Passive energy law.
   * @tparam PassiveLaw Radial Piola stress operator.
   */
  template <class PassiveEnergyLaw = UsykSphericalEnergy<Real>,
    class PassiveLaw = UsykSpherePassiveLaw<Real>>
  using PoroelasticSphereT =
    PoroelasticSphere::Solver::StepperT<PassiveEnergyLaw, PassiveLaw>;
}

#endif

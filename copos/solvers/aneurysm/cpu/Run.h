/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Run.h
 * @brief A run of the artery with an aneurysm on the CPU: the wall, the blood, the
 *        ventricle of the inlet and the windkessels of the outlets, step by step.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_RUN_H
#define COPOS_SOLVERS_ANEURYSM_CPU_RUN_H

#include <functional>
#include <vector>

#include "Blood.h"
#include "BloodElasticity.h"
#include "BloodLaw.h"
#include "BloodShear.h"
#include "Copos/Aneurysm/Case.h"
#include "Copos/Aneurysm/WallCoupling.h"

namespace Copos::Aneurysm
{
  /// @brief Options of the blood of the CPU program, beyond those of Case.
  struct BloodOptions
  {
    CarreauYasudaLaw carreau; ///< Carreau-Yasuda; a run sets its plateau.
    ElasticLaw elastic; ///< Viscoelastic blood.
    Real tangentialDamping = 1.0e3; ///< Damping along the inlet (Pa s/m).
    Real meshStiffening = 0.75; ///< Stiffening of small cells of the mesh motion.

    /// @brief Reads the options of the command line, which start with `-aneurysm_`.
    void readOptions();
  };

  /**
   * @brief Energies and powers of a step, for the balance of the energy.
   *
   * The energies are those of the end of the step and the powers those of the step.
   * With @f$ E @f$ the sum of the four energies, the scheme obeys
   * @f[
   *   \frac{E^{n+1} - E^n}{\Delta t} = P_{in} - D_{visc} - D_{time} - K_{out}
   *   - D_{tan} - D_{stab} - D_{profile} - D_{wk} - P_{coupling} - R_{wall} .
   * @f]
   * The viscosity, backward Euler, the damping along the inlet and the resistances only
   * take energy. The stabilisation may give back a part of what it has taken, because
   * its projections are those of the step before, and so may the elastic stress, whose
   * power is in @f$ D_{visc} @f$. The scheme of the wall is what is left of its own
   * balance, getWallRemainder(). Nothing is left of that of the blood, and
   * getBloodRemainder() is its defect.
   */
  struct EnergyRecord
  {
    Real time = 0; ///< Time (s).
    Real kinetic = 0; ///< Kinetic energy of the blood (J).
    Real wallKinetic = 0; ///< Kinetic energy of the wall (J).
    Real wallElastic = 0; ///< Elastic energy of the wall (J).
    Real outletEnergy = 0; ///< Energy of the compliances (J).
    Real inletPower = 0; ///< Power that the inlet gives the blood (W).
    Real outletPower = 0; ///< Power that the blood gives through the outlets (W).
    Real windkesselPower = 0; ///< Power that the windkessels receive (W).
    Real windkesselDissipation = 0; ///< Power that they dissipate (W).
    Real viscousPower = 0; ///< Power that the stress of the blood dissipates (W).
    Real stabilizationPower = 0; ///< Power that the stabilisation takes (W).
    Real timeDissipation = 0; ///< Power that backward Euler takes from the blood (W).
    Real kineticOutflow = 0; ///< Kinetic energy that leaves through the openings (W).
    Real tangentialPower = 0; ///< Power of the damping along the inlet (W).
    Real bloodWallPower = 0; ///< Power that the blood gives through the wall (W).
    Real wallPower = 0; ///< Power that the wall receives from the blood (W).

    /// @brief Sum of the energies. @return Blood, wall and compliances (J).
    Real getEnergy() const
    {
      return kinetic + wallKinetic + wallElastic + outletEnergy;
    }

    /**
     * @brief Defect of the energy of the blood in the step.
     * @param[in] last Record of the step before.
     * @return What the kinetic energy lost and no term explains, zero (W).
     */
    Real getBloodRemainder(const EnergyRecord& last) const
    {
      return inletPower - outletPower - viscousPower - timeDissipation -
        kineticOutflow - tangentialPower - stabilizationPower - bloodWallPower -
        (kinetic - last.kinetic) / (time - last.time);
    }

    /**
     * @brief Power that the scheme of the wall takes in the step.
     * @param[in] last Record of the step before.
     * @return What the wall received and did not keep (W).
     */
    Real getWallRemainder(const EnergyRecord& last) const
    {
      return wallPower -
        (wallKinetic + wallElastic - last.wallKinetic - last.wallElastic) /
        (time - last.time);
    }

    /**
     * @brief Defect of the energy of the windkessels in the step.
     * @param[in] last Record of the step before.
     * @return What they received less what they kept and dissipated, zero (W).
     */
    Real getOutletRemainder(const EnergyRecord& last) const
    {
      return windkesselPower - windkesselDissipation -
        (outletEnergy - last.outletEnergy) / (time - last.time);
    }
  };

  /// @brief What a run shows of a step to the program that asked for it.
  struct StepView
  {
    std::size_t step; ///< Number of the step, from one.
    const Lumen& lumen; ///< Wall of the mesh.
    const Blood& blood; ///< Blood, with the fields of the step.
    WallCoupling& coupling; ///< Wall side of the coupling.
    const StepRecord& record; ///< History of the step.
    const EnergyRecord& energy; ///< Energies of the step.

    /// Elastic stress of the blood, or null when the law has none.
    const BloodElasticity* elasticity;

    /// Factor of the profile of each outlet, @f$ A \int u_n^2 / Q^2 @f$, of the step.
    const std::vector<OutletProfile>& profiles;

    /**
     * Largest difference of the two velocities on the wall after each coupling
     * iteration of the step (m/s).
     */
    const std::vector<Real>& slips;

    /// Relative change of the wall in each coupling iteration of the step.
    const std::vector<Real>& changes;

    /// Shear stress of the wall and rheology of the blood of the step.
    const BloodShear& shear;
  };

  /// @brief Changes of a run that the checks need and the options do not give.
  struct RunControls
  {
    /// Pressure of the inlet by the time (Pa); empty takes that of the ventricle.
    std::function<Real(Real)> inletPressure;

    /**
     * Pressure of the blood at the start (Pa); negative takes the reference pressure.
     * Another value starts the blood and its traction on the wall away from the
     * pressure of the preload of the wall: it is the control of the check of rest.
     */
    Real startPressure = -1.0;

    std::function<void(const StepView&)> observe; ///< Called at the end of each step.
    bool isQuiet = false; ///< Whether the steps are not printed.
  };

  /// @brief What a run returns.
  struct RunResult
  {
    Real referencePressure = 0; ///< Pressure of the preload (Pa).
    Real robin = 0; ///< Robin coefficient (Pa s/m).
    std::size_t unfinishedSteps = 0; ///< Steps that ended above the tolerance.
    Real diameter = 0; ///< Diameter of the inlet (m).
    PreloadReport preload; ///< Report of the preload of the wall.
    bool readsPreload = false; ///< Whether the state of the wall was read from a file.
    std::vector<StepRecord> history; ///< History, step by step.
    std::vector<EnergyRecord> energy; ///< Energies; the first one is the start.
    Real wallSeconds = 0; ///< Time in the solves of the wall (s).
    Real meshSeconds = 0; ///< Time in the motion of the mesh (s).
    Real bloodSeconds = 0; ///< Time in the solves of the blood (s).
    Real shearSeconds = 0; ///< Time in the shear of the wall and the rheology (s).
    std::vector<RheologyRecord> rheology; ///< Shear and rheology, step by step.
    std::vector<BeatRecord> beats; ///< Indices of each window of the wall shear stress.
    Real largestTrace = 0; ///< Largest trace of the conformation, viscoelastic only.
    Real smallestEigenvalue = 1; ///< Smallest eigenvalue of the conformation.
  };

  /**
   * @brief Runs a case.
   *
   * It writes `history_<sac>_<law>.csv`, `energy_<sac>_<law>.csv` and
   * `rheology_<sac>_<law>.csv` in the folder of the results, the state of the preload of
   * the sac when no run had written it, the fields every `saveEvery` steps, and at the
   * end of each window of getIndicesSteps() steps a line of `beats_<sac>_<law>.csv`
   * and the indices of the wall shear stress, `indices_<sac>_<law>_beat<k>.vtk`.
   *
   * @param[in] data Data of the run.
   * @param[in] options Options of the blood.
   * @param[in] controls Changes for the checks.
   * @return History, energies and timings.
   */
  RunResult run(
    const Case& data, const BloodOptions& options, const RunControls& controls = {});
}

#endif

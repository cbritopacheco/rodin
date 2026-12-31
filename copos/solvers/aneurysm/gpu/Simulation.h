/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Simulation.h
 * @brief Run of the artery with an aneurysm with the blood on the device: the time
 *        loop, the wall on the host and what both exchange.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_GPU_SIMULATION_H
#define COPOS_SOLVERS_ANEURYSM_GPU_SIMULATION_H

#include <functional>
#include <memory>
#include <string>

#include "AneurysmDevice.h"
#include "Copos/Aneurysm/Case.h"
#include "Copos/Aneurysm/WallCoupling.h"
#include "Copos/Coupling/InterfaceQuasiNewton.h"

namespace Copos::Aneurysm::Device
{
  /// @brief Options of the blood of the device program, beyond those of Case.
  struct BloodOptions
  {
    Real zeroShearViscosity = 0.0720; ///< Carreau-Yasuda at rest (Pa s).
    Real shearTime = 6.1529; ///< Time of the Carreau-Yasuda law (s).
    Real shearIndex = 0.2081; ///< Its power index.
    Real shearYasuda = 1.4173; ///< Its Yasuda exponent.

    /**
     * Elastic model: `owens`, whose steady shear viscosity is the Carreau-Yasuda one,
     * or `oldroyd`, with one relaxation time and one polymer viscosity.
     */
    std::string elasticModel = "owens";
    Real solventViscosity = 1.2e-3; ///< Plasma (Pa s).
    Real cellRelaxation = 0.005; ///< Owens: relaxation time of a single cell (s).
    Real polymerViscosity = 2.3e-3; ///< Oldroyd-B: polymer viscosity (Pa s).
    Real relaxation = 0.01; ///< Oldroyd-B: relaxation time (s).
    Real stretchFactor = 0.0; ///< Linear Phan-Thien-Tanner factor.
    Real gradientFactor = 1.0; ///< Factor of the DEVSS-G viscosity.
    Real implicitFactor = 2.0; ///< Factor of the implicit increment of the stress.
    Real inletDamping =
      1.0e3; ///< Damping along the inlet, relative to the mesh (Pa s/m).

    /// @brief Reads the options of the command line, which start with `-aneurysm_`.
    void readOptions();

    /**
     * @brief Constants of the blood of a run.
     * @param[in] data Data of the run, with its law and its viscosity.
     * @return Constants for BloodRheology.
     */
    BloodLaw getLaw(const Case& data) const;
  };

  /**
   * @brief Energies and powers of a step.
   *
   * The energies are those of the end of the step and the powers those of the step.
   * The blood obeys, to the tolerance of its linear solver,
   * @f[
   *   \frac{K^{n+1} - K^n}{\Delta t} = P_{in} - P_{out} - K_{out} - D_{tan}
   *     - D_{visc} - D_{stress} - D_{time} - D_{stab} - P_{wall} ,
   * @f]
   * with every term integrated from the fields: getBloodDefect() is what is left.
   */
  struct EnergyRecord
  {
    Real time = 0; ///< Time (s).
    Real kinetic = 0; ///< Kinetic energy of the blood (J).
    Real wallKinetic = 0; ///< Kinetic energy of the wall (J).
    Real wallElastic = 0; ///< Elastic energy of the wall (J).
    Real outletEnergy = 0; ///< Energy of the compliances (J).
    Real kineticRate = 0; ///< Rate of the kinetic energy of the blood in the step (W).
    Real inletPower = 0; ///< Power that the pressure of the inlet gives the blood (W).
    Real outletPower = 0; ///< Power that the blood gives through the outlets (W).
    Real windkesselPower = 0; ///< Power that the windkessels receive (W).
    Real windkesselDissipation = 0; ///< Power that they dissipate (W).
    Real viscousPower = 0; ///< Power that the implicit viscosity dissipates (W).
    Real stressPower = 0; ///< Power that the explicit stress takes (W).
    Real timeDissipation = 0; ///< Power that backward Euler takes from the blood (W).
    Real stabilizationPower = 0; ///< Power that the subgrid scales take (W).
    Real kineticOutflow = 0; ///< Kinetic energy that leaves through the openings (W).
    Real tangentialPower = 0; ///< Power of the damping along the inlet (W).
    Real bloodWallPower = 0; ///< Power that the blood gives through the wall (W).
    Real wallPower = 0; ///< Power that the wall receives from the blood (W).
    Real solverPower = 0; ///< Solution times the residual of the last system (W).

    /// @brief Sum of the energies. @return Blood, wall and compliances (J).
    Real getEnergy() const
    {
      return kinetic + wallKinetic + wallElastic + outletEnergy;
    }

    /**
     * @brief What the balance of the kinetic energy of the blood leaves.
     * @return Rate of the energy and every power, zero for a solved step (W).
     */
    Real getBloodDefect() const
    {
      return kineticRate - inletPower + outletPower + kineticOutflow + tangentialPower +
        viscousPower + stressPower + timeDissipation + stabilizationPower +
        bloodWallPower;
    }

    /// @brief Largest term of that balance. @return Its size (W).
    Real getBloodScale() const
    {
      Real scale = 0;
      for (const Real term : {kineticRate, inletPower, outletPower, kineticOutflow,
             tangentialPower, viscousPower, stressPower, timeDissipation,
             stabilizationPower, bloodWallPower})
        scale = std::max(scale, std::abs(term));
      return scale;
    }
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

    /// Sign of the traction of the wall in the blood; minus one is a control.
    Real tractionSign = 1.0;

    /// Whether the conformation is carried by the velocity relative to the mesh.
    bool isCarriedRelative = true;

    bool isQuiet = false; ///< Whether the steps are not printed.
    bool writesFiles = true; ///< Whether the histories are written.
  };

  /**
   * @brief A run: blood on the device, wall on the host, Robin-Robin coupling.
   *
   * The wall and its preload, the ventricle, the windkessels and the history are those
   * of include/Copos/Aneurysm, the same as in the CPU program. The wall is solved on
   * the host and exchanges with the device one value per vertex: its displacement, its
   * velocity and its traction go, and the velocity of the blood comes back, once per
   * coupling iteration.
   */
  class Simulation
  {
    public:
      /**
       * @brief Sets the run up: wall and preload, blood at rest under the reference
       *        pressure, windkessels at that pressure.
       * @param[in] data Data of the run.
       * @param[in] options Options of the blood.
       * @param[in] controls Changes for the checks.
       */
      Simulation(
        const Case& data, const BloodOptions& options, RunControls controls = {});

      /// @brief Frees the run.
      ~Simulation();

      Simulation(const Simulation&) = delete;
      Simulation& operator=(const Simulation&) = delete;

      /**
       * @brief Advances a time step and writes it in the histories.
       * @return History of the step.
       */
      const StepRecord& advance();

      /// @brief Advances every step of the data, printing them unless the run is quiet.
      void run();

      /// @brief History of the last step. @return Its record.
      const StepRecord& getRecord() const;

      /// @brief Energies of the last step. @return Its record.
      const EnergyRecord& getEnergy() const;

      /// @brief Integrals of the blood of the last step. @return Sums.
      const BloodSums& getSums() const;

      /// @brief Stress of the blood after the last step. @return Report.
      const StressReport& getStress() const;

      /// @brief Motion of the mesh of the last step. @return Report.
      const MeshReport& getMeshReport() const;

      /// @brief Scalars of the last step of the blood. @return Step data.
      const StepData& getStepData() const;

      /// @brief Fields of the blood. @return State on the device.
      const BloodState& getState() const;

      /// @brief Mesh of the blood. @return Mesh on the host.
      const BloodMesh& getMesh() const;

      /// @brief Stress of the blood. @return Its solver.
      BloodRheology& getRheology();

      /// @brief System of the blood. @return The one of the last solve.
      FlowSystem& getSystem();

      /// @brief Wall side of the coupling. @return Coupling.
      WallCoupling& getCoupling();

      /// @brief Wall of the mesh. @return Lumen.
      const Lumen& getLumen() const;

      /// @brief Pressure of the preload. @return Reference pressure (Pa).
      Real getReferencePressure() const;

      /// @brief Robin coefficient. @return @f$ \alpha @f$ (Pa s/m).
      Real getRobin() const;

      /// @brief Report of the preload of the wall. @return Report.
      const PreloadReport& getPreload() const;

      /// @brief Whether the state of the wall was read from a file. @return True if so.
      bool readsPreload() const;

      /// @brief Steps done. @return Number of steps.
      std::size_t getStep() const;

      /// @brief Iterations of the linear solver of the blood so far. @return Count.
      std::size_t getLinearIterations() const;

      /**
       * @brief Seconds in a stage so far.
       * @param[in] stage 0 the wall, 1 the mesh, 2 the blood, 3 the transfers between
       *            the host and the device.
       * @return Seconds.
       */
      Real getSeconds(int stage) const;

    private:
      struct Data;
      std::unique_ptr<Data> m_data; ///< Everything of the run.
  };
}

#endif

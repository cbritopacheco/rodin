/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_translation.cpp
 * @brief Blood, wall and mesh that move together as one rigid body: the openings move
 *        along their normals, and nothing may cross them.
 *
 * With the velocity of the blood, of the wall and of the mesh equal to a constant
 * @f$ U @f$, the constant velocity @f$ U @f$ and the constant reference pressure solve
 * the discrete equations exactly: the time derivative cancels with the flux of the
 * moving mesh, and the outlets, the inlet and the wall see no relative motion. The
 * solver starts from blood at rest at zero pressure and has to find that state. No
 * motion of a beat checks this, because its openings stay in their planes.
 *
 * Control: the velocity of the mesh left out. The flow through the openings is then
 * @f$ U A @f$ and the outlets resist it.
 */
#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  /// Velocity of everything (m/s): along no axis of the openings.
  constexpr Real Velocity[3] = {0.05, 0.03, 0.08};

  /// @brief Distances of the solution to the exact one.
  struct Ride
  {
    Real velocity = 0; ///< Largest difference of a velocity to the constant (m/s).
    Real pressure = 0; ///< Largest difference of the pressure to the reference (Pa).
    Real flow = 0; ///< Largest flow through an opening (m^3/s).
    int iterations = 0; ///< Iterations of the linear solver.
  };

  /**
   * @brief Solves one step of the rigid motion.
   * @param[in] data Data of the run. @param[in] law Law of the blood.
   * @param[in] movesMesh Whether the blood is told the velocity of the mesh.
   * @return Distances to the exact solution.
   */
  Ride run(Case data, Rheology law, bool movesMesh)
  {
    data.rheology = law;
    RunControls controls;
    controls.isQuiet = true;
    controls.writesFiles = false;
    Simulation simulation(data, BloodOptions(), controls);
    const BloodState& state = simulation.getState();
    const std::size_t N = static_cast<std::size_t>(state.nodes);

    // ---- Everything moves by U dt ----
    std::vector<Real> velocity(3 * N), displacement = fetchToHost(state.displacement);
    std::vector<Real> traction(3 * N, 0.0), x = fetchToHost(state.coordinates);
    sendToDevice(displacement, state.displacementOld);
    for (std::size_t k = 0; k < 3; ++k)
    {
      for (std::size_t i = 0; i < N; ++i)
      {
        velocity[i + k * N] = Velocity[k];
        displacement[i + k * N] += data.dt * Velocity[k];
        x[i + k * N] += data.dt * Velocity[k];
      }
    }
    const Lumen& lumen = simulation.getLumen();
    for (std::size_t v = 0; v < lumen.vertex.size(); ++v)
    {
      for (std::size_t k = 0; k < 3; ++k)
      {
        traction[static_cast<std::size_t>(lumen.vertex[v]) + k * N] =
          simulation.getCoupling().getTraction()(3 * v + k);
      }
    }
    sendToDevice(displacement, state.displacement);
    sendToDevice(x, state.coordinates);
    sendToDevice(velocity, state.velocity);
    sendToDevice(velocity, state.wallVelocity);
    sendToDevice(traction, state.traction);
    if (movesMesh)
      sendToDevice(velocity, state.meshVelocity);
    // The guess of the solver: blood at rest and without pressure.
    ::Kokkos::deep_copy(state.next, Real(0));
    ::Kokkos::deep_copy(state.pressureNext, Real(0));

    // ---- One step with the outlets of the program ----
    StepData step = simulation.getStepData();
    step.inletPressure = simulation.getReferencePressure();
    const auto areas = getOpeningAreas(state);
    for (int k = 0; k < 2; ++k)
    {
      const auto law = Windkessel(data.outlets[k], step.inletPressure).getLaw(data.dt);
      step.outletBase[k] = step.inletPressure;
      step.outletResistance[k] = law.impedance * areas[static_cast<std::size_t>(k) + 1];
    }
    simulation.getRheology().predict(state, data.dt);
    FlowSystem& system = simulation.getSystem();
    system.assemble(state, step);
    FlowSolver solver(system, state.nodes);
    Ride ride;
    ride.iterations = solver.solve(system);
    system.store(state);

    const auto found = fetchToHost(state.next);
    for (std::size_t e = 0; e < found.size(); ++e)
      ride.velocity = larger(ride.velocity, std::abs(found[e] - velocity[e]));
    ride.pressure = Test::getLargestDistance(state.pressureNext, step.inletPressure);
    const BloodSums sums = getBloodSums(state, step);
    for (int k = 0; k < state.openings; ++k)
      ride.flow = larger(ride.flow, std::abs(sums.openings[k].flow));
    return ride;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv, "Rigid motion of the blood, the wall and the mesh",
    [](const std::string& mesh, const std::string& results) {
      const Case data = Test::makeCase(mesh, results);
      // The tolerance of the linear solver is 1e-10 of a right-hand side made by the
      // pressure of 12000 Pa; the flow of U through an opening is about 1e-6 m^3/s.
      static constexpr Real SmallSpeed = 1e-6;
      static constexpr Real SmallPressure = 1e-2;
      static constexpr Real SmallFlow = 1e-11;
      for (const Rheology law :
        {Rheology::Newtonian, Rheology::CarreauYasuda, Rheology::Viscoelastic})
      {
        const std::string name = getName(law);
        const Ride ride = run(data, law, true);
        check(ride.iterations > 0 && ride.velocity < SmallSpeed,
          (name + ": the blood rides with the mesh (m/s)").c_str(), ride.velocity,
          SmallSpeed);
        check(ride.pressure < SmallPressure,
          (name + ": the pressure stays at the reference (Pa)").c_str(), ride.pressure,
          SmallPressure);
        check(ride.flow < SmallFlow,
          (name + ": nothing crosses the openings (m^3/s)").c_str(), ride.flow,
          SmallFlow);
      }
      const Ride control = run(data, Rheology::Newtonian, false);
      check(control.velocity > 1e3 * SmallSpeed,
        "control, mesh velocity left out: the blood does not ride", control.velocity,
        1e3 * SmallSpeed);
      check(control.flow > 1e3 * SmallFlow, "control: blood crosses the openings",
        control.flow, 1e3 * SmallFlow);
    });
}

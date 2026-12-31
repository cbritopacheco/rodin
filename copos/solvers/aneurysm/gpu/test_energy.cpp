/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_energy.cpp
 * @brief Balance of the energy of a short run of the beat, for the three laws.
 *
 * Blood. Every term of the balance of its kinetic energy is integrated from the fields
 * of the step (BloodSums.cpp) and none from the matrix:
 * @f[
 *   \frac{K^{n+1} - K^n}{\Delta t} + D_{time} + D_{visc} + D_{stress} + D_{stab}
 *     + P_{wall} + P_{out} + K_{out} + D_{tan} - P_{in} = x \cdot (A x - b) ,
 * @f]
 * where the right-hand side is the solution times the residual of the system that was
 * solved. The two sides are computed apart: they agree to rounding only if each term
 * integrated is the one assembled, and the right-hand side is zero to the tolerance of
 * the linear solver.
 *
 * Windkessels. What they receive is what their compliances keep and their resistances
 * and their scheme dissipate, to rounding (the identity of Windkessel.h).
 *
 * Whole system. The energy of the blood, of the wall and of the compliances changes by
 * the work of the inlet less every dissipation; what is left is what the time scheme of
 * the wall dissipates, because the two sides of the interface exchange the same power
 * once the coupling iterations have converged. It must be positive, and smaller than
 * the work of the viscosity that a balance without it would leave.
 *
 * Controls: the balance of the blood without the power of the interface, and without
 * that of the subgrid scales; the whole system without the viscous work; the whole
 * system with three plain iterations of the coupling, which do not converge.
 */
#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  /// Steps of each run: the ramp and a few steps of the beat.
  constexpr std::size_t Steps = 32;

  /// @brief Largest defects of a run, over the largest term of its balance.
  struct Balance
  {
    Real identity = 0; ///< Defect of the blood less the residual power of the solver.
    Real defect = 0; ///< Defect of the blood.
    Real withoutWall = 0; ///< The same without the power of the interface.
    Real withoutSubgrid = 0; ///< The same without the power of the subgrid scales.
    Real withoutStress = 0; ///< The same without the power of the explicit stress.
    Real windkessel = 0; ///< Defect of the identity of the windkessels.
    Real profile = 0; ///< Power that the outlets give less what the beds receive.
    Real system = 0; ///< Remainder of the whole system over the work of the inlet.
    Real interface = 0; ///< Power of the blood on the wall less that the wall takes.
    Real scale = 0; ///< Largest term of the balance of the blood (W).
    Real viscous = 0; ///< Work of the viscosity and of the explicit stress (J).
    Real work = 0; ///< Work of the inlet over the run (J).
    Real remainder = 0; ///< Energy that the whole system lost without a named term (J).
  };

  /**
   * @brief Runs a law and measures its balances.
   * @param[in] data Data of the run. @param[in] law Law of the blood.
   * @return Largest defects.
   */
  Balance run(Case data, Rheology law)
  {
    data.rheology = law;
    RunControls controls;
    controls.isQuiet = true;
    Simulation simulation(data, BloodOptions(), controls);
    Balance balance;
    EnergyRecord last = simulation.getEnergy();
    const Real dt = data.dt;
    Real scale = 0;
    std::vector<EnergyRecord> records;
    for (std::size_t step = 0; step < Steps; ++step)
    {
      simulation.advance();
      records.push_back(simulation.getEnergy());
      scale = larger(scale, records.back().getBloodScale());
    }
    balance.scale = scale;
    for (const EnergyRecord& e : records)
    {
      const Real defect = e.getBloodDefect();
      balance.identity =
        larger(balance.identity, std::abs(defect - e.solverPower) / scale);
      balance.defect = larger(balance.defect, std::abs(defect) / scale);
      balance.withoutWall =
        larger(balance.withoutWall, std::abs(defect - e.bloodWallPower) / scale);
      balance.withoutSubgrid =
        larger(balance.withoutSubgrid, std::abs(defect - e.stabilizationPower) / scale);
      balance.withoutStress =
        larger(balance.withoutStress, std::abs(defect - e.stressPower) / scale);
      const Real kept = (e.outletEnergy - last.outletEnergy) / dt;
      balance.windkessel = larger(balance.windkessel,
        std::abs(e.windkesselPower - e.windkesselDissipation - kept) /
          std::max(std::abs(e.windkesselPower), 1e-300));
      balance.profile =
        larger(balance.profile, std::abs(e.outletPower - e.windkesselPower) / scale);
      balance.interface =
        larger(balance.interface, std::abs(e.bloodWallPower - e.wallPower) / scale);
      // Whole system: what the energies did not keep of the work of the inlet, less
      // every dissipation that has a name.
      const Real named = e.viscousPower + e.stressPower + e.timeDissipation +
        e.stabilizationPower + e.kineticOutflow + e.tangentialPower +
        (e.outletPower - e.windkesselPower) + e.windkesselDissipation;
      balance.work += dt * e.inletPower;
      balance.viscous += dt * (e.viscousPower + e.stressPower);
      balance.remainder +=
        dt * (e.inletPower - named) - (e.getEnergy() - last.getEnergy());
      last = e;
    }
    balance.system = balance.remainder / balance.work;
    return balance;
  }
}

int main(int argc, char** argv)
{
  const std::string name = argc > 3 ? argv[3] : "";
  return Test::runChecks(argc, argv, "Energy of a short run of the beat",
    [&](const std::string& mesh, const std::string& results) {
      const Rheology law = getRheology(name);
      Case data = Test::makeCase(mesh, results);
      data.steps = Steps;
      data.ramp = 0.02;
      // Tolerances: the identity is rounding of sums of some 1e4 terms; the defect is
      // the residual that the linear solver leaves, with its tolerance of 1e-10 on a
      // right-hand side whose entries are those of the pressure of 12000 Pa.
      static constexpr Real Rounding = 1e-9;
      static constexpr Real Solved = 1e-5;
      static constexpr Real Seen = 1e-3;
      static constexpr Real Bounded = 3e-3;
      const Balance b = run(data, law);
      std::printf("  largest term of the balance of the blood %.4g W, work of the inlet "
                  "%.4g J, viscous work %.4g J\n",
        b.scale, b.work, b.viscous);
      check(b.identity < Rounding, "terms integrated = solution . residual", b.identity,
        Rounding);
      check(b.defect < Solved, "balance of the blood closes", b.defect, Solved);
      check(
        b.windkessel < Rounding, "identity of the windkessels", b.windkessel, Rounding);
      // The factor of the profile is that of the step before.
      check(b.profile < Seen, "the outlets give the beds what the beds receive",
        b.profile, Seen);
      check(b.interface < Seen, "the wall receives the power that the blood gives",
        b.interface, Seen);
      // The remainder is what the scheme of the wall takes: a small loss, never a gain.
      check(b.system > 0 && b.system < Bounded,
        "remainder of the whole system over the work of the inlet: a loss", b.system,
        Bounded);

      // Controls: a term left out of the balance.
      check(b.withoutWall > Seen, "control, no interface power: the balance opens",
        b.withoutWall, Seen);
      check(b.withoutSubgrid > Seen, "control, no subgrid power: the balance opens",
        b.withoutSubgrid, Seen);
      const Real blind = b.system + b.viscous / b.work;
      check(blind > Bounded, "control, no viscous power: the whole system opens", blind,
        Bounded);
      // The explicit stress of Carreau-Yasuda is eta (grad u)^T, whose power vanishes
      // with the divergence of the velocity: only that of the elastic blood is seen.
      if (law == Rheology::Viscoelastic)
      {
        check(b.withoutStress > Seen, "control, no stress power: the balance opens",
          b.withoutStress, Seen);
      }
      if (law != Rheology::Newtonian)
        return;
      // Control: three plain coupling iterations. They leave a slip on the wall that
      // carries the pressure of the lumen, and the whole system does not close.
      Case plain = data;
      plain.acceleration.isOn = 0;
      plain.coupling.iterations = 3;
      const Balance control = run(plain, law);
      check(std::abs(control.system) > Bounded,
        "control, three plain coupling iterations: the whole system opens",
        control.system, Bounded);
      check(control.defect < Solved, "control: and the balance of the blood closes",
        control.defect, Solved);
    });
}

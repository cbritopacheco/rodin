/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_energy.cpp
 * @brief Balance of the energy of a pulsatile run of the artery with an aneurysm.
 *
 * Every term is computed after the solve by its own loop over the cells and the faces
 * (BloodBalance.h), or by the wall and the windkessels themselves. With
 * @f$ E = K_b + K_w + W_w + E_c @f$ the energies of the blood, of the wall (kinetic and
 * elastic) and of the compliances, each step has
 * @f[
 *   \frac{E^{n+1} - E^n}{\Delta t} = P_{in} - D_{profile} - D_{0D} - D_{\mu}
 *     - D_{\Delta t} - K_{out} - D_{t} - D_{s} - P_{slip} - R_b - R_w ,
 * @f]
 * with the power of the inlet, the dissipation of the resistance of the outlets on the
 * profile of the velocity, that of the windkessels, the viscous one, that of backward
 * Euler, the kinetic energy that leaves with the backflow term, the damping along the
 * inlet, the stabilisation and the power of the coupling, which is the one that the blood gives through
 * the wall less the one that the wall receives and has no sign until the coupling
 * iterations converge. Three identities add up to it, and the check takes them apart:
 *
 *  - windkessels: what they receive is what they store and dissipate, to rounding;
 *  - wall: what it receives less what it stores, @f$ R_w @f$, is what Newmark's scheme
 *    takes or gives, small against the power that it receives;
 *  - blood: what no term explains, @f$ R_b @f$, is zero to the tolerance of the linear
 *    solver, because the power of the stabilisation is computed from its coefficients
 *    and projections (Blood::getStabilizationPower()).
 */
#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    /// @brief Sums of a run that the checks compare.
    struct Balance
    {
      Real inletWork = 0; ///< Work of the inlet (J).
      Real wallWork = 0; ///< Sum of the size of the work that the wall receives (J).
      Real outletWork = 0; ///< Sum of the size of the work of the windkessels (J).
      Real blood = 0; ///< Largest defect of the power of the blood in a step (W).
      Real stabilization = 0; ///< Energy that the stabilisation takes (J).
      Real wall = 0; ///< Energy that the scheme of the wall takes (J).
      Real outlet = 0; ///< Sum of the size of the defect of the windkessels (J).
      Real coupling = 0; ///< Energy of the coupling (J).
      Real profile = 0; ///< Energy that the outlets take on the profile (J).
      Real viscous = 0; ///< Energy that the viscosity takes (J).
      Real change = 0; ///< Change of the energy of the whole run (J).
      Real defect = 0; ///< Change that the computed terms do not explain (J).
    };

    /**
     * @brief Adds up the balance of a run.
     * @param[in] records Energies of the steps; the first one is the start.
     * @param[in] alter Change made to every record before, for the controls.
     * @return Sums.
     */
    Balance getBalance(const std::vector<EnergyRecord>& records,
      const std::function<void(EnergyRecord&)>& alter = {})
    {
      Balance sum;
      std::vector<EnergyRecord> altered = records;
      if (alter)
      {
        for (EnergyRecord& record : altered)
          alter(record);
      }
      for (std::size_t n = 1; n < altered.size(); ++n)
      {
        const EnergyRecord& r = altered[n];
        const EnergyRecord& last = altered[n - 1];
        const Real dt = r.time - last.time;
        const Real coupling = r.bloodWallPower - r.wallPower;
        const Real profile = r.outletPower - r.windkesselPower;
        sum.inletWork += dt * r.inletPower;
        sum.wallWork += dt * std::abs(r.wallPower);
        sum.outletWork += dt * std::abs(r.windkesselPower);
        sum.blood = std::max(sum.blood, std::abs(r.getBloodRemainder(last)));
        sum.stabilization += dt * r.stabilizationPower;
        sum.wall += dt * r.getWallRemainder(last);
        sum.outlet += dt * std::abs(r.getOutletRemainder(last));
        sum.coupling += dt * coupling;
        sum.profile += dt * profile;
        sum.viscous += dt * r.viscousPower;
        // The whole balance, with every computed term and no remainder.
        sum.defect += r.getEnergy() - last.getEnergy() -
          dt *
            (r.inletPower - profile - r.windkesselDissipation - r.viscousPower -
              r.stabilizationPower - r.timeDissipation - r.kineticOutflow -
              r.tangentialPower - coupling);
      }
      sum.change = altered.back().getEnergy() - altered.front().getEnergy();
      return sum;
    }

    /**
     * @brief Largest distance of the pressure of the inlet to that of the ventricle.
     * @param[in] data Data of the run.
     * @param[in] history Steps of the run.
     * @param[in] scale Factor of the swing of the pressure, for the control.
     * @return Distance (Pa).
     */
    Real getInletError(
      const Case& data, const std::vector<StepRecord>& history, Real scale)
    {
      VentricleInlet ventricle;
      ventricle.warmUp(data.warmUpBeats);
      Real error = 0;
      for (const StepRecord& record : history)
      {
        ventricle.advance(data.dt);
        const Real s = std::min(record.time / data.ramp, 1.0);
        const Real exact = data.referencePressure +
          scale * s * s * (3 - 2 * s) *
            (ventricle.getPressure() - data.referencePressure);
        error = std::max(error, std::abs(record.inletPressure - exact));
      }
      return error;
    }

    /**
     * @brief Largest distance of the pressure of an outlet to that of a windkessel.
     * @param[in] data Data of the run.
     * @param[in] history Steps of the run.
     * @param[in] outlet Index of the outlet.
     * @param[in] elements Elements of the windkessel.
     * @return Distance (Pa).
     */
    Real getOutletError(const Case& data, const std::vector<StepRecord>& history,
      std::size_t outlet, const WindkesselParameters& elements)
    {
      std::vector<Real> flows;
      for (const StepRecord& record : history)
        flows.push_back(record.outletFlow[outlet]);
      const std::vector<Real> alone =
        integrateAlone(elements, data.referencePressure, flows, data.dt);
      Real error = 0;
      for (std::size_t n = 0; n < alone.size(); ++n)
        error = std::max(error, std::abs(alone[n] - history[n].outletPressure[outlet]));
      return error;
    }
  }

  int checkEnergy(const Folders& folders)
  {
    std::printf("Energy of a pulsatile run\n");
    static constexpr std::size_t Steps = 60;
    static constexpr Real OutletTolerance = 1.0e-9;
    static constexpr Real WallTolerance = 0.05;
    static constexpr Real BloodTolerance = 0.02;
    static constexpr Real DefectTolerance = 1.0e-6;
    static constexpr Real ProfileTolerance = 0.1;
    Case data = makeCase(folders, "bif_h090", "S", "energy");
    data.steps = Steps;
    // The outlets are not alike, so that one taken for the other is seen.
    data.outlets[1].distal *= 2;
    data.outlets[1].compliance /= 2;
    const RunResult result = run(data, BloodOptions(), makeQuiet());
    const Balance sum = getBalance(result.energy);
    Real largestPower = 0;
    for (const EnergyRecord& record : result.energy)
      largestPower = std::max(largestPower, std::abs(record.inletPower));
    std::printf(" work of the inlet %.4g J, change of the energy %.4g J (unexplained "
                "%.4g J)\n viscous %.4g J, profile of the outlets %.4g J, coupling %.4g "
                "J, stabilisation %.4g J, scheme of the wall %.4g J of %.4g J\n",
      sum.inletWork, sum.change, sum.defect, sum.viscous, sum.profile, sum.coupling,
      sum.stabilization, sum.wall, sum.wallWork);

    const auto closesOutlets = [](const Balance& b) {
      return b.outlet < OutletTolerance * b.outletWork;
    };
    const auto closesWall = [](const Balance& b) {
      return std::abs(b.wall) < WallTolerance * b.wallWork;
    };
    const auto closesBlood = [largestPower](const Balance& b) {
      return b.blood < DefectTolerance * largestPower;
    };
    check(closesOutlets(sum), "E1 defect of the windkessels over their work",
      sum.outlet / sum.outletWork, 0.0);
    check(closesWall(sum), "E2 scheme of the wall over the work that it receives",
      sum.wall / sum.wallWork, 0.0);
    check(closesBlood(sum),
      "E3 largest defect of the blood over the largest power of the inlet",
      sum.blood / largestPower, 0.0);
    check(sum.stabilization > 0 && sum.stabilization < BloodTolerance * sum.inletWork,
      "E4 stabilisation of the blood over the work of the inlet",
      sum.stabilization / sum.inletWork, 0.0);
    check(std::abs(sum.defect + sum.wall) < DefectTolerance * sum.inletWork,
      "E5 only the scheme of the wall is left of the whole balance (J)",
      sum.defect + sum.wall, 0.0);
    check(std::abs(sum.defect) < BloodTolerance * sum.inletWork,
      "E6 change of the energy that no term explains over the work of the inlet",
      sum.defect / sum.inletWork, 0.0);
    check(sum.profile > 0 && sum.profile < ProfileTolerance * sum.inletWork,
      "E7 the resistance of the outlets on the profile takes energy",
      sum.profile / sum.inletWork, 0.0);
    check(std::abs(sum.coupling) < BloodTolerance * sum.inletWork,
      "E8 energy of the coupling over the work of the inlet",
      sum.coupling / sum.inletWork, 0.0);

    // The energy closes with any pressure at the openings: they are compared with the
    // ventricle and with the windkessels, run here alone.
    static constexpr Real InletTolerance = 1.0e-6;
    static constexpr Real AloneTolerance = 5.0;
    const Real inletError = getInletError(data, result.history, 1.0);
    check(inletError < InletTolerance,
      "E15 pressure of the inlet against the ventricle alone (Pa)", inletError, 0.0);
    static constexpr Real WrongSwing = 0.5;
    check(!(getInletError(data, result.history, WrongSwing) < InletTolerance),
      "E16 control: against half of its swing it fails",
      getInletError(data, result.history, WrongSwing));
    for (std::size_t k = 0; k < 2; ++k)
    {
      const Real error = getOutletError(data, result.history, k, data.outlets[k]);
      check(error < AloneTolerance,
        "E17 pressure of an outlet against its windkessel alone (Pa)", error, 0.0);
      const Real swapped = getOutletError(data, result.history, k, data.outlets[1 - k]);
      check(!(swapped < AloneTolerance),
        "E18 control: against the windkessel of the other outlet it fails", swapped);
    }

    // Controls: a term left out, and a sign changed, are seen.
    const Balance noElastic =
      getBalance(result.energy, [](EnergyRecord& r) { r.wallElastic = 0; });
    check(!closesWall(noElastic),
      "E9 control: without the elastic energy the wall does not close",
      noElastic.wall / noElastic.wallWork);
    const Balance flipped = getBalance(
      result.energy, [](EnergyRecord& r) { r.bloodWallPower = -r.bloodWallPower; });
    check(!closesBlood(flipped),
      "E10 control: the power through the wall with the other sign does not close",
      flipped.blood / largestPower);
    const Balance noViscous =
      getBalance(result.energy, [](EnergyRecord& r) { r.viscousPower = 0; });
    check(!closesBlood(noViscous),
      "E13 control: without the viscous power the blood does not close",
      noViscous.blood / largestPower);
    const Balance noStabilization =
      getBalance(result.energy, [](EnergyRecord& r) { r.stabilizationPower = 0; });
    check(!closesBlood(noStabilization),
      "E14 control: nor without that of the stabilisation",
      noStabilization.blood / largestPower);
    const Balance noStore =
      getBalance(result.energy, [](EnergyRecord& r) { r.outletEnergy = 0; });
    check(!closesOutlets(noStore),
      "E11 control: without the energy of the compliances they do not close",
      noStore.outlet / noStore.outletWork);
    const Balance noOutflow =
      getBalance(result.energy, [](EnergyRecord& r) { r.outletPower = 0; });
    check(!closesBlood(noOutflow),
      "E12 control: without the power of the outlets the blood does not close",
      noOutflow.blood / largestPower);
    return Check::failures;
  }
}

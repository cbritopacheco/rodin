/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_tube.cpp
 * @brief Steady flow in the tube with a very stiff wall against Poiseuille, and the
 *        pressure of the outlet against a windkessel alone.
 *
 * Poiseuille. The wall of the tube is a thousand times stiffer, the outlet holds the
 * reference pressure and the inlet a little more. The steady flow of a Newtonian
 * blood in a tube of radius @f$ R @f$ and length @f$ L @f$ is
 * @f$ Q = \pi R^4 \Delta p / (8 \mu L) @f$, its largest velocity is twice the mean one,
 * and the power of the two openings is the one that the viscosity dissipates. The
 * stabilisation vanishes for this flow, so that the last one is a check of the terms of
 * the balance of the energy that has no remainder to hide in. The force of the shear
 * stress of the wall is the fall of the pressure times the section, and its modulus
 * @f$ 4 \mu Q / (\pi R^3) @f$; the shear is that of the cell of each face of the wall,
 * which is of first order in the size of the cells: it has @f$ 1 - h / D @f$ of that
 * force, and the check is against that estimate.
 *
 * Windkessel. In a run from the ventricle with the elastic wall, the pressure of the
 * outlet is compared with the three elements integrated alone, with the exact solution
 * of each step for the flows that the run measured. The mean pressure of the blood on
 * the faces of the outlet is that of the windkessel only when the resistance is
 * divided by the factor of the profile (Case::correctsOutletProfile).
 */
#include "BloodBalance.h"
#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    constexpr Real Radius = 0.002; ///< Radius of the tube (m).
    constexpr Real Length = 0.050; ///< Length of the tube (m).

    /// @brief Checks the steady flow. @param[in] folders Folders of the check.
    void checkPoiseuille(const Folders& folders)
    {
      static constexpr Real Stiffer = 1.0e3;
      static constexpr Real Drop = 20.0;
      static constexpr Real TimeStep = 0.1;
      static constexpr std::size_t Steps = 25;
      static constexpr Real RiseTime = 0.3;
      static constexpr Real HoldingCompliance = 1.0e-3;
      static constexpr Real HoldingResistance = 1.0e15;
      // The mesh has two cells and a half in the radius. The flow of the interpolant
      // of the parabola is lower by two thirds of (h / R)^2, eleven per cent, and the
      // polygon of the section takes five more.
      static constexpr Real FlowTolerance = 0.2;
      static constexpr Real ShapeTolerance = 0.08;
      // What no term explains is what the stabilisation takes. It vanishes for the
      // exact flow, not for the one of this mesh: 0.049 of the power here and 0.018
      // on tube_h050, as the square of the size of the cells.
      static constexpr Real PowerTolerance = 0.08;
      static constexpr Real DefectTolerance = 1.0e-6;
      static constexpr Real SteadyTolerance = 1.0e-3;
      // The gradient of the cell of a face of the wall is that of the chord of the
      // parabola across the cell, lower by the height of the cell over the diameter:
      // 0.8 mm over 4 mm here, first order. The force is compared with that estimate,
      // getChordShare(), and not with one: 0.799 against 0.801 here and 0.892 against
      // 0.875 on tube_h050, so that a wrong factor of the shear does not hide in the
      // error of the mesh.
      static constexpr Real ForceTolerance = 0.06;
      static constexpr Real ShearTolerance = 0.12;
      // The mean shear rate of a parabola is two thirds of that of the wall. That of
      // the run is above it, 1.07, by the blood that enters with a flat profile.
      static constexpr Real RateTolerance = 0.12;
      static constexpr Real LawTolerance = 1.0e-12;
      static constexpr Real HalfViscosity = 0.5;
      Case data = makeTube(folders, "poiseuille");
      WallMaterial& artery = data.wall.artery;
      artery.c10 *= Stiffer;
      artery.c01 *= Stiffer;
      artery.c11 *= Stiffer;
      artery.bulk *= Stiffer;
      data.dt = TimeStep;
      data.steps = Steps;
      // The outlet holds its pressure: no resistance, and a store that does not fill.
      data.outlets[0] = {.proximal = 0.0,
        .distal = HoldingResistance,
        .compliance = HoldingCompliance,
        .venous = ReferencePressure};
      RunControls controls = makeQuiet();
      controls.inletPressure = [](Real time) {
        return ReferencePressure + Drop * std::min(time / RiseTime, 1.0);
      };
      Real largest = 0;
      Real gradient = 0;
      Real area = 0;
      Real chord = 0;
      TubeShear shear, turned, thinner;
      controls.observe = [&](const StepView& view) {
        if (view.step != Steps)
          return;
        const BloodMesh& mesh = view.blood.getMesh();
        for (int v = 0; v < mesh.getVertexCount(); ++v)
          largest = std::max(largest, view.blood.getVelocity().segment<3>(3 * v).norm());
        gradient = getPressureSlope(view, Length);
        area = mesh.getArea(1);
        shear = getTubeShear(view, view.shear.getWall(), Length);
        chord = getChordShare(view, Radius);
        // Controls: the normals of the other side, and a blood of half the viscosity.
        const BloodShear::Law& law = view.shear.getLaw();
        turned = getTubeShear(view, Length, law, true, false);
        BloodShear::Law half = law;
        half.viscosity = [mu = HalfViscosity * data.viscosity](Real) { return mu; };
        thinner = getTubeShear(view, Length, half, false, false);
      };
      const RunResult result = run(data, BloodOptions(), controls);
      const StepRecord& last = result.history.back();
      const StepRecord& before = result.history[result.history.size() - 2];
      const EnergyRecord& energy = result.energy.back();
      const Real stabilization = energy.stabilizationPower;
      const Real defect =
        energy.getBloodRemainder(result.energy[result.energy.size() - 2]);
      const auto getFlow = [&](Real viscosity, Real radius) {
        return std::numbers::pi * std::pow(radius, 4) * gradient / (8 * viscosity);
      };
      const Real exact = getFlow(data.viscosity, Radius);
      const Real exactLargest = gradient * Radius * Radius / (4 * data.viscosity);
      // The section of the mesh is a polygon inside the circle.
      const Real meshRadius = std::sqrt(area / std::numbers::pi);
      const Real netPower = energy.inletPower - energy.outletPower;
      std::printf(
        " drop of the openings %.5g Pa, slope of the pressure %.5g Pa/m (%.5g "
        "Pa over the length)\n flow %.5g m^3/s against %.5g (%.5g with the "
        "radius %.4g mm of the area of the mesh)\n largest velocity %.4g m/s "
        "against %.4g\n power of the openings %.4g W: viscous %.4g, kinetic "
        "that leaves %.4g, along the inlet %.4g, stabilisation %.4g; wall moved "
        "%.3g m\n",
        last.inletPressure - last.outletPressure[0], gradient, gradient * Length,
        last.outletFlow[0], exact, getFlow(data.viscosity, meshRadius), 1e3 * meshRadius,
        largest, exactLargest, netPower, energy.viscousPower, energy.kineticOutflow,
        energy.tangentialPower, stabilization, last.largestDisplacement);
      check(std::abs(last.outletFlow[0] / before.outletFlow[0] - 1) < SteadyTolerance,
        "P1 the flow is steady", last.outletFlow[0] / before.outletFlow[0] - 1, 0.0);
      check(std::abs(last.inletFlow / last.outletFlow[0] - 1) < SteadyTolerance,
        "P2 the flow of the inlet is that of the outlet",
        last.inletFlow / last.outletFlow[0] - 1, 0.0);
      const Real error = last.outletFlow[0] / exact - 1;
      check(std::abs(error) < FlowTolerance,
        "P3 flow against Poiseuille with the slope of the pressure", error, 0.0);
      check(std::abs(largest / exactLargest - 1) < ShapeTolerance,
        "P4 largest velocity against Poiseuille", largest / exactLargest - 1, 0.0);
      check(stabilization > 0 && stabilization < PowerTolerance * netPower,
        "P5 power of the stabilisation over that of the openings",
        stabilization / netPower, 0.0);
      check(std::abs(defect) < DefectTolerance * netPower,
        "P9 power of the openings that no term explains, over it", defect / netPower,
        0.0);
      check(energy.viscousPower > 0.5 * netPower && energy.viscousPower < netPower,
        "P6 viscous power over the power of the openings", energy.viscousPower / netPower,
        1.0);
      // Controls: the same flow is not that of a blood of half the viscosity, and the
      // power does not close without the viscous one.
      const Real wrong = last.outletFlow[0] / getFlow(0.5 * data.viscosity, Radius) - 1;
      check(!(std::abs(wrong) < FlowTolerance),
        "P7 control: the flow fails against Poiseuille with half the viscosity", wrong);
      check(!(std::abs(defect + energy.viscousPower) < DefectTolerance * netPower),
        "P8 control: the power fails without the viscous one",
        (defect + energy.viscousPower) / netPower);

      // Shear stress of the wall.
      const Real exactShear = 4 * data.viscosity * last.outletFlow[0] /
        (std::numbers::pi * std::pow(Radius, 3));
      const RheologyRecord& rheology = result.rheology.back();
      std::printf(" shear of the wall along the axis %.5g Pa, modulus %.5g Pa; the fall "
                  "of the pressure asks for %.5g Pa, %.4g of it with the chord of the "
                  "cells of the wall, and the flow for %.5g Pa\n largest "
                  "shear rate %.5g 1/s, mean %.5g 1/s; viscosity of the law %.5g to "
                  "%.5g Pa s, apparent %.9g Pa s\n",
        shear.axial, shear.modulus, shear.balance, chord, exactShear,
        rheology.largestShearRate, rheology.shearRate, rheology.smallestViscosity,
        rheology.largestViscosity, rheology.apparentViscosity);
      check(std::abs(shear.getRatio() - chord) < ForceTolerance,
        "P10 force of the wall shear over the fall of the pressure times the section, "
        "against 1 - h / D",
        shear.getRatio(), chord);
      check(std::abs(shear.modulus / exactShear - 1) < ShearTolerance,
        "P11 modulus of the wall shear over 4 mu Q / (pi R^3)",
        shear.modulus / exactShear, 1.0);
      check(std::abs(rheology.apparentViscosity / data.viscosity - 1) < LawTolerance &&
          rheology.smallestViscosity == data.viscosity &&
          rheology.largestViscosity == data.viscosity &&
          std::abs(rheology.viscosity / data.viscosity - 1) < LawTolerance &&
          rheology.elasticEnergy == 0 && rheology.largestWeissenberg == 0 &&
          rheology.elasticShare == 0,
        "P12 viscosity of the Newtonian blood, with no elastic part (Pa s)",
        rheology.apparentViscosity, data.viscosity);
      check(!(std::abs(turned.getRatio() - chord) < ForceTolerance),
        "P13 control: with the normals of the other side the force fails",
        turned.getRatio());
      check(!(std::abs(thinner.getRatio() - chord) < ForceTolerance) &&
          !(std::abs(thinner.modulus / exactShear - 1) < ShearTolerance),
        "P14 control: the shear of half the viscosity fails", thinner.getRatio());
      // The shear rate of the blood: two thirds of that of the wall over the tube.
      static constexpr Real MeanOverWall = 2.0 / 3.0;
      const Real exactRate = MeanOverWall * exactShear / data.viscosity;
      check(std::abs(rheology.shearRate / exactRate - 1) < RateTolerance &&
          rheology.largestShearRate > rheology.shearRate,
        "P15 mean shear rate of the blood over two thirds of 4 Q / (pi R^3)",
        rheology.shearRate / exactRate, 1.0);
      // Control: sqrt(D : D), without the two, is lower by its root.
      check(!(std::abs(rheology.shearRate / (std::numbers::sqrt2 * exactRate) - 1) <
              RateTolerance),
        "P16 control: the rate without the two of sqrt(2 D : D) fails",
        rheology.shearRate / (std::numbers::sqrt2 * exactRate));
    }

    /// @brief Outlet of a run of the elastic tube from the ventricle.
    struct Outlet
    {
      std::vector<Real> flows; ///< Flow of each step (m^3/s).
      std::vector<Real> pressures; ///< Pressure of the outlet of the windkessel (Pa).
      Real faceError = 0; ///< Largest distance to the mean pressure of the blood (Pa).
      Real profile = 0; ///< Factor of the profile of the last step.
      Real swing = 0; ///< Range of the pressure of the outlet (Pa).
      Case data; ///< Data of the run.
    };

    /**
     * @brief Runs the elastic tube from the ventricle.
     * @param[in] folders Folders of the check.
     * @param[in] correctsProfile Whether the resistance is divided by the factor of
     *            the profile of the outlet.
     * @return Outlet of the run.
     */
    Outlet runOutlet(const Folders& folders, bool correctsProfile)
    {
      static constexpr std::size_t Steps = 40;
      Outlet outlet;
      outlet.data = makeTube(folders, "windkessel");
      outlet.data.steps = Steps;
      BloodOptions options;
      outlet.data.correctsOutletProfile = correctsProfile;
      RunControls controls = makeQuiet();
      controls.observe = [&](const StepView& view) {
        const Real face = getOpeningFlow(view.blood.getMesh(), 2,
          view.blood.getVelocity(), view.blood.getOldVelocity(),
          view.blood.getMeshVelocity(), view.blood.getPressure(), 0.0)
                            .pressure;
        outlet.faceError =
          std::max(outlet.faceError, std::abs(face - view.record.outletPressure[0]));
        outlet.profile = view.profiles[0].getFactor();
      };
      const RunResult result = run(outlet.data, options, controls);
      Real lowest = ReferencePressure;
      Real highest = ReferencePressure;
      for (const StepRecord& record : result.history)
      {
        outlet.flows.push_back(record.outletFlow[0]);
        outlet.pressures.push_back(record.outletPressure[0]);
        lowest = std::min(lowest, record.outletPressure[0]);
        highest = std::max(highest, record.outletPressure[0]);
      }
      outlet.swing = highest - lowest;
      std::printf(" resistance %s: swing of the outlet %.6g Pa, last flow %.5g m^3/s, "
                  "factor of the profile %.4g, mean pressure of the blood on the faces "
                  "within %.4g Pa\n",
        correctsProfile ? "over the factor of the profile" : "as it is", outlet.swing,
        outlet.flows.back(), outlet.profile, outlet.faceError);
      return outlet;
    }

    /// @brief Checks the outlet of a run. @param[in] folders Folders of the check.
    void checkWindkessel(const Folders& folders)
    {
      static constexpr Real AloneTolerance = 1.0e-3;
      static constexpr Real FaceTolerance = 0.03;
      const Outlet plain = runOutlet(folders, false);
      const auto getError = [&](const WindkesselParameters& elements) {
        const std::vector<Real> alone =
          integrateAlone(elements, ReferencePressure, plain.flows, plain.data.dt);
        Real error = 0;
        for (std::size_t n = 0; n < alone.size(); ++n)
          error = std::max(error, std::abs(alone[n] - plain.pressures[n]));
        return error;
      };
      const WindkesselParameters& elements = plain.data.outlets[0];
      check(plain.swing > 100.0, "K1 the pressure of the outlet moves (Pa)", plain.swing,
        100.0);
      check(getError(elements) < AloneTolerance * plain.swing,
        "K2 outlet against the windkessel alone, over its swing",
        getError(elements) / plain.swing, 0.0);
      // Control: the windkessel alone with twice the compliance, or without the
      // proximal resistance, is not the one that the blood has seen.
      WindkesselParameters wrong = elements;
      wrong.compliance *= 2;
      check(!(getError(wrong) < AloneTolerance * plain.swing),
        "K3 control: twice the compliance fails", getError(wrong) / plain.swing);
      wrong = elements;
      wrong.proximal = 0;
      check(!(getError(wrong) < AloneTolerance * plain.swing),
        "K4 control: no proximal resistance fails", getError(wrong) / plain.swing);

      // The pressure that the blood has on the outlet. The resistance on the velocity
      // of each point gives it the one of the windkessel only over the factor of the
      // profile; as the brief asks for it, it is higher, and that is the control.
      const Outlet corrected = runOutlet(folders, true);
      check(corrected.faceError < FaceTolerance * corrected.swing,
        "K5 mean pressure of the blood on the outlet against the windkessel, with the "
        "factor of the profile, over its swing",
        corrected.faceError / corrected.swing, 0.0);
      check(!(plain.faceError < FaceTolerance * plain.swing),
        "K6 control: without the factor of the profile it fails",
        plain.faceError / plain.swing);
      check(plain.profile > 1.0 && plain.profile < 4.0 / 3.0,
        "K7 factor of the profile, between a flat one and a parabola", plain.profile,
        1.0);
    }
  }

  int checkTube(const Folders& folders)
  {
    std::printf("Steady flow in the stiff tube against Poiseuille\n");
    checkPoiseuille(folders);
    std::printf("Outlet of the elastic tube against the windkessel alone\n");
    checkWindkessel(folders);
    return Check::failures;
  }
}

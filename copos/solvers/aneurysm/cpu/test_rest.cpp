/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_rest.cpp
 * @brief Rest under the reference pressure, and the coupling iterations.
 *
 * Rest. The wall is preloaded with the reference pressure and the blood starts with
 * it. With the inlet and the two venous pressures held at that value nothing may move:
 * a reference pressure applied twice, or on one side only, would show as a flow and as
 * a drift of the wall. The control starts the blood, and its traction on the wall, at
 * zero pressure. Nothing shears either: the shear stress of the wall, its mean over a
 * window, the shear rate and the elastic stress of a viscoelastic blood are zero.
 *
 * Coupling. Within a step the difference of the two velocities on the wall and the
 * change of the wall must fall with the iterations, and the default run and the theta
 * scheme must be close to one that iterates until it stops changing. The control is a
 * run with one plain iteration.
 *
 * Motion. The blood alone in a tube that moves sideways, and in one that turns about
 * its axis, as one body: both have an exact solution, and they fail if the convection
 * or the conditions of the openings forget the velocity of the mesh.
 */
#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    constexpr Real TubeRadius = 0.002; ///< Radius of the straight tube (m).

    /// @brief What a run at rest gives.
    struct Rest
    {
      Real speed = 0; ///< Largest velocity of the blood of the run (m/s).
      Real flow = 0; ///< Largest flow through an opening (m^3/s).
      Real drift = 0; ///< Largest motion of a vertex of the wall after step one (m).
      Real offset = 0; ///< Largest distance of the wall from the observed lumen (m).
      Real shear = 0; ///< Largest shear stress of the wall (Pa).
      Real shearRate = 0; ///< Largest shear rate of a cell (1/s).
      Real elasticStress = 0; ///< Largest norm of the elastic stress (Pa).
      Real elasticEnergy = 0; ///< Largest elastic energy of the blood (J).
      Real tawss = 0; ///< Largest TAWSS of a vertex of the sac in a window (Pa).
      Real viscosity = 0; ///< Mean viscosity of the law of the last window (Pa s).
      std::size_t windows = 0; ///< Windows of the wall shear stress that ended.
      Real seconds = 0; ///< Length of the last one (s).
      bool isComplete = false; ///< Whether the last one had all its steps.
      bool isBroken = false; ///< Whether the run stopped with an error.
    };

    constexpr std::size_t RestSteps = 10; ///< Steps of a run at rest.
    constexpr std::size_t WindowSteps = 4; ///< Steps of a window of the runs at rest.

    /**
     * @brief Runs the artery with every pressure held at the reference one.
     * @param[in] folders Folders of the check.
     * @param[in] startPressure Pressure of the blood at the start (Pa), or negative for
     *            the reference one.
     * @param[in] rheology Law of the blood.
     * @param[in] indicesSteps Steps of a window of the wall shear stress, or zero for
     *            a beat, which the run does not reach.
     * @return Motion of the blood and of the wall.
     */
    Rest runRest(const Folders& folders, Real startPressure,
      Rheology rheology = Rheology::Newtonian, std::size_t indicesSteps = WindowSteps)
    {
      static constexpr Real NoRamp = 1.0e30;
      Case data = makeCase(folders, "bif_h090", "S", "rest");
      data.steps = RestSteps;
      data.ramp = NoRamp;
      data.rheology = rheology;
      data.indicesSteps = indicesSteps;
      for (WindkesselParameters& outlet : data.outlets)
        outlet.venous = ReferencePressure;
      Rest rest;
      std::vector<Vector3> first;
      RunControls controls = makeQuiet();
      controls.startPressure = startPressure;
      controls.observe = [&](const StepView& view) {
        rest.speed =
          std::max(rest.speed, view.blood.getVelocity().lpNorm<Eigen::Infinity>());
        rest.flow = std::max({rest.flow, std::abs(view.record.inletFlow),
          std::abs(view.record.outletFlow[0]), std::abs(view.record.outletFlow[1])});
        rest.offset = std::max(rest.offset, view.record.largestDisplacement);
        const RheologyRecord& rheology = view.shear.getRecord();
        rest.shear =
          std::max({rest.shear, rheology.sacLargestShear, rheology.arteryLargestShear});
        rest.shearRate = std::max(rest.shearRate, rheology.largestShearRate);
        rest.elasticStress = std::max(rest.elasticStress, rheology.largestElasticStress);
        rest.elasticEnergy =
          std::max(rest.elasticEnergy, std::abs(rheology.elasticEnergy));
        const ShellWall& wall = view.coupling.getWall();
        if (first.empty())
        {
          for (int v = 0; v < wall.getVertexCount(); ++v)
            first.push_back(wall.getPosition(v));
        }
        for (int v = 0; v < wall.getVertexCount(); ++v)
          rest.drift = std::max(rest.drift, (wall.getPosition(v) - first[v]).norm());
      };
      try
      {
        const RunResult result = run(data, BloodOptions(), controls);
        rest.windows = result.beats.size();
        for (const BeatRecord& beat : result.beats)
        {
          rest.tawss = std::max(rest.tawss, beat.largestTawss);
          rest.viscosity = beat.viscosity;
          rest.seconds = beat.seconds;
          rest.isComplete = beat.isComplete;
        }
      }
      catch (const std::exception& error)
      {
        std::printf(" the run stopped: %s\n", error.what());
        rest.isBroken = true;
      }
      return rest;
    }

    /// @brief What a short run from the ventricle gives at its last step.
    struct Beat
    {
      Real displacement = 0; ///< Largest displacement from the observed lumen (m).
      Real flow = 0; ///< Flow into the artery (m^3/s).
      std::vector<Real> slips; ///< Slip after each iteration of the last step (m/s).
      std::vector<Real> changes; ///< Change of the wall in each one.
    };

    /**
     * @brief Runs the start of a beat.
     * @param[in] folders Folders of the check.
     * @param[in] iterations Coupling iterations of a step.
     * @param[in] isAccelerated Whether the iterations have the quasi-Newton step.
     * @param[in] scheme Traction that the blood receives.
     * @param[in] tolerance Change of the wall that ends the iterations of a step.
     * @return Last step.
     */
    Beat runBeat(const Folders& folders, std::size_t iterations, bool isAccelerated,
      Coupling::Scheme scheme = Coupling::Scheme::Robin, Real tolerance = 0)
    {
      static constexpr std::size_t Steps = 10;
      Case data = makeCase(folders, "bif_h090", "S", "coupling");
      data.steps = Steps;
      data.coupling.iterations = iterations;
      data.coupling.tolerance = tolerance;
      data.coupling.scheme = scheme;
      BloodOptions options;
      data.acceleration.isOn = isAccelerated ? 1 : 0;
      Beat beat;
      RunControls controls = makeQuiet();
      controls.observe = [&](const StepView& view) {
        beat.displacement = view.record.largestDisplacement;
        beat.flow = view.record.inletFlow;
        beat.slips = view.slips;
        beat.changes = view.changes;
      };
      run(data, options, controls);
      return beat;
    }

    /**
     * @brief Whether the values of a list fall, each below the one before.
     * @param[in] values List. @param[in] first Index of the first one compared.
     * @return Whether they all fall.
     */
    bool falls(const std::vector<Real>& values, std::size_t first)
    {
      for (std::size_t k = first + 1; k < values.size(); ++k)
      {
        if (!(values[k] < values[k - 1]))
          return false;
      }
      return true;
    }

    /**
     * @brief Builds the blood of the tube alone, without the wall.
     * @param[in] data Data of the tube.
     * @param[in] faces Faces of the file of the mesh.
     * @param[in] lumen Wall of the file.
     * @param[in] robin Robin coefficient (Pa s/m).
     * @param[in] viscosity Viscosity (Pa s).
     * @return Blood.
     */
    std::unique_ptr<Blood> makeBlood(const Case& data, const BoundaryFaces& faces,
      const Lumen& lumen, Real robin, Real viscosity)
    {
      return std::make_unique<Blood>(
        Blood::Parameters{.mesh = data.mesh,
          .meshScale = data.meshScale,
          .labels = data.labels,
          .density = data.density,
          .dt = data.dt,
          .robin = robin,
          .viscosity = [viscosity](Real) { return viscosity; }},
        faces, lumen);
    }

    /**
     * @brief Tube that moves sideways as one body.
     *
     * With the velocity of the blood, of the wall and of the mesh equal, the uniform
     * velocity and the uniform pressure solve the discrete equations.
     */
    void checkTranslation(
      const Case& data, const BoundaryFaces& faces, const Lumen& lumen)
    {
      static constexpr Real Speed = 0.05;
      static constexpr Real SpeedTolerance = 1.0e-9;
      static constexpr Real PressureTolerance = 1.0e-5;
      static constexpr std::size_t Steps = 3;
      // Its ends move in their planes, as those of the artery do.
      const Vector3 velocity =
        Speed * (lumen.openingCentre[1] - lumen.openingCentre[0]).unitOrthogonal();
      const auto count = static_cast<Eigen::Index>(lumen.vertex.size());
      const auto getErrors = [&](bool movesMesh) {
        const auto blood =
          makeBlood(data, faces, lumen, data.density * Speed, data.viscosity);
        Eigen::VectorXd displacement = Eigen::VectorXd::Zero(3 * count);
        blood->start(0.0, displacement, velocity);
        blood->setTraction(Eigen::VectorXd::Zero(3 * count));
        std::array<Real, 2> errors{0, 0};
        for (std::size_t step = 0; step < Steps; ++step)
        {
          for (Eigen::Index v = 0; v < count && movesMesh; ++v)
            displacement.segment<3>(3 * v) += data.dt * velocity;
          blood->moveMesh(displacement);
          blood->solve();
          for (int v = 0; v < blood->getMesh().getVertexCount(); ++v)
          {
            errors[0] = std::max(errors[0],
              (blood->getVelocity().segment<3>(3 * v) - velocity).norm() / Speed);
            errors[1] = std::max(errors[1], std::abs(blood->getPressure()(v)));
          }
          blood->commit();
        }
        return errors;
      };
      const auto ride = getErrors(true);
      check(ride[0] < SpeedTolerance, "M1 distance of the velocity to that of the wall",
        ride[0], 0.0);
      check(ride[1] < PressureTolerance, "M2 largest pressure (Pa)", ride[1], 0.0);
      const auto control = getErrors(false);
      check(!(control[0] < SpeedTolerance) && !(control[1] < PressureTolerance),
        "M3 control: without the motion of the mesh it does not ride", control[0]);
    }

    /**
     * @brief Tube that turns about its axis with the blood inside.
     *
     * The blood turns as a solid, and its pressure rises with the radius by
     * @f$ \rho \Omega^2 r^2 / 2 @f$. On the mesh that turns too, the derivative in
     * time at a vertex is already the whole acceleration and the convection by
     * @f$ u - w @f$ is nothing: convection by @f$ u @f$ would count the acceleration
     * twice and give twice the pressure. The resistance of the outlet and the viscosity
     * are large, so that nothing leaves and the blood takes the turn of the wall at once.
     *
     * The time step is short: the chord that a vertex of the wall follows in a step
     * points inwards, and squeezes the viscous blood in proportion to the step.
     */
    void checkRotation(const Case& tube, const BoundaryFaces& faces, const Lumen& lumen)
    {
      static constexpr Real TimeStep = 1.0e-4;
      static constexpr Real Rate = 20.0;
      static constexpr Real Viscosity = 1.0;
      static constexpr Real Resistance = 1.0e6;
      static constexpr Real Robin = 1.0e6;
      static constexpr Real Tolerance = 0.15;
      static constexpr std::size_t Steps = 50;
      Case data = tube;
      data.dt = TimeStep;
      const Vector3 origin = lumen.openingCentre[0];
      const Vector3 span = lumen.openingCentre[1] - origin;
      const Vector3 axis = span.normalized();
      const auto count = static_cast<Eigen::Index>(lumen.vertex.size());
      const auto blood = makeBlood(data, faces, lumen, Robin, Viscosity);
      Eigen::VectorXd displacement = Eigen::VectorXd::Zero(3 * count);
      blood->start(0.0, displacement);
      blood->setTraction(Eigen::VectorXd::Zero(3 * count));
      blood->setOpening(data.labels.outlets[0], 0.0, Resistance);
      for (std::size_t step = 1; step <= Steps; ++step)
      {
        const Eigen::AngleAxisd turn(Rate * step * data.dt, axis);
        for (Eigen::Index v = 0; v < count; ++v)
        {
          const Vector3 arm = lumen.surface.points[v] - origin;
          displacement.segment<3>(3 * v) = turn * arm - arm;
        }
        blood->moveMesh(displacement);
        blood->solve();
        if (step < Steps)
          blood->commit();
      }

      // Slope of the pressure over the square of the radius in the second half of the
      // tube, away from the inlet, whose pressure is uniform.
      Real error = 0;
      Real sums[4] = {0, 0, 0, 0};
      Real number = 0;
      for (int v = 0; v < blood->getMesh().getVertexCount(); ++v)
      {
        const Vector3 arm = blood->getMesh().points[v] - origin;
        const Real station = arm.dot(axis) / span.norm();
        if (station < 0.5 || station > 0.9)
          continue;
        const Vector3 radial = arm - arm.dot(axis) * axis;
        const Vector3 exact = Rate * axis.cross(radial);
        error = std::max(error, (blood->getVelocity().segment<3>(3 * v) - exact).norm());
        const Real square = radial.squaredNorm();
        const Real pressure = blood->getPressure()(v);
        number += 1;
        sums[0] += square;
        sums[1] += pressure;
        sums[2] += square * square;
        sums[3] += square * pressure;
      }
      const Real slope =
        (number * sums[3] - sums[0] * sums[1]) / (number * sums[2] - sums[0] * sums[0]);
      const Real exact = 0.5 * data.density * Rate * Rate;
      const Real speed = Rate * TubeRadius;
      check(error < Tolerance * speed, "M4 the blood turns as a solid, over its speed",
        error / speed, 0.0);
      check(std::abs(slope / exact - 1) < Tolerance,
        "M5 rise of the pressure with the radius, over that of a solid turn",
        slope / exact, 1.0);
      check(!(std::abs(slope / (2 * exact) - 1) < Tolerance),
        "M6 control: it is not that of the convection by the whole velocity",
        slope / (2 * exact));
    }
  }

  int checkRest(const Folders& folders)
  {
    std::printf("Rest under the reference pressure\n");
    // Scales: the blood of a beat moves at 0.1 m/s and 1e-6 m^3/s, the wall 1e-5 m.
    static constexpr Real SpeedTolerance = 1.0e-7;
    static constexpr Real FlowTolerance = 1.0e-12;
    static constexpr Real DriftTolerance = 1.0e-10;
    static constexpr Real OffsetTolerance = 1.0e-6;
    const auto isAtRest = [](const Rest& rest) {
      return !rest.isBroken && rest.speed < SpeedTolerance && rest.flow < FlowTolerance &&
        rest.drift < DriftTolerance;
    };
    const Rest rest = runRest(folders, -1.0);
    check(rest.speed < SpeedTolerance, "A1 largest velocity of the blood (m/s)",
      rest.speed, 0.0);
    check(rest.flow < FlowTolerance, "A2 largest flow through an opening (m^3/s)",
      rest.flow, 0.0);
    check(rest.drift < DriftTolerance, "A3 drift of the wall after the first step (m)",
      rest.drift, 0.0);
    check(rest.offset < OffsetTolerance,
      "A4 distance of the wall from the observed lumen (m)", rest.offset, 0.0);
    check(isAtRest(rest), "A5 the artery is at rest");
    // Nothing shears. Scales of a beat: 1 Pa on the wall, 100 1/s in the blood, 1 Pa
    // of elastic stress and 1e-8 J of elastic energy.
    static constexpr Real ShearTolerance = 1.0e-7;
    static constexpr Real RateTolerance = 1.0e-4;
    static constexpr Real EnergyTolerance = 1.0e-15;
    // The floor of the shear rate of the law, 1e-8 1/s, is not that of rest.
    static constexpr Real ViscosityTolerance = 1.0e-6;
    static constexpr Real Rounding = 1.0e-12;
    static constexpr std::size_t Windows = 2; // Ten steps have two windows of four.
    const Case defaults;
    const auto shearsNothing = [](const Rest& run) {
      return !run.isBroken && run.shear < ShearTolerance && run.tawss < ShearTolerance &&
        run.shearRate < RateTolerance && run.elasticStress < ShearTolerance &&
        run.elasticEnergy < EnergyTolerance;
    };
    check(rest.shear < ShearTolerance, "A7 largest shear stress of the wall (Pa)",
      rest.shear, 0.0);
    check(rest.tawss < ShearTolerance, "A8 largest TAWSS of the sac in a window (Pa)",
      rest.tawss, 0.0);
    check(rest.shearRate < RateTolerance, "A9 largest shear rate of a cell (1/s)",
      rest.shearRate, 0.0);
    check(rest.windows == Windows && rest.isComplete &&
        std::abs(rest.seconds / (WindowSteps * defaults.dt) - 1) < Rounding,
      "A10 windows of four steps in ten steps, and their length (s)", rest.seconds,
      WindowSteps * defaults.dt);
    check(std::abs(rest.viscosity / defaults.viscosity - 1) < Rounding &&
        rest.elasticStress == 0 && rest.elasticEnergy == 0,
      "A11 the Newtonian blood has its viscosity and no elastic stress (Pa s)",
      rest.viscosity, defaults.viscosity);

    // The viscoelastic blood at rest has no elastic stress, and the viscosity of rest
    // of its law. Its run is shorter than its window of a beat, which is written as
    // not complete.
    const Rest elastic = runRest(folders, -1.0, Rheology::Viscoelastic, 0);
    const CarreauYasudaLaw carreau;
    std::printf(" viscoelastic: shear %.3g Pa, shear rate %.3g 1/s, elastic stress %.3g "
                "Pa and energy %.3g J, viscosity %.6g Pa s\n",
      elastic.shear, elastic.shearRate, elastic.elasticStress, elastic.elasticEnergy,
      elastic.viscosity);
    check(isAtRest(elastic) && shearsNothing(elastic),
      "A12 the viscoelastic blood at rest: largest elastic stress (Pa)",
      elastic.elasticStress, 0.0);
    check(std::abs(elastic.viscosity / carreau.mu0 - 1) < ViscosityTolerance,
      "A13 its viscosity is that of rest of its law (Pa s)", elastic.viscosity,
      carreau.mu0);
    check(elastic.windows == 1 && !elastic.isComplete &&
        std::abs(elastic.seconds / (RestSteps * defaults.dt) - 1) < Rounding,
      "A14 a run shorter than a beat leaves one window that is not complete (s)",
      elastic.seconds, RestSteps * defaults.dt);

    // Control: the reference pressure on the side of the wall only.
    const Rest control = runRest(folders, 0.0);
    std::printf(" control: velocity %.3g m/s, flow %.3g m^3/s, drift %.3g m, shear of "
                "the wall %.3g Pa, shear rate %.3g 1/s\n",
      control.speed, control.flow, control.drift, control.shear, control.shearRate);
    check(!isAtRest(control),
      "A6 control: the blood started at zero pressure is not at rest", control.speed);
    check(!shearsNothing(control) && !(control.shear < ShearTolerance) &&
        !(control.tawss < ShearTolerance) && !(control.shearRate < RateTolerance),
      "A15 control: that blood shears on the wall (Pa)", control.shear);
    return Check::failures;
  }

  int checkMotion(const Folders& folders)
  {
    std::printf("Tube that moves as one body: the blood rides with it\n");
    const Case data = makeTube(folders, "motion");
    const BoundaryFaces faces = readMedit(data.mesh, data.meshScale);
    const Lumen lumen = extractLumen(faces, data.labels);
    checkTranslation(data, faces, lumen);
    checkRotation(data, faces, lumen);
    return Check::failures;
  }

  int checkCoupling(const Folders& folders)
  {
    std::printf("Coupling iterations\n");
    static constexpr std::size_t Many = 8;
    static constexpr std::size_t Few = 3;
    static constexpr Real Tolerance = 0.03;
    static constexpr Real TightTolerance = 2.0e-3;
    static constexpr Real Fall = 0.01;
    const auto print = [](const char* name, const Beat& beat) {
      std::printf(" %s: displacement %.6g m, inlet flow %.6g m^3/s\n  slip (m/s):", name,
        beat.displacement, beat.flow);
      for (const Real slip : beat.slips)
        std::printf(" %.3g", slip);
      std::printf("\n  change:");
      for (const Real change : beat.changes)
        std::printf(" %.3g", change);
      std::printf("\n");
    };
    const auto getDifference = [](const Beat& a, const Beat& b) {
      return std::max(
        std::abs(a.displacement / b.displacement - 1), std::abs(a.flow / b.flow - 1));
    };

    const Beat plain = runBeat(folders, Many, false);
    print("plain, 8 iterations", plain);
    check(falls(plain.slips, 0), "C1 the slip falls with the plain iterations",
      plain.slips.back() / plain.slips.front(), 0.0);
    check(falls(plain.changes, 1), "C2 the change falls with the plain iterations",
      plain.changes.back() / plain.changes[1], 0.0);

    const Beat reference = runBeat(folders, Many, true);
    print("quasi-Newton, 8 iterations", reference);
    check(reference.slips.back() < Fall * reference.slips.front(),
      "C3 the slip falls a hundred times with the quasi-Newton iterations",
      reference.slips.back() / reference.slips.front(), 0.0);
    check(reference.changes.back() < Fall * reference.changes[1],
      "C4 the change falls a hundred times with them",
      reference.changes.back() / reference.changes[1], 0.0);

    const Coupling::Parameters defaults = Case().coupling;
    const Beat toTolerance =
      runBeat(folders, defaults.iterations, true, defaults.scheme, defaults.tolerance);
    print("quasi-Newton to the tolerance (default)", toTolerance);
    check(getDifference(toTolerance, reference) < TightTolerance,
      "C8 the default against eight iterations, displacement and flow",
      getDifference(toTolerance, reference), 0.0);

    const Beat theta = runBeat(folders, Many, true, Coupling::Scheme::Theta);
    print("theta, 8 iterations", theta);
    check(getDifference(theta, reference) < TightTolerance,
      "C9 the theta scheme against the Robin one, displacement and flow",
      getDifference(theta, reference), 0.0);
    check(theta.slips.back() < Fall * theta.slips.front(),
      "C10 and its slip falls a hundred times", theta.slips.back() / theta.slips.front(),
      0.0);

    const Beat three = runBeat(folders, Few, true);
    print("quasi-Newton, 3 iterations", three);
    check(getDifference(three, reference) < Tolerance,
      "C5 three iterations against eight, displacement and flow",
      getDifference(three, reference), 0.0);

    // The plain iterations of the brief, for the record: they are not close.
    const Beat plainThree = runBeat(folders, Few, false);
    print("plain, 3 iterations", plainThree);
    std::printf(" plain, 3 iterations against the reference: %.3g\n",
      getDifference(plainThree, reference));
    check(getDifference(plain, reference) < getDifference(plainThree, reference),
      "C6 eight plain iterations are closer to the reference than three",
      getDifference(plain, reference), 0.0);

    // Control: one iteration, which is no iteration at all, is far from the reference.
    const Beat one = runBeat(folders, 1, false);
    print("plain, 1 iteration", one);
    check(!(getDifference(one, reference) < Tolerance),
      "C7 control: one iteration fails the tolerance of three",
      getDifference(one, reference));
    return Check::failures;
  }
}

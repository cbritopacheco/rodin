/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_elastic.cpp
 * @brief Viscoelastic blood on a moving mesh.
 *
 * Transport. A conformation that is linear along the tube is carried by a uniform
 * velocity @f$ U @f$ on a mesh that moves with another one, @f$ W @f$. The values of
 * the vertices ride with them, so they must change by the slope times
 * @f$ (W - U) \Delta t @f$, to rounding. The control transports with @f$ U @f$ alone,
 * as on a mesh at rest.
 *
 * Shear. In a steady simple shear of rate @f$ \dot\gamma @f$ the conformation of
 * Oldroyd-B has the shear component @f$ \lambda \dot\gamma @f$ and the one along the
 * flow @f$ 1 + 2 (\lambda \dot\gamma)^2 @f$. The vertices ride with the blood, so
 * that the check is that of the gradient of the vertices and of the local update.
 *
 * Tube. The steady flow of Oldroyd-B in the stiff tube is that of Poiseuille with the
 * sum of the two viscosities, and its conformation is the one of the shear above with
 * the shear rate @f$ \Delta p \, r / (2 \eta L) @f$ of each radius.
 *
 * Owens. The steady viscosity of Owens' blood is that of Carreau-Yasuda by
 * construction, so the two laws must give the same steady flow in the tube, which is
 * not that of the Newtonian blood.
 *
 * Limit. With a relaxation time far below the time step the elastic stress is the
 * viscous one of the polymer, and a pulsatile run must be that of the Newtonian blood
 * of the sum of the two viscosities. The control is the Newtonian blood of the solvent.
 */
#include "BloodBalance.h"
#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;
    using Matrix3 = BloodMesh::Matrix3;
    using Field = BloodMesh::Field;

    constexpr Real Radius = 0.002; ///< Radius of the tube (m).
    constexpr Real Length = 0.050; ///< Length of the tube (m).
    constexpr Real EndMargin = 0.004; ///< Distance to the openings of what is compared.
    constexpr int Components = BloodElasticity::Components; ///< Of the conformation.

    /// @brief Mesh of the tube, with its axis.
    struct Tube
    {
      BloodMesh mesh; ///< Mesh of the blood.
      Vector3 origin = Vector3::Zero(); ///< Centre of the inlet (m).
      Vector3 axis = Vector3::Zero(); ///< From the inlet to the outlet.
      LumenLabels labels; ///< Labels of the mesh.

      /// @brief Position along the axis. @param[in] v Vertex. @return Distance (m).
      Real getStation(int v) const
      {
        return (mesh.points[v] - origin).dot(axis);
      }

      /// @brief Vector from the axis. @param[in] v Vertex. @return Radial vector (m).
      Vector3 getRadial(int v) const
      {
        const Vector3 offset = mesh.points[v] - origin;
        return offset - offset.dot(axis) * axis;
      }
    };

    /// @brief Loads the tube. @param[in] folders Folders of the check. @return Tube.
    Tube loadTube(const Folders& folders)
    {
      const Case data = makeTube(folders, "elastic");
      const BoundaryFaces faces = readMedit(data.mesh, data.meshScale);
      const Lumen lumen = extractLumen(faces, data.labels);
      const Blood blood(Blood::Parameters{.mesh = data.mesh,
                          .meshScale = data.meshScale,
                          .labels = data.labels,
                          .density = data.density,
                          .dt = data.dt,
                          .robin = 1.0,
                          .viscosity = [](Real) { return 1.0; }},
        faces, lumen);
      Tube tube;
      tube.mesh = blood.getMesh();
      tube.origin = lumen.openingCentre[0];
      tube.axis = (lumen.openingCentre[1] - lumen.openingCentre[0]).normalized();
      tube.labels = data.labels;
      return tube;
    }

    /**
     * @brief Elastic part of the blood of the tube, Oldroyd-B.
     * @param[in] tube Tube.
     * @param[in] relaxation Relaxation time (s).
     * @param[in] dt Time step (s).
     * @param[in] usesMeshVelocity Whether the transport is relative to the mesh.
     * @return Parameters.
     */
    BloodElasticity::Parameters makeOldroyd(
      const Tube& tube, Real relaxation, Real dt, bool usesMeshVelocity)
    {
      BloodElasticity::Parameters parameters;
      parameters.law.model = ElasticModel::OldroydB;
      parameters.law.relaxation = relaxation;
      parameters.dt = dt;
      parameters.inlet = tube.labels.inlet;
      parameters.outlets = tube.labels.outlets;
      parameters.walls = {tube.labels.artery, tube.labels.sac};
      parameters.usesMeshVelocity = usesMeshVelocity;
      return parameters;
    }

    /// @brief Checks the transport. @param[in] tube Tube.
    void checkTransport(const Tube& tube)
    {
      static constexpr Real Slope = 40.0;
      static constexpr Real Speed = 0.3;
      static constexpr Real MeshSpeed = 0.1;
      static constexpr Real TimeStep = 1.0e-3;
      static constexpr Real NoRelaxation = 1.0e9;
      static constexpr Real Tolerance = 1.0e-9;
      const int vertices = tube.mesh.getVertexCount();
      Eigen::VectorXd start = Eigen::VectorXd::Zero(Components * vertices);
      for (int v = 0; v < vertices; ++v)
      {
        for (int c = 0; c < Components; ++c)
          start(Components * v + c) = Slope * (c + 1) / Components * tube.getStation(v);
      }
      // The mesh at the end of the step, and the two uniform velocities.
      BloodMesh moved = tube.mesh;
      Field velocity(3 * vertices);
      Field meshVelocity(3 * vertices);
      for (int v = 0; v < vertices; ++v)
      {
        moved.points[v] += MeshSpeed * TimeStep * tube.axis;
        velocity.segment<3>(3 * v) = Speed * tube.axis;
        meshVelocity.segment<3>(3 * v) = MeshSpeed * tube.axis;
      }
      const auto getError = [&](bool usesMeshVelocity) {
        BloodElasticity elasticity(
          makeOldroyd(tube, NoRelaxation, TimeStep, usesMeshVelocity), moved);
        elasticity.setLogConformation(start);
        elasticity.predict(moved, velocity, meshVelocity);
        elasticity.correct(moved, velocity);
        Real error = 0;
        int compared = 0;
        for (int v = 0; v < vertices; ++v)
        {
          const Real station = tube.getStation(v);
          if (elasticity.isOnWall(v) || station < EndMargin ||
            station > Length - EndMargin)
            continue;
          ++compared;
          for (int c = 0; c < Components; ++c)
          {
            const Real exact = start(Components * v + c) +
              Slope * (c + 1) / Components * (MeshSpeed - Speed) * TimeStep;
            error = std::max(error,
              std::abs(elasticity.getLogConformation()(Components * v + c) - exact));
          }
        }
        if (compared == 0)
          throw std::logic_error("No vertex of the tube is compared.");
        return error / (Slope * Speed * TimeStep);
      };
      const Real error = getError(true);
      check(error < Tolerance, "T1 transport relative to the moving mesh", error, 0.0);
      const Real wrong = getError(false);
      check(!(wrong < Tolerance),
        "T2 control: the transport with the velocity alone fails", wrong);
    }

    /// @brief Checks the steady simple shear. @param[in] tube Tube.
    void checkShear(const Tube& tube)
    {
      static constexpr Real Relaxation = 0.01;
      static constexpr Real ShearRate = 100.0;
      static constexpr Real TimeStep = 1.0e-3;
      static constexpr std::size_t Steps = 300;
      // The local update of the device program is not exact: its own check
      // (solvers/atrium/gpu/test_owens.cpp) has this tolerance for this time step.
      static constexpr Real Tolerance = 1.0e-5;
      const int vertices = tube.mesh.getVertexCount();
      // A direction across the axis.
      Vector3 across = tube.axis.unitOrthogonal();
      Field velocity(3 * vertices);
      for (int v = 0; v < vertices; ++v)
      {
        velocity.segment<3>(3 * v) =
          ShearRate * (tube.mesh.points[v] - tube.origin).dot(across) * tube.axis;
      }
      // The vertices ride with the blood, so that nothing is transported: this
      // velocity slips on the wall, whose vertices keep only the shear across it.
      BloodElasticity elasticity(
        makeOldroyd(tube, Relaxation, TimeStep, true), tube.mesh);
      for (std::size_t step = 0; step < Steps; ++step)
      {
        elasticity.predict(tube.mesh, velocity, velocity);
        elasticity.correct(tube.mesh, velocity);
      }
      const Real weissenberg = Relaxation * ShearRate;
      const auto getError = [&](Real alongFlow, Real acrossFlow) {
        const Matrix3 exact = Matrix3::Identity() +
          weissenberg *
            (tube.axis * across.transpose() + across * tube.axis.transpose()) +
          alongFlow * tube.axis * tube.axis.transpose() +
          acrossFlow * across * across.transpose();
        Real error = 0;
        for (int v = 0; v < vertices; ++v)
        {
          const Real station = tube.getStation(v);
          if (elasticity.isOnWall(v) || station < EndMargin ||
            station > Length - EndMargin)
            continue;
          error = std::max(error, (elasticity.getConformation(v) - exact).norm());
        }
        return error;
      };
      const Real normal = 2 * weissenberg * weissenberg;
      const Real error = getError(normal, 0.0);
      check(error < Tolerance, "T3 conformation of the steady shear of Oldroyd-B", error,
        0.0);
      // Control: the normal stress across the flow is that of the other derivative.
      check(!(getError(0.0, normal) < Tolerance),
        "T4 control: the lower convected derivative fails", getError(0.0, normal));
    }

    constexpr std::size_t SteadySteps = 40; ///< Steps of a steady run of the tube.

    /**
     * @brief Runs the stiff tube under a small fall of the pressure until it is steady.
     * @param[in] folders Folders of the check.
     * @param[in] rheology Law of the blood.
     * @param[in] options Constants of the law.
     * @param[in] observe Called at the last step.
     * @return Result of the run.
     */
    RunResult runSteadyTube(const Folders& folders, Rheology rheology,
      const BloodOptions& options, const std::function<void(const StepView&)>& observe)
    {
      static constexpr Real Stiffer = 1.0e3;
      static constexpr Real Drop = 20.0;
      static constexpr Real TimeStep = 0.05;
      static constexpr Real RiseTime = 0.3;
      static constexpr Real HoldingCompliance = 1.0e-3;
      static constexpr Real HoldingResistance = 1.0e15;
      Case data = makeTube(folders, "elastic");
      data.rheology = rheology;
      WallMaterial& artery = data.wall.artery;
      artery.c10 *= Stiffer;
      artery.c01 *= Stiffer;
      artery.c11 *= Stiffer;
      artery.bulk *= Stiffer;
      data.dt = TimeStep;
      data.steps = SteadySteps;
      data.outlets[0] = {.proximal = 0.0,
        .distal = HoldingResistance,
        .compliance = HoldingCompliance,
        .venous = ReferencePressure};
      RunControls controls = makeQuiet();
      controls.inletPressure = [](Real time) {
        return ReferencePressure + Drop * std::min(time / RiseTime, 1.0);
      };
      controls.observe = [&](const StepView& view) {
        if (view.step == SteadySteps && observe)
          observe(view);
      };
      return run(data, options, controls);
    }

    /// @brief Checks the steady flow of Oldroyd-B. @param[in] folders Folders.
    void checkSteadyTube(const Folders& folders)
    {
      // As in the check of the Newtonian blood: two cells and a half in the radius.
      static constexpr Real FlowTolerance = 0.2;
      static constexpr Real ShearTolerance = 0.25;
      static constexpr Real NormalTolerance = 0.4;
      static constexpr Real AcrossTolerance = 0.1;
      static constexpr Real WallShearTolerance = 0.45;
      static constexpr Real WallNormalTolerance = 0.7;
      BloodOptions options;
      options.elastic.model = ElasticModel::OldroydB;
      const ElasticLaw& law = options.elastic;
      const Real viscosity = law.solventViscosity + law.polymerViscosity;
      const Tube tube = loadTube(folders);
      // Inside and on the wall, each with the right relaxation time and with twice it.
      Real shearError[2][2] = {{0, 0}, {0, 0}};
      Real normalError[2][2] = {{0, 0}, {0, 0}};
      Real acrossError = 0; // Component across the wall, which the flow leaves alone.
      Real smallest = 0;
      Real slope = 0;
      const auto observe = [&](const StepView& view) {
        slope = getPressureSlope(view, Length);
        const Real wallRate = slope * Radius / (2 * viscosity);
        smallest = view.elasticity->getSmallestEigenvalue();
        for (int v = 0; v < tube.mesh.getVertexCount(); ++v)
        {
          const Real station = tube.getStation(v);
          if (station < Length / 3 || station > 2 * Length / 3)
            continue;
          const Vector3 radial = tube.getRadial(v);
          const int place = view.elasticity->isOnWall(v) ? 1 : 0;
          const Matrix3 c = view.elasticity->getConformation(v);
          const Real rate = wallRate * radial.norm() / Radius;
          // The velocity falls with the radius: the shear component is negative.
          const Real shear =
            radial.norm() > 0 ? tube.axis.dot(c * radial.normalized()) : 0.0;
          const Real normal = tube.axis.dot(c * tube.axis) - 1;
          // The second entry is the control, with twice the relaxation time.
          for (int k = 0; k < 2; ++k)
          {
            const Real weissenberg = (k + 1) * law.relaxation * rate;
            const Real wall = (k + 1) * law.relaxation * wallRate;
            shearError[place][k] =
              std::max(shearError[place][k], std::abs(shear + weissenberg) / wall);
            normalError[place][k] = std::max(normalError[place][k],
              std::abs(normal - 2 * weissenberg * weissenberg) / (2 * wall * wall));
          }
          if (place == 1)
          {
            const Vector3 across = radial.normalized();
            const Real wall = law.relaxation * wallRate;
            acrossError = std::max(
              acrossError, std::abs(across.dot(c * across) - 1) / (2 * wall * wall));
          }
        }
      };
      const RunResult result =
        runSteadyTube(folders, Rheology::Viscoelastic, options, observe);
      const StepRecord& last = result.history.back();
      const Real exact = std::numbers::pi * std::pow(Radius, 4) * slope / (8 * viscosity);
      const Real wallRate = slope * Radius / (2 * viscosity);
      std::printf(" slope of the pressure %.5g Pa/m, Weissenberg number of the wall "
                  "%.4g, flow %.5g m^3/s against %.5g; largest trace %.4g, smallest "
                  "eigenvalue %.4g\n",
        slope, law.relaxation * wallRate, last.outletFlow[0], exact, result.largestTrace,
        smallest);
      check(std::abs(last.outletFlow[0] / exact - 1) < FlowTolerance,
        "T5 flow of Oldroyd-B against Poiseuille with the sum of the viscosities",
        last.outletFlow[0] / exact - 1, 0.0);
      check(shearError[0][0] < ShearTolerance,
        "T6 shear component of the conformation, over that of the wall", shearError[0][0],
        0.0);
      check(normalError[0][0] < NormalTolerance,
        "T7 component along the flow, over that of the wall", normalError[0][0], 0.0);
      check(smallest > 0, "T8 the conformation is positive definite", smallest, 1.0);
      check(
        !(shearError[0][1] < ShearTolerance) && !(normalError[0][1] < NormalTolerance),
        "T9 control: the stress of twice the relaxation time fails", shearError[0][1]);
      // A vertex of the wall takes the mean gradient of its cells, which is that of a
      // point inside: its shear is low by the size of a cell over the diameter, 20 %
      // here, on top of the error of the flow.
      check(shearError[1][0] < WallShearTolerance, "T12 shear component on the wall",
        shearError[1][0], 0.0);
      check(normalError[1][0] < WallNormalTolerance,
        "T13 component along the flow on the wall", normalError[1][0], 0.0);
      check(acrossError < AcrossTolerance, "T14 component across the wall stays at one",
        acrossError, 0.0);
      check(!(shearError[1][1] < WallShearTolerance),
        "T15 control: twice the relaxation time fails on the wall", shearError[1][1]);
    }

    /// @brief Checks the steady flow of Owens' blood. @param[in] folders Folders.
    void checkSteadyOwens(const Folders& folders)
    {
      static constexpr Real Tolerance = 0.03;
      // Flow of each law over the fall of its pressure along the tube.
      const auto getConductance = [&](Rheology rheology) {
        Real slope = 0;
        const RunResult result = runSteadyTube(folders, rheology, BloodOptions(),
          [&](const StepView& view) { slope = getPressureSlope(view, Length); });
        std::printf(" %s: flow %.5g m^3/s, slope of the pressure %.5g Pa/m",
          getName(rheology), result.history.back().outletFlow[0], slope);
        if (rheology == Rheology::Viscoelastic)
        {
          std::printf(", largest trace %.4g, smallest eigenvalue %.4g",
            result.largestTrace, result.smallestEigenvalue);
        }
        std::printf("\n");
        return result.history.back().outletFlow[0] / slope;
      };
      const Real elastic = getConductance(Rheology::Viscoelastic);
      const Real carreau = getConductance(Rheology::CarreauYasuda);
      const Real newtonian = getConductance(Rheology::Newtonian);
      check(std::abs(elastic / carreau - 1) < Tolerance,
        "T10 steady flow of Owens' blood against Carreau-Yasuda", elastic / carreau - 1,
        0.0);
      check(!(std::abs(elastic / newtonian - 1) < Tolerance),
        "T11 control: against the Newtonian blood it fails", elastic / newtonian - 1);
    }

    /// @brief Last step of a pulsatile run of the tube.
    struct Pulse
    {
      Real flow = 0; ///< Flow into the tube (m^3/s).
      Real displacement = 0; ///< Largest displacement of the wall (m).
      Real viscous = 0; ///< Energy that the stress of the blood has taken (J).
    };

    /**
     * @brief Runs the start of a beat in the elastic tube.
     * @param[in] folders Folders of the check.
     * @param[in] viscosity Viscosity of a Newtonian blood (Pa s), or zero for the
     *            viscoelastic one with a relaxation time far below the time step.
     * @return Last step.
     */
    Pulse runPulse(const Folders& folders, Real viscosity)
    {
      static constexpr std::size_t Steps = 20;
      static constexpr Real StepsOfRelaxation = 20.0;
      // Ten times the viscosities of the blood, so that they matter in a few steps.
      static constexpr Real Thicker = 10.0;
      Case data = makeTube(folders, "limit");
      data.steps = Steps;
      BloodOptions options;
      options.elastic.model = ElasticModel::OldroydB;
      options.elastic.solventViscosity *= Thicker;
      options.elastic.polymerViscosity *= Thicker;
      options.elastic.relaxation = data.dt / StepsOfRelaxation;
      if (viscosity > 0)
        data.viscosity = viscosity;
      else
        data.rheology = Rheology::Viscoelastic;
      const RunResult result = run(data, options, makeQuiet());
      Pulse pulse;
      pulse.flow = result.history.back().inletFlow;
      pulse.displacement = result.history.back().largestDisplacement;
      for (const EnergyRecord& record : result.energy)
        pulse.viscous += data.dt * record.viscousPower;
      std::printf(" %s: inlet %.6g m^3/s, displacement %.6g m, viscous energy %.5g J\n",
        viscosity > 0 ? "Newtonian" : "viscoelastic", pulse.flow, pulse.displacement,
        pulse.viscous);
      return pulse;
    }
  }

  int checkElastic(const Folders& folders)
  {
    std::printf("Viscoelastic blood: transport on a moving mesh and steady shear\n");
    const Tube tube = loadTube(folders);
    checkTransport(tube);
    checkShear(tube);
    std::printf("Viscoelastic blood: steady flow of Oldroyd-B in the stiff tube\n");
    checkSteadyTube(folders);
    return Check::failures;
  }

  int checkOwens(const Folders& folders)
  {
    std::printf("Viscoelastic blood: steady flow of Owens' blood in the stiff tube\n");
    checkSteadyOwens(folders);
    return Check::failures;
  }

  int checkLimit(const Folders& folders)
  {
    std::printf("Viscoelastic blood: limit of a short relaxation time\n");
    static constexpr Real Tolerance = 0.03;
    // The stress of the polymer is that of the gradient of the vertices at the start
    // of the step, and the terms that stabilise it take energy where the gradient of
    // the cells differs from it: more on a coarse mesh.
    static constexpr Real EnergyTolerance = 0.15;
    static constexpr Real Thicker = 10.0;
    const ElasticLaw law;
    const Real solvent = Thicker * law.solventViscosity;
    const Real total = solvent + Thicker * law.polymerViscosity;
    const Pulse elastic = runPulse(folders, 0.0);
    const Pulse newtonian = runPulse(folders, total);
    const Pulse thin = runPulse(folders, solvent);
    const auto getDifference = [&](const Pulse& other) {
      return std::max(std::abs(elastic.flow / other.flow - 1),
        std::abs(elastic.displacement / other.displacement - 1));
    };
    const auto getEnergyDifference = [&](const Pulse& other) {
      return std::abs(elastic.viscous / other.viscous - 1);
    };
    check(getDifference(newtonian) < Tolerance,
      "L1 flow and displacement against the Newtonian blood of the sum of the "
      "viscosities",
      getDifference(newtonian), 0.0);
    check(getEnergyDifference(newtonian) < EnergyTolerance,
      "L2 energy that the stress takes against that blood",
      getEnergyDifference(newtonian), 0.0);
    check(!(getDifference(thin) < Tolerance) &&
        !(getEnergyDifference(thin) < EnergyTolerance),
      "L3 control: against the Newtonian blood of the solvent both fail",
      getDifference(thin));
    std::printf(
      " energy against the blood of the solvent: %.4g\n", getEnergyDifference(thin));
    return Check::failures;
  }
}

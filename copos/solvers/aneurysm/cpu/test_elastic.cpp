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
 * the shear rate @f$ \Delta p \, r / (2 \eta L) @f$ of each radius. The force of the
 * shear stress of its wall is the fall of the pressure times the section, as for any
 * law, the elastic stress carries @f$ \eta_p / (\eta_s + \eta_p) @f$ of it, and the
 * density of the elastic energy is @f$ \eta_p \lambda \dot\gamma^2 @f$.
 *
 * Owens. The steady viscosity of Owens' blood is that of Carreau-Yasuda by
 * construction, so the two laws must give the same steady flow in the tube, which is
 * not that of the Newtonian blood. The shear of the wall of each law balances the fall
 * of its pressure with the same error of the mesh, which the shear of another law
 * does not.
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

    /**
     * Bound of the force of the shear of the wall over that of the fall of the pressure,
     * around the share that the cells of the wall can have of it, getChordShare(): the
     * viscoelastic bloods are 0.030 and 0.039 below it on tube_h080.
     */
    constexpr Real ChordTolerance = 0.06;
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
      // The gradient of the cell of a face of the wall is that of the chord of the
      // parabola across the cell, lower by the height of the cell over the diameter;
      // the stress of a vertex of the wall is low too (T12, T13). The force is
      // compared with that estimate, getChordShare(): 0.772 against 0.801.
      static constexpr Real ForceTolerance = ChordTolerance;
      static constexpr Real ShareTolerance = 0.05;
      static constexpr Real EnergyTolerance = 0.4;
      static constexpr Real WallEnergyTolerance = 0.5;
      static constexpr Real WeissenbergTolerance = 0.3;
      static constexpr Real ApparentTolerance = 0.15;
      // The two energies against those of the shear rate that the run has at its
      // vertices: the errors of the mesh above are in both sides, and what is left is
      // that the conformation has the gradient of each vertex and not the shear rate of
      // its cells, 0.884 and 0.967. A factor of the energy does not hide in them.
      static constexpr Real OwnEnergyTolerance = 0.15;
      static constexpr Real OwnWallEnergyTolerance = 0.1;
      static constexpr Real Rounding = 1.0e-12;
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
      TubeShear shear, solvent;
      Real wallEnergy = 0; // Density of the elastic energy at the vertices of the wall.
      Real wallNumber = 0; // Weissenberg number there.
      // The same two energies from the shear rate that the run has at its vertices,
      // which is low as the energy is, and not from that of the exact flow.
      Real wallOwn = 0;
      Real wholeOwn = 0;
      Real numberError = 0; // Of the Weissenberg number against that shear rate.
      Real chord = 0; // Share of the shear of the wall that its cells can have.
      Real largestNumber = 0; // Largest Weissenberg number of a vertex of the tube.
      Real largestStation = 0; // Where it is along the tube (m).
      int wallCount = 0;
      Real volume = 0;
      const auto observe = [&](const StepView& view) {
        slope = getPressureSlope(view, Length);
        const Real wallRate = slope * Radius / (2 * viscosity);
        smallest = view.elasticity->getSmallestEigenvalue();
        shear = getTubeShear(view, view.shear.getWall(), Length);
        // Control: the shear of the solvent alone, without the elastic stress.
        solvent = getTubeShear(view, Length, view.shear.getLaw(), false, false);
        const Field energy = view.shear.getElasticEnergy();
        const Field number = view.shear.getWeissenberg();
        volume = view.shear.getBulk().volume;
        chord = getChordShare(view, Radius);
        const BloodMesh& mesh = view.blood.getMesh();
        const Field rate = view.shear.getShearRate();
        for (int v = 0; v < mesh.getVertexCount(); ++v)
        {
          numberError = Check::larger(numberError,
            std::abs(number(v) - law.relaxation * rate(v)) /
              (law.relaxation * rate.maxCoeff()));
        }
        // The elastic energy of a cell is that of the mean of its four vertices.
        static constexpr Real Quarter = 0.25;
        for (int c = 0; c < mesh.getCellCount(); ++c)
        {
          for (const int v : mesh.cells[c])
          {
            wholeOwn += Quarter * mesh.getGeometry(c).volume * law.polymerViscosity *
              law.relaxation * rate(v) * rate(v);
          }
        }
        for (int v = 0; v < tube.mesh.getVertexCount(); ++v)
        {
          const Real station = tube.getStation(v);
          if (number(v) > largestNumber)
          {
            largestNumber = number(v);
            largestStation = station;
          }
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
            wallEnergy += energy(v);
            wallOwn += law.polymerViscosity * number(v) * number(v) / law.relaxation;
            wallNumber += number(v);
            ++wallCount;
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

      // Shear stress of the wall and what the elastic stress has of it.
      const RheologyRecord& rheology = result.rheology.back();
      const Real weissenberg = law.relaxation * wallRate;
      const Real exactEnergy =
        law.polymerViscosity * law.relaxation * wallRate * wallRate;
      const Real exactShare = law.polymerViscosity / viscosity;
      wallEnergy /= wallCount;
      wallOwn /= wallCount;
      wallNumber /= wallCount;
      std::printf(
        " shear of the wall along the axis %.5g Pa (%.5g Pa of the solvent "
        "alone); the fall of the pressure asks for %.5g Pa, %.4g of it with the chord "
        "of the cells of the wall\n elastic energy "
        "%.5g J (%.5g with the shear rate of the vertices), on the wall %.5g J/m^3 "
        "against %.5g (%.5g); Weissenberg number on "
        "the wall %.4g, largest of a cell %.4g and of a vertex %.4g, at %.3g of "
        "the length; apparent viscosity %.5g Pa s\n",
        shear.axial, solvent.axial, shear.balance, chord, rheology.elasticEnergy,
        wholeOwn, wallEnergy, exactEnergy, wallOwn, wallNumber,
        rheology.largestWeissenberg, largestNumber, largestStation / Length,
        rheology.apparentViscosity);
      check(std::abs(shear.getRatio() - chord) < ForceTolerance,
        "T16 force of the wall shear over the fall of the pressure times the section, "
        "against 1 - h / D",
        shear.getRatio(), chord);
      check(std::abs(shear.elasticShare / exactShare - 1) < ShareTolerance,
        "T17 share of the wall shear of the elastic stress, over eta_p / eta",
        shear.elasticShare / exactShare, 1.0);
      check(!(std::abs(solvent.getRatio() - chord) < ForceTolerance) &&
          solvent.elasticShare == 0,
        "T18 control: the elastic part left out, the force fails", solvent.getRatio());
      // The energy of the whole tube: eta_p lambda gamma^2 with the shear rate of each
      // radius, which is half that of the wall over the volume.
      const Real wholeEnergy = 0.5 * exactEnergy * volume;
      check(std::abs(rheology.elasticEnergy / wholeEnergy - 1) < EnergyTolerance,
        "T19 elastic energy of the blood over eta_p lambda gamma^2 of each radius",
        rheology.elasticEnergy / wholeEnergy, 1.0);
      check(std::abs(wallEnergy / exactEnergy - 1) < WallEnergyTolerance,
        "T20 density of the elastic energy on the wall over eta_p lambda gamma^2",
        wallEnergy / exactEnergy, 1.0);
      // The largest of a cell is above that of the wall of the middle of the tube.
      check(std::abs(wallNumber / weissenberg - 1) < WeissenbergTolerance &&
          rheology.largestWeissenberg > wallNumber,
        "T21 Weissenberg number on the wall over lambda times its shear rate",
        wallNumber / weissenberg, 1.0);
      // It is the relaxation time times the shear rate of the run, vertex by vertex
      // and in the cell that has the largest.
      const Real cellNumber = law.relaxation * rheology.largestShearRate;
      check(numberError < Rounding &&
          std::abs(rheology.largestWeissenberg / cellNumber - 1) < Rounding,
        "T21 Weissenberg number of the vertices and largest of a cell, over lambda "
        "times the shear rate of the run",
        rheology.largestWeissenberg / cellNumber, 1.0);
      check(std::abs(rheology.apparentViscosity / viscosity - 1) < ApparentTolerance &&
          std::abs(rheology.viscosity / viscosity - 1) < ApparentTolerance,
        "T22 apparent viscosity over the sum of the two viscosities",
        rheology.apparentViscosity / viscosity, 1.0);
      // Control: the energy of twice the relaxation time is not that one.
      check(!(std::abs(rheology.elasticEnergy / (2 * wholeEnergy) - 1) < EnergyTolerance),
        "T23 control: the energy of twice the relaxation time fails",
        rheology.elasticEnergy / (2 * wholeEnergy));
      check(std::abs(rheology.elasticEnergy / wholeOwn - 1) < OwnEnergyTolerance,
        "T33 elastic energy of the blood over eta_p lambda gamma^2 of the shear rate of "
        "its vertices",
        rheology.elasticEnergy / wholeOwn, 1.0);
      check(std::abs(wallEnergy / wallOwn - 1) < OwnWallEnergyTolerance,
        "T34 its density on the wall, the same", wallEnergy / wallOwn, 1.0);
      // Control: the trace of the stress without its half is twice the energy.
      check(!(std::abs(2 * rheology.elasticEnergy / wholeOwn - 1) < OwnEnergyTolerance) &&
          !(std::abs(2 * wallEnergy / wallOwn - 1) < OwnWallEnergyTolerance) &&
          !(std::abs(rheology.elasticEnergy / (2 * wholeOwn) - 1) < OwnEnergyTolerance) &&
          !(std::abs(wallEnergy / (2 * wallOwn) - 1) < OwnWallEnergyTolerance),
        "T35 control: twice and half those energies fail",
        2 * rheology.elasticEnergy / wholeOwn);
    }

    /// @brief What a steady run of a law of the blood in the stiff tube leaves.
    struct SteadyLaw
    {
      Real conductance = 0; ///< Flow over the fall of the pressure along the tube.
      TubeShear shear; ///< Shear stress of the wall.
      TubeShear other; ///< Control: the shear with a part of another law.
      Real chord = 0; ///< Share of the shear of the wall that its cells can have.
      RheologyRecord rheology; ///< Rheology of the last step.
      Real axisViscosity = 0; ///< Viscosity of the law near the axis (Pa s).
      Real wallViscosity = 0; ///< Viscosity of the law on the wall (Pa s).
    };

    /// @brief Checks the steady flow of Owens' blood. @param[in] folders Folders.
    void checkSteadyOwens(const Folders& folders)
    {
      static constexpr Real Tolerance = 0.03;
      static constexpr Real ForceTolerance = ChordTolerance; // As for Oldroyd-B.
      // The force of the shear over that of the pressure, against the Newtonian one,
      // which has the same error of the mesh.
      static constexpr Real LawTolerance = 0.02;
      static constexpr Real ElasticLawTolerance = 0.08;
      static constexpr Real ViscosityTolerance = 0.02;
      static constexpr Real Rounding = 1.0e-12;
      static constexpr Real NearAxis = 0.3; // Share of the radius.
      static constexpr Real AxisOverWall = 1.05; // Least ratio of the viscosities.
      const Case defaults;
      // Flow of each law over the fall of its pressure along the tube, and its shear.
      const auto runLaw = [&](Rheology rheology) {
        SteadyLaw law;
        Real slope = 0;
        const RunResult result =
          runSteadyTube(folders, rheology, BloodOptions(), [&](const StepView& view) {
            slope = getPressureSlope(view, Length);
            law.shear = getTubeShear(view, view.shear.getWall(), Length);
            law.chord = getChordShare(view, Radius);
            // Controls: the shear of Carreau-Yasuda with the viscosity of the
            // Newtonian blood, and that of Owens' blood without its elastic stress.
            BloodShear::Law wrong = view.shear.getLaw();
            if (rheology == Rheology::CarreauYasuda)
              wrong.viscosity = [mu = defaults.viscosity](Real) { return mu; };
            law.other = getTubeShear(view, Length, wrong, false, false);
            const BloodMesh& mesh = view.blood.getMesh();
            const Vector3 origin = view.lumen.openingCentre[0];
            const Vector3 axis = (view.lumen.openingCentre[1] - origin).normalized();
            const Field viscosity = view.shear.getViscosity();
            int count[2] = {0, 0};
            Real sum[2] = {0, 0};
            for (int v = 0; v < mesh.getVertexCount(); ++v)
            {
              const Vector3 offset = mesh.points[v] - origin;
              const Real station = offset.dot(axis);
              const Real radius = (offset - station * axis).norm();
              if (station < Length / 3 || station > 2 * Length / 3)
                continue;
              // On the wall, or near the axis, or neither.
              const int place = radius > (1 - NearAxis / 2) * Radius
                ? 1
                : (radius < NearAxis * Radius ? 0 : -1);
              if (place < 0)
                continue;
              sum[place] += viscosity(v);
              ++count[place];
            }
            law.axisViscosity = sum[0] / count[0];
            law.wallViscosity = sum[1] / count[1];
          });
        law.conductance = result.history.back().outletFlow[0] / slope;
        law.rheology = result.rheology.back();
        std::printf(" %s: flow %.5g m^3/s, slope of the pressure %.5g Pa/m",
          getName(rheology), result.history.back().outletFlow[0], slope);
        if (rheology == Rheology::Viscoelastic)
        {
          std::printf(", largest trace %.4g, smallest eigenvalue %.4g",
            result.largestTrace, result.smallestEigenvalue);
        }
        std::printf("\n   shear of the wall along the axis %.5g Pa of %.5g Pa, %.4g of "
                    "it elastic; viscosity of the law %.5g to %.5g Pa s, %.5g near the "
                    "axis and %.5g near the wall, apparent %.5g\n",
          law.shear.axial, law.shear.balance, law.shear.elasticShare,
          law.rheology.smallestViscosity, law.rheology.largestViscosity,
          law.axisViscosity, law.wallViscosity, law.rheology.apparentViscosity);
        return law;
      };
      const SteadyLaw elastic = runLaw(Rheology::Viscoelastic);
      const SteadyLaw carreau = runLaw(Rheology::CarreauYasuda);
      const SteadyLaw newtonian = runLaw(Rheology::Newtonian);
      check(std::abs(elastic.conductance / carreau.conductance - 1) < Tolerance,
        "T10 steady flow of Owens' blood against Carreau-Yasuda",
        elastic.conductance / carreau.conductance - 1, 0.0);
      check(!(std::abs(elastic.conductance / newtonian.conductance - 1) < Tolerance),
        "T11 control: against the Newtonian blood it fails",
        elastic.conductance / newtonian.conductance - 1);

      // The shear of the wall of each law balances the fall of its pressure, with the
      // error of the gradient of the cells of the wall, which is that of the mesh.
      const Real ratio = newtonian.shear.getRatio();
      const Real chord = newtonian.chord;
      check(std::abs(carreau.shear.getRatio() - chord) < ForceTolerance &&
          std::abs(elastic.shear.getRatio() - chord) < ForceTolerance &&
          std::abs(ratio - chord) < ForceTolerance,
        "T24 force of the wall shear of Carreau-Yasuda over that of the pressure, "
        "against 1 - h / D",
        carreau.shear.getRatio(), chord);
      check(std::abs(carreau.shear.getRatio() / ratio - 1) < LawTolerance,
        "T25 the same over that of the Newtonian blood", carreau.shear.getRatio() / ratio,
        1.0);
      check(!(std::abs(carreau.other.getRatio() / ratio - 1) < LawTolerance),
        "T26 control: with the viscosity of the Newtonian blood it fails",
        carreau.other.getRatio() / ratio);
      check(std::abs(elastic.shear.getRatio() / ratio - 1) < ElasticLawTolerance,
        "T27 force of the wall shear of Owens' blood over that of the Newtonian",
        elastic.shear.getRatio() / ratio, 1.0);
      check(!(std::abs(elastic.other.getRatio() / ratio - 1) < ElasticLawTolerance),
        "T28 control: without its elastic stress it fails",
        elastic.other.getRatio() / ratio);
      // Carreau-Yasuda: between its plateaus, and thicker where the blood shears less.
      const CarreauYasudaLaw plateaus;
      const RheologyRecord& r = carreau.rheology;
      check(r.smallestViscosity > defaults.viscosity &&
          r.largestViscosity < plateaus.mu0 && r.viscosity > r.smallestViscosity &&
          r.viscosity < r.largestViscosity,
        "T29 viscosity of Carreau-Yasuda between its plateaus (Pa s)", r.viscosity);
      check(carreau.axisViscosity > AxisOverWall * carreau.wallViscosity &&
          carreau.wallViscosity > defaults.viscosity,
        "T30 its viscosity near the axis over that of the wall",
        carreau.axisViscosity / carreau.wallViscosity);
      check(!(newtonian.axisViscosity > AxisOverWall * newtonian.wallViscosity) &&
          std::abs(newtonian.axisViscosity / defaults.viscosity - 1) < Rounding &&
          std::abs(newtonian.wallViscosity / defaults.viscosity - 1) < Rounding,
        "T31 control: the Newtonian blood has one viscosity, and fails",
        newtonian.axisViscosity / newtonian.wallViscosity);
      check(std::abs(elastic.rheology.viscosity / r.viscosity - 1) < ViscosityTolerance,
        "T32 mean viscosity of Owens' blood over that of Carreau-Yasuda",
        elastic.rheology.viscosity / r.viscosity, 1.0);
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

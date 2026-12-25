/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_Explicit_PETSc_MPI.cpp
 * @brief Blood and wall of a coronary tree, solved one after the other, with distributed
 *        meshes. P2/P1 blood, P1 wall.
 *
 * `CoronaryArtery_FSI_Explicit_PETSc_Seq` is the complete program and the one to use.
 * This one has the same scheme with these differences:
 *
 * - The matrices and the fields are distributed, but the transfer between the meshes is
 *   not. The program stops with more than one process.
 * - The wall is neo-Hookean and has no contact with the heart.
 * - The flow has no stabilization of the convection and of the divergence.
 * - Some coupling iterations per step, with the relaxation of Aitken.
 * - The wall starts without load, unless a prestress is asked.
 *
 * Labels of the blood: 2 interface, 4 inlet, 7 to 10, 14 and 15 outlets. Labels of the
 * wall: 2 interface, 17 inlet, 18 to 22 and 31 outlets. The faces of the interface that
 * touch an end get the label 99 and do not move.
 */

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>

#include <boost/mpi.hpp>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/StartLoad.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Coronary/Windkessel.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;
using Copos::Run::readOption;
using namespace Rodin::Examples::Heart;

namespace
{
  using Vector = Math::SpatialVector<Real>;

  struct BoundaryFluid
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{7, 8, 9, 10, 14, 15}};
    static constexpr Attribute FSIRing = 99;
  };

  struct BoundarySolid
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 17;
    static constexpr std::array<Attribute, 6> Outlets{{18, 19, 20, 21, 22, 31}};
    static constexpr Attribute FSIRing = 99;
  };

  struct Config
  {
    std::string fluidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSIFluid.mesh";
    std::string solidMeshPath =
      "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    std::string resultsDir = ".";
    std::size_t outputEvery = 10; ///< Time steps between two outputs of the fields.
    Real meshScale = 1.0e-3;      ///< The meshes are in millimetres.

    Real dt = 1.0e-3; ///< Time step (s).
    std::size_t nsteps = 3 * static_cast<int>(0.85 / 1.0e-3);

    /// Part of the pressure drop between the inlet and an outlet that acts on the blood.
    Real pressureDropScale = 0.5;

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 1.0e-12;
    BloodRheology viscosity{.mu0 = 0.0186058,
      .muInf = 0.0042963,
      .lambda = 0.2435,
      .n = 0.2079,
      .yasuda = 1.5410,
      .gammaRegularization = 1.0e-3};

    /// Tubes after each outlet: proximal radius and length, distal radius and length (m).
    std::map<Attribute, Windkessel> outlets{
      {7, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {8, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {9, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {10, {.Rp = 4.e-4, .Lp = 0.01, .Rd = 2e-4, .Ld = 0.0025}},
      {14, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
      {15, {.Rp = 6.e-4, .Lp = 0.0125, .Rd = 3e-4, .Ld = 0.0025}},
    };

    Real inletImpedance = 1.e3; ///< Normal resistance of the inlet (Pa s/m).
    Real inletTangentialDamping = 1.e3; ///< Tangential resistance (Pa s/m).

    /// The wall starts without load, unless -coronary_prestress_steps is given.
    StartLoad start{.prestressSteps = 0};

    Real solidDensity = 1060.0;
    Real solidYoungModulus = 2.0e6;
    Real solidPoissonRatio = 0.4;

    /// Newmark: with gamma above 1/2 the scheme damps the fast vibrations of the wall.
    Real newmarkBeta = 0.3025;
    Real newmarkGamma = 0.6;

    std::size_t couplingIterations = 3; ///< Solves of the wall and the blood per step.
    Real couplingRelaxation = 0.5; ///< Part of the change in the first of them.
    Real couplingTolerance = 1.0e-6; ///< Relative change of the wall that ends them.

    /// Coefficient of the Robin condition (Pa s/m). If it is zero, the program takes
    /// robinGamma times the root of the density by the Young modulus of the wall.
    Real robinAlpha = 0.0;
    Real robinGamma = 1.0;
  };

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  void readOptions(Config& cfg)
  {
    readOption("-coronary_fluid_mesh", cfg.fluidMeshPath);
    readOption("-coronary_solid_mesh", cfg.solidMeshPath);
    readOption("-coronary_results_dir", cfg.resultsDir);
    readOption("-coronary_output_every", cfg.outputEvery, 1);
    cfg.start.readOptions();
    readOption("-coronary_dt", cfg.dt, 1.0e-9);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_coupling_iterations", cfg.couplingIterations, 1);
    readOption("-coronary_coupling_relaxation", cfg.couplingRelaxation);
    readOption("-coronary_coupling_tolerance", cfg.couplingTolerance);
    readOption("-coronary_robin_alpha", cfg.robinAlpha);
    readOption("-coronary_robin_gamma", cfg.robinGamma);
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    // A direct solver for every linear system that has no options of its own.
    Copos::Run::setDirectSolver();

    const boost::mpi::environment env(argc, argv);
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(env, world);

    Config cfg;
    readOptions(cfg);
    std::filesystem::create_directories(cfg.resultsDir);
    const std::string output = cfg.resultsDir + "/CoronaryArtery_FSI_Explicit";

    const Ventricle::Input modelInput = makeVentricleInput(
      Rodin::Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    // ---- Meshes ----
    DistributedMesh meshFluid =
      loadMesh(context, cfg.fluidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        tagRing(mesh, BoundaryFluid::FSI, BoundaryFluid::FSIRing, BoundaryFluid::Inlet,
          BoundaryFluid::Outlets);
      });
    DistributedMesh meshSolid =
      loadMesh(context, cfg.solidMeshPath, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        tagRing(mesh, BoundarySolid::FSI, BoundarySolid::FSIRing, BoundarySolid::Inlet,
          BoundarySolid::Outlets);
      });
    const std::size_t dim = meshFluid.getSpaceDimension();
    const FaceTwins twins =
      matchFaces(meshFluid, BoundaryFluid::FSI, meshSolid, BoundarySolid::FSI);

    const FlatSet<Attribute> outletFaces(
      BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
    FlatSet<Attribute> openFaces = outletFaces;
    openFaces.insert(BoundaryFluid::Inlet);
    FlatSet<Attribute> fixedFluidFaces = openFaces;
    fixedFluidFaces.insert(BoundaryFluid::FSIRing);
    FlatSet<Attribute> clampedFaces(
      BoundarySolid::Outlets.begin(), BoundarySolid::Outlets.end());
    clampedFaces.insert({BoundarySolid::Inlet, BoundarySolid::FSIRing});
    warnAboutEmptyConditions(meshFluid,
      {{"interface", {BoundaryFluid::FSI}}, {"inlet", {BoundaryFluid::Inlet}},
        {"outlets", outletFaces}});
    warnAboutEmptyConditions(meshSolid,
      {{"interface", {BoundarySolid::FSI}}, {"ends of the wall", clampedFaces}});

    // ---- Spaces and fields ----
    using VelocityFES = H1<2, Vector, DistributedMesh>;
    using PressureFES = H1<1, Real, DistributedMesh>;
    using DisplacementFES = H1<1, Vector, DistributedMesh>;
    VelocityFES uh(std::integral_constant<size_t, 2>{}, meshFluid, dim);
    PressureFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    DisplacementFES dfh(std::integral_constant<size_t, 1>{}, meshFluid, dim);
    DisplacementFES dh(std::integral_constant<size_t, 1>{}, meshSolid, dim);
    using VelocityField = PETSc::Variational::GridFunction<VelocityFES>;
    using PressureField = PETSc::Variational::GridFunction<PressureFES>;
    using DisplacementField = PETSc::Variational::GridFunction<DisplacementFES>;
    const VectorFunction zero(0.0, 0.0, 0.0);

    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);
    u.setName("u");
    p.setName("p");
    VelocityField uOld(uh); // velocity at the start of the step
    auto& uCur = u.getSolution();
    auto& pCur = p.getSolution();

    PETSc::Variational::TrialFunction d(dh);
    PETSc::Variational::TestFunction w(dh);
    DisplacementField dState(dh); // displacement that Newton solves for
    DisplacementField dOld(dh); // displacement at the start of the step
    DisplacementField dIter(dh); // displacement of the last coupling iteration, relaxed

    // Traction of the blood on the wall per current area, lambda = -sigma n. Only its
    // values on the interface are used.
    VelocityField interfaceTraction(uh);

    // Integral of a function over faces of the blood.
    PressureField one(ph);
    one = 1.0;
    PETSc::Variational::TestFunction constant(ph);
    LinearForm<PressureFES, ::Vec> functional(constant);
    const auto integrate = [&](const auto& f, const FlatSet<Attribute>& faces) -> Real {
      functional = BoundaryIntegral(f, constant).over(faces);
      functional.assemble();
      return functional(one);
    };

    // ---- Outlets ----
    std::map<Attribute, Windkessel> outlets = cfg.outlets;
    std::map<Attribute, Real> outletArea, outletFlow;
    for (const Attribute outlet : BoundaryFluid::Outlets)
    {
      outletArea[outlet] = integrate(one, {outlet});
      outletFlow[outlet] = 0.0;
    }

    // Data of the open faces, by label. The pressure of an outlet has the flow of the
    // last step. The resistance of its proximal tube, times the area, corrects it with
    // the new flow.
    std::map<Attribute, Real> facePressure, faceResistance;
    const auto byLabel = [](const std::map<Attribute, Real>& values) {
      return RealFunction(
        [&values](const Point& x) { return values.at(*x.getPolytope().getAttribute()); });
    };

    // ---- Wall ----
    const Real dt = cfg.dt;
    const Real lambda = cfg.solidYoungModulus * cfg.solidPoissonRatio /
      ((1.0 + cfg.solidPoissonRatio) * (1.0 - 2.0 * cfg.solidPoissonRatio));
    const Real mu = cfg.solidYoungModulus / (2.0 * (1.0 + cfg.solidPoissonRatio));
    const Solid::NeoHookean law(lambda, mu);
    Newmark newmark(dState, dt, cfg.newmarkBeta, cfg.newmarkGamma);

    // Coefficient of the Robin condition.
    const Real robinAlpha = (cfg.robinAlpha > 0.0)
      ? cfg.robinAlpha
      : cfg.robinGamma * std::sqrt(cfg.solidDensity * cfg.solidYoungModulus);
    Alert::Info() << "Coefficient of the Robin condition: " << robinAlpha << " Pa s/m"
                  << Alert::Raise;

    // ---- Mesh of the blood ----
    const auto wallDisplacement = VectorFunction(dim, [&](const Point& x) -> Vector {
      return dIter.getValue(movePointToTwin(x, meshSolid, twins.fluidToSolid));
    });
    MeshLift lift(
      meshFluid, dfh, wallDisplacement, BoundaryFluid::FSI, fixedFluidFaces, 0.0);
    const auto& meshVelocity = lift.getVelocity();

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);
    const auto backflow =
      0.5 * cfg.fluidDensity * Copos::Flow::entering(transport, normalFluid);
    const auto normalVelocity = Dot(u, normalFluid) * normalFluid;

    const auto viscosity = [&](Real squaredShear) {
      const Real smallest = cfg.viscosity.gammaRegularization;
      return cfg.viscosity(std::sqrt(smallest * smallest + squaredShear));
    };
    const GalerkinStep galerkinStep(uOld, meshVelocity, cfg.fluidDensity, dt, viscosity);

    // Robin condition of the blood, sigma n + alpha u = alpha w - lambda, with the
    // velocity w of the mesh and the last traction lambda. The other term cancels the
    // flux of the convection through the interface. The orders are exact on flat faces.
    auto robinReaction = BoundaryIntegral(
      (robinAlpha - 0.5 * cfg.fluidDensity * Dot(transport, normalFluid)) * Dot(u, v));
    auto robinLoad = BoundaryIntegral(robinAlpha * meshVelocity - interfaceTraction, v);
    robinReaction.over(BoundaryFluid::FSI).setOrder(6);
    robinLoad.over(BoundaryFluid::FSI).setOrder(4);
    // New traction. It is the reaction of the blood in the equations that it solves, so
    // the wall receives the force that the blood loses.
    const auto newTraction = interfaceTraction + robinAlpha * (uCur - meshVelocity);

    // Resistance of the outlets on the change of the flow.
    auto outletReaction = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(u, normalFluid) * normalFluid, v));
    auto outletLoad = BoundaryIntegral(
      byLabel(faceResistance) * Dot(Dot(uOld, normalFluid) * normalFluid, v));
    outletReaction.over(outletFaces).setOrder(4);
    outletLoad.over(outletFaces).setOrder(4);

    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(galerkinStep, u, v) -
      FlowLinearIntegrator(galerkinStep, v) - Integral(p, Div(v)) + Integral(Div(u), q) +
      cfg.pressurePenalty * Integral(p, q) +
      BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      outletReaction - outletLoad +
      cfg.inletImpedance *
        BoundaryIntegral(Dot(normalVelocity, v)).over(BoundaryFluid::Inlet) +
      cfg.inletTangentialDamping *
        BoundaryIntegral(Dot(u - normalVelocity, v)).over(BoundaryFluid::Inlet) +
      robinReaction - robinLoad + DirichletBC(u, zero).on(BoundaryFluid::FSIRing);
    Solver::KSP flowSolver(flow);

    // ---- Equations of the wall ----
    // Robin condition of the wall, per reference area: the blood pushes it with the last
    // traction and pulls it towards the last velocity of the blood. The velocity of the
    // wall is the one that moves the mesh, (d - d^n) / dt.
    const auto arealStretch =
      RealFunction([&](const Point& x) { return getArealStretch(x, dIter); });
    const auto robinForce = VectorFunction(dim, [&](const Point& x) -> Vector {
      const Point twin = movePointToTwin(x, meshFluid, twins.solidToFluid);
      const Vector velocity = (dState.getValue(x) - dOld.getValue(x)) / dt;
      return getArealStretch(x, dIter) *
        (robinAlpha * (velocity - uCur.getValue(twin)) -
          interfaceTraction.getValue(twin));
    });
    auto robinTangent = BoundaryIntegral(arealStretch * Dot(d, w));
    auto robinResidual = BoundaryIntegral(robinForce, w);
    robinTangent.over(BoundarySolid::FSI).setOrder(2);
    robinResidual.over(BoundarySolid::FSI).setOrder(3);

    Problem wall(d, w);
    wall = cfg.solidDensity / (cfg.newmarkBeta * dt * dt) * Integral(d, w) +
      Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.solidDensity * Integral(newmark.getAcceleration(), w) +
      Solid::InternalVirtualWorkResidual(law, w, dState) +
      robinAlpha / dt * robinTangent + robinResidual +
      DirichletBC(d, zero).on(clampedFaces);
    wall.assemble();
    Solver::KSP wallSolver(wall);
    Solver::SNES newton(wallSolver);
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    // The unknown is the change of the displacement in the step.
    newton.setStateUpdate([&](const PETSc::Math::Vector& state) {
      dState.setData(state, 0);
      dState += dOld;
      newmark.update(dState);
    });

    // ---- Output ----
    DisplacementField fluidTraction(dfh);
    IO::XDMF fluidFile(world, output + "fluid");
    fluidFile.setMesh(meshFluid);
    fluidFile.add("FluidVelocity", uCur);
    fluidFile.add("FluidPressure", pCur);
    fluidFile.add("ALEMeshVelocity", lift.getVelocity());
    fluidFile.add("FluidTraction", fluidTraction);
    fluidFile.add("ALEDisp", lift.getDisplacement());
    IO::XDMF solidFile(world, output + "solid");
    solidFile.setMesh(meshSolid);
    solidFile.add("Displacement", dState);
    solidFile.add("SolidVelocity", newmark.getVelocity());
    const auto writeFields = [&](Real t) {
      fluidTraction.project(Region::Faces, interfaceTraction, BoundaryFluid::FSI);
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    // The files keep the mesh of the first output, which is the reference one.
    writeFields(0.0);

    std::ofstream csv(output + ".csv");
    if (!csv)
      throw std::runtime_error("The file " + output + ".csv cannot be written.");
    csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
    for (const Attribute outlet : BoundaryFluid::Outlets)
      csv << ",q_out_" << outlet << ",p_out_" << outlet;
    csv << '\n';

    // ---- Start ----
    if (cfg.start.prestressSteps > 0)
    {
      const Real pressure = cfg.start.prestressFraction * model.getState().par;
      prestressWall(law, pressure, cfg.start,
        {.interface = BoundarySolid::FSI, .clamped = clampedFaces}, dState);
      Alert::Info() << "Wall in equilibrium under " << pressure << " Pa" << Alert::Raise;
      dOld = dState;
      dIter = dState;
      lift.start();
      Copos::Flow::setPressureTraction(
        interfaceTraction, pressure, normalFluid, RealFunction(1.0), BoundaryFluid::FSI);
    }

    // ---- Time steps ----
    // Part of the last change that an iteration keeps. Aitken corrects it from the second
    // one of each step. One iteration alone keeps the whole change.
    constexpr Real SmallestRelaxation = 0.05;
    Real relaxation = cfg.couplingIterations == 1
      ? 1.0
      : std::clamp(cfg.couplingRelaxation, SmallestRelaxation, 1.0);
    for (std::size_t step = 1; step <= cfg.nsteps; ++step)
    {
      if (!model.step(dt).converged)
      {
        throw std::runtime_error(
          "The ventricle did not converge in step " + std::to_string(step) + ".");
      }
      const auto& heart = model.getState();
      const Real load = cfg.start.getFactor(step);
      facePressure[BoundaryFluid::Inlet] = load * heart.par;
      for (const auto& [outlet, tubes] : outlets)
      {
        facePressure[outlet] =
          load * (heart.par - cfg.pressureDropScale * (heart.par - tubes.pout));
        faceResistance[outlet] = cfg.pressureDropScale *
          tubes.getResistance(cfg.viscosity, outletFlow[outlet]) * outletArea[outlet];
      }

      newmark.predict(dOld);
      dIter = newmark.getDisplacementPredictor();
      DisplacementField difference(dh), previous(dh);
      Real change = 0.0;
      std::size_t iteration = 0;
      while (iteration < cfg.couplingIterations)
      {
        ++iteration;
        newton.solve();
        if (!newton.converged())
        {
          throw std::runtime_error("Newton of the wall did not converge in step " +
            std::to_string(step) + ", iteration " + std::to_string(iteration) + ".");
        }
        difference = dState;
        difference -= dIter;
        const Real size = dState.norm();
        change = size > 0.0 ? difference.norm() / size : 0.0;
        if (iteration > 1)
        {
          // Relaxation that cancels the difference if it changes linearly (Aitken).
          auto jump = difference;
          jump -= previous;
          PetscScalar product = 0.0, square = 0.0;
          PetscErrorCode ierr = VecDot(previous.getData(), jump.getData(), &product);
          assert(ierr == PETSC_SUCCESS);
          ierr = VecDot(jump.getData(), jump.getData(), &square);
          assert(ierr == PETSC_SUCCESS);
          (void)ierr;
          if (square > 0.0)
          {
            relaxation =
              std::clamp(-relaxation * product / square, SmallestRelaxation, 1.0);
          }
        }
        previous = difference;
        difference *= relaxation;
        dIter += difference;
        if (iteration > 1 && change < cfg.couplingTolerance)
          break;

        lift.move(dt);
        flow.assemble().setFieldSplits();
        Copos::Run::solve(flowSolver);
        VelocityField traction(uh);
        traction.project(Region::Faces, newTraction, BoundaryFluid::FSI);
        interfaceTraction = traction;
      }

      const auto flux = Dot(uCur, normalFluid);
      const Real inflow = integrate(flux, {BoundaryFluid::Inlet});
      Real outflow = 0.0;
      for (auto& [outlet, tubes] : outlets)
      {
        outletFlow[outlet] = integrate(flux, {outlet});
        outflow += outletFlow[outlet];
        tubes.advance(
          cfg.viscosity, heart.pv, model.getHistory().nm1.pv, outletFlow[outlet], dt);
      }
      Alert::Info() << "Step " << step << " of " << cfg.nsteps << ": pressure from "
                    << pCur.min() << " to " << pCur.max() << " Pa, inflow plus outflow "
                    << inflow + outflow << " m^3/s, " << iteration
                    << " coupling iterations, last change " << change << Alert::Raise;

      // The mesh and the blood follow the relaxed displacement.
      dState = dIter;
      newmark.update(dState);
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0)
        writeFields(heart.t);

      csv << heart.t << ',' << heart.y << ',' << heart.v << ',' << heart.pv << ','
          << heart.par << ',' << heart.pd << ',' << inflow << ',' << outflow;
      for (const auto& [outlet, tubes] : outlets)
        csv << ',' << outletFlow[outlet] << ',' << tubes.pout;
      csv << std::endl;
    }
    return EXIT_SUCCESS;
  });
}

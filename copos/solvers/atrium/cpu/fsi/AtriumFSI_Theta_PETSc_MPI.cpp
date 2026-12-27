/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AtriumFSI_Theta_PETSc_MPI.cpp
 * @brief Left atrium with a thick elastic wall, coupled step by step with the blood.
 *
 * The blood has degree one for the velocity and for the pressure, and the wall degree one.
 * The mesh of the wall is not a file: it is the surface of the atrium extruded outwards.
 * Each step solves the wall once and the blood once, with the Robin-Robin coupling that has
 * an interface variable (He, Wick, Yue and Zheng, arXiv:2612.16745, 2026). With
 * `-atrium_coupling robin` it is that of Burman, Durst, Fernandez, Guzman and Ruz. See
 * Copos/Coupling/ExplicitCoupling.h.
 *
 * - Blood: OseenStep with orthogonal subscales on a moving mesh, and the Carreau-Yasuda
 *   viscosity. The pulmonary veins have the pressure 1200 + 200 sin(2 pi t / T) Pa with an
 *   impedance. The mitral valve is a resistance that changes with the sign of the pressure
 *   drop to the ventricle, a reduced model.
 * - Wall: neo-Hookean, almost incompressible, with a viscosity, and Newmark in time. The
 *   image shows the atrium already under pressure. So the wall starts with the stress that
 *   balances the mean pressure, which linear elasticity gives, and with no displacement.
 *   The openings are clamped and the outer face is free.
 *
 * The wall has no fibres. The programs of the device have a thinner model, a membrane with
 * one family of fibres, which moves the nodes of the blood itself.
 *
 * Labels: 4 wall, 1, 2, 3 and 5 pulmonary veins, 6 mitral valve. Each linear problem has a
 * prefix for its options: `atrium_fluid_`, `atrium_solid_`, `atrium_ale_`,
 * `atrium_image_` for the stress of the image, and `atrium_mass_` for the averages of the
 * shear stress.
 *
 *   mpirun -n 16 AtriumFSI_Theta_PETSc_MPI -atrium_mesh Coarse.mesh
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <boost/mpi.hpp>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/InterfaceScatter.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/Newmark.h"
#include "Copos/Coronary/NewmarkOptions.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/Options.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/PressureTraction.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/ReusedSolve.h"
#include "Copos/Solid/ExtrudedWall.h"
#include "Copos/Run/Progress.h"
#include "Copos/Solid/Prestressed.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::readOption;

namespace
{
  using Ventricle = Rodin::Heart::CCMLC2014T<>;
#include "../../ventricle.inc"

  /// @brief Labels of the faces of the two meshes.
  struct Boundary
  {
    static constexpr Attribute Wall = 4;
    static constexpr std::array<Attribute, 4> Veins{1, 2, 3, 5};
    static constexpr Attribute Mitral = 6;
    static constexpr Attribute Ring = 99; ///< Faces of the wall that touch an opening.
    static constexpr Attribute Outer = 101; ///< Outer face of the wall.
    static constexpr Attribute Rim = 102; ///< Wall around the openings.
  };

  /// @brief Parameters, in SI units.
  struct Config
  {
    std::string mesh = "../resources/examples/Heart/Atrium/Coarse.mesh";
    std::string resultsDir = "results";
    Real meshScale = 1.0e-3;
    std::size_t steps = 850;
    std::size_t outputEvery = 10;
    Real dt = 1.0e-3;
    Real period = 0.85;

    Real density = 1060.0;
    BloodRheology viscosity{
      .mu0 = 0.0720, .muInf = 0.0049, .lambda = 6.1529, .n = 0.2081, .yasuda = 1.4173};
    Real veinPressureMean = 1200.0;
    Real veinPressureAmplitude = 200.0;
    Real veinImpedance = 1.0e3; ///< Of both components of the velocity (Pa s/m).
    Real mitralResistanceOpen = 5.0e6; ///< Pa s/m^3.
    Real mitralResistanceClosed = 1.0e12;

    Real wallThickness = 1.0e-3;
    std::size_t wallLayers = 2;
    Real wallDensity = 1060.0;
    Real wallShearModulus = 6.0e3;
    Real wallPoissonRatio = 0.45;
    Real wallViscosity = 1.0e3; ///< Pa s.
    NewmarkParameters newmark;
    Real meshStiffening = 0.75; ///< Stiffening of small cells, see MeshLift.

    Copos::Coupling::Parameters coupling{.scheme = Copos::Coupling::Scheme::Theta};
  };

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  void readOptions(Config& cfg)
  {
    readOption("-atrium_mesh", cfg.mesh);
    readOption("-atrium_mesh_scale", cfg.meshScale, 1.0e-9);
    readOption("-atrium_results_dir", cfg.resultsDir);
    readOption("-atrium_steps", cfg.steps);
    readOption("-atrium_output_every", cfg.outputEvery, 1);
    readOption("-atrium_dt", cfg.dt, 1.0e-9);
    readOption("-atrium_vein_impedance", cfg.veinImpedance, 0.0);
    readOption("-atrium_mitral_resistance", cfg.mitralResistanceOpen, 0.0);
    readOption("-atrium_wall_thickness", cfg.wallThickness, 1.0e-9);
    readOption("-atrium_wall_layers", cfg.wallLayers, 1);
    readOption("-atrium_wall_shear_modulus", cfg.wallShearModulus, 1.0e-9);
    readOption("-atrium_wall_viscosity", cfg.wallViscosity, 0.0);
    Copos::Coupling::readOptions(cfg.coupling, "atrium_");
    readNewmarkOptions(
      cfg.newmark, "atrium_", getSmallestNewmarkGamma(cfg.coupling.scheme));
  }

  /// @brief Default options of the linear solvers.
  void setSolvers()
  {
    using Copos::Run::setDefaultOption;
    // Schur factorization of the blood, as in Atrium.cpp. The large terms of the closed
    // valve need ILU for the velocity.
    setDefaultOption("-atrium_fluid_ksp_type", "fgmres");
    setDefaultOption("-atrium_fluid_ksp_rtol", "1e-8");
    setDefaultOption("-atrium_fluid_pc_type", "fieldsplit");
    setDefaultOption("-atrium_fluid_pc_fieldsplit_type", "schur");
    setDefaultOption("-atrium_fluid_pc_fieldsplit_schur_fact_type", "full");
    setDefaultOption("-atrium_fluid_pc_fieldsplit_schur_precondition", "selfp");
    setDefaultOption("-atrium_fluid_fieldsplit_velocity_ksp_type", "preonly");
    setDefaultOption("-atrium_fluid_fieldsplit_velocity_pc_type", "bjacobi");
    setDefaultOption("-atrium_fluid_fieldsplit_velocity_sub_pc_type", "ilu");
    setDefaultOption("-atrium_fluid_fieldsplit_pressure_ksp_type", "preonly");
    setDefaultOption("-atrium_fluid_fieldsplit_pressure_pc_type", "gamg");
    setDefaultOption("-atrium_fluid_fieldsplit_pressure_pc_use_amat", "false");
    setDefaultOption("-atrium_ale_ksp_type", "cg");
    setDefaultOption("-atrium_ale_pc_type", "gamg");
    setDefaultOption("-atrium_ale_ksp_rtol", "1e-10");
    // The inertia of the wall dominates in a short step, so ILU is enough. The image has
    // none, and a thin wall bends too easily for an iterative method.
    setDefaultOption("-atrium_solid_ksp_type", "gmres");
    setDefaultOption("-atrium_solid_ksp_gmres_restart", "100");
    setDefaultOption("-atrium_solid_ksp_rtol", "1e-6");
    setDefaultOption("-atrium_solid_pc_type", "bjacobi");
    setDefaultOption("-atrium_solid_sub_pc_type", "ilu");
    Copos::Run::setDirectSolver("atrium_image_");
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    setSolvers();
    boost::mpi::environment env(argc, argv);
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI context(env, world);
    const bool isRoot = world.rank() == 0;

    Config cfg;
    readOptions(cfg);
    const Real dt = cfg.dt;
    const std::string output = cfg.resultsDir + "/AtriumFSI_Theta";
    if (isRoot)
      std::filesystem::create_directories(cfg.resultsDir);
    world.barrier();

    // ---- Meshes ----
    // Only the first process builds the wall, before the mesh of the blood is divided.
    const FlatSet<Attribute> veins(Boundary::Veins.begin(), Boundary::Veins.end());
    FlatSet<Attribute> openFaces = veins;
    openFaces.insert(Boundary::Mitral);
    LocalMesh wholeWall;
    DistributedMesh meshFluid =
      Copos::Run::loadMesh(context, cfg.mesh, cfg.meshScale, 3, [&](LocalMesh& mesh) {
        requireFaces(mesh, {Boundary::Wall, Boundary::Mitral});
        tagRing(mesh, Boundary::Wall, Boundary::Ring, Boundary::Mitral, Boundary::Veins);
        wholeWall = Copos::Solid::extrudeWall(mesh, {Boundary::Wall, Boundary::Ring},
          {.outer = Boundary::Outer, .rim = Boundary::Rim}, cfg.wallThickness,
          cfg.wallLayers);
        Alert::Info() << "The blood has " << mesh.getVertexCount() << " vertices and the "
                      << "wall " << wholeWall.getVertexCount() << Alert::Raise;
      });
    DistributedMesh meshSolid =
      Copos::Run::shareMesh(context, [&] { return std::move(wholeWall); });

    // Reference area of each face of the interface, and over its present area.
    std::vector<Real> referenceArea(
      meshFluid.getShard().getPolytopeCount(meshFluid.getDimension() - 1), 0.0);
    std::vector<Real> inverseStretches(referenceArea.size(), 1.0);
    for (auto it = meshFluid.getFace(); it; ++it)
      referenceArea[it->getIndex()] = it->getMeasure();
    const auto updateStretch = [&] {
      for (auto it = meshFluid.getFace(); it; ++it)
      {
        if (it->getAttribute() == Boundary::Wall)
        {
          inverseStretches[it->getIndex()] =
            referenceArea[it->getIndex()] / it->getMeasure();
        }
      }
    };
    const auto inverseStretch = RealFunction(
      [&](const Point& x) { return inverseStretches[x.getPolytope().getIndex()]; });

    // ---- Spaces and fields ----
    using VectorFES = H1<1, Math::SpatialVector<Real>, DistributedMesh>;
    using ScalarFES = H1<1, Real, DistributedMesh>;
    VectorFES uh(std::integral_constant<size_t, 1>{}, meshFluid, 3);
    ScalarFES ph(std::integral_constant<size_t, 1>{}, meshFluid);
    VectorFES dh(std::integral_constant<size_t, 1>{}, meshSolid, 3);
    ScalarFES sh(std::integral_constant<size_t, 1>{}, meshSolid);
    using VectorField = PETSc::Variational::GridFunction<VectorFES>;
    using ScalarField = PETSc::Variational::GridFunction<ScalarFES>;
    const VectorFunction zero(0.0, 0.0, 0.0);

    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);
    u.setName("velocity");
    p.setName("pressure");
    VectorField uOld(uh); // velocity at the start of the step
    auto& uCur = u.getSolution();
    auto& pCur = p.getSolution();

    PETSc::Variational::TrialFunction d(dh);
    PETSc::Variational::TestFunction w(dh);
    VectorField dState(dh); // displacement that Newton solves for
    VectorField dOld(dh); // displacement at the start of the step
    VectorField dIter(dh); // displacement of the last coupling iteration

    // On the vertices of the interface: the traction of the blood on the wall per
    // reference area, the displacement of the wall, and the datum of the wall.
    VectorField traction(uh), wallDisplacement(uh), robinDatum(uh), wallDatum(dh);
    const InterfaceScatter interface(dState, {Boundary::Wall, Boundary::Ring}, traction,
      {Boundary::Wall, Boundary::Ring});
    VectorField onInterface(uh); // one on the interface and zero elsewhere
    {
      VectorField one(dh);
      one = VectorFunction(1.0, 1.0, 1.0);
      interface.copyToFluid(one, onInterface);
    }

    // ---- Mesh of the blood ----
    FlatSet<Attribute> fixedFaces = openFaces;
    fixedFaces.insert(Boundary::Ring);
    MeshLift lift(meshFluid, uh, wallDisplacement, Boundary::Wall, fixedFaces,
      cfg.meshStiffening, "atrium_ale_");
    const auto& meshVelocity = lift.getVelocity();

    // ---- Coupling ----
    const Real lambda =
      2 * cfg.wallShearModulus * cfg.wallPoissonRatio / (1 - 2 * cfg.wallPoissonRatio);
    const Real youngModulus = 2 * cfg.wallShearModulus * (1 + cfg.wallPoissonRatio);
    const Copos::Coupling::ExplicitCoupling coupling(
      cfg.coupling, std::sqrt(cfg.wallDensity * youngModulus));
    const Real robinAlpha = coupling.getCoefficient();
    if (isRoot)
    {
      Alert::Info() << "Coupling " << Copos::Coupling::getName(cfg.coupling.scheme)
                    << " with coefficient " << robinAlpha << " Pa s/m" << Alert::Raise;
    }

    // ---- Blood ----
    const auto normalFluid = BoundaryNormal(meshFluid);
    // Velocity relative to the mesh, averaged over the step as in the cells.
    const auto transport = uOld - Copos::Flow::meshTransport(meshVelocity, dt);
    const auto backflow =
      0.5 * cfg.density * Copos::Flow::entering(transport, normalFluid);

    SplitSubscalesParameters flowParameters;
    flowParameters.density = cfg.density;
    flowParameters.timeStep = dt;
    flowParameters.pressureScale = 1.0; // P1/P1 is not stable without it
    flowParameters.viscosity = [&](Real squaredShear) {
      const Real smallest = cfg.viscosity.gammaRegularization;
      return cfg.viscosity(std::sqrt(smallest * smallest + squaredShear));
    };
    SplitSubscales<VectorField, ScalarField, VectorField> subscales(
      flowParameters, ph, uh);
    const OseenStep oseenStep(uOld, meshVelocity, subscales);

    // Robin condition of the blood, J sigma n + alpha u = alpha w - T, with the stretch J
    // of the interface, integrated over its present area. The other term cancels the flux
    // of the convection. One order on both sides makes them cancel when the velocities
    // agree.
    auto robinReaction = BoundaryIntegral(
      (robinAlpha * inverseStretch - 0.5 * cfg.density * Dot(transport, normalFluid)) *
      Dot(u, v));
    auto robinLoad =
      BoundaryIntegral(inverseStretch * (robinAlpha * meshVelocity - traction), v);
    robinReaction.over(Boundary::Wall).setOrder(3);
    robinLoad.over(Boundary::Wall).setOrder(3);

    // Pressure of each opening, and resistance of the valve times its area.
    std::map<Attribute, Real> facePressure;
    Real mitral = 0.0;
    const auto mitralImpedance = RealFunction([&](const Point&) { return mitral; });

    Problem flow(u, p, v, q);
    flow = FlowBilinearIntegrator(oseenStep, u, v) - FlowLinearIntegrator(oseenStep, v) -
      Integral(p, Div(v)) + Integral(Div(u), q) +
      BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
      BoundaryIntegral(byLabel(facePressure) * Dot(v, normalFluid)).over(openFaces) +
      cfg.veinImpedance * BoundaryIntegral(Dot(u, v)).over(veins) +
      BoundaryIntegral(mitralImpedance * Dot(u, normalFluid), Dot(v, normalFluid))
        .over(Boundary::Mitral) +
      robinReaction - robinLoad + DirichletBC(u, zero).on(Boundary::Ring);
    addPressureStabilization(flow, subscales, p, q);

    // ---- Wall ----
    // Stress of the image: that of linear elasticity under the mean pressure.
    const auto normalSolid = BoundaryNormal(meshSolid);
    PETSc::Variational::TrialFunction load(dh);
    {
      Problem image(load, w);
      image = LinearElasticityIntegral(load, w)(lambda, cfg.wallShearModulus) +
        cfg.veinPressureMean * BoundaryIntegral(normalSolid, w).over(Boundary::Wall) +
        DirichletBC(load, zero).on({Boundary::Ring, Boundary::Rim});
      image.assemble();
      Copos::Run::solve(image, "atrium_image_");
    }
    const Copos::Solid::Prestressed law(
      Rodin::Solid::NeoHookean(lambda, cfg.wallShearModulus),
      Copos::Solid::getLinearStress(load.getSolution(), lambda, cfg.wallShearModulus));
    Newmark newmark(dState, dt, cfg.newmark);
    const Real inertia = cfg.wallDensity / (cfg.newmark.beta * dt * dt);
    const Real velocityFactor = cfg.newmark.gamma / (cfg.newmark.beta * dt);
    Problem wall(d, w);
    wall = inertia * Integral(d, w) +
      Rodin::Solid::InternalVirtualWorkTangent(law, d, w, dState) +
      cfg.wallViscosity * velocityFactor * Integral(Jacobian(d), Jacobian(w)) +
      robinAlpha / dt * BoundaryIntegral(d, w).over(Boundary::Wall) +
      // Residual
      cfg.wallDensity * Integral(newmark.getAcceleration(), w) +
      Rodin::Solid::InternalVirtualWorkResidual(law, w, dState) +
      cfg.wallViscosity * Integral(Jacobian(newmark.getVelocity()), Jacobian(w)) +
      robinAlpha / dt * BoundaryIntegral(dState - dOld, w).over(Boundary::Wall) -
      BoundaryIntegral(wallDatum, w).over(Boundary::Wall) +
      DirichletBC(d, zero).on({Boundary::Ring, Boundary::Rim});
    wall.assemble();
    Solver::KSP wallSolver(wall);
    Solver::SNES newton(wallSolver);
    SNESSetOptionsPrefix(newton.getHandle(), "atrium_solid_");
    newton.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);
    Copos::Run::ReusedNewton wallNewton(newton, Copos::Run::ReusedNewton::Kept::Tangent);
    // The unknown is the change of the displacement in the step.
    newton.setStateUpdate([&](const PETSc::Math::Vector& state) {
      dState.setData(state, 0);
      dState += dOld;
      newmark.update(dState);
    });

    // ---- Pieces of a coupling iteration ----
    const auto solveWall = [&] {
      robinDatum = uCur;
      robinDatum *= robinAlpha;
      robinDatum *= onInterface;
      robinDatum += traction;
      interface.copyToSolid(robinDatum, wallDatum);
      if (!wallNewton.solve())
        throw std::runtime_error("Newton of the wall did not converge.");
      dIter -= dState;
      const Real size = dState.norm();
      const Real change = size > 0.0 ? dIter.norm() / size : 0.0;
      dIter = dState;
      return change;
    };
    const auto moveMesh = [&] {
      interface.copyToFluid(dState, wallDisplacement);
      lift.move(dt);
      updateStretch();
    };
    VectorField slip(uh);
    const auto updateTraction = [&] {
      slip = uCur;
      slip -= meshVelocity;
      slip *= onInterface;
      slip *= robinAlpha;
      traction += slip;
    };
    const auto solveBlood = [&] {
      subscales.setTransport(uOld, meshVelocity);
      flow.assemble().setFieldSplits();
      Copos::Run::solve(flow, "atrium_fluid_");
    };

    // ---- Start ----
    Copos::Flow::BoundaryFunctional boundary(ph);
    const Real mitralArea = boundary.measure(Boundary::Mitral);
    const Ventricle::Input input =
      ventricleInput(cfg.period, [&](Real) { return cfg.veinPressureMean; });
    Ventricle ventricle(input);
    startVentricle(ventricle, input);
    Copos::Flow::setPressureTraction(
      traction, cfg.veinPressureMean, normalFluid, RealFunction(1.0), Boundary::Wall);
    // Mean pressure of the blood on the valve, which opens it.
    Real mitralPressure = cfg.veinPressureMean;

    // ---- Output ----
    WallStress wallStress(uCur, pCur, cfg.viscosity, Boundary::Wall, "atrium_mass_");
    IO::XDMF fluidFile(world, output + "fluid");
    fluidFile.setMesh(meshFluid);
    fluidFile.add("FluidVelocity", uCur);
    fluidFile.add("FluidPressure", pCur);
    fluidFile.add("ALEDisp", lift.getDisplacement());
    fluidFile.add("shearStress", wallStress.getShear());
    IO::XDMF solidFile(world, output + "solid");
    solidFile.setMesh(meshSolid);
    solidFile.add("Displacement", dState);
    const auto writeFields = [&](Real t) {
      wallStress.update();
      fluidFile.write(t).flush();
      solidFile.write(t).flush();
    };
    writeFields(0.0);

    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    if (isRoot)
    {
      csv.open(output + ".csv");
      csv << "t,p_veins,p_ventricle,p_mitral,valve_open,q_veins,q_mitral,volume,q_slip,"
             "e_interface,wall_max,coupling_its,coupling_rel\n";
    }
    // Volume of the lumen, the flux of a third of the position.
    const auto position = VectorFunction(3, [](const Point& x) {
      return Math::SpatialVector<Real>(x.getPhysicalCoordinates());
    });
    FlatSet<Attribute> allFaces = fixedFaces;
    allFaces.insert(Boundary::Wall);
    ScalarField distance(sh); // of each vertex of the wall to its reference position

    // ---- Time steps ----
    for (std::size_t step = 1; step <= cfg.steps; ++step)
    {
      const Real t = step * dt;
      if (!ventricle.step(dt).converged)
        throw std::runtime_error("The ventricle did not converge.");
      const Real veinPressure = cfg.veinPressureMean +
        cfg.veinPressureAmplitude * std::sin(2 * std::numbers::pi * t / cfg.period);
      const Real ventriclePressure = ventricle.getState().pv;
      for (const Attribute vein : Boundary::Veins)
        facePressure[vein] = veinPressure;
      facePressure[Boundary::Mitral] = ventriclePressure;
      const bool isOpen = mitralPressure > ventriclePressure;
      mitral =
        (isOpen ? cfg.mitralResistanceOpen : cfg.mitralResistanceClosed) * mitralArea;

      newmark.predict(dOld);
      dIter = newmark.getDisplacementPredictor();
      const auto [iterations, change] =
        coupling.advance(solveWall, moveMesh, updateTraction, solveBlood);

      const auto flux = Dot(uCur, normalFluid);
      const Real veinFlow = boundary.integrate(flux, veins);
      const Real mitralFlow = boundary.integrate(flux, Boundary::Mitral);
      mitralPressure = boundary.integrate(pCur, Boundary::Mitral) / mitralArea;
      // Flow through the wall and its power. Both vanish when the velocities agree.
      const auto relative = uCur - meshVelocity;
      const Real slipFlow =
        boundary.integrate(Dot(relative, normalFluid), Boundary::Wall);
      const Real slipPower =
        boundary.integrate(inverseStretch * Dot(traction, relative), Boundary::Wall, 2);
      const Real volume = boundary.integrate(Dot(position, normalFluid), allFaces) / 3;
      distance = Sqrt(Dot(dState, dState));
      const Real largest = distance.max();

      if (isRoot)
      {
        Copos::Run::warnUnreadOptions();
        Alert::Info() << Copos::Run::progress(step, cfg.steps) << "Step " << step << " of "
                      << cfg.steps << ": veins "
                      << veinPressure << " Pa, ventricle " << ventriclePressure
                      << " Pa, valve " << (isOpen ? "open" : "closed") << ", flows "
                      << veinFlow << " and " << mitralFlow << " m^3/s, volume " << volume
                      << " m^3, largest displacement " << largest << " m, " << iterations
                      << " coupling iterations" << Alert::Raise;
        csv << t << ',' << veinPressure << ',' << ventriclePressure << ','
            << mitralPressure << ',' << isOpen << ',' << veinFlow << ',' << mitralFlow
            << ',' << volume << ',' << slipFlow << ',' << slipPower << ',' << largest
            << ',' << iterations << ',' << change << std::endl;
      }

      subscales.advance(uOld, uCur, pCur, meshVelocity);
      uOld = uCur;
      dOld = dState;
      lift.commit();
      if (step % cfg.outputEvery == 0 || step == cfg.steps)
        writeFields(t);
    }
    return EXIT_SUCCESS;
  });
}

/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArtery_FSI_PETSc_MPI.cpp
 * @brief Coronary tree with an elastic wall, coupled in one system, on several
 *        processes. The pressures come from a ventricle of ordinary differential
 *        equations.
 *
 * The mesh has the blood (cells 1) and the wall (cells 2), with common vertices. Its
 * faces are: 2 the wall that the blood touches, 4 the inlet, 7 to 10, 14 and 15 the
 * outlets, 17 the end of the wall at the inlet, which rests on springs. The other ends
 * of the wall are free. The faces of the wall that touch an inlet or an outlet of the
 * blood are clamped, so the edge has the velocity and the displacement of both.
 *
 * SNES solves for the corrections of the velocity (du), of the pressure (dp) and of
 * the displacement of the step (deta). Every equation is posed on the reference mesh,
 * which moves for the output only. The fluid is pulled back, see ReferenceALEFluid.h,
 * and its tangent has the derivatives of the shape and of the viscosity.
 *
 * Fluid and solid share the velocity and its test function, so both the kinematic
 * condition and the balance of tractions hold without interface terms:
 *   momentum of the fluid and of the solid, tested with v,
 *   (d^{n+1} - d^n) / dt = u^{n+1} in the solid, tested with z.
 * Time integration is backward Euler in both materials. The mesh velocity on the
 * interface is then the solid velocity, as the geometric conservation law needs.
 *
 * Options: -coronary_fsi_mesh, -coronary_dt (s), -coronary_nsteps,
 * -coronary_pressurization_steps, -coronary_solid_young_modulus (Pa).
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "PETSc/PDEs/ReferenceALEFluid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Math;
using namespace Rodin::Solver;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;
using Copos::Run::readOption;

namespace
{
  using MeshType = DistributedMesh;

  constexpr int RootRank = 0;

  double beginTimer(MPI_Comm comm, bool isRoot, const std::string& label)
  {
    MPI_Barrier(comm);
    if (isRoot)
      std::cout << "[timer] begin " << label << std::endl;
    return MPI_Wtime();
  }

  void endTimer(MPI_Comm comm, bool isRoot, const std::string& label, double start)
  {
    const double local = MPI_Wtime() - start;
    double global = 0.0;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, comm);

    if (isRoot)
    {
      std::cout << std::fixed << std::setprecision(6) << "[timer] end   " << label
                << " : " << global << " s max/rank" << std::endl;
    }
  }

  struct Volume
  {
    static constexpr Attribute Fluid = 1;
    static constexpr Attribute Solid = 2;
  };

  struct Boundary
  {
    static constexpr Attribute FSI = 2;
    static constexpr Attribute Inlet = 4;
    static constexpr std::array<Attribute, 6> Outlets{{10, 15, 9, 14, 8, 7}};
    static constexpr Attribute SolidInlet = 17;

    /// @brief Interface faces that touch a fluid cap, tagged at run time.
    static constexpr Attribute FSIRing = 1000;
  };

  struct RCR
  {
    Real Rp = 1.0e8;
    Real C = 1.0e-11;
    Real Rd = 1.0e9;
    Real pc = 10500.0;
    Real pout = 11000.0;
  };

  struct Config
  {
    std::string meshPath = "../resources/examples/Heart/CoronaryArtery/MergedFSI.mesh";
    std::string xdmfBasename = "CoronaryArtery_FSI";
    std::string csvPath = "CoronaryArtery_FSI.csv";
    Real meshScale = 1.0e-3;

    Real dt = 1.0e-3;
    size_t nsteps = 2550;

    Real fluidDensity = 1060.0;
    Real pressurePenalty = 1.0e-12;
    Real inletBackflowStabilization = 1.0;
    Real outletBackflowStabilization = 1.0;
    BloodRheology viscosity{.mu0 = 0.0186058,
      .muInf = 0.0042963,
      .lambda = 0.2435,
      .n = 0.2079,
      .yasuda = 1.5410,
      .gammaRegularization = 1.0e-3};

    Real solidDensity = 1060.0;

    /// @brief Same wall as CoronaryArtery_FSI_Explicit_PETSc_MPI.cpp.
    ///
    /// A neo-Hookean tube has a limit pressure close to mu h / R. The wall must
    /// be stiff enough to keep the arterial pressure below it.
    Real solidYoungModulus = 2.0e6;
    Real solidPoissonRatio = 0.4;

    /// @brief Steps that inflate the stress-free vessel to the initial pressures.
    size_t pressurizationSteps = 20;

    Real ringStiffness = 8.0e4;
    Real inactiveRegularization = 1.0e-10;
  };

  void updateRCR(const Ventricle& model, RCR& bc, Real Q, Real dt)
  {
    const Real cap = bc.C / dt;
    const auto& s = model.getState();

    // The far end has the pressure of the ventricle.
    bc.pc = (cap * bc.pc + Q + s.pv / bc.Rd) / (cap + 1.0 / bc.Rd);
    bc.pout = bc.pc + bc.Rp * Q;
  }

  /// @brief Returns the smallest cell size @f$|K|^{1/d}@f$ over all processes.
  Real getMinimumCellSize(const MeshType& mesh)
  {
    Real local = std::numeric_limits<Real>::max();
    for (auto it = mesh.getCell(); it; ++it)
      local = std::min(local, it->getMeasure());
    const Real measure = boost::mpi::all_reduce(
      mesh.getContext().getCommunicator(), local, boost::mpi::minimum<Real>());
    return std::pow(measure, Real(1) / mesh.getDimension());
  }

  /**
   * @brief Reads the options of the command line.
   * @param[in,out] cfg Parameters. They keep their value when the option is absent.
   */
  void readOptions(Config& cfg)
  {
    readOption("-coronary_fsi_mesh", cfg.meshPath);
    readOption("-coronary_solid_young_modulus", cfg.solidYoungModulus);
    readOption("-coronary_dt", cfg.dt);
    readOption("-coronary_nsteps", cfg.nsteps);
    readOption("-coronary_pressurization_steps", cfg.pressurizationSteps);
  }

}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    // The system is an indefinite saddle point problem.
    Copos::Run::setDirectSolver();

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);
    const auto& comm = context.getCommunicator();
    const bool isRoot = comm.rank() == RootRank;

    if (isRoot)
    {
      std::cout << "Starting CoronaryArtery_FSI_PETSc_MPI on " << comm.size()
                << " processes." << std::endl;
    }

    Config cfg;
    readOptions(cfg);

    const Ventricle::Input modelInput =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::Quemada);
    Ventricle model(modelInput);
    initializeVentricle(model, modelInput);

    const double makeMeshStart = beginTimer(PETSC_COMM_WORLD, isRoot, "makeMesh");
    MeshType mesh =
      loadMesh(context, cfg.meshPath, cfg.meshScale, 3, [](LocalMesh& local) {
      requireFaces(local, {Boundary::FSI, Boundary::Inlet, Boundary::SolidInlet});
      for (const Attribute outlet : Boundary::Outlets)
        requireFaces(local, {outlet});
      tagRing(
        local, Boundary::FSI, Boundary::FSIRing, Boundary::Inlet, Boundary::Outlets);
    });
    endTimer(PETSC_COMM_WORLD, isRoot, "makeMesh", makeMeshStart);

    const size_t dim = mesh.getSpaceDimension();

    const std::vector<Math::SpatialPoint> referenceVertices = getVertices(mesh);

    using VelocityFES = H1<2, Math::SpatialVector<Real>, MeshType>;
    using PressureFES = H1<1, Real, MeshType>;
    // The displacement uses the velocity space, so (d - d^n) / dt = u is exact.
    using DisplacementFES = VelocityFES;

    VelocityFES uh(std::integral_constant<size_t, 2>{}, mesh, dim);
    PressureFES ph(std::integral_constant<size_t, 1>{}, mesh);
    DisplacementFES dh(std::integral_constant<size_t, 2>{}, mesh, dim);

    if (isRoot)
    {
      std::cout << "[dofs] velocity uh = " << uh.getSize() << std::endl;
      std::cout << "[dofs] pressure ph = " << ph.getSize() << std::endl;
      std::cout << "[dofs] displacement dh = " << dh.getSize() << std::endl;
      std::cout << "[dofs] monolithic total = "
                << (uh.getSize() + ph.getSize() + dh.getSize()) << std::endl;
    }

    PETSc::Variational::TrialFunction du(uh);
    PETSc::Variational::TrialFunction dp(ph);
    PETSc::Variational::TrialFunction deta(dh);
    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);
    PETSc::Variational::TestFunction z(dh);

    du.setName("du");
    dp.setName("dp");
    deta.setName("deta");

    PETSc::Variational::GridFunction uState(uh);
    PETSc::Variational::GridFunction pState(ph);
    PETSc::Variational::GridFunction etaState(dh);
    PETSc::Variational::GridFunction dState(dh);
    PETSc::Variational::GridFunction uOld(uh);
    PETSc::Variational::GridFunction dOld(dh);

    PETSc::Variational::GridFunction meshVelocity(dh);
    PETSc::Variational::GridFunction undeformed(dh);
    PETSc::Variational::GridFunction one(ph);

    auto zero = VectorFunction(dim, [&](const Point&) {
      Math::SpatialVector<Real> value(dim);
      value.setZero();
      return value;
    });

    uState = zero;
    pState = 0.0;
    etaState = zero;
    dState = zero;
    uOld = zero;
    dOld = zero;
    meshVelocity = zero;
    undeformed = zero;
    one = 1.0;

    uState.setName("Velocity");
    pState.setName("FluidPressure");
    etaState.setName("DisplacementIncrement");
    dState.setName("Displacement");
    meshVelocity.setName("ALEMeshVelocity");

    size_t nv = mesh.getVertexCount();
    size_t nc = mesh.getCellCount();
    if (isRoot)
    {
      std::cout << "Mesh loaded with " << nv << " vertices and " << nc << " cells."
                << std::endl;
    }

    IO::XDMF xdmf(comm, cfg.xdmfBasename, RootRank);
    xdmf.setMesh(mesh);
    xdmf.add("Velocity", uState);
    xdmf.add("FluidPressure", pState);
    xdmf.add("Displacement", dState);
    xdmf.add("ALEMeshVelocity", meshVelocity);
    xdmf.write(0.0).flush();

    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    if (isRoot)
    {
      csv.open(cfg.csvPath);
      csv << "t,lv_y,lv_v,lv_pv,lv_par,lv_pd,q_in,q_out_total";
      for (const Attribute outlet : Boundary::Outlets)
        csv << ",q_out_" << outlet << ",p_out_" << outlet;
      csv << '\n';
    }

    std::map<Attribute, RCR> wk;
    for (const Attribute outlet : Boundary::Outlets)
      wk.emplace(outlet, RCR{});

    Real pinValue = model.getState().par;
    std::map<Attribute, Real> outletPressureValue;
    for (const Attribute outlet : Boundary::Outlets)
      outletPressureValue[outlet] = wk.at(outlet).pout;

    auto pin = RealFunction([&](const Point&) { return pinValue; });
    const auto pout = RealFunction([&](const Point& x) {
      return outletPressureValue.at(*x.getPolytope().getAttribute());
    });

    const Real solidLambda = cfg.solidYoungModulus * cfg.solidPoissonRatio /
      ((1.0 + cfg.solidPoissonRatio) * (1.0 - 2.0 * cfg.solidPoissonRatio));
    const Real solidMu = cfg.solidYoungModulus / (2.0 * (1.0 + cfg.solidPoissonRatio));
    Solid::NeoHookean law(solidLambda, solidMu);
    Solid::InternalVirtualWorkTangent solidTangent(law, deta, v, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, v, dState);

    const Real dt = cfg.dt;
    const Real solidInertia = cfg.solidDensity / dt;

    const auto normal = BoundaryNormal(mesh);

    // Carreau--Yasuda law of the regularized squared shear rate.
    const auto& cy = cfg.viscosity;
    const Examples::ALE::ViscosityLaw viscosity([cy](Real squaredShear) {
      const Real shear = squaredShear + cy.gammaRegularization * cy.gammaRegularization;
      const Real power = (cy.n - 1.0) / cy.yasuda;
      const Real drop = cy.mu0 - cy.muInf;
      const Real x = std::pow(cy.lambda * cy.lambda * shear, 0.5 * cy.yasuda);
      return Examples::ALE::ViscosityLaw::Value{
        cy.muInf + drop * std::pow(1.0 + x, power),
        0.5 * (cy.n - 1.0) * drop * std::pow(1.0 + x, power - 1.0) * x / shear};
    });

    const Examples::ALE::ReferenceFluidState fluid{std::cref(uState), std::cref(uOld),
      std::cref(pState), std::cref(dState), std::cref(dOld), cfg.fluidDensity, viscosity,
      dt};
    Examples::ALE::ReferenceFluidTangent fluidVU(
      fluid, Examples::ALE::Field::Velocity, du, v);
    Examples::ALE::ReferenceFluidTangent fluidVP(
      fluid, Examples::ALE::Field::Pressure, dp, v);
    Examples::ALE::ReferenceFluidTangent fluidVD(
      fluid, Examples::ALE::Field::Displacement, deta, v);
    Examples::ALE::ReferenceFluidTangent fluidQU(
      fluid, Examples::ALE::Field::Velocity, du, q);
    Examples::ALE::ReferenceFluidTangent fluidQD(
      fluid, Examples::ALE::Field::Displacement, deta, q);
    Examples::ALE::ReferenceFluidResidual fluidV(fluid, v);
    Examples::ALE::ReferenceFluidResidual fluidQ(fluid, q);

    // Damping of the entering fluid. The residual convects with the new velocity,
    // so the damping that cancels its boundary flux needs it too: with the one of
    // the last step an inflow that accelerates brings in energy. The caps are
    // fixed, so the mesh velocity vanishes there and the reference normal is the
    // current one. The tangent declares no degree: 3 K, as the residual.
    constexpr size_t fluxOrder = 6;
    const auto entering = Copos::Flow::entering(uState, normal);
    const auto enteringTangent = Copos::Flow::enteringTangent(uState, du, normal);
    const Real inletFactor = 0.5 * cfg.inletBackflowStabilization * cfg.fluidDensity;
    const Real outletFactor = 0.5 * cfg.outletBackflowStabilization * cfg.fluidDensity;
    const FlatSet<Attribute> outletSet(
      Boundary::Outlets.begin(), Boundary::Outlets.end());
    auto inletTangent = BoundaryIntegral(Dot(enteringTangent, v));
    auto outletTangent = BoundaryIntegral(Dot(enteringTangent, v));
    inletTangent.over(Boundary::Inlet).setOrder(fluxOrder);
    outletTangent.over(outletSet).setOrder(fluxOrder);

    // The kinematic rows carry the units of the momentum rows. On the interface
    // they compete with the harmonic extension, whose relative weight is the
    // kinematic error it introduces: well below the Newton tolerance and above
    // roundoff.
    constexpr Real extensionWeight = 1e-10;
    const Real kinematicScale = solidInertia;
    const Real extensionScale =
      extensionWeight * kinematicScale / dt * std::pow(getMinimumCellSize(mesh), 2);

    // Faces where the reference mesh does not move.
    FlatSet<Attribute> fixedFaces(outletSet);
    fixedFaces.insert(Boundary::Inlet);
    fixedFaces.insert(Boundary::FSIRing);

    Problem fsi(du, dp, deta, v, q, z);

    fsi =
      /* ALE Navier--Stokes on the reference fluid domain. */
      fluidVU.over(Volume::Fluid) + fluidVP.over(Volume::Fluid) +
      fluidVD.over(Volume::Fluid) + fluidQU.over(Volume::Fluid) +
      fluidQD.over(Volume::Fluid) + fluidV.over(Volume::Fluid) +
      fluidQ.over(Volume::Fluid) +
      cfg.pressurePenalty * Integral(dp, q).over(Volume::Fluid) +
      cfg.pressurePenalty * Integral(pState, q).over(Volume::Fluid) +
      BoundaryIntegral(pin * Dot(v, normal)).over(Boundary::Inlet) +
      BoundaryIntegral(pout * Dot(v, normal)).over(outletSet) +
      inletFactor * inletTangent + outletFactor * outletTangent +
      inletFactor * BoundaryIntegral(entering * Dot(uState, v)).over(Boundary::Inlet) +
      outletFactor * BoundaryIntegral(entering * Dot(uState, v)).over(outletSet)

      /* Solid momentum, tested with the same function as the fluid momentum. */
      + solidInertia * Integral(du, v).over(Volume::Solid) +
      solidTangent.over(Volume::Solid) +
      solidInertia * Integral(uState - uOld, v).over(Volume::Solid) +
      solidInternal.over(Volume::Solid)

      /* Springs on the end of the wall at the inlet. */
      + cfg.ringStiffness * BoundaryIntegral(deta, v).over(Boundary::SolidInlet) +
      cfg.ringStiffness * BoundaryIntegral(dState, v).over(Boundary::SolidInlet)

      /* Solid kinematics and harmonic extension of the displacement. */
      + (kinematicScale / dt) * Integral(deta, z).over(Volume::Solid) -
      kinematicScale * Integral(du, z).over(Volume::Solid) +
      (kinematicScale / dt) * Integral(etaState, z).over(Volume::Solid) -
      kinematicScale * Integral(uState, z).over(Volume::Solid) +
      extensionScale * Integral(Jacobian(deta), Jacobian(z)).over(Volume::Fluid) +
      extensionScale * Integral(Jacobian(etaState), Jacobian(z)).over(Volume::Fluid)

      /* Inactive pressure in the solid. */
      + cfg.inactiveRegularization * Integral(dp, q).over(Volume::Solid) +
      cfg.inactiveRegularization * Integral(pState, q).over(Volume::Solid)

      /* Essential conditions of the corrections. */
      + DirichletBC(du, -uState).on(Boundary::FSIRing) +
      DirichletBC(deta, -etaState).on(fixedFaces);

    double start = beginTimer(PETSC_COMM_WORLD, isRoot, "first assembly");
    fsi.assemble().setFieldSplits();
    endTimer(PETSC_COMM_WORLD, isRoot, "first assembly", start);

    // SNES starts each step from the solution of the last one.
    Solver::KSP ksp(fsi);
    Solver::SNES snes(ksp);
    snes.setTolerances(1.0e-10, 1.0e-8, 1.0e-10, 50, 10000);

    // The solver works on the reference mesh; only the output sees it deformed.
    const auto writeDeformed = [&](Real time) {
      meshVelocity = (1.0 / dt) * etaState;
      displaceVertices(mesh, referenceVertices, dState);
      xdmf.write(time).flush();
      displaceVertices(mesh, referenceVertices, undeformed);
    };

    snes.setStateUpdate([&](const PETSc::Math::Vector& state) {
      uState.setData(state, fsi.getFieldOffset(0, uState.getData()));
      pState.setData(state, fsi.getFieldOffset(1, pState.getData()));
      etaState.setData(state, fsi.getFieldOffset(2, etaState.getData()));

      dState = dOld + etaState;
    });

    using FluxLinearForm = LinearForm<PressureFES, ::Vec>;
    PETSc::Variational::TestFunction qFlux(ph);
    FluxLinearForm flux(qFlux);
    // Flow that leaves the blood through the faces of one label.
    const auto getOutflow = [&](Attribute faces) -> Real {
      flux = BoundaryIntegral(Dot(uState, normal), qFlux).over(faces);
      flux.assemble();
      return flux(one);
    };

    const auto commitStep = [&]() {
      uOld.setData(uState.getData());
      dOld.setData(dState.getData());
    };

    // The mesh is stress free, but the cycle starts at arterial pressure. A load
    // of that size in one step is an impact, so the vessel is inflated first.
    // Backward Euler damps the inflation and leaves the static equilibrium.
    for (size_t step = 1; step <= cfg.pressurizationSteps; ++step)
    {
      const Real fraction =
        static_cast<Real>(step) / static_cast<Real>(cfg.pressurizationSteps);
      pinValue = fraction * model.getState().par;
      for (const auto& [tag, bc] : wk)
        outletPressureValue[tag] = fraction * bc.pout;
      snes.solve();
      if (!snes.converged())
        throw std::runtime_error("The pressurization of the vessel did not converge.");
      commitStep();
    }

    for (size_t step = 1; step <= cfg.nsteps; ++step)
    {
      advance(model, dt);

      const auto& s = model.getState();
      pinValue = s.par;

      for (const auto& [tag, bc] : wk)
        outletPressureValue[tag] = bc.pout;

      if (isRoot)
      {
        Alert::Info() << "Coronary monolithic ALE FSI step " << step << " / "
                      << cfg.nsteps << Alert::Raise;
      }

      start = beginTimer(PETSC_COMM_WORLD, isRoot, "solve");
      snes.solve();
      endTimer(PETSC_COMM_WORLD, isRoot, "solve", start);
      if (!snes.converged())
        throw std::runtime_error("The blood and the wall did not converge in step " +
          std::to_string(step) + ".");

      const Real qIn = getOutflow(Boundary::Inlet);
      std::map<Attribute, Real> qOut;
      Real qOutSum = 0.0;
      for (const Attribute outlet : Boundary::Outlets)
      {
        qOut[outlet] = getOutflow(outlet);
        qOutSum += qOut[outlet];
        updateRCR(model, wk[outlet], qOut[outlet], dt);
      }

      commitStep();

      start = beginTimer(PETSC_COMM_WORLD, isRoot, "output");
      writeDeformed(s.t);
      endTimer(PETSC_COMM_WORLD, isRoot, "output", start);

      if (isRoot)
      {
        csv << s.t << ',' << s.y << ',' << s.v << ',' << s.pv << ',' << s.par << ','
            << s.pd << ',' << qIn << ',' << qOutSum;
        for (const Attribute outlet : Boundary::Outlets)
          csv << ',' << qOut[outlet] << ',' << wk[outlet].pout;
        csv << '\n';
        csv.flush();
      }
    }

    xdmf.close();
    return EXIT_SUCCESS;
  });
}

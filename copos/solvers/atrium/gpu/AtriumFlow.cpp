/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file AtriumFlow.cpp
 * @brief Pressure-driven Newtonian flow in the left atrium on a fixed domain,
 *        assembled and solved on the device.
 *
 * The labels of the openings and the parameters of the lumped ventricle are
 * those of copos/solvers/atrium/cpu/Atrium.cpp. The coupling is another one:
 * the valve law is that of the ventricle, which reads the pressure of the
 * mitral plane. README.md of this folder gives the scheme.
 *
 * Each step solves, for P1/P1 velocity and pressure and w = u^n,
 *
 *   rho/dt (u, v) + rho/2 [((grad u) w, v) - (u, (grad v) w)] + mu (grad u, grad v)
 *   - (p, div v) + (div u, q)
 *   + rho (tau (grad u) w, (grad v) w) + (tau/rho) (grad p, grad q)
 *   + <p_pv n, v>_veins + <p_out n, v>_mitral
 *   + Z_pv <u, v>_veins + Z_m <u.n, v.n>_mitral  =  rho/dt (w, v),
 *
 * with u = 0 on the wall. The convection is skew-symmetric, so it neither
 * produces nor removes kinetic energy whatever the direction of the flow
 * through an opening; this replaces the backflow term of the CPU driver. tau is
 * the cellwise parameter [(2/dt)^2 + (2|w|/h)^2 + (4 nu/h^2)^2]^(-1/2),
 * evaluated on the device from w and the cell volume. The streamline term is
 * not the residual-based stabilisation of the CPU drivers: it has no
 * orthogonal projection and no dynamic subscale.
 *
 * Openings, with the labels of the Atrium meshes: veins 1, 2, 3,
 * 5 with p_pv = mean + amplitude sin(2 pi t/T) and impedance Z_pv; mitral
 * plane 6 with the lumped ventricle Rodin::Heart::CCMLC2014, p_out = p_v and
 * Z_m = |Gamma|/K, K the conductance of its valve law; the ventricle reads
 * p_v + Q/K as its atrial pressure, Q the flow rate of the plane, so the valve
 * is open while the flow leaves the atrium; wall 4. The ventricle runs on the
 * host: it is a system of nine scalar equations.
 *
 * The mesh is a tetrahedral MEDIT mesh of the fluid in millimetres
 * (resources/examples/Heart/Atrium/Coarse.mesh), scaled to metres.
 *
 * Usage:
 *   KokkosAtriumFlow mesh.mesh [key=value ...]
 * Keys: cycles (2), steps (850, per cycle), period (0.85), rho (1060),
 * mu (0.0049), p_in (1200), p_in_amplitude (200), ramp (0.25, cycles),
 * z_in (1000), lv (1), p_out (0), output (AtriumFlow), output_every (17),
 * scale (1e-3). Those of the iterative solvers: tolerance (1e-8),
 * max_iterations (5000) and, for the native GMRES, restart (200). With PETSc,
 * solver (jacobi; schur, whose tolerance is 1e-10) and check_assembly (0: the
 * step whose fused system is compared with the generic one). An unknown key
 * stops the program.
 * Output: <output>.xdmf (velocity, pressure) and <output>.csv, one row per step.
 *
 * Linear solver. KokkosAtriumFlowPETSc (this file with RODIN_ATRIUM_PETSC) is
 * the flow of KokkosAtriumRheologyPETSc with fluid=N, order=1, stab=split and
 * the term of the time step in tau, and shares its pieces: one kernel per cell
 * assembles the step in the PETSc matrix (rheology/fused.inc), and BiCGStab(4)
 * with Jacobi or the Schur factorisation of solver=schur solves it
 * (rheology/solver.inc). Every PETSc option of the command line still counts.
 * Each solve starts from the previous step. KokkosAtriumFlow uses the native
 * Kokkos assembly: cuDSS (RODIN_USE_CUDSS) or RocSolverRF when available,
 * GMRES with Jacobi otherwise.
 */
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Kokkos.h>
#include <Rodin/Kokkos/Solver.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>
#ifdef RODIN_ATRIUM_PETSC
#include <Rodin/PETSc.h>
#include <Rodin/Kokkos/PETSc.h>

#include <petscmat_kokkos.hpp>

#include "Copos/Run/Program.h"
#include "Copos/Run/SchurSolver.h"
#elif defined(RODIN_USE_CUDSS) || defined(RODIN_USE_ROCSOLVER)
#define DEVICE_SOLVER
#endif

#include "Copos/Run/Progress.h"
#include "Copos/Run/Settings.h"

#if defined(KOKKOS_ENABLE_CUDA)
using Backend = Rodin::Context::CUDA;
#elif defined(KOKKOS_ENABLE_HIP)
using Backend = Rodin::Context::HIP;
#elif defined(KOKKOS_ENABLE_SYCL)
using Backend = Rodin::Context::SYCL;
#else
using Backend = ::Kokkos::DefaultHostExecutionSpace;
#endif

// A global using directive on Rodin would make Kokkos ambiguous in the Kokkos headers.
using DeviceContext = Rodin::Context::Kokkos<Rodin::Context::Local, Backend>;
using Ventricle = Rodin::Heart::CCMLC2014T<>;

namespace
{
  using Real = Rodin::Real;
  using Exec = ::Kokkos::DefaultExecutionSpace;
  using Memory = Exec::memory_space;
  using RealView = ::Kokkos::View<Real*, Memory>;
  using IntView = ::Kokkos::View<int*, Memory>;

#include "rheology/base.inc"
#ifdef RODIN_ATRIUM_PETSC
#include "rheology/fused.inc"
#include "fsi/wallblock.inc"
}

#include "rheology/solver.inc"

namespace
{
#endif

  /// @brief Run parameters, set by key=value arguments.
  struct Parameters
  {
    Real scale = 1e-3;
    Real period = 0.85;
    size_t cycles = 2;
    size_t steps = 850;
    Real rho = 1060;
    Real mu = 0.0049;
    Real inletPressureMean = 1200;
    Real inletPressureAmplitude = 200;
    Real rampCycles = 0.25;
    Real inletImpedance = 1000;
    bool ventricle = true;
    Real outletPressure = 0;
    std::string output = "AtriumFlow";
    size_t outputEvery = 17;
    Real tolerance = 1e-8;
    size_t restart = 200;
    size_t maxIterations = 5000;
    std::string solver = "jacobi"; ///< jacobi or schur.
    size_t checkAssembly = 0; ///< Step whose fused system is compared, 0: none.
  };

  /**
   * @brief Reads the parameters.
   * @param argc Number of arguments of `main`.
   * @param argv Arguments of `main`, the mesh first.
   * @return Parameters of the run.
   */
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    const Copos::Run::Settings settings(argc - 1, argv + 1);
    P.scale = settings.get("scale", P.scale);
    P.period = settings.get("period", P.period);
    P.cycles = settings.get("cycles", P.cycles);
    P.steps = settings.get("steps", P.steps);
    P.rho = settings.get("rho", P.rho);
    P.mu = settings.get("mu", P.mu);
    P.inletPressureMean = settings.get("p_in", P.inletPressureMean);
    P.inletPressureAmplitude = settings.get("p_in_amplitude", P.inletPressureAmplitude);
    P.rampCycles = settings.get("ramp", P.rampCycles);
    P.inletImpedance = settings.get("z_in", P.inletImpedance);
    P.ventricle = settings.get("lv", P.ventricle);
    P.outletPressure = settings.get("p_out", P.outletPressure);
    P.output = settings.get("output", P.output);
    P.outputEvery = settings.get("output_every", P.outputEvery);
#ifndef DEVICE_SOLVER
#ifdef RODIN_ATRIUM_PETSC
    P.solver = settings.get("solver", P.solver);
    if (P.solver != "jacobi" && P.solver != "schur")
      throw std::invalid_argument("solver is jacobi or schur.");
    if (P.solver == "schur")
      P.tolerance = schurTolerance;
    P.checkAssembly = settings.get("check_assembly", P.checkAssembly);
#else
    P.restart = settings.get("restart", P.restart);
#endif
    P.tolerance = settings.get("tolerance", P.tolerance);
    P.maxIterations = settings.get("max_iterations", P.maxIterations);
#endif
    settings.requireAllRead();
    if (P.steps == 0 || P.outputEvery == 0)
      throw std::invalid_argument("steps and output_every must be positive.");
    return P;
  }

  /**
   * @brief Parameter of the stabilisation in a cell, divided by a density.
   * @tparam Velocity View of the convecting velocity.
   */
  template <class Velocity>
  struct StabilisationTime
  {
    Velocity velocity;
    Real dt;
    Real nu;      ///< Kinematic viscosity.
    Real density;

    /**
     * @brief Evaluates 1 / (density sqrt((2/dt)^2 + (2|w|/h)^2 + (4 nu/h^2)^2)).
     * @param point Point of a tetrahedron, of volume |det J|/6 = h^3.
     * @return The parameter at the point.
     */
    KOKKOS_INLINE_FUNCTION Real operator()(
      const ::Rodin::Kokkos::View<::Rodin::Geometry::Point>& point) const
    {
      const auto w = velocity.getValue(point);
      Real speed2 = 0;
      for (Rodin::Index i = 0; i < 3; ++i)
        speed2 += w(i) * w(i);
      const Real h = ::Kokkos::cbrt(point.getDistortion() / 6);
      const Real a = 2 / dt;
      const Real b2 = 4 * speed2 / (h * h);
      const Real c = 4 * nu / (h * h);
      return 1 / (density * ::Kokkos::sqrt(a * a + b2 + c * c));
    }
  };

  /**
   * @brief Solves the flow of all the cycles.
   * @param meshPath Path of the mesh of the fluid.
   * @param P Parameters of the run.
   */
  void run(const std::string& meshPath, const Parameters& P)
  {
    using namespace Rodin;
    using namespace Rodin::Geometry;
    using namespace Rodin::Variational;

    Mesh host;
    host.load(meshPath, IO::FileFormat::MEDIT);
    if (host.getDimension() != 3 || host.getCellCount() == 0 ||
      host.getPolytopeCount(Polytope::Type::Tetrahedron) != host.getCellCount())
    {
      throw std::runtime_error(meshPath +
        " is not a tetrahedral mesh of the fluid (a Git LFS pointer, "
        "or a combined fluid-solid mesh?).");
    }
    host.scale(P.scale);
    // Vertices and cells near in space, near in memory.
    host = host.renumber(Ordering::Morton{});
    computeIncidences(host);
    const Mesh<DeviceContext> mesh(DeviceContext{}, host);

    H1 vh(std::integral_constant<size_t, 1>{}, mesh, 3);
    H1 qh(std::integral_constant<size_t, 1>{}, mesh);
#ifdef RODIN_ATRIUM_PETSC
    PETSc::Variational::TrialFunction u(vh);
    PETSc::Variational::TrialFunction p(qh);
    PETSc::Variational::TestFunction v(vh);
    PETSc::Variational::TestFunction q(qh);
    u.setName("u");
    p.setName("p");
    // Device test functions of the diagnostic forms, kept on the host.
    TestFunction vk(vh);
    TestFunction qk(qh);
#else
    TrialFunction u(vh);
    TrialFunction p(qh);
    TestFunction v(vh);
    TestFunction q(qh);
    auto& vk = v;
    auto& qk = q;
#endif
    GridFunction velocity(vh);
    GridFunction pressure(qh);
    velocity = Zero(3);
    pressure = 0.0;
    std::cout << "[mesh] " << meshPath << "  cells=" << host.getCellCount()
              << " vertices=" << host.getVertexCount()
              << " unknowns=" << (vh.getSize() + qh.getSize()) << std::endl;

    P1Mesh vertices;
    if (!setupMesh(vertices, host, qh, vh))
      throw std::runtime_error("The P1 spaces are not numbered by vertex.");

    // Areas of the openings, and the functionals that give the flow rates and
    // the mean pressure of the mitral plane: int_G phi n and int_G psi, assembled
    // once.
    const BoundaryNormal normal(mesh);
    LinearForm veinFlux(vk);
    LinearForm mitralFlux(vk);
    LinearForm veinMean(qk);
    LinearForm mitralMean(qk);
    veinFlux = BoundaryIntegral(normal, vk).over(veins[0], veins[1], veins[2], veins[3]);
    mitralFlux = BoundaryIntegral(normal, vk).over(mitral);
    veinMean =
      BoundaryIntegral(RealFunction(1), qk).over(veins[0], veins[1], veins[2], veins[3]);
    mitralMean = BoundaryIntegral(RealFunction(1), qk).over(mitral);
    veinFlux.assemble();
    mitralFlux.assemble();
    veinMean.assemble();
    mitralMean.assemble();
    const Real veinArea = veinMean.getVector().download().sum();
    const Real mitralArea = mitralMean.getVector().download().sum();
    const Real volume = host.getVolume();
    const Real h = std::cbrt(volume / static_cast<Real>(host.getCellCount()));
    std::cout << "[boundary] venous area = " << veinArea
              << " m^2  mitral area = " << mitralArea << " m^2  volume = " << 1e6 * volume
              << " mL  mean cell size = " << 1e3 * h << " mm" << std::endl;
    if (!(veinArea > 0) || !(mitralArea > 0))
    {
      throw std::runtime_error(
        "No venous or mitral faces: labels 1, 2, 3, 5 and 6 are expected.");
    }

    // Lumped ventricle, on the host. It reads the mean pressure of the mitral
    // plane at the last step as its atrial pressure.
    Real atrialPressure = P.rampCycles > 0 ? Real(0) : P.inletPressureMean;
    const Ventricle::Input input = ventricleInput(P.period, &atrialPressure);
    Ventricle ventricle(input);
    startVentricle(ventricle, input);

    IO::XDMF xdmf(P.output);
    xdmf.grid().setMesh(mesh).add("velocity", velocity).add("pressure", pressure);
    xdmf.write(0).flush();
    std::ofstream csv(P.output + ".csv");
    csv << "t,cycle,pVenous,pOut,valveOpen,qIn,qOut,pInletMean,pOutletMean,"
           "maxSpeedComponent,kineticEnergy,timeDissipation,"
           "assembly,solve,iterations\n";

    // The problem and the solver outlive the time loop: the sparsity pattern is
    // the same at every step, so a direct device solver keeps its analysis.
#if defined(RODIN_ATRIUM_PETSC)
    Problem flow(u, p, v, q);
    if (P.solver == "schur")
      setSchurOptions();
    PETSc::Solver::KSP solver(flow);
    configureSolver(solver, P.tolerance, P.maxIterations);
    KeptPreconditioner kept(P.solver == "schur" ? KeptPreconditioner::schurLag : 1);
    // The fused assembly takes the viscosity and the increment by vertex.
    std::optional<FusedFlow> fused = makeFusedFlow(vertices, host, qh, 2);
    const RealView constantViscosity("AtriumFlow::viscosity", vertices.nodes);
    const RealView noIncrement("AtriumFlow::increment", vertices.nodes);
    ::Kokkos::deep_copy(constantViscosity, P.mu);
    size_t fallbacks = 0;
    bool fieldSplits = false;
#elif defined(DEVICE_SOLVER)
    using System = Math::LinearSystem<Rodin::Kokkos::Math::SparseMatrix<Real, Backend>,
      Rodin::Kokkos::Math::Vector<Real, Backend>>;
    Problem<System, decltype(u), decltype(p), decltype(v), decltype(q)> flow(u, p, v, q);
#ifdef RODIN_USE_CUDSS
    Solver::CuDSS solver(flow);
#else
    Solver::RocSolverRF solver(flow);
#endif
#else
    Problem flow(u, p, v, q);
    Solver::GMRES solver(flow);
    solver.setTolerance(P.tolerance)
      .setMaxIterations(P.maxIterations)
      .setRestart(P.restart);
#endif

    const Real dt = P.period / static_cast<Real>(P.steps);
    const Real rho = P.rho;
    const Real mu = P.mu;
    const Real nu = mu / rho;
    const RealView next("AtriumFlow::next", 3 * static_cast<size_t>(vertices.nodes));
    const Real pi = Math::Constants::pi();
    const size_t total = P.cycles * P.steps;
    std::chrono::duration<double> assembly{0}, solve{0};
    for (size_t step = 1; step <= total; ++step)
    {
      const Real time = step * dt;
      const Real rampTime = P.rampCycles * P.period;
      const Real ramp = rampTime > 0 && time < rampTime
        ? 0.5 * (1 - std::cos(pi * time / rampTime))
        : Real(1);
      const Real pIn = ramp *
        (P.inletPressureMean +
          P.inletPressureAmplitude * std::sin(2 * pi * time / P.period));

      // Mitral plane: ventricular pressure and valve law, or a prescribed pressure.
      Real pOut = ramp * P.outletPressure;
      Real mitralImpedance = 0;
      bool valveOpen = true;
      if (P.ventricle)
      {
        if (!ventricle.step(dt).converged)
        {
          throw std::runtime_error(
            "The lumped ventricle did not converge at t = " + std::to_string(time) + ".");
        }
        pOut = ventricle.getState().pv;
        valveOpen = atrialPressure > pOut;
        mitralImpedance = mitralArea / (valveOpen ? input.Kat : input.Kp);
      }

      using Velocity =
        ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(velocity)>>;
      const Velocity w(velocity);
      const RealFunction tau(StabilisationTime<Velocity>{w, dt, nu, 1});
      const RealFunction pressureTau(StabilisationTime<Velocity>{w, dt, nu, rho});

      const auto setProblem = [&] {
        flow = (rho / dt) * Integral(u, v) +
          (0.5 * rho) * Integral(Dot(Mult(Jacobian(u), velocity), v)) -
          (0.5 * rho) * Integral(Dot(u, Mult(Jacobian(v), velocity))) +
          mu * Integral(Jacobian(u), Jacobian(v)) - Integral(p, Div(v)) +
          Integral(Div(u), q) +
          rho *
            Integral(
              Dot(Mult(tau, Mult(Jacobian(u), velocity)), Mult(Jacobian(v), velocity))) +
          Integral(Dot(Mult(pressureTau, Grad(p)), Grad(q))) +
          pIn * BoundaryIntegral(normal, v).over(veins[0], veins[1], veins[2], veins[3]) +
          pOut * BoundaryIntegral(normal, v).over(mitral) +
          P.inletImpedance *
            BoundaryIntegral(u, v).over(veins[0], veins[1], veins[2], veins[3]) +
          mitralImpedance *
            BoundaryIntegral(Dot(normal, u), Dot(normal, v)).over(mitral) -
          (rho / dt) * Integral(velocity, v) + DirichletBC(u, Zero(3)).on(wall);
      };

      auto t0 = std::chrono::steady_clock::now();
#ifdef RODIN_ATRIUM_PETSC
      const RealView un = coefficients(velocity);
      copy(un, u.getSolution().getData());
      copy(coefficients(pressure), p.getSolution().getData());
      const FlowCoefficients k{rho, dt, pIn, pOut, P.inletImpedance, mitralImpedance,
        Fluid::Newtonian, false, 4 / (dt * dt)};
      assembleStep(
        flow, fused, !fieldSplits, step == P.checkAssembly,
        [&] {
          // Few terms: only the vectors, the type and the size of the matrix.
          flow = BoundaryIntegral(p, q).over(mitral);
          flow.assemble();
        },
        [&] {
          setProblem();
          flow.assemble();
        },
        FusedFields{un, un, un, constantViscosity, noIncrement, {}, {}, {}},
        coefficients(pressure), k);
      if (!fieldSplits)
      {
        // Named splits u and p for -pc_type fieldsplit; harmless otherwise.
        flow.setFieldSplits();
        fieldSplits = true;
      }
#else
      setProblem();
      flow.assemble();
#endif
      auto t1 = std::chrono::steady_clock::now();
#ifdef DEVICE_SOLVER
      solver.factorize(flow.getLinearSystem());
      if (!solver.success())
        throw std::runtime_error(
          "Factorisation failed at step " + std::to_string(step) + ".");
#endif
#ifdef RODIN_ATRIUM_PETSC
      kept.prepare(solver.getHandle(), valveOpen);
      const auto [reason, iterations] = solveFlow(flow, solver, kept, step, fallbacks);
      auto t2 = std::chrono::steady_clock::now();
      if (reason < 0)
      {
        throw std::runtime_error("The linear solver failed at step " +
          std::to_string(step) + ": " + KSPConvergedReasons[reason] + " after " +
          std::to_string(iterations) + " iterations.");
      }
      copy(u.getSolution().getData(), next);
      copy(p.getSolution().getData(), coefficients(pressure));
#else
      solver.solve();
      auto t2 = std::chrono::steady_clock::now();
      if (!solver.success())
      {
        throw std::runtime_error(
          "The linear solver failed at step " + std::to_string(step) + ".");
      }
      const long iterations = -1;
      ::Kokkos::deep_copy(next, coefficients(u.getSolution()));
      pressure.setData(p.getSolution().getData());
#endif
      assembly += t1 - t0;
      solve += t2 - t1;

      // Flow rates, pressures and energies of the step, on the device. n is
      // outward: the venous flux is negated to read as the inflow.
      FlowSums::value_type sums;
      ::Kokkos::parallel_reduce("AtriumFlow::sums",
        ::Kokkos::RangePolicy<Exec>(0, vertices.nodes),
        FlowSums{vertices.nodes, false, next, coefficients(velocity), next,
          coefficients(pressure), vertices.volume, veinFlux.getVector().getView(),
          mitralFlux.getVector().getView(), veinMean.getVector().getView(),
          mitralMean.getVector().getView()},
        sums);
      ::Kokkos::deep_copy(coefficients(velocity), next);
      const Real qIn = -sums.veinFlux;
      const Real qOut = sums.mitralFlux;
      const Real pVein = sums.veinPressure / veinArea;
      const Real planePressure = sums.mitralPressure / mitralArea;
      // Kinetic energy, and the energy that backward Euler removes per unit time.
      const Real kinetic = 0.5 * rho * sums.kinetic;
      const Real timeDissipation = 0.5 * rho / dt * sums.jump;
      // With the skew-symmetric convection, the natural condition of the mitral
      // plane balances p + rho (u.n)^2/2, not p, against p_out + Z u.n. The
      // ventricle reads the mean of that balance, p_out + Q/K: its inflow
      // K (p_at - p_v) is then the flow rate of the plane, and the valve
      // closes when the flow reverses rather than when the jet lowers p.
      atrialPressure =
        P.ventricle ? pOut + mitralImpedance * qOut / mitralArea : planePressure;
      const Real speed = sums.speed;
      if (!std::isfinite(speed) || speed > 50)
      {
        throw std::runtime_error("Diverged at step " + std::to_string(step) +
          ": max |u_i| = " + std::to_string(speed) + " m/s.");
      }
      const size_t cycle = (step - 1) / P.steps + 1;
      csv << time << ',' << cycle << ',' << pIn << ',' << pOut << ','
          << (valveOpen ? 1 : 0) << ',' << qIn << ',' << qOut << ',' << pVein << ','
          << planePressure << ',' << speed << ',' << kinetic << ',' << timeDissipation
          << ',' << std::chrono::duration<double>(t1 - t0).count() << ','
          << std::chrono::duration<double>(t2 - t1).count() << ',' << iterations << '\n';
      if (step % P.outputEvery == 0 || step == total)
      {
        xdmf.write(time).flush();
        csv.flush();
        std::cout << Copos::Run::progress(step, total) << "Step " << step << " / " << total
                  << "  t=" << time
                  << " s  p_pv=" << pIn << "  p_out=" << pOut << " Pa  valve "
                  << (valveOpen ? "open" : "closed") << "  qIn=" << qIn
                  << "  qOut=" << qOut << " m^3/s  max|u_i|=" << speed
                  << " m/s  assembly " << std::chrono::duration<double>(t1 - t0).count()
                  << " s  solve " << std::chrono::duration<double>(t2 - t1).count()
                  << " s  its=" << iterations << std::endl;
      }
      else
        Copos::Run::tick(step, total);
    }
    std::cout << "Assembly " << assembly.count() << " s, solve " << solve.count()
              << " s in " << total << " steps" << std::endl;
  }
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumFlow mesh.mesh [key=value ...]" << std::endl;
    return EXIT_FAILURE;
  }
  const ::Kokkos::ScopeGuard runtime(argc, argv);
#ifdef RODIN_ATRIUM_PETSC
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();
    run(argv[1], parse(argc, argv));
    return EXIT_SUCCESS;
  });
#else
  try
  {
    run(argv[1], parse(argc, argv));
    return EXIT_SUCCESS;
  }
  catch (const std::exception& e)
  {
    std::cerr << "Fatal error: " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
#endif
}

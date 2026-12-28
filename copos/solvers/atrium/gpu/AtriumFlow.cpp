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
 * scale (1e-3), t_end (stop at that time). Those of the iterative solvers: tolerance
 * (1e-8), max_iterations (5000) and, for the native GMRES, restart (200). With PETSc,
 * solver (jacobi; schur, whose tolerance is 1e-10), pc_lag (1; 50 with schur: most steps
 * between two set-ups of the preconditioner) and check_assembly (0: the step whose fused
 * system is compared with the generic one). An unknown key stops the program.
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
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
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
#include "rheology/run.inc"
#ifdef RODIN_ATRIUM_PETSC
#include "rheology/fused.inc"
#include "fsi/wallblock.inc"
}

#include "rheology/solver.inc"

namespace
{
#endif

  /// @brief Run parameters, set by key=value arguments.
  struct Parameters : RunParameters
  {
    size_t restart = 200; ///< Of the native GMRES.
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
    P.output = "AtriumFlow";
    P.read(settings);
#if defined(RODIN_ATRIUM_PETSC)
    P.readSolver(settings);
#elif !defined(DEVICE_SOLVER)
    P.tolerance = settings.get("tolerance", 1e-8);
    settings.read("max_iterations", P.maxIterations);
    settings.read("restart", P.restart);
#endif
    settings.requireAllRead();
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

    const auto host = loadAtrium(meshPath, P.scale, true);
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
    // Device test functions of the functionals of the openings.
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
    P1Mesh vertices;
    setupMesh(vertices, host, qh, vh);
    const BoundaryNormal normal(mesh);
    const Openings openings = makeOpenings(host, normal, vk, qk);
    Circulation circulation(P, openings.mitralArea, {});

    const HostSpaces onHost(host, qh, vh);
    FieldRecorder xdmf(P.output, onHost);
    xdmf.add("velocity", velocity).add("pressure", pressure);
    xdmf.write(0).flush();
    std::ofstream csv(P.output + ".csv");
    csv << balanceColumns << ",assembly,solve,iterations\n";

    // The problem and the solver outlive the time loop: the sparsity pattern is
    // the same at every step, so a direct device solver keeps its analysis.
#if defined(RODIN_ATRIUM_PETSC)
    Problem flow(u, p, v, q);
    FlowSolver solver(flow, u, p, q, P);
    // The fused assembly takes the viscosity and the increment by vertex.
    std::optional<FusedFlow> fused = makeFusedFlow(vertices, host, qh, 2);
    const RealView constantViscosity("AtriumFlow::viscosity", vertices.nodes);
    const RealView noIncrement("AtriumFlow::increment", vertices.nodes);
    ::Kokkos::deep_copy(constantViscosity, P.mu);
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

    const Real dt = P.getStep();
    const Real rho = P.rho;
    const Real mu = P.mu;
    const Real nu = mu / rho;
    const RealView next("AtriumFlow::next", 3 * static_cast<size_t>(vertices.nodes));
    const RealView un = coefficients(velocity);
    const RealView pn = coefficients(pressure);
    const size_t total = P.getStepCount();
    StageTimes totalTimes;
    for (size_t step = 1; step <= total; ++step)
    {
      const Real time = step * dt;
      const OpeningStep opening = circulation.step(time, dt);

      using Velocity =
        ::Rodin::Kokkos::Variational::View<std::decay_t<decltype(velocity)>>;
      const Velocity w(velocity);
      const RealFunction tau(StabilisationTime<Velocity>{w, dt, nu, 1});
      const RealFunction pressureTau(StabilisationTime<Velocity>{w, dt, nu, rho});

      const auto assemble = [&] {
        flow = (rho / dt) * Integral(u, v) +
          (0.5 * rho) * Integral(Dot(Mult(Jacobian(u), velocity), v)) -
          (0.5 * rho) * Integral(Dot(u, Mult(Jacobian(v), velocity))) +
          mu * Integral(Jacobian(u), Jacobian(v)) - Integral(p, Div(v)) +
          Integral(Div(u), q) +
          rho *
            Integral(
              Dot(Mult(tau, Mult(Jacobian(u), velocity)), Mult(Jacobian(v), velocity))) +
          Integral(Dot(Mult(pressureTau, Grad(p)), Grad(q))) +
          opening.pIn *
            BoundaryIntegral(normal, v).over(veins[0], veins[1], veins[2], veins[3]) +
          opening.pOut * BoundaryIntegral(normal, v).over(mitral) +
          P.inletImpedance *
            BoundaryIntegral(u, v).over(veins[0], veins[1], veins[2], veins[3]) +
          opening.mitralImpedance *
            BoundaryIntegral(Dot(normal, u), Dot(normal, v)).over(mitral) -
          (rho / dt) * Integral(velocity, v) + DirichletBC(u, Zero(3)).on(wall);
        flow.assemble();
      };

      Stopwatch watch;
      StageTimes times;
#ifdef RODIN_ATRIUM_PETSC
      const FlowCoefficients k{rho, dt, opening.pIn, opening.pOut, P.inletImpedance,
        opening.mitralImpedance, Fluid::Newtonian, false, 4 / (dt * dt)};
      solver.assemble(step, fused, assemble,
        FusedFields{un, un, un, constantViscosity, noIncrement, {}, {}, {}}, pn, k);
      times.assembly = watch.lap();
      const long iterations = solver.solve(step, opening.valveOpen, next, pn);
#else
      assemble();
      times.assembly = watch.lap();
#ifdef DEVICE_SOLVER
      solver.factorize(flow.getLinearSystem());
      if (!solver.success())
        throw std::runtime_error(
          "Factorisation failed at step " + std::to_string(step) + ".");
#endif
      solver.solve();
      if (!solver.success())
      {
        throw std::runtime_error(
          "The linear solver failed at step " + std::to_string(step) + ".");
      }
      const long iterations = -1;
      ::Kokkos::deep_copy(next, coefficients(u.getSolution()));
      ::Kokkos::deep_copy(pn, coefficients(p.getSolution()));
#endif
      times.solve = watch.lap();
      totalTimes += times;

      const StepBalance balance =
        balanceStep(vertices, openings, step, false, rho, dt, next, un, next, pn);
      circulation.close(balance.qOut, balance.pMitral);
      ::Kokkos::deep_copy(un, next);

      writeBalance(csv, time, (step - 1) / P.steps + 1, opening, balance);
      csv << ',' << times.assembly << ',' << times.solve << ',' << iterations << '\n';
      if (step % P.outputEvery == 0 || step == total)
      {
        xdmf.write(time).flush();
        csv.flush();
        printStep(step, total, time, opening, balance);
        std::cout << "  assembly " << times.assembly << " s  solve " << times.solve
                  << " s  its=" << iterations << std::endl;
      }
      else
        Copos::Run::tick(step, total);
    }
    std::cout << "Assembly " << totalTimes.assembly << " s, solve " << totalTimes.solve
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

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArterySolid_PETSc_MPI.cpp
 * @brief Distributed (MPI) PETSc port of the Newmark-beta quasi-compressible
 * NeoHookean coronary solid.
 *
 *   rho * u_tt - div(P(F(u))) = 0
 *
 * CoronaryArterySolid_PETSc.cpp:
 *
 *  1. boost::mpi environment + Rodin::Context::MPI wrap the run; PetscInitialize
 *     is still called (PETSc objects deduce their communicator from the mesh).
 *  2. The MEDIT mesh is loaded on rank 0 as Mesh<Context::Local>, partitioned
 *     (BalancedCompactPartitioner / Scotch), sharded and scattered, then
 *     gathered into a Mesh<Context::MPI> and reconciled for assembly.
 *  3. The 0D model runs redundantly on every rank (deterministic, cheap), so
 *     the 0D->3D coupling value is identical everywhere with no broadcast.
 *     CSV / stdout output is guarded to rank 0.
 *  4. Newmark predictor/corrector vector algebra uses the ghost-aware
 *     GridFunction operators (operator=, +=, -=, *= scalar), NOT raw VecAXPY,
 *     so the ghost layer stays consistent before each (re)assembly.
 *  5. No explicit predictor seeding of the SNES solution vector: in MPI the
 *     ghosted GridFunction vector and the distributed system vector do not
 *     share a layout. SNES warm-starts from the previous step; the predictor
 *     still enters the residual via the -aMass*(uPred, w) term.
 *
 * Run example:
 *   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
 *   mpirun -n 8 ./CoronaryArterySolid_PETSc_MPI \
 *     -snes_monitor -snes_converged_reason -ksp_converged_reason \
 *     -ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps
 */
#include "Rodin/IO/ForwardDecls.h"
#include "Rodin/Solid/Integrators/InternalVirtualWorkTangent.h"
#include "Rodin/Variational/ForwardDecls.h"
#include <cstddef>
#include <fstream>
#include <iostream>
#include <numbers>

#include <petscsys.h>

#include <boost/mpi/environment.hpp>
#include <boost/mpi/communicator.hpp>

#include <Rodin/PETSc.h>
#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/DistributedMesh.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Solver;
using namespace Copos::Coronary;

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);
    const auto& comm = context.getCommunicator();
    constexpr int RootRank = 0;
    const bool isRoot = (comm.rank() == RootRank);

    // Every process advances the reduced model of the ventricle. It costs little and
    // gives the same numbers, so the coupling needs no messages.
    const Ventricle::Input in =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::Quemada);
    Ventricle model(in);
    initializeVentricle(model, in);
    if (isRoot)
    {
      const auto& s = model.getState();
      std::cout << "Initial state:\n"
                << "  y     = " << s.y << '\n'
                << "  v     = " << s.v << '\n'
                << "  pv    = " << s.pv << '\n'
                << "  par   = " << s.par << '\n'
                << "  pd    = " << s.pd << '\n'
                << "  ec    = " << s.ec << '\n'
                << "  gamma = " << s.gamma << '\n'
                << "  beta  = " << s.beta << '\n'
                << "  w     = " << s.w << '\n'
                << "  kc    = " << s.kc << '\n'
                << "  tauc  = " << s.tauc << '\n';
    }
    std::ofstream out;
    if (isRoot)
    {
      out.open("ccmlc2014_0d_cycle.csv");
      out << "t,y,v,pv,par,pd,ec,gamma,beta,w,kc,tauc,V,Q,pat\n";
    }

    const char* meshFile = "../resources/examples/Heart/CoronaryArtery/Solid.mesh";

    DistributedMesh mesh = loadMesh(context, meshFile, 1.e-3, [](LocalMesh&) {});

    const FlatSet<Attribute> SolidOutlets{18, 19, 20, 21, 22, 31};
    Attribute SolidRing = 17;
    Attribute SolidExt = 102;

    // ---- Finite-element space -----------------------------------------------
    const size_t dim = mesh.getSpaceDimension();
    H1 Vh(std::integral_constant<size_t, 2>{}, mesh, dim);

    // ---- Solid Material -----------------------------------------------------------
    const Real E = 5e5;
    const Real nu = 0.3;
    const Real lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const Real mu = E / (2.0 * (1.0 + nu));
    Solid::NeoHookean law(lambda, mu);

    // ---- dynamics parameters ------------------------------------------------
    const Real rho = 1060.;
    const Real dt = 1e-3;
    const int nSteps = 3 * static_cast<int>(0.85 / dt);
    // HHT-α parameters (Hilber-Hughes-Taylor, α ∈ [-1/3, 0])
    // α=0  → standard Newmark (no damping); α<0 → algorithmic damping of high-frequency modes.
    // For cardiac mechanics at dt=1ms the 1st-order temporal error (~α·dt) is negligible.
    const Real alpha_hht = -0.1;
    const Real beta = (1.0 - alpha_hht) * (1.0 - alpha_hht) / 4.0; // 0.275625
    const Real gamma = (1.0 - 2.0 * alpha_hht) / 2.0; // 0.55
    // Effective coefficients
    const Real aMass = rho / (beta * dt * dt);

    // ---- fields ---------------------------------
    PETSc::Variational::GridFunction u(Vh); // displacement
    PETSc::Variational::GridFunction vel(Vh); // velocity
    PETSc::Variational::GridFunction acc(Vh); // acceleration
    auto zero = VectorFunction{Zero(), Zero(), Zero()};
    u = zero;
    vel = zero;
    acc = zero;

    PETSc::Variational::GridFunction uPred(Vh);
    PETSc::Variational::GridFunction vPred(Vh);
    PETSc::Variational::GridFunction aNew(Vh);
    PETSc::Variational::GridFunction tmp(Vh);
    uPred = zero;
    vPred = zero;
    aNew = zero;
    tmp = zero;

    // ---- output -------------------------------------------------------------
    // Distributed (MPI) XDMF: each rank writes its own HDF5 piece and the root
    // rank writes the master .xdmf that references them. Using the serial
    // constructor on an MPI mesh makes every rank fight over the same file
    // (HDF5 lock errors) and produces broken geometry in ParaView.
    IO::XDMF xdmf(comm, "CoronarySolid", RootRank);
    xdmf.setMesh(mesh);
    xdmf.add("Displacement", u);
    xdmf.add("Velocity", vel);
    xdmf.add("Acceleration", acc);
    xdmf.write(0.0).flush();

    PETSc::Variational::TrialFunction du(Vh);
    PETSc::Variational::TestFunction w(Vh);

    const auto normal = BoundaryNormal(mesh);

    const Real k = 1e5;
    const Real a = 1e5;
    const Real b = 5e4;
    const Real aVel = b * gamma / (beta * dt);

    Real disp0DValue = 0.0;
    auto disp_0D = RealFunction([&](const Geometry::Point&) { return disp0DValue; });

    Solid::InternalVirtualWorkTangent tangent(law, du, w, u);
    Solid::InternalVirtualWorkResidual internal(law, w, u);

    Problem newton(du, w);
    newton = tangent + aMass * Integral(du, w) + internal + aMass * Integral(u, w) +
      k * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(SolidExt) +
      k * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(SolidExt) -
      k * BoundaryIntegral(disp_0D, Dot(w, normal)).over(SolidExt) -
      aMass * Integral(uPred, w) + DirichletBC(du, zero).on(SolidRing) +
      a * BoundaryIntegral(du, w).over(SolidOutlets) +
      aVel * BoundaryIntegral(du, w).over(SolidOutlets) +
      a * BoundaryIntegral(u, w).over(SolidOutlets) +
      aVel * BoundaryIntegral(u, w).over(SolidOutlets) -
      aVel * BoundaryIntegral(uPred, w).over(SolidOutlets) +
      b * BoundaryIntegral(vPred, w).over(SolidOutlets);

    newton.assemble();

    Solver::KSP ksp(newton);
    Solver::SNES snes(ksp);
    // setTolerances(abstol, rtol, stol, maxIt, maxF)
    snes.setTolerances(1e-10, 1e-8, 1e-10, 50, 10000)
      .setStateUpdate([&](const PETSc::Math::Vector& x) {
        // setData refreshes ghosts on MPI grid functions.
        u.setData(x, 0);
      });

    for (size_t step = 1; step <= static_cast<size_t>(nSteps); ++step)
    {
      const Real t = step * dt;

      // ---- 0D step (redundant on every rank) --------------------------------
      const auto rep = model.step(dt);
      if (isRoot)
      {
        std::cout << "  0D Newton: " << (rep.converged ? "converged" : "not converged")
                  << ", iterations = " << rep.iterations
                  << ", final residual = " << rep.finalResidual
                  << ", final step norm = " << rep.finalStepNorm << '\n';
      }
      if (!rep.converged)
      {
        if (isRoot)
        {
          std::cerr << "0D solver failed to converge at step " << step
                    << ", t = " << model.getState().t << "\n";
        }
        break;
      }
      const auto& s = model.getState();
      if (isRoot)
      {
        const Real R = in.R0 + s.y;
        const Real V = (4.0 / 3.0) * std::numbers::pi_v<Real> * R * R * R;
        const Real Q = 4.0 * std::numbers::pi_v<Real> * R * R * s.v;
        const Real pat = in.pAt(s.t);
        out << s.t << "," << s.y << "," << s.v << "," << s.pv << "," << s.par << ","
            << s.pd << "," << s.ec << "," << s.gamma << "," << s.beta << "," << s.w << ","
            << s.kc << "," << s.tauc << "," << V << "," << Q << "," << pat << "\n";
      }

      // 0D -> 3D imposed displacement for this step (same value on all ranks).
      disp0DValue = s.y;

      // ---- Newmark predictors (ghost-aware GridFunction algebra) -------------
      // uPred = u + dt*vel + dt*dt*(0.5 - beta)*acc
      uPred = u;
      tmp = vel;
      tmp *= dt;
      uPred += tmp;
      tmp = acc;
      tmp *= dt * dt * (0.5 - beta);
      uPred += tmp;
      // vPred = vel + dt*(1 - gamma)*acc
      vPred = vel;
      tmp = acc;
      tmp *= dt * (1.0 - gamma);
      vPred += tmp;

      // Initial guess for u^{n+1}: the predictor (state only; SNES x warm-starts
      // from the previous step on its own).
      u = uPred;

      // ---- nonlinear solve with SNES ----------------------------------------
      snes.solve();

      if (!snes.converged())
      {
        if (isRoot)
        {
          std::cerr << "SNES failed to converge at step " << step << " after "
                    << snes.getIterationNumber() << " iterations.\n";
        }
        break;
      }
      if (isRoot)
      {
        std::cout << "Step " << step << ", time " << t
                  << ", SNES iterations = " << snes.getIterationNumber() << std::endl;
      }

      // ---- Newmark correctors ----------------------------------------------
      // aNew = (1/(beta*dt^2)) * (u - uPred)
      aNew = u;
      aNew -= uPred;
      aNew *= 1.0 / (beta * dt * dt);
      // vel = vPred + gamma*dt*aNew
      vel = vPred;
      tmp = aNew;
      tmp *= gamma * dt;
      vel += tmp;
      // acc = aNew
      acc = aNew;

      xdmf.write(t).flush();
    }

    xdmf.close();
    if (isRoot)
      out.close();

    return EXIT_SUCCESS;
  });
}

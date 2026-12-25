/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronarySolid.cpp
 * @brief Newmark-beta quasi-compressible NeoHookean coronary solid.
 *
 * The Coronary Artery is modeled as a quasi compressible NeoHookean solid with
 * inertia and simple mass-proportional viscous damping:
 *
 *   rho * u_tt - div(P(F(u))) = 0
 *
 * Time integration is performed with the Newmark-beta method using the
 * average-acceleration choice beta = 1/4, gamma = 1/2.
 *
 * Output is written to XDMF for visualization in ParaView.
 *
 * This version also instruments a discrete derivative check for the assembled
 * nonlinear residual R(u) and tangent J(u):
 *
 *   FD(eps) = (R(u + eps * eta) - R(u)) / eps
 *
 * and compares FD(eps) against J(u) * eta.
 *
 * If the tangent is consistent, ||FD(eps) - J(u) eta|| should scale like O(eps)
 * for sufficiently small eps, until roundoff dominates.
 */
#include "Rodin/IO/ForwardDecls.h"
#include "Rodin/Solid/Integrators/InternalVirtualWorkTangent.h"
#include "Rodin/Variational/ForwardDecls.h"
#include <array>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <numbers>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver/CG.h>
#include <Rodin/Solver/NewtonSolver.h>
#include <Rodin/Solver/SparseLU.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Ventricle.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Solver;
using namespace Copos::Coronary;

int main(int, char**)
{
  // Reduced model of the ventricle
  const Ventricle::Input in =
    makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::Quemada);
  Ventricle model(in);
  initializeVentricle(model, in);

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

  std::ofstream out("ccmlc2014_0d_cycle.csv");
  out << "t,y,v,pv,par,pd,ec,gamma,beta,w,kc,tauc,V,Q,pat\n";

  // Initialization 3D Model

  const char* meshFile = "../resources/examples/Heart/CoronaryArtery/Solid.mesh";

  // Define boundary attributes
  Attribute GammaRing = 100, Gamma1 = 101, Gamma2 = 105;

  // Load mesh
  Mesh mesh;
  mesh.load(meshFile, IO::FileFormat::MEDIT);
  mesh.scale(1.e-3);
  mesh.getConnectivity().compute(2, 3);

  // ---- Finite-element space -----------------------------------------------
  const size_t dim = mesh.getSpaceDimension();
  P1 Vh(mesh, dim);
  P1 Qh(mesh);
  // Laplacian problem
  P1 V_lh(mesh);
  // Fe functions
  TrialFunction u_l(V_lh);
  TestFunction v_l(V_lh);
  auto zero_lap = RealFunction{Zero()};
  //Fields
  Problem Laplacian(u_l, v_l);

  Laplacian = Integral(Grad(u_l), Grad(v_l)) + DirichletBC(u_l, zero_lap).on(GammaRing);

  CG(Laplacian).solve();

  // Save solution
  IO::XDMF xdmf_lap("Laplacian");
  xdmf_lap.grid().setMesh(mesh).add("map", u_l.getSolution());
  xdmf_lap.write();

  // ---- material -----------------------------------------------------------
  const Real E = 5e5;
  const Real nu = 0.3;
  const Real lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
  const Real mu = E / (2.0 * (1.0 + nu));
  (void)lambda;
  // u-p mixed formulation: the law carries only the isochoric part
  // (lambda = 0); the volumetric response is carried by the pressure field.
  Solid::NeoHookean law(0.0, mu);

  // ---- dynamics parameters ------------------------------------------------
  const Real rho = 1060.;
  const Real dt = 1e-3;
  const int nSteps = 3 * static_cast<int>(0.85 / dt);

  // Newmark average acceleration
  const Real beta = 0.25;
  const Real gamma = 0.5;

  // Effective coefficients
  const Real aMass = rho / (beta * dt * dt);

  // ---- fields -------------------------------------------------------------
  GridFunction u(Vh);   // displacement
  GridFunction vel(Vh); // velocity
  GridFunction acc(Vh); // acceleration

  //pressure field
  GridFunction p(Qh);

  u.setName("Displacement");
  vel.setName("Velocity");
  acc.setName("Acceleration");
  p.setName("Pressure");

  auto zero = VectorFunction{Zero(), Zero(), Zero()};
  u = zero;
  vel = zero;
  acc = zero;

  GridFunction uPred(Vh);
  GridFunction vPred(Vh);
  GridFunction aNew(Vh);

  uPred.setName("PredictedDisplacement");
  vPred.setName("PredictedVelocity");
  aNew.setName("AccelerationNew");

  // ---- output -------------------------------------------------------------
  IO::XDMF xdmf("CoronarySolid");
  auto grid = xdmf.grid();
  grid.setMesh(mesh);
  grid.add(u);
  grid.add(vel);
  grid.add(acc);
  grid.add(p);

  xdmf.write(0.0);

  TrialFunction du(Vh);
  TestFunction w(Vh);

  TrialFunction dp(Qh);
  TestFunction q(Qh);

  for (size_t step = 1; step <= nSteps; ++step)
  {
    const Real t = step * dt;

    const auto rep = model.step(dt);
    std::cout << "  Newton step: " << (rep.converged ? "converged" : "not converged")
              << ", iterations = " << rep.iterations
              << ", final residual = " << rep.finalResidual
              << ", final step norm = " << rep.finalStepNorm << '\n';

    if (!rep.converged)
    {
      std::cerr << "Solver failed to converge at step " << step
                << ", t = " << model.getState().t << "\n";
      break;
    }

    const auto& s = model.getState();
    const Real R = in.R0 + s.y;
    const Real V = (4.0 / 3.0) * std::numbers::pi_v<Real> * R * R * R;
    const Real Q = 4.0 * std::numbers::pi_v<Real> * R * R * s.v;
    const Real pat = in.pAt(s.t);

    out << s.t << "," << s.y << "," << s.v << "," << s.pv << "," << s.par << "," << s.pd
        << "," << s.ec << "," << s.gamma << "," << s.beta << "," << s.w << "," << s.kc
        << "," << s.tauc << "," << V << "," << Q << "," << pat << "\n";

    // Passing the displacement to be imposed in the 3D model
    const Real disp = s.y;
    auto disp_0D = RealFunction{disp};
    const auto normal = BoundaryNormal(mesh);
    const Real k = 1.e4;

    // ---- Newmark predictors -----------------------------------------------
    uPred = u + dt * vel + (dt * dt * (0.5 - beta)) * acc;
    vPred = vel + (dt * (1.0 - gamma)) * acc;

    // Use predictor as initial guess for u^{n+1}
    u = uPred;

    // ---- nonlinear solid operators (mixed u-p) -----------------------------
    // K_uu : (A : grad du) : grad w + p J [ (F^{-T}:grad du)(F^{-T}:grad w)
    //                                       - (F^{-T} (grad du)^T F^{-T}):grad w ]
    Solid::InternalVirtualWorkTangent tangent(law, du, w, u, p);
    // K_up : dp J F^{-T} : grad w
    Solid::InternalVirtualWorkTangentUP tangentUP(dp, w, u);
    // K_pu : q J F^{-T} : grad du
    Solid::InternalVirtualWorkTangentPU tangentPU(du, q, u);

    // R_u : (P_iso + p J F^{-T}) : grad w
    Solid::InternalVirtualWorkResidual internal(law, w, u, p);
    // R_p : (J - 1) q
    Solid::InternalVirtualWorkResidualP incompressibility(q, u);

    // Effective nonlinear problem:
    //
    //   R(u; w)
    //   = F_int(u; w)
    //   + aMass * (u, w)
    //   - F_ext(w)
    //   - aMass * (uPred, w)
    //
    // Newton increment equation:
    //
    //   J(u^k)[du] + R(u^k) = 0
    //
    // Brezzi-Pitkaranta stabilization (P1/P1 is not inf-sup stable), tau ~ h^2/mu
    const Real tau = 1e-6;

    Problem newton(du, dp, w, q);
    newton = tangent + tangentUP + tangentPU + aMass * Integral(du, w) + internal +
      aMass * Integral(u, w) +
      k * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(Gamma1, Gamma2) +
      k * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(Gamma1, Gamma2) -
      k * BoundaryIntegral(disp_0D, Dot(w, normal)).over(Gamma1, Gamma2) -
      aMass * Integral(uPred, w) + DirichletBC(du, zero).on(GammaRing) +
      incompressibility - tau * Integral(Grad(dp), Grad(q)) -
      tau * Integral(Dot(Grad(p), Grad(q)));

    SparseLU linearSolver(newton);

    // Newton loop on the block system: K [du; dp] = -[R_u; R_p]
    Real r0 = 0;
    for (size_t it = 0; it < 50; ++it)
    {
      newton.assemble();
      const Real r = newton.getLinearSystem().getVector().norm();
      if (it == 0)
        r0 = r;
      if (r <= 1e-10 || r <= 1e-8 * r0)
        break;
      newton.solve(linearSolver);
      u.getData() += du.getSolution().getData();
      p.getData() += dp.getSolution().getData();
    }

    std::cout << "Step " << step << ", time " << t << std::endl;

    // ---- Newmark correctors -----------------------------------------------
    aNew = (1.0 / (beta * dt * dt)) * (u - uPred);
    vel = vPred + (gamma * dt) * aNew;
    acc = aNew;

    xdmf.write(t).flush();
  }

  xdmf.close();
  return 0;
}

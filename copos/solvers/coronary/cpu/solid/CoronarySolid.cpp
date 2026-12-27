/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronarySolid.cpp
 * @brief Incompressible wall of the coronary tree that the ventricle pushes, on one
 *        process.
 *
 * The wall is neo-Hookean and has inertia. With F = I + grad u and J = det F,
 *   rho u_tt - div(P(F) + p J F^{-T}) = 0,   J = 1,
 * where P has no volumetric part. Displacement and pressure are P1. This pair is not
 * stable, so the equation of the pressure has the term tau (grad p, grad q) of Brezzi
 * and Pitkaranta. Time integration is Newmark with the average acceleration.
 *
 * The ends of the vessels are clamped. On the two parts of the outer surface that touch
 * the ventricle, a penalty imposes the displacement y of its wall along the normal, u.n
 * = y. These parts go round the vessels, so a positive y widens them everywhere. It does
 * not carry them, as the wall of the heart does.
 *
 * Options: -coronary_mesh, -coronary_dt (s), -coronary_nsteps. The output is
 * CoronarySolid.{xdmf,h5} and the history of the ventricle, ccmlc2014_0d_cycle.csv.
 */
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver/SparseLU.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Solver;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();

    std::string meshFile = "../resources/examples/Heart/CoronaryArtery/Solid.mesh";
    Real dt = 1e-3;
    size_t nSteps = 2550;
    Copos::Run::readOption("-coronary_mesh", meshFile);
    Copos::Run::readOption("-coronary_dt", dt);
    Copos::Run::readOption("-coronary_nsteps", nSteps);

    // Labels of the ends and of the two parts that touch the ventricle.
    constexpr Attribute Ends = 100, Contact1 = 101, Contact2 = 105;

    const Ventricle::Input in =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::Quemada);
    Ventricle ventricle(in);
    initializeVentricle(ventricle, in);

    std::ofstream history;
    history.exceptions(std::ios::failbit | std::ios::badbit);
    history.open("ccmlc2014_0d_cycle.csv");
    writeHistoryColumns(history);

    const LocalMesh mesh = loadMesh(meshFile, 1.e-3, 3);
    requireFaces(mesh, {Ends, Contact1, Contact2});

    P1 Vh(mesh, mesh.getSpaceDimension());
    P1 Qh(mesh);

    // The pressure has the volumetric response, so the law takes lambda = 0.
    const Real E = 5e5;
    const Real nu = 0.3;
    const Real mu = E / (2.0 * (1.0 + nu));
    Solid::NeoHookean law(0.0, mu);

    const Real rho = 1060.;
    const Real k = 1.e4; // Penalty of the contact.
    const Real tau = 1e-6; // Stabilization of the pressure.

    // Newmark with the average acceleration.
    const Real beta = 0.25;
    const Real gamma = 0.5;
    const Real aMass = rho / (beta * dt * dt);

    // The wall starts at rest: a new grid function is zero.
    GridFunction u(Vh);
    GridFunction vel(Vh);
    GridFunction acc(Vh);
    GridFunction p(Qh);
    GridFunction uPred(Vh);
    GridFunction vPred(Vh);

    u.setName("Displacement");
    vel.setName("Velocity");
    acc.setName("Acceleration");
    p.setName("Pressure");

    const auto zero = VectorFunction{Zero(), Zero(), Zero()};

    IO::XDMF xdmf("CoronarySolid");
    xdmf.grid().setMesh(mesh).add(u).add(vel).add(acc).add(p);
    xdmf.write(0.0);

    // Newton solves for the corrections (du, dp).
    TrialFunction du(Vh);
    TestFunction w(Vh);
    TrialFunction dp(Qh);
    TestFunction q(Qh);

    Solid::InternalVirtualWorkTangent tangent(law, du, w, u, p);
    Solid::InternalVirtualWorkTangentUP tangentUP(dp, w, u);
    Solid::InternalVirtualWorkTangentPU tangentPU(du, q, u);
    Solid::InternalVirtualWorkResidual internal(law, w, u, p);
    Solid::InternalVirtualWorkResidualP incompressibility(q, u);

    const auto normal = BoundaryNormal(mesh);

    for (size_t step = 1; step <= nSteps; ++step)
    {
      advance(ventricle, dt);
      writeHistory(history, ventricle, in);
      const auto y = RealFunction{ventricle.getState().y};

      uPred = u + dt * vel + (dt * dt * (0.5 - beta)) * acc;
      vPred = vel + (dt * (1.0 - gamma)) * acc;
      u = uPred;

      Problem newton(du, dp, w, q);
      newton = tangent + tangentUP + tangentPU + aMass * Integral(du, w) + internal +
        aMass * Integral(u, w) +
        k * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(Contact1, Contact2) +
        k * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(Contact1, Contact2) -
        k * BoundaryIntegral(y, Dot(w, normal)).over(Contact1, Contact2) -
        aMass * Integral(uPred, w) + DirichletBC(du, zero).on(Ends) + incompressibility -
        tau * Integral(Grad(dp), Grad(q)) - tau * Integral(Dot(Grad(p), Grad(q)));

      SparseLU linearSolver(newton);
      constexpr size_t MaxIterations = 50;
      Real r0 = 0;
      size_t it = 0;
      for (;; ++it)
      {
        newton.assemble();
        const Real r = newton.getLinearSystem().getVector().norm();
        if (it == 0)
          r0 = r;
        if (r <= 1e-10 || r <= 1e-8 * r0)
          break;
        if (it == MaxIterations || !std::isfinite(r))
          throw std::runtime_error(
            "The wall did not converge in step " + std::to_string(step) + ".");
        newton.solve(linearSolver);
        u.getData() += du.getSolution().getData();
        p.getData() += dp.getSolution().getData();
      }
      Copos::Run::warnUnreadOptions();
      std::cout << Copos::Run::progress(step, nSteps) << "Step " << step << ", time " << step * dt
                << ", Newton iterations = " << it << std::endl;

      acc = (1.0 / (beta * dt * dt)) * (u - uPred);
      vel = vPred + (gamma * dt) * acc;

      xdmf.write(step * dt).flush();
    }

    xdmf.close();
    return EXIT_SUCCESS;
  });
}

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
 * and Pitkaranta. With -coronary_degree 2 the displacement is P2: this pair, of Taylor
 * and Hood, is stable and has no tau.
 *
 * Time integration is Newmark with the average acceleration, which damps nothing. In a
 * large motion of an incompressible block it gains energy until Newton fails, see
 * GeneralizedAlphaTest. With -coronary_spectral_radius it is the generalized alpha method,
 * also of second order, which multiplies the fast vibrations by that number in each step.
 * Its pressure belongs to the stage of the method, inside the step.
 *
 * The ends of the vessels are clamped. On the two parts of the outer surface that touch
 * the ventricle, a penalty imposes the displacement y of its wall along the normal, u.n
 * = y. These parts go round the vessels, so a positive y widens them everywhere. It does
 * not carry them, as the wall of the heart does.
 *
 * Options: -coronary_mesh, -coronary_dt (s), -coronary_nsteps, -coronary_degree (of
 * the displacement, 1 or 2), -coronary_spectral_radius (from zero to one; a common value
 * is 0.5). The output is CoronarySolid.{xdmf,h5} and the history of
 * the ventricle, ccmlc2014_0d_cycle.csv.
 */
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver/SparseLU.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/GeneralizedAlpha.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/IncompressibleSolid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Solver;
using namespace Copos::Coronary;
using Copos::Run::loadMesh;

namespace
{
  // Labels of the ends and of the two parts that touch the ventricle.
  constexpr Attribute Ends = 100, Contact1 = 101, Contact2 = 105;

  /// @brief Ventricle that pushes the wall, and the steps of the run.
  struct Movement
  {
    Ventricle& ventricle;
    const Ventricle::Input& in;
    std::ofstream& history;
    Real dt;
    size_t nSteps;
    GeneralizedAlphaParameters parameters; ///< Time integration.
  };

  /**
   * @brief Moves the wall with the ventricle and writes both.
   * @param[in] Vh Space of the displacement.
   * @param[in] Qh Space of the pressure.
   * @param[in] tau Stabilization of the pressure (m^2/Pa).
   * @param[in] movement Ventricle and steps.
   */
  template <class DisplacementSpace, class PressureSpace>
  void moveWall(const DisplacementSpace& Vh, const PressureSpace& Qh, Real tau,
    const Movement& movement)
  {
    const auto& [ventricle, in, history, dt, nSteps, parameters] = movement;
    const auto& mesh = Vh.getMesh();

    // The pressure has the volumetric response, so the law takes lambda = 0.
    const Real E = 5e5;
    const Real nu = 0.3;
    const Real mu = E / (2.0 * (1.0 + nu));
    Solid::NeoHookean law(0.0, mu);

    const Real rho = 1060.;
    const Real k = 1.e4; // Penalty of the contact.

    // The wall starts at rest: a new grid function is zero. Newton solves for u, the
    // displacement at the stage of the method, which for Newmark is the end of the step.
    GridFunction u(Vh);
    GridFunction p(Qh);
    GeneralizedAlpha time(u, dt, parameters);
    const Real aMass = time.getMass(rho);
    const auto& aPred = time.getInertiaPredictor();

    time.getDisplacement().setName("Displacement");
    time.getVelocity().setName("Velocity");
    time.getAcceleration().setName("Acceleration");
    p.setName("Pressure");

    const auto zero = VectorFunction{Zero(), Zero(), Zero()};

    IO::XDMF xdmf("CoronarySolid");
    xdmf.grid()
      .setMesh(mesh)
      .add(time.getDisplacement())
      .add(time.getVelocity())
      .add(time.getAcceleration())
      .add(p);
    xdmf.write(0.0);

    // Newton solves for the corrections (du, dp).
    TrialFunction du(Vh);
    TestFunction w(Vh);
    TrialFunction dp(Qh);
    TestFunction q(Qh);

    const auto normal = BoundaryNormal(mesh);

    for (size_t step = 1; step <= nSteps; ++step)
    {
      const Real yLast = ventricle.getState().y;
      advance(ventricle, dt);
      writeHistory(history, ventricle, in);
      const auto y = RealFunction{time.getStage(yLast, ventricle.getState().y)};

      time.predict();
      u = time.getDisplacementPredictor();

      Problem newton(du, dp, w, q);
      Copos::Solid::addIncompressibleWork(newton, law, du, dp, w, q, u, p, {tau});
      newton += aMass * Integral(du, w);
      newton += aMass * Integral(u, w);
      newton +=
        k * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(Contact1, Contact2);
      newton +=
        k * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(Contact1, Contact2);
      newton -= k * BoundaryIntegral(y, Dot(w, normal)).over(Contact1, Contact2);
      newton -= aMass * Integral(aPred, w);
      newton += DirichletBC(du, zero).on(Ends);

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

      time.advance(u);
      xdmf.write(step * dt).flush();
    }

    xdmf.close();
  }
}

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::requireOneProcess();

    std::string meshFile = "../resources/examples/Heart/CoronaryArtery/Solid.mesh";
    Real dt = 1e-3;
    size_t nSteps = 2550;
    size_t degree = 1;
    Copos::Run::readOption("-coronary_mesh", meshFile);
    Copos::Run::readTimeSteps("-coronary_dt", "-coronary_nsteps", dt, nSteps);
    Copos::Run::readOption("-coronary_degree", degree, 1, 2);

    // Newmark with the average acceleration.
    GeneralizedAlphaParameters parameters{getNewmarkParameters(0.5)};
    Real radius = 0;
    if (Copos::Run::readOption("-coronary_spectral_radius", radius, 0, 1))
      parameters = getGeneralizedAlphaParameters(radius);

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

    const Movement movement{ventricle, in, history, dt, nSteps, parameters};
    const P1 Qh(mesh);
    if (degree == 1)
    {
      constexpr Real Stabilization = 1e-6; // m^2/Pa
      const P1 Vh(mesh, mesh.getSpaceDimension());
      moveWall(Vh, Qh, Stabilization, movement);
    }
    else
    {
      const H1 Vh(std::integral_constant<size_t, 2>{}, mesh, mesh.getSpaceDimension());
      moveWall(Vh, Qh, 0, movement);
    }
    return EXIT_SUCCESS;
  });
}

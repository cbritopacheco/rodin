/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CoronaryArterySolid_PETSc_MPI.cpp
 * @brief Compressible wall of the coronary tree that the ventricle pushes, on several
 *        processes.
 *
 * The wall is neo-Hookean and has inertia, rho u_tt - div P(I + grad u) = 0, with P2
 * displacements. Time integration is Newmark with gamma = 0.6, which damps the fast
 * vibrations of the mesh and is of first order. With -coronary_spectral_radius it is the
 * generalized alpha method, of second order: each step multiplies the fast vibrations by
 * that number, from zero to one, and the slow ones lose much less than with Newmark.
 *
 * The inlet end is clamped and the outlet ends rest on springs and dampers. On the
 * whole outer surface a penalty imposes the displacement y of the wall of the ventricle
 * along the normal, u.n = y. This surface goes round the vessels, so a positive y
 * widens them everywhere. It does not carry them, as the wall of the heart does.
 *
 * Options: -coronary_mesh, -coronary_dt (s), -coronary_nsteps,
 * -coronary_spectral_radius (a common value is 0.5). The output is
 * CoronarySolid.{xdmf,h5} and the history of the ventricle, ccmlc2014_0d_cycle.csv.
 *
 *   mpirun -n 8 CoronaryArterySolid_PETSc_MPI -coronary_nsteps 850 -snes_monitor
 */
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/GeneralizedAlpha.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/Ventricle.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/Program.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Coronary;
using Copos::Run::DistributedMesh;
using Copos::Run::loadMesh;

int main(int argc, char** argv)
{
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::setDirectSolver();

    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);
    constexpr int RootRank = 0;
    const bool isRoot = world.rank() == RootRank;

    std::string meshFile = "../resources/examples/Heart/CoronaryArtery/FSISolid.mesh";
    Real dt = 1e-3;
    size_t nSteps = 2550;
    Copos::Run::readOption("-coronary_mesh", meshFile);
    Copos::Run::readTimeSteps("-coronary_dt", "-coronary_nsteps", dt, nSteps);

    // Newmark with gamma > 1/2 and the beta that damps the fast vibrations the most.
    GeneralizedAlphaParameters parameters{getNewmarkParameters(0.6)};
    Real radius = 0;
    if (Copos::Run::readOption("-coronary_spectral_radius", radius, 0, 1))
      parameters = getGeneralizedAlphaParameters(radius);

    // Labels of the ends of the vessels and of the outer surface.
    constexpr Attribute Inlet = 17, Outer = 102;
    const FlatSet<Attribute> Outlets{18, 19, 20, 21, 22, 31};

    // Every process advances the reduced model of the ventricle. It costs little and
    // gives the same numbers, so the coupling needs no messages.
    const Ventricle::Input in =
      makeVentricleInput(Heart::CCMLC2014::Model::WindkesselRheology::Quemada);
    Ventricle ventricle(in);
    initializeVentricle(ventricle, in);

    std::ofstream history;
    history.exceptions(std::ios::failbit | std::ios::badbit);
    if (isRoot)
    {
      history.open("ccmlc2014_0d_cycle.csv");
      writeHistoryColumns(history);
    }

    DistributedMesh mesh =
      loadMesh(context, meshFile, 1.e-3, 3, [&](const LocalMesh& whole) {
        FlatSet<Attribute> labels(Outlets.begin(), Outlets.end());
        labels.insert({Inlet, Outer});
        requireFaces(whole, labels);
      });

    H1 Vh(std::integral_constant<size_t, 2>{}, mesh, mesh.getSpaceDimension());

    const Real E = 5e5;
    const Real nu = 0.3;
    const Real lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const Real mu = E / (2.0 * (1.0 + nu));
    Solid::NeoHookean law(lambda, mu);

    const Real rho = 1060.;

    // Penalty of the contact, and springs and dampers of the outlets.
    const Real k = 1e5;
    const Real a = 1e5;
    const Real b = 5e4;

    // The wall starts at rest: a new grid function is zero. Newton solves for u, the
    // displacement at the stage of the method, which for Newmark is the end of the step.
    PETSc::Variational::GridFunction u(Vh);
    GeneralizedAlpha time(u, dt, parameters);
    const Real aMass = time.getMass(rho);
    const Real aVel = time.getDamping(b);
    const auto& aPred = time.getInertiaPredictor();
    const auto& uPred = time.getDisplacementPredictor();
    const auto& vPred = time.getVelocityPredictor();
    const auto zero = VectorFunction{Zero(), Zero(), Zero()};

    IO::XDMF xdmf(world, "CoronarySolid", RootRank);
    xdmf.setMesh(mesh);
    xdmf.add("Displacement", time.getDisplacement());
    xdmf.add("Velocity", time.getVelocity());
    xdmf.add("Acceleration", time.getAcceleration());
    xdmf.write(0.0).flush();

    // Newton solves for the correction du.
    PETSc::Variational::TrialFunction du(Vh);
    PETSc::Variational::TestFunction w(Vh);

    const auto normal = BoundaryNormal(mesh);
    Real yStage = 0; // displacement of the ventricle at the stage
    const RealFunction y = [&](const Point&) { return yStage; };

    Solid::InternalVirtualWorkTangent tangent(law, du, w, u);
    Solid::InternalVirtualWorkResidual internal(law, w, u);

    Problem newton(du, w);
    newton = tangent + aMass * Integral(du, w) + internal + aMass * Integral(u, w) +
      k * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(Outer) +
      k * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(Outer) -
      k * BoundaryIntegral(y, Dot(w, normal)).over(Outer) - aMass * Integral(aPred, w) +
      DirichletBC(du, zero).on(Inlet) + a * BoundaryIntegral(du, w).over(Outlets) +
      aVel * BoundaryIntegral(du, w).over(Outlets) +
      a * BoundaryIntegral(u, w).over(Outlets) +
      aVel * BoundaryIntegral(u, w).over(Outlets) -
      aVel * BoundaryIntegral(uPred, w).over(Outlets) +
      b * BoundaryIntegral(vPred, w).over(Outlets);
    newton.assemble();

    Solver::KSP ksp(newton);
    Solver::SNES snes(ksp);
    // SNES starts each step from the displacement of the last one.
    snes.setTolerances(1e-10, 1e-8, 1e-10, 50, 10000)
      .setStateUpdate([&](const PETSc::Math::Vector& x) { u.setData(x, 0); });

    for (size_t step = 1; step <= nSteps; ++step)
    {
      const Real yLast = ventricle.getState().y;
      advance(ventricle, dt);
      yStage = time.getStage(yLast, ventricle.getState().y);
      if (isRoot)
        writeHistory(history, ventricle, in);

      time.predict();
      snes.solve();
      if (!snes.converged())
        throw std::runtime_error(
          "The wall did not converge in step " + std::to_string(step) + ".");
      if (isRoot)
      {
        Copos::Run::warnUnreadOptions();
        std::cout << Copos::Run::progress(step, nSteps) << "Step " << step << ", time "
                  << step * dt << ", Newton iterations = " << snes.getIterationNumber() << std::endl;
      }

      time.advance(u);
      xdmf.write(step * dt).flush();
    }

    xdmf.close();
    return EXIT_SUCCESS;
  });
}

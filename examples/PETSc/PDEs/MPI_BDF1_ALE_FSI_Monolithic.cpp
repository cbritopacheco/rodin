/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file MPI_BDF1_ALE_FSI_Monolithic.cpp
 * @brief Distributed monolithic BDF1 ALE FSI on one conforming mesh.
 *
 * @example MPI monolithic BDF1 ALE FSI on a single conforming mesh
 *
 * This example is the distributed-memory counterpart of
 * Seq_BDF1_ALE_FSI_Monolithic.cpp.
 *
 * The computational mesh is a single conforming strip split into a fluid
 * subdomain and a solid subdomain:
 *
 *   fluid:  [0, L] x [0,   Hf]
 *   solid:  [0, L] x [Hf, Hf + Hs]
 *
 * # Unknowns
 *
 *   u    one continuous velocity: fluid velocity below y = Hf, solid velocity
 *        above it
 *   p    fluid pressure
 *   eta  displacement increment d^{n+1} - d^n: solid motion above y = Hf, ALE
 *        extension below it
 *
 * # Formulation
 *
 * Every integral is taken on the undeformed mesh. The mesh coordinates never
 * change during a solve; they are moved only to write the output and are then
 * restored. Find (u, p, eta) such that for all (v, q, z)
 *
 *   ALE fluid residual (u, p, d; v, q)      in the fluid, ReferenceALEFluid.h
 *   + rhoS ((u - u^n) / dt + alpha u, v) + (P(d), grad v)      in the solid
 *   + (eta / dt - u, z)                                        in the solid
 *   + epsALE (grad eta, grad z)                                in the fluid
 *   = 0.
 *
 * Interface conditions:
 *
 * - Kinematic. The velocity space is continuous, so the fluid velocity on the
 *   interface equals the solid velocity eta / dt.
 * - Dynamic. Fluid and solid momentum share the test function v. The interface
 *   rows therefore add both internal forces with the same weight, which is
 *   the equality of the physical tractions.
 *
 * Eliminating the interface velocity through u = eta / dt while testing the
 * solid with z would instead weight the fluid traction by 1 / dt.
 *
 * The ALE extension also reaches the interface rows of z. The coefficient
 * epsALE keeps this from acting as a constraint on the solid motion. Fluid
 * interior rows contain only the extension, so its scale does not alter the
 * mesh motion.
 *
 * # Newton tangent
 *
 * The tangent is exact, including every shape derivative. Check it with
 *
 *   ./PETSc_MPI_BDF1_ALE_FSI_Monolithic -fsi_nx 3 -fsi_fluid_ny 2 -fsi_solid_ny 1 \
 *     -fsi_Nt 2 -fsi_T 0.02 -snes_test_jacobian
 *
 * # Remaining approximation
 *
 * The pressure space is global. The inactive-region regularization removes its
 * null rows in the solid part.
 *
 * In post-processing, do not warp the transient mesh again by the displacement
 * field unless you want an exaggerated view.
 *
 * Suggested MPI smoke test:
 *
 *   mpirun -n 2 ./PETSc_MPI_BDF1_ALE_FSI_Monolithic \
 *     -fsi_nx 12 -fsi_fluid_ny 4 -fsi_solid_ny 2 -fsi_Nt 1 -fsi_T 0.02 \
 *     -snes_monitor -snes_converged_reason -ksp_converged_reason
 *
 * The executable installs these PETSc defaults unless the command line
 * overrides them:
 *
 *   -ksp_type preonly
 *   -pc_type lu
 *   -pc_factor_mat_solver_type mumps
 *   -mat_mumps_icntl_20 0
 *
 * The MUMPS ICNTL(20)=0 default uses the dense right-hand-side solve path.
 * The sparse RHS path can be attractive for some problems, but in this
 * distributed mixed FSI system it produced solver breakdowns/segfaults during
 * the first linear solve on two MPI ranks.
 */

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <petscsys.h>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Types.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Geometry/BalancedCompactPartitioner.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/MPI/Context/MPI.h>
#include <Rodin/MPI/Geometry/Mesh.h>
#include <Rodin/MPI/Geometry/Sharder.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

#include "ReferenceALEFluid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Math;
using namespace Rodin::Solver;
using namespace Rodin::Variational;

namespace
{
  using LocalMesh = Mesh<Context::Local>;
  using MPIMesh = Mesh<Context::MPI>;

  constexpr int RootRank = 0;

  struct Volume
  {
      static constexpr Attribute Fluid = 1;
      static constexpr Attribute Solid = 2;
  };

  struct Boundary
  {
      static constexpr Attribute Inlet = 10;
      static constexpr Attribute Outlet = 11;
      static constexpr Attribute FluidWall = 12;
      static constexpr Attribute SolidClampLeft = 13;
      static constexpr Attribute SolidClampRight = 14;
      static constexpr Attribute SolidFree = 15;
      static constexpr Attribute FSI = 16;
  };

  static Real pulseTrain(const Real t, const Real amplitude, const Real duration,
    const Real gap, const Index count)
  {
    if (t < 0.0 || duration <= 0.0 || count == 0)
      return 0.0;

    const Real period = duration + std::max<Real>(gap, 0.0);
    const Index pulse = static_cast<Index>(std::floor(t / period));

    if (count > 0 && pulse >= count)
      return 0.0;

    const Real localTime = t - static_cast<Real>(pulse) * period;
    if (localTime > duration)
      return 0.0;

    return amplitude * std::sin(Constants::pi() * localTime / duration);
  }

  static Math::SpatialPoint centroid(const LocalMesh& mesh, const Polytope& polytope)
  {
    Math::SpatialPoint c(mesh.getSpaceDimension());
    c.setZero();

    const auto& vertices = polytope.getVertices();
    for (const auto& v : vertices)
      c += mesh.getVertexCoordinates(v);

    c /= static_cast<Real>(vertices.size());
    return c;
  }

  /**
   * @brief Maps a uniform logical rectangle to a two-layer FSI strip.
   *
   * The interface row is forced to be exactly at y = Hf.  This avoids the
   * common bug where y = Hf does not coincide with a mesh row because
   * Hf / (Hf + Hs) differs from nfy / (nfy + nsy).
   */
  static void mapMeshToFSIStrip(
    LocalMesh& mesh, size_t nfy, size_t nsy, Real L, Real Hf, Real Hs)
  {
    Real xmin = std::numeric_limits<Real>::max();
    Real xmax = -std::numeric_limits<Real>::max();
    Real ymin = std::numeric_limits<Real>::max();
    Real ymax = -std::numeric_limits<Real>::max();

    for (auto it = mesh.getVertex(); it; ++it)
    {
      const auto x = mesh.getVertexCoordinates(it->getIndex());
      xmin = std::min(xmin, x.x());
      xmax = std::max(xmax, x.x());
      ymin = std::min(ymin, x.y());
      ymax = std::max(ymax, x.y());
    }

    const Real rInterface = static_cast<Real>(nfy) / static_cast<Real>(nfy + nsy);

    for (auto it = mesh.getVertex(); it; ++it)
    {
      auto x = mesh.getVertexCoordinates(it->getIndex());

      const Real rx = (x.x() - xmin) / (xmax - xmin);
      const Real ry = (x.y() - ymin) / (ymax - ymin);

      x(0) = L * rx;

      if (ry <= rInterface)
      {
        x(1) = Hf * ry / rInterface;
      }
      else
      {
        x(1) = Hf + Hs * (ry - rInterface) / (Real(1) - rInterface);
      }

      mesh.setVertexCoordinates(it->getIndex(), x);
    }

    mesh.flush();
  }

  template <class MeshType>
  static void saveReferenceVertices(
    const MeshType& mesh, std::vector<Math::SpatialPoint>& vertices)
  {
    vertices.resize(mesh.getVertexCount());

    for (auto it = mesh.getVertex(); it; ++it)
      vertices[it->getIndex()] = mesh.getVertexCoordinates(it->getIndex());
  }

  template <class MeshType, class FESType, class GridFunctionType>
  static void moveMeshWithVertexDisplacement(MeshType& mesh,
    const std::vector<Math::SpatialPoint>& referenceVertices,
    const FESType& displacementFES, const GridFunctionType& displacement)
  {
    assert(mesh.getVertexCount() == referenceVertices.size());
    assert(displacementFES.getVectorDimension() >= mesh.getSpaceDimension());

    const size_t dim = mesh.getSpaceDimension();

    for (auto it = mesh.getVertex(); it; ++it)
    {
      const Index vertex = it->getIndex();
      auto x = referenceVertices[vertex];

      for (Index c = 0; c < static_cast<Index>(dim); ++c)
        x(c) += displacement[displacementFES.getGlobalIndex({0, vertex}, c)];

      mesh.setVertexCoordinates(vertex, x);
    }

    mesh.flush();
  }

  static LocalMesh makeFSIMesh(
    size_t nx, size_t nfy, size_t nsy, Real L, Real Hf, Real Hs)
  {
    Mesh mesh;
    mesh = mesh.UniformGrid(Polytope::Type::Triangle, {nx + 1, nfy + nsy + 1});

    mapMeshToFSIStrip(mesh, nfy, nsy, L, Hf, Hs);

    mesh.getConnectivity().compute(1, 2);
    mesh.getConnectivity().compute(2, 1);

    constexpr Real eps = 1e-10;
    const Real yTop = Hf + Hs;

    for (auto it = mesh.getCell(); it; ++it)
    {
      const auto c = centroid(mesh, *it);
      if (c.y() < Hf)
        mesh.setAttribute(it.key(), Volume::Fluid);
      else
        mesh.setAttribute(it.key(), Volume::Solid);
    }

    /* Exterior boundary attributes. */
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto c = centroid(mesh, *it);

      if (std::abs(c.y()) < eps)
      {
        mesh.setAttribute(it.key(), Boundary::FluidWall);
      }
      else if (std::abs(c.x()) < eps && c.y() < Hf - eps)
      {
        mesh.setAttribute(it.key(), Boundary::Inlet);
      }
      else if (std::abs(c.x() - L) < eps && c.y() < Hf - eps)
      {
        mesh.setAttribute(it.key(), Boundary::Outlet);
      }
      else if (std::abs(c.x()) < eps && c.y() > Hf + eps)
      {
        mesh.setAttribute(it.key(), Boundary::SolidClampLeft);
      }
      else if (std::abs(c.x() - L) < eps && c.y() > Hf + eps)
      {
        mesh.setAttribute(it.key(), Boundary::SolidClampRight);
      }
      else if (std::abs(c.y() - yTop) < eps)
      {
        mesh.setAttribute(it.key(), Boundary::SolidFree);
      }
    }

    /* Internal interface facets.
     *
     * Faces touching x = 0 or x = L are left untagged. Their endpoint DOFs are
     * already governed by exterior essential conditions, so adding an FSI
     * identification there would over-constrain the correction system.
     */
    const size_t faceDim = mesh.getDimension() - 1;
    for (auto it = mesh.getFace(); it; ++it)
    {
      const auto c = centroid(mesh, *it);
      bool touchesExterior = false;
      for (const auto vertex : it->getVertices())
      {
        const auto x = mesh.getVertexCoordinates(vertex);
        touchesExterior =
          touchesExterior || std::abs(x.x()) < eps || std::abs(x.x() - L) < eps;
      }

      if (!touchesExterior && std::abs(c.y() - Hf) < eps)
        mesh.setAttribute({faceDim, it->getIndex()}, Boundary::FSI);
    }

    return mesh;
  }

  static MPIMesh makeMPIFSIStrip(const Rodin::Context::MPI& context, size_t nx,
    size_t nfy, size_t nsy, Real L, Real Hf, Real Hs)
  {
    const auto& comm = context.getCommunicator();

    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == RootRank)
    {
      LocalMesh local = makeFSIMesh(nx, nfy, nsy, L, Hf, Hs);

      const size_t D = local.getDimension();
      local.getConnectivity().compute(D, D);
      local.getConnectivity().compute(D, 0);
      local.getConnectivity().compute(D, D - 1);
      local.getConnectivity().compute(D - 1, D);
      local.getConnectivity().compute(D - 1, 0);
      local.getConnectivity().compute(D - 1, 1);
      local.getConnectivity().compute(1, 0);

#ifdef RODIN_USE_SCOTCH
      Scotch::Partitioner partitioner(local);
#else
      Geometry::BalancedCompactPartitioner partitioner(local);
#endif
      partitioner.partition(static_cast<size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(RootRank);
    }

    MPIMesh mesh = sharder.gather(RootRank);

    const size_t D = mesh.getDimension();
    mesh.getConnectivity().compute(D, D);
    mesh.getConnectivity().compute(D, 0);
    mesh.getConnectivity().compute(D, D - 1);
    mesh.getConnectivity().compute(D - 1, D);
    mesh.getConnectivity().compute(D - 1, 0);
    mesh.getConnectivity().compute(D - 1, 1);
    mesh.getConnectivity().compute(1, 0);
    mesh.reconcile(D - 1);
    if (D > 1)
      mesh.reconcile(1);

    return mesh;
  }
}

int main(int argc, char** argv)
{
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);

  const auto setPETScDefault = [](const char* name, const char* value) {
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr = PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name, &set);
    assert(ierr == PETSC_SUCCESS);
    if (!set)
    {
      ierr = PetscOptionsSetValue(PETSC_NULLPTR, name, value);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
  };

  setPETScDefault("-ksp_type", "preonly");
  setPETScDefault("-pc_type", "lu");
  setPETScDefault("-pc_factor_mat_solver_type", "mumps");
  // MUMPS ICNTL(20)=0 selects dense RHS handling.  In this distributed
  // monolithic FSI system the sparse RHS path caused breakdowns/segfaults
  // during the first Newton linear solve on multiple MPI ranks.
  setPETScDefault("-mat_mumps_icntl_20", "0");

  {
    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Rodin::Context::MPI context(env, world);
    const auto& comm = context.getCommunicator();
    const bool isRoot = comm.rank() == RootRank;

    PetscInt nxOpt = 48;
    PetscInt fluidNyOpt = 12;
    PetscInt solidNyOpt = 4;
    PetscInt ntOpt = 100;

    PetscReal finalTimeOpt = 1.0;
    PetscReal inletAmplitudeOpt = 1.25;
    PetscReal pulseDurationOpt = 0.18;
    PetscReal pulseGapOpt = 0.35;
    PetscInt pulseCountOpt = 1;

    PetscReal solidEOpt = 2.0e2;
    PetscReal solidNuOpt = 0.3;
    PetscReal solidDensityOpt = 5.0e-1;
    PetscReal solidRayleighAlphaOpt = 5.0e-2;
    PetscReal inactiveOpt = 1e-8;

    PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_nx", &nxOpt, PETSC_NULLPTR);
    PetscOptionsGetInt(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_fluid_ny", &fluidNyOpt, PETSC_NULLPTR);
    PetscOptionsGetInt(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_ny", &solidNyOpt, PETSC_NULLPTR);
    PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_Nt", &ntOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_T", &finalTimeOpt, PETSC_NULLPTR);

    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_inlet_amplitude",
      &inletAmplitudeOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_pulse_duration",
      &pulseDurationOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_pulse_gap", &pulseGapOpt, PETSC_NULLPTR);
    PetscOptionsGetInt(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_pulse_count", &pulseCountOpt, PETSC_NULLPTR);

    PetscOptionsGetReal(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_E", &solidEOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(
      PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_nu", &solidNuOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_density",
      &solidDensityOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_rayleigh_alpha",
      &solidRayleighAlphaOpt, PETSC_NULLPTR);
    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_inactive_regularization",
      &inactiveOpt, PETSC_NULLPTR);

    const size_t nx = static_cast<size_t>(std::max<PetscInt>(3, nxOpt));
    const size_t nfy = static_cast<size_t>(std::max<PetscInt>(2, fluidNyOpt));
    const size_t nsy = static_cast<size_t>(std::max<PetscInt>(1, solidNyOpt));
    const Index Nt = static_cast<Index>(std::max<PetscInt>(1, ntOpt));

    const Real L = 4.0;
    const Real Hf = 1.0;
    const Real Hs = 0.25;
    const Real T = static_cast<Real>(finalTimeOpt);
    const Real dt = T / static_cast<Real>(Nt);

    MPIMesh mesh = makeMPIFSIStrip(context, nx, nfy, nsy, L, Hf, Hs);
    const size_t dim = mesh.getSpaceDimension();

    std::vector<Math::SpatialPoint> referenceVertices;
    saveReferenceVertices(mesh, referenceVertices);

    /* Global spaces.
     *
     * Velocity and displacement use the same space: the solid relation
     * eta = dt u then holds without a projection error.
     */
    H1 uh(std::integral_constant<size_t, 2>{}, mesh, dim);
    H1 ph(std::integral_constant<size_t, 1>{}, mesh);
    H1 dh(std::integral_constant<size_t, 2>{}, mesh, dim);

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
    PETSc::Variational::GridFunction pOld(ph);
    PETSc::Variational::GridFunction etaOld(dh);
    PETSc::Variational::GridFunction dOld(dh);
    PETSc::Variational::GridFunction dReference(dh);

    PETSc::Variational::GridFunction meshVelocity(dh);
    PETSc::Variational::GridFunction inletVelocity(uh);

    // The solver works on the reference mesh; only the output sees it deformed.
    const auto writeDeformed = [&](const auto& write) {
      moveMeshWithVertexDisplacement(mesh, referenceVertices, dh, dState);
      write();
      dReference = Zero(dim);
      moveMeshWithVertexDisplacement(mesh, referenceVertices, dh, dReference);
    };

    uState.setName("FluidVelocity");
    pState.setName("FluidPressure");
    etaState.setName("DisplacementIncrement");
    dState.setName("Displacement");
    meshVelocity.setName("ALEMeshVelocity");

    uState = Zero(dim);
    pState = 0.0;
    etaState = Zero(dim);
    dState = Zero(dim);
    uOld = Zero(dim);
    pOld = 0.0;
    etaOld = Zero(dim);
    dOld = Zero(dim);
    meshVelocity = Zero(dim);
    inletVelocity = Zero(dim);

    IO::XDMF xdmf(comm, "out/MPI_BDF1_Monolithic_ALE_FSI", RootRank);
    auto grid = xdmf.grid("FSI");
    grid.setMesh(mesh, IO::XDMF::MeshPolicy::Transient);
    grid.add("velocity", uState);
    grid.add("pressure", pState);
    grid.add("displacement", dState);
    grid.add("mesh_velocity", meshVelocity);
    xdmf.write(0.0);

    const Real rhoF = 1.0;
    const Real muF = 0.02;

    const Real solidE = static_cast<Real>(solidEOpt);
    const Real solidNu = static_cast<Real>(solidNuOpt);
    const Real solidLambda = solidE * solidNu / ((1.0 + solidNu) * (1.0 - 2.0 * solidNu));
    const Real solidMu = solidE / (2.0 * (1.0 + solidNu));
    const Real rhoS = static_cast<Real>(solidDensityOpt);
    const Real solidRayleighAlpha = static_cast<Real>(solidRayleighAlphaOpt);
    const Real inactive = static_cast<Real>(inactiveOpt);

    Solid::NeoHookean law(solidLambda, solidMu);

    Solid::InternalVirtualWorkTangent solidTangent(law, deta, v, dState);
    Solid::InternalVirtualWorkResidual solidInternal(law, v, dState);

    const Examples::ALE::ReferenceFluidState fluid{std::cref(uState), std::cref(uOld),
      std::cref(pState), std::cref(dState), std::cref(dOld), rhoF, muF, dt};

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

    /* Backflow stabilization rho / 2 max(-u.n, 0) u.v on the outlet.
     *
     * The mesh is fixed on the outlet, so its reference and current normal
     * fluxes coincide and the mesh velocity vanishes there.
     */
    auto n = BoundaryNormal(mesh);
    const auto backflow = Max(-Dot(uState, n), 0.0);
    RealFunction isBackflow(
      [&](const Point& x) -> Real { return Dot(uState, n).getValue(x) < 0 ? 1.0 : 0.0; });

    /* Relative weight of the ALE extension in the displacement rows.
     *
     * The interface rows balance it against the solid mass, which scales as
     * h^2 / dt. The value makes the resulting kinematic error negligible with
     * respect to the Newton tolerance and stays above roundoff.
     */
    constexpr Real aleScale = 1e-10;

    const Real solidInertia = rhoS / dt + solidRayleighAlpha * rhoS;

    Problem fsi(du, dp, deta, v, q, z);

    fsi =
      /* ALE Navier--Stokes on the reference fluid domain. */
      fluidVU.over(Volume::Fluid) + fluidVP.over(Volume::Fluid) +
      fluidVD.over(Volume::Fluid) + fluidQU.over(Volume::Fluid) +
      fluidQD.over(Volume::Fluid) + fluidV.over(Volume::Fluid) +
      fluidQ.over(Volume::Fluid) +
      BoundaryIntegral(0.5 * rhoF * backflow * Dot(du, v)).over(Boundary::Outlet) -
      BoundaryIntegral(0.5 * rhoF * isBackflow * Dot(Dot(du, n) * uState, v))
        .over(Boundary::Outlet) +
      BoundaryIntegral(0.5 * rhoF * Dot(backflow * uState, v)).over(Boundary::Outlet)

      /* Solid momentum, tested with the same function as the fluid momentum. */
      + solidInertia * Integral(du, v).over(Volume::Solid) +
      solidTangent.over(Volume::Solid) +
      solidInertia * Integral(uState, v).over(Volume::Solid) -
      (rhoS / dt) * Integral(uOld, v).over(Volume::Solid) +
      solidInternal.over(Volume::Solid)

      /* Solid kinematics and ALE extension. */
      + (1.0 / dt) * Integral(deta, z).over(Volume::Solid) -
      Integral(du, z).over(Volume::Solid) +
      (1.0 / dt) * Integral(etaState, z).over(Volume::Solid) -
      Integral(uState, z).over(Volume::Solid) +
      aleScale * Integral(Jacobian(deta), Jacobian(z)).over(Volume::Fluid) +
      aleScale * Integral(Jacobian(etaState), Jacobian(z)).over(Volume::Fluid)

      /* Inactive pressure in the solid. */
      + inactive * Integral(dp, q).over(Volume::Solid) +
      inactive * Integral(pState, q).over(Volume::Solid)

      /* Essential conditions of the corrections. */
      + DirichletBC(du, inletVelocity - uState).on(Boundary::Inlet) +
      DirichletBC(du, -uState)
        .on(Boundary::FluidWall, Boundary::SolidClampLeft, Boundary::SolidClampRight) +
      DirichletBC(deta, -etaState)
        .on(Boundary::Inlet, Boundary::Outlet, Boundary::FluidWall,
          Boundary::SolidClampLeft, Boundary::SolidClampRight);

    fsi.assemble().setFieldSplits();

    Solver::KSP ksp(fsi);
    Solver::SNES snes(ksp);

    snes.setTolerances(1e-10, 1e-8, 1e-10, 30, 10000);

    snes.setStateUpdate([&](const PETSc::Math::Vector& state) {
      uState.setData(state, fsi.getFieldOffset(0, uState.getData()));
      pState.setData(state, fsi.getFieldOffset(1, pState.getData()));
      etaState.setData(state, fsi.getFieldOffset(2, etaState.getData()));

      dState = dOld + etaState;
      meshVelocity = (1.0 / dt) * etaState;
    });

    Real t = 0.0;

    for (Index step = 1; step <= Nt; ++step)
    {
      t += dt;

      inletVelocity = VectorFunction(dim, [&](const Point& x) {
        const Real y = std::clamp(x.y(), 0.0, Hf);
        const Real profile = 4.0 * y * (Hf - y) / (Hf * Hf);
        const Real amplitude = pulseTrain(t, static_cast<Real>(inletAmplitudeOpt),
          static_cast<Real>(pulseDurationOpt), static_cast<Real>(pulseGapOpt),
          static_cast<Index>(pulseCountOpt));

        Math::SpatialVector<Real> value(dim);
        value.setZero();
        value(0) = amplitude * profile;
        return value;
      });

      // Initial Newton guess: repeat the previous displacement increment.
      uState = uOld;
      pState = pOld;
      etaState = etaOld;
      dState = dOld + etaState;
      meshVelocity = (1.0 / dt) * etaState;

      if (isRoot)
      {
        Alert::Info() << "MPI monolithic BDF1 ALE FSI step " << step << " / " << Nt
                      << Alert::Raise;
      }

      snes.solve();

      if (!snes.converged())
      {
        Alert::MemberFunctionException("MPI_BDF1_Monolithic_ALE_FSI", "main")
          << "SNES failed to converge at step " << step << Alert::Raise;
      }

      uOld.setData(uState.getData());
      pOld.setData(pState.getData());
      etaOld.setData(etaState.getData());
      dOld.setData(dState.getData());

      writeDeformed([&]() { xdmf.write(t); });
      xdmf.flush();
    }
  }

  PetscFinalize();
  return 0;
}

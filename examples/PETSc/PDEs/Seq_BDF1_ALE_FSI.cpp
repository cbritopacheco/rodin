/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example Time-dependent ALE FSI with semi-implicit Dirichlet-Neumann coupling
 *
 * The scheme follows the semi-implicit projection coupling of
 *
 *   M. A. Fernandez, J.-F. Gerbeau, C. Grandmont, "A projection semi-implicit
 *   scheme for the coupling of an elastic structure with an incompressible
 *   fluid", Int. J. Numer. Meth. Engng 69 (2007).
 *
 * A fully explicit Dirichlet-Neumann scheme is unstable here for every time
 * step: the structure is as light as the fluid, and the added mass of the
 * incompressible fluid acts on the structure with a delay. The cure is to treat
 * the pressure stress implicitly and everything else explicitly.
 *
 * Geometry convention:
 *
 *   solidMesh        reference solid mesh, used for hyperelastic assembly
 *   fluidMesh        current ALE fluid mesh, used for fluid assembly
 *   solidOutputMesh  moved solid mesh, used only for XDMF output
 *
 * One time step computes
 *
 * 1. Geometry. The known interface position d^n is extended harmonically into
 *    the fluid, so the interface moves with v^n. A higher-order extrapolation
 *    would make the inertia of the viscous step act as an explicit added mass
 *    of larger magnitude and destabilise light walls. The P1 extension is the
 *    motion that
 *    the vertices perform, so the mesh velocity w satisfies the discrete
 *    geometric conservation law of MeshStepGeometry.h.
 *
 * 2. ALE advection-viscous step. Find ut with ut = w on the interface:
 *
 *      rho r / dt (ut - ut^n, v) + (r grad p^n, v)
 *      + rho ((ut^n - w^) . grad ut + div(ut^n) ut / 2, v)
 *      + 2 mu (eps(ut), eps(v)) = 0.
 *
 * 3. Projection-solid coupling, iterated to convergence:
 *
 *      dt / rho (grad p, grad q) + <p, q> / alpha
 *        = -(div ut, q) + <(ut - v_s) . n, q> + <p_prev, q> / alpha
 *
 *    followed by the solid with the load
 *
 *      <p n, z> - R(z),
 *
 *    where R(z) is the residual of step 2 on the interface. This variational
 *    traction is the discrete reaction of the fluid: it includes the area change
 *    and needs neither nodal gradients nor their projection.
 *
 * Each step assembles and factorizes every matrix once. The coupling iteration
 * corrects the solid with that tangent and is accelerated by Anderson's method,
 * which also removes the error of the frozen tangent.
 *
 * The Robin term vanishes at convergence, where v_s . n is the flux of the
 * projected velocity. It only accelerates the iteration; alpha is the impedance
 * of the wall over one time step. Robin conditions for this scheme are analysed
 * in Astorino, Chouly, Fernandez, SIAM J. Sci. Comput. 31 (2009).
 *
 * Stability. The inertia of the fluid cells next to the interface stays
 * explicit, so the scheme needs rhoS Hs >= C rhoF h with h the fluid cell size:
 * refine the fluid when the time step is small and the wall light. With the
 * default data, 6 fluid layers lose stability at dt = 0.0025 and 12 do not.
 *
 * The displacement converges to that of Seq_BDF1_ALE_FSI_Monolithic.cpp under
 * mesh refinement at fixed dt.
 *
 * Visualization note: the solid mesh written to XDMF is already moved. Do not
 * apply "Warp By Vector" to SolidDisplacement in addition.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <Eigen/QR>

#include <Rodin/Types.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include <Rodin/PETSc.h>

#include "MeshStepGeometry.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Math;
using namespace Rodin::Solver;
using namespace Rodin::Variational;

namespace
{
  using LocalMesh = Mesh<Context::Local>;

  struct FluidBoundary
  {
      static constexpr Attribute Inlet = 1;
      static constexpr Attribute Outlet = 2;
      static constexpr Attribute Wall = 3;
      static constexpr Attribute FSI = 4;
  };

  struct SolidBoundary
  {
      static constexpr Attribute FSI = 11;
      static constexpr Attribute ClampLeft = 12;
      static constexpr Attribute ClampRight = 13;
      static constexpr Attribute Free = 14;
  };

  struct InterfaceSegment
  {
      Index fluid;
      Index solid;
      Real xmin;
      Real xmax;
  };

  struct InterfaceMap
  {
    std::unordered_map<Index, Index> fluidToSolid;
    std::vector<InterfaceSegment> segments;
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

    const Real pi = Constants::pi();

    return amplitude * std::sin(pi * localTime / duration);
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

  static std::pair<Real, Real> segmentXRange(
    const LocalMesh& mesh, const Polytope& segment)
  {
    const auto& vertices = segment.getVertices();

    const Real x0 = mesh.getVertexCoordinates(vertices[0]).x();
    const Real x1 = mesh.getVertexCoordinates(vertices[1]).x();

    return {std::min(x0, x1), std::max(x0, x1)};
  }

  static void mapMeshToBox(LocalMesh& mesh, Real L, Real H, Real y0)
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

    for (auto it = mesh.getVertex(); it; ++it)
    {
      auto x = mesh.getVertexCoordinates(it->getIndex());

      x(0) = L * (x.x() - xmin) / (xmax - xmin);
      x(1) = y0 + H * (x.y() - ymin) / (ymax - ymin);

      mesh.setVertexCoordinates(it->getIndex(), x);
    }

    mesh.flush();
  }

  static LocalMesh makeStripMesh(size_t nx, size_t ny, Real L, Real H, Real y0)
  {
    Mesh mesh;

    mesh = mesh.UniformGrid(Polytope::Type::Triangle, {nx + 1, ny + 1});

    mapMeshToBox(mesh, L, H, y0);

    mesh.getConnectivity().compute(1, 2);

    return mesh;
  }

  static void labelFluidBoundaries(LocalMesh& mesh, Real L, Real H)
  {
    constexpr Real eps = 1e-10;

    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto c = centroid(mesh, *it);

      if (std::abs(c.x()) < eps)
        mesh.setAttribute(it.key(), FluidBoundary::Inlet);
      else if (std::abs(c.x() - L) < eps)
        mesh.setAttribute(it.key(), FluidBoundary::Outlet);
      else if (std::abs(c.y()) < eps)
        mesh.setAttribute(it.key(), FluidBoundary::Wall);
      else if (std::abs(c.y() - H) < eps)
        mesh.setAttribute(it.key(), FluidBoundary::FSI);
    }
  }

  static void labelSolidBoundaries(LocalMesh& mesh, Real L, Real Hf, Real Hs)
  {
    constexpr Real eps = 1e-10;
    const Real yTop = Hf + Hs;

    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto c = centroid(mesh, *it);

      if (std::abs(c.y() - Hf) < eps)
        mesh.setAttribute(it.key(), SolidBoundary::FSI);
      else if (std::abs(c.x()) < eps)
        mesh.setAttribute(it.key(), SolidBoundary::ClampLeft);
      else if (std::abs(c.x() - L) < eps)
        mesh.setAttribute(it.key(), SolidBoundary::ClampRight);
      else if (std::abs(c.y() - yTop) < eps)
        mesh.setAttribute(it.key(), SolidBoundary::Free);
    }
  }

  static InterfaceMap buildInterfaceMap(
    const LocalMesh& fluidReferenceMesh, const LocalMesh& solidReferenceMesh)
  {
    InterfaceMap map;
    std::map<long long, Index> solidByMidpoint;

    auto key = [](Real x) -> long long {
      return static_cast<long long>(std::llround(1e12 * x));
    };

    for (auto it = solidReferenceMesh.getBoundary(); it; ++it)
    {
      if (it->getAttribute() != SolidBoundary::FSI)
        continue;

      solidByMidpoint.emplace(key(centroid(solidReferenceMesh, *it).x()), it->getIndex());
    }

    for (auto it = fluidReferenceMesh.getBoundary(); it; ++it)
    {
      if (it->getAttribute() != FluidBoundary::FSI)
        continue;

      const auto c = centroid(fluidReferenceMesh, *it);
      const auto found = solidByMidpoint.find(key(c.x()));

      if (found == solidByMidpoint.end())
        throw std::runtime_error("Failed to match a fluid interface segment.");

      const Index fluidFace = it->getIndex();
      const Index solidFace = found->second;

      map.fluidToSolid.emplace(fluidFace, solidFace);

      const auto [xmin, xmax] = segmentXRange(fluidReferenceMesh, *it);
      map.segments.push_back({fluidFace, solidFace, xmin, xmax});
    }

    std::sort(map.segments.begin(), map.segments.end(),
      [](const InterfaceSegment& a, const InterfaceSegment& b) {
        return a.xmin < b.xmin;
      });

    return map;
  }

  static Point forwardFluidPointToSolid(
    const Point& p, const LocalMesh& solidReferenceMesh, const InterfaceMap& map)
  {
    const auto found = map.fluidToSolid.find(p.getPolytope().getIndex());

    if (found == map.fluidToSolid.end())
      throw std::runtime_error("Fluid point is not on a mapped FSI face.");

    auto solidFace = solidReferenceMesh.getFace(found->second);

    Point q(p);
    q.setPolytope(*solidFace);

    return q;
  }

  /**
   * @brief Pairs the interface degrees of freedom of two nodal P2 spaces.
   * @returns Matching lists (fluid, solid) without repetition.
   */
  template <class FluidFES, class SolidFES>
  static std::pair<std::vector<PetscInt>, std::vector<PetscInt>> buildInterfaceTrace(
    const FluidFES& fluidFES, const SolidFES& solidFES, const InterfaceMap& map)
  {
    const auto collect = [](const auto& fes, Index face) {
      const auto& mesh = fes.getMesh();
      const auto polytope = mesh.getFace(face);
      const auto& nodes = H1Element<2, Real>::getNodes(polytope->getGeometry());
      const size_t dim = fes.getVectorDimension();
      std::vector<std::pair<Real, Index>> entries;
      for (size_t a = 0; a < nodes.size(); ++a)
        entries.emplace_back(Point(*polytope, nodes[a]).x(), a * dim);
      // Matching faces share their nodes, not necessarily their orientation.
      std::sort(entries.begin(), entries.end());
      std::vector<Index> dofs;
      for (const auto& [x, local] : entries)
      {
        for (size_t c = 0; c < dim; ++c)
          dofs.push_back(fes.getGlobalIndex({mesh.getDimension() - 1, face}, local + c));
      }
      return dofs;
    };

    std::map<Index, Index> unique;
    for (const auto& segment : map.segments)
    {
      const auto fluidDOFs = collect(fluidFES, segment.fluid);
      const auto solidDOFs = collect(solidFES, segment.solid);
      for (size_t i = 0; i < fluidDOFs.size(); ++i)
        unique.emplace(fluidDOFs[i], solidDOFs[i]);
    }
    std::pair<std::vector<PetscInt>, std::vector<PetscInt>> trace;
    for (const auto& [fluidDOF, solidDOF] : unique)
    {
      trace.first.push_back(static_cast<PetscInt>(fluidDOF));
      trace.second.push_back(static_cast<PetscInt>(solidDOF));
    }
    return trace;
  }

  /// @brief Collects the degrees of freedom on boundary faces, without repetition.
  template <class FES>
  static std::vector<PetscInt> getBoundaryDOFs(
    const FES& fes, const FlatSet<Attribute>& attributes)
  {
    const auto& mesh = fes.getMesh();
    std::set<PetscInt> dofs;
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto attribute = it->getAttribute();
      if (!attribute || !attributes.count(*attribute))
        continue;
      for (const auto dof : fes.getDOFs(it->getDimension(), it->getIndex()))
        dofs.insert(static_cast<PetscInt>(dof));
    }
    return {dofs.begin(), dofs.end()};
  }

  /// @brief Reads selected entries of a sequential vector.
  static std::vector<PetscScalar> getEntries(::Vec x, const std::vector<PetscInt>& dofs)
  {
    std::vector<PetscScalar> values(dofs.size());
    [[maybe_unused]] const PetscErrorCode ierr =
      VecGetValues(x, static_cast<PetscInt>(dofs.size()), dofs.data(), values.data());
    assert(ierr == PETSC_SUCCESS);
    return values;
  }

  /// @brief Writes selected entries of a sequential vector.
  static void setEntries(::Vec x, const std::vector<PetscInt>& dofs,
    const std::vector<PetscScalar>& values, ::InsertMode mode)
  {
    assert(dofs.size() == values.size());
    [[maybe_unused]] PetscErrorCode ierr = VecSetValues(
      x, static_cast<PetscInt>(dofs.size()), dofs.data(), values.data(), mode);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecAssemblyBegin(x);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecAssemblyEnd(x);
    assert(ierr == PETSC_SUCCESS);
  }

  static Point pointOnVertex(const LocalMesh& mesh, Index vi)
  {
    auto v = mesh.getVertex(vi);

    Math::SpatialPoint rc(1);
    rc.setZero();

    return Point(*v, rc);
  }

  static void saveReferenceVertices(
    const LocalMesh& mesh, std::vector<Math::SpatialPoint>& vertices)
  {
    vertices.resize(mesh.getVertexCount());

    for (auto it = mesh.getVertex(); it; ++it)
      vertices[it->getIndex()] = mesh.getVertexCoordinates(it->getIndex());
  }

  static void restoreMesh(
    LocalMesh& mesh, const std::vector<Math::SpatialPoint>& referenceVertices)
  {
    for (auto it = mesh.getVertex(); it; ++it)
    {
      const Index vi = it->getIndex();
      mesh.setVertexCoordinates(vi, referenceVertices[vi]);
    }

    mesh.flush();
  }

  template <class GridFunctionType>
  static void moveMeshWithDisplacement(LocalMesh& mesh, const LocalMesh& referenceMesh,
    const std::vector<Math::SpatialPoint>& referenceVertices,
    const GridFunctionType& displacement)
  {
    for (auto it = mesh.getVertex(); it; ++it)
    {
      const Index vi = it->getIndex();

      auto x = referenceVertices[vi];

      const Point p = pointOnVertex(referenceMesh, vi);
      x += displacement(p);

      mesh.setVertexCoordinates(vi, x);
    }

    mesh.flush();
  }
}

int main(int argc, char** argv)
{
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);

  PetscInt nxOpt = 48;
  PetscInt fluidNyOpt = 12;
  PetscInt solidNyOpt = 12;
  PetscInt ntOpt = 100;

  PetscReal finalTimeOpt = 1.0;

  PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_nx", &nxOpt, PETSC_NULLPTR);
  PetscOptionsGetInt(
    PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_fluid_ny", &fluidNyOpt, PETSC_NULLPTR);
  PetscOptionsGetInt(
    PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_ny", &solidNyOpt, PETSC_NULLPTR);
  PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_Nt", &ntOpt, PETSC_NULLPTR);
  PetscOptionsGetReal(
    PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_T", &finalTimeOpt, PETSC_NULLPTR);

  PetscReal backflowStabilizationScaleOpt = 1.0;
  PetscReal inletAmplitudeOpt = 1.25;
  PetscReal pulseDurationOpt = 0.18;
  PetscReal pulseGapOpt = 0.35;
  PetscInt pulseCountOpt = 1;
  PetscReal solidEOpt = 2.0e2;
  PetscReal solidNuOpt = 0.3;
  PetscReal solidDensityOpt = 5.0e-1;
  PetscReal solidRayleighAlphaOpt = 5.0e-2;
  PetscReal solidRayleighBetaOpt = 2.5e-4;
  // Relative change of the interface velocity between coupling iterations.
  PetscReal couplingToleranceOpt = 1e-8;
  PetscInt couplingMaxItOpt = 100;

  PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_backflow_stabilization_scale",
    &backflowStabilizationScaleOpt, PETSC_NULLPTR);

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

  PetscOptionsGetReal(
    PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_density", &solidDensityOpt, PETSC_NULLPTR);

  PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_rayleigh_alpha",
    &solidRayleighAlphaOpt, PETSC_NULLPTR);

  PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_damping",
    &solidRayleighAlphaOpt, PETSC_NULLPTR);

  PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_solid_rayleigh_beta",
    &solidRayleighBetaOpt, PETSC_NULLPTR);

  PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_coupling_tolerance",
    &couplingToleranceOpt, PETSC_NULLPTR);

  PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, "-fsi_coupling_max_it",
    &couplingMaxItOpt, PETSC_NULLPTR);

  const size_t nx = static_cast<size_t>(std::max<PetscInt>(2, nxOpt));
  const size_t fluidNy = static_cast<size_t>(std::max<PetscInt>(2, fluidNyOpt));
  const size_t solidNy = static_cast<size_t>(std::max<PetscInt>(1, solidNyOpt));
  const Index Nt = static_cast<Index>(std::max<PetscInt>(1, ntOpt));

  const Real L = 4.0;
  const Real Hf = 1.0;
  const Real Hs = 0.25;

  const Real T = static_cast<Real>(finalTimeOpt);
  const Real dt = T / static_cast<Real>(Nt);

  {
    /*
     * Meshes.
     *
     * fluidMesh is mutable/current.
     * solidMesh remains reference.
     * solidOutputMesh is only for XDMF output.
     */
    LocalMesh fluidMesh = makeStripMesh(nx, fluidNy, L, Hf, 0.0);
    LocalMesh solidMesh = makeStripMesh(nx, solidNy, L, Hs, Hf);
    LocalMesh solidOutputMesh = solidMesh;

    labelFluidBoundaries(fluidMesh, L, Hf);
    labelSolidBoundaries(solidMesh, L, Hf, Hs);
    labelSolidBoundaries(solidOutputMesh, L, Hf, Hs);

    std::vector<Math::SpatialPoint> fluidReferenceVertices;
    std::vector<Math::SpatialPoint> solidReferenceVertices;

    saveReferenceVertices(fluidMesh, fluidReferenceVertices);
    saveReferenceVertices(solidMesh, solidReferenceVertices);

    const InterfaceMap interfaceMap = buildInterfaceMap(fluidMesh, solidMesh);

    const size_t dim = fluidMesh.getSpaceDimension();

    /*
     * Function spaces.
     */
    H1 uh(std::integral_constant<size_t, 2>{}, fluidMesh, dim);
    H1 ph(std::integral_constant<size_t, 1>{}, fluidMesh);
    P1 dfh(fluidMesh, dim);

    // The trace matches the fluid velocity, and P2 avoids bending locking.
    H1 solidVh(std::integral_constant<size_t, 2>{}, solidMesh, dim);
    H1 solidOutputVh(std::integral_constant<size_t, 2>{}, solidOutputMesh, dim);

    /*
     * Fluid unknowns.
     */
    PETSc::Variational::TrialFunction u(uh);
    PETSc::Variational::TrialFunction p(ph);
    PETSc::Variational::TrialFunction d(dfh);

    u.setName("FluidVelocity");
    p.setName("FluidPressure");
    d.setName("ALEDisplacementTrial");

    PETSc::Variational::TestFunction v(uh);
    PETSc::Variational::TestFunction q(ph);
    PETSc::Variational::TestFunction z(dfh);

    PETSc::Variational::GridFunction uOld(uh);
    PETSc::Variational::GridFunction pOld(ph);
    PETSc::Variational::GridFunction pPrevious(ph);
    PETSc::Variational::GridFunction inletVelocity(uh);
    PETSc::Variational::GridFunction wallVelocity(uh);
    PETSc::Variational::GridFunction meshVelocity(dfh);
    PETSc::Variational::GridFunction fluidDisplacement(dfh);
    PETSc::Variational::GridFunction fluidDisplacementOld(dfh);

    meshVelocity.setName("ALEMeshVelocity");
    fluidDisplacement.setName("FluidALEDisplacement");

    uOld = Zero(dim);
    pOld = 0.0;
    pPrevious = 0.0;
    inletVelocity = Zero(dim);
    wallVelocity = Zero(dim);
    meshVelocity = Zero(dim);
    fluidDisplacement = Zero(dim);
    fluidDisplacementOld = Zero(dim);

    /*
     * Solid assembly fields on reference solidMesh.
     */
    PETSc::Variational::GridFunction solidDisplacement(solidVh);
    PETSc::Variational::GridFunction solidDisplacementOld(solidVh);
    PETSc::Variational::GridFunction solidVelocity(solidVh);
    PETSc::Variational::GridFunction solidVelocityOld(solidVh);

    solidDisplacement.setName("SolidDisplacement");
    solidVelocity.setName("SolidVelocity");

    const auto zero = Zero(dim);

    solidDisplacement = zero;
    solidDisplacementOld = zero;
    solidVelocity = zero;
    solidVelocityOld = zero;

    /*
     * Solid output fields on solidOutputMesh.
     *
     * These are necessary because XDMF requires the attribute mesh to match
     * the grid mesh.
     */
    PETSc::Variational::GridFunction solidOutputDisplacement(solidOutputVh);
    PETSc::Variational::GridFunction solidOutputVelocity(solidOutputVh);

    solidOutputDisplacement.setName("SolidDisplacement");
    solidOutputVelocity.setName("SolidVelocity");

    solidOutputDisplacement = zero;
    solidOutputVelocity = zero;

    /*
     * XDMF output.
     */
    IO::XDMF xdmf("out/BDF1_ALE_FSI_SemiImplicit");

    auto fluidGrid = xdmf.grid("Fluid");
    fluidGrid.setMesh(fluidMesh, IO::XDMF::MeshPolicy::Transient);
    fluidGrid.add("velocity", u.getSolution());
    fluidGrid.add("pressure", p.getSolution());
    fluidGrid.add("mesh_velocity", meshVelocity);
    fluidGrid.add("ale_displacement", fluidDisplacement);

    auto solidGrid = xdmf.grid("Solid");
    solidGrid.setMesh(solidOutputMesh, IO::XDMF::MeshPolicy::Transient);
    solidGrid.add(solidOutputDisplacement);
    solidGrid.add(solidOutputVelocity);

    solidOutputDisplacement.setData(solidDisplacement.getData());
    solidOutputVelocity.setData(solidVelocity.getData());

    xdmf.write(0.0).flush();

    /*
     * Parameters.
     */
    const Real rhoF = 1.0;
    const Real muF = 0.02;

    const Real solidE = static_cast<Real>(solidEOpt);
    const Real solidNu = static_cast<Real>(solidNuOpt);

    const Real solidLambda = solidE * solidNu / ((1.0 + solidNu) * (1.0 - 2.0 * solidNu));

    const Real solidMu = solidE / (2.0 * (1.0 + solidNu));

    const Real rhoS = static_cast<Real>(solidDensityOpt);
    const Real solidRayleighAlpha = static_cast<Real>(solidRayleighAlphaOpt);

    const Real solidRayleighBeta = static_cast<Real>(solidRayleighBetaOpt);

    const Real solidMassCoeff = rhoS / (dt * dt) + solidRayleighAlpha * rhoS / dt;

    Solid::NeoHookean law(solidLambda, solidMu);

    auto n = BoundaryNormal(fluidMesh);

    VectorFunction interfaceDisplacement(
      dim, [&](const Point& xf) -> Math::SpatialVector<Real> {
        return solidDisplacementOld.getValue(
          forwardFluidPointToSolid(xf, solidMesh, interfaceMap));
      });

    /*
     * Harmonic extension on the reference mesh.
     *
     * Its matrix never changes, so later steps update only the boundary data and
     * keep the factorization.
     */
    Problem ale(d, z);
    ale = Integral(Jacobian(d), Jacobian(z)) +
      DirichletBC(d, Zero(dim))
        .on(FluidBoundary::Inlet, FluidBoundary::Outlet, FluidBoundary::Wall) +
      DirichletBC(d, interfaceDisplacement).on(FluidBoundary::FSI);
    ale.assemble();
    Solver::KSP aleSolver(ale);

    /*
     * Factors of the discrete geometric conservation law on the new mesh.
     */
    const auto meshStep = [&](const Point& x) {
      return Examples::ALE::MeshStepGeometry(Jacobian(meshVelocity).getValue(x), dt);
    };
    RealFunction oldVolume([&](const Point& x) { return meshStep(x).getVolumeRatio(); });
    // Inertia and half the divergence of the transport share one assembly sweep.
    const auto reaction = (rhoF / dt) * oldVolume + (0.5 * rhoF) * Div(uOld);
    VectorFunction transport(dim, [&](const Point& x) -> Math::SpatialVector<Real> {
      Math::SpatialVector<Real> a = uOld.getValue(x);
      a -= meshStep(x).getTransport(meshVelocity.getValue(x));
      return a;
    });
    VectorFunction oldPressureGradient(
      dim, [&](const Point& x) -> Math::SpatialVector<Real> {
        return meshStep(x).getOldGradientDensity(Grad(pOld).getValue(x));
      });

    const auto explicitForce = (rhoF / dt) * oldVolume * uOld - oldPressureGradient;

    const Real backflowScale = static_cast<Real>(backflowStabilizationScaleOpt);
    const auto backflow = Max(-Dot(uOld, n), 0.0);

    /*
     * ALE advection-viscous step.
     */
    /* The geometric factors report no polynomial degree, so the automatic
     * quadrature would ignore them. On affine cells they are constant for a P1
     * motion and the highest degree is that of the convective term.
     */
    constexpr size_t convectionOrder = 5;
    auto reactionTerm = Integral(reaction * Dot(u, v));
    auto convectionTerm = Integral(Dot(Mult(Jacobian(u), transport), v));
    auto explicitTerm = Integral(explicitForce, v);
    reactionTerm.setOrder(convectionOrder);
    convectionTerm.setOrder(convectionOrder);
    explicitTerm.setOrder(convectionOrder);

    Problem viscous(u, v);
    viscous = reactionTerm + rhoF * convectionTerm +
      muF * Integral(Jacobian(u) + Transpose(Jacobian(u)), Jacobian(v)) +
      backflowScale *
        BoundaryIntegral(0.5 * rhoF * backflow * Dot(u, v)).over(FluidBoundary::Outlet) -
      explicitTerm + DirichletBC(u, inletVelocity).on(FluidBoundary::Inlet) +
      DirichletBC(u, Zero(dim)).on(FluidBoundary::Wall) +
      DirichletBC(u, meshVelocity).on(FluidBoundary::FSI);

    /*
     * Residual of the advection-viscous step. Its interface entries are the
     * discrete reaction of the wall.
     */
    const auto& uNew = u.getSolution();
    PETSc::Variational::LinearForm viscousReaction(v);
    auto inertialReaction = Integral(
      reaction * uNew + rhoF * Mult(Jacobian(uNew), transport) - explicitForce, v);
    inertialReaction.setOrder(convectionOrder);
    viscousReaction = inertialReaction +
      muF * Integral(Jacobian(uNew) + Transpose(Jacobian(uNew)), Jacobian(v));

    /*
     * Pressure projection with the Robin condition of the wall.
     *
     * The impedance is that of a slab of thickness Hs, free on top, under
     * backward Euler: Z = R tanh(Hs / l), where l is the distance travelled by a
     * compression wave in one step. It tends to the wall inertia rhoS Hs / dt for
     * large steps and to the wave impedance for small ones. The wall inertia
     * alone overestimates it when l < Hs, and the iteration then diverges.
     */
    const Real wallMass = rhoS * (1.0 / dt + solidRayleighAlpha);
    const Real wallModulus = (solidLambda + 2.0 * solidMu) * (dt + solidRayleighBeta);
    const Real impedance = std::sqrt(wallMass * wallModulus) *
      std::tanh(Hs * std::sqrt(wallMass / wallModulus));
    Problem projection(p, q);
    projection = (dt / rhoF) * Integral(Grad(p), Grad(q)) +
      (1.0 / impedance) * BoundaryIntegral(p, q).over(FluidBoundary::FSI) -
      BoundaryIntegral((1.0 / impedance) * pPrevious - Dot(wallVelocity, n), q)
        .over(FluidBoundary::FSI) +
      DirichletBC(p, RealFunction(0.0)).on(FluidBoundary::Outlet);

    // Part of the projection load that does not change within the step.
    PETSc::Variational::LinearForm viscousFlux(q);
    viscousFlux = BoundaryIntegral(Dot(uNew, n), q).over(FluidBoundary::FSI) +
      Integral(-1.0 * Div(uNew), q);

    PETSc::Variational::LinearForm pressureLoad(v);
    pressureLoad = BoundaryIntegral(p.getSolution() * n, v).over(FluidBoundary::FSI);

    /*
     * Solid problem on its reference mesh. The Rayleigh term is the backward
     * difference of the internal force.
     */
    PETSc::Variational::TrialFunction du(solidVh);
    PETSc::Variational::TestFunction w(solidVh);

    const Real internalScale = 1.0 + solidRayleighBeta / dt;
    const Solid::InternalVirtualWorkTangent solidTangent(law, du, w, solidDisplacement);
    const Solid::InternalVirtualWorkResidual solidInternal(law, w, solidDisplacement);
    const Solid::InternalVirtualWorkResidual solidInternalOld(
      law, w, solidDisplacementOld);

    Problem solid(du, w);
    solid = internalScale * solidTangent + solidMassCoeff * Integral(du, w) +
      internalScale * solidInternal + solidMassCoeff * Integral(solidDisplacement, w) +
      DirichletBC(du, Zero(dim)).on(SolidBoundary::ClampLeft, SolidBoundary::ClampRight);

    // Part of the solid load that does not change within the step.
    PETSc::Variational::LinearForm solidHistory(w);
    solidHistory =
      Integral(
        solidMassCoeff * solidDisplacementOld + (rhoS / dt) * solidVelocityOld, w) +
      (solidRayleighBeta / dt) * solidInternalOld;

    const auto [fluidTrace, solidTrace] = buildInterfaceTrace(uh, solidVh, interfaceMap);
    const auto pressureTrace = getBoundaryDOFs(ph, {FluidBoundary::FSI});

    // Loads added after the elimination must vanish on the constrained rows.
    const auto clampedDOFs =
      getBoundaryDOFs(solidVh, {SolidBoundary::ClampLeft, SolidBoundary::ClampRight});
    const auto outletDOFs = getBoundaryDOFs(ph, {FluidBoundary::Outlet});
    const std::vector<PetscScalar> clampedZeros(clampedDOFs.size(), 0.0);
    const std::vector<PetscScalar> outletZeros(outletDOFs.size(), 0.0);

    const auto addLoad = [](auto& problem, ::Vec load) {
      [[maybe_unused]] const PetscErrorCode ierr =
        VecAXPY(problem.getLinearSystem().getVector(), 1.0, load);
      assert(ierr == PETSC_SUCCESS);
    };

    /*
     * State of the coupling iteration: solid velocity and Robin pressure, the
     * latter in velocity units.
     */
    using StateVector = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
    std::vector<PetscInt> solidDOFs(solidVh.getSize());
    std::iota(solidDOFs.begin(), solidDOFs.end(), 0);

    const auto getState = [&](::Vec velocity, ::Vec pressure) {
      const auto v0 = getEntries(velocity, solidDOFs);
      const auto p0 = getEntries(pressure, pressureTrace);
      StateVector x(v0.size() + p0.size());
      for (size_t i = 0; i < v0.size(); ++i)
        x(i) = PetscRealPart(v0[i]);
      for (size_t i = 0; i < p0.size(); ++i)
        x(v0.size() + i) = PetscRealPart(p0[i]) / impedance;
      return x;
    };

    const auto setState = [&](const StateVector& x) {
      const size_t n0 = solidDOFs.size();
      setEntries(solidVelocity.getData(), solidDOFs,
        std::vector<PetscScalar>(x.data(), x.data() + n0), INSERT_VALUES);
      std::vector<PetscScalar> p0(pressureTrace.size());
      for (size_t i = 0; i < p0.size(); ++i)
        p0[i] = impedance * x(n0 + i);
      setEntries(pPrevious.getData(), pressureTrace, p0, INSERT_VALUES);
      setEntries(wallVelocity.getData(), fluidTrace,
        getEntries(solidVelocity.getData(), solidTrace), INSERT_VALUES);
      solidDisplacement = solidDisplacementOld + dt * solidVelocity;
    };

    Real t = 0.0;

    for (Index step = 1; step <= Nt; ++step)
    {
      t += dt;

      inletVelocity = VectorFunction(dim, [&](const Point& x) {
        const Real y = std::clamp(x.y(), 0.0, Hf);
        const Real profile = 4.0 * y * (Hf - y) / (Hf * Hf);

        return Math::Vector<Real>{
          {pulseTrain(t, static_cast<Real>(inletAmplitudeOpt),
             static_cast<Real>(pulseDurationOpt), static_cast<Real>(pulseGapOpt),
             static_cast<Index>(pulseCountOpt)) *
              profile,
            0.0}};
      });

      /*
       * Geometry.
       */
      restoreMesh(fluidMesh, fluidReferenceVertices);
      ale.assemble(AssemblyTarget::RHS);
      aleSolver.solve();
      fluidDisplacement.setData(d.getSolution().getData());
      meshVelocity = (1.0 / dt) * (fluidDisplacement - fluidDisplacementOld);
      moveMeshWithDisplacement(
        fluidMesh, fluidMesh, fluidReferenceVertices, fluidDisplacement);

      /*
       * Explicit part.
       */
      viscous.assemble();
      Solver::KSP(viscous).solve();
      viscousReaction.assemble();

      /*
       * Implicit part.
       *
       * Every matrix is assembled and factorized once per step. The iteration
       * needs one residual, two boundary integrals and two back substitutions.
       */
      const Index maxIterations = static_cast<Index>(couplingMaxItOpt);
      const Real tolerance = static_cast<Real>(couplingToleranceOpt);
      StateVector x = getState(solidVelocityOld.getData(), pOld.getData());
      setState(x);

      projection.assemble();
      Solver::KSP projectionSolver(projection);
      viscousFlux.assemble();
      ::Vec flux = viscousFlux.getVector();
      setEntries(flux, outletDOFs, outletZeros, INSERT_VALUES);

      solid.assemble();
      Solver::KSP solidSolver(solid);
      solidHistory.assemble();
      setEntries(solidHistory.getVector(), clampedDOFs, clampedZeros, INSERT_VALUES);

      /*
       * Fixed-point iteration x -> g(x) with Anderson acceleration, where g
       * solves the projection and corrects the solid with the tangent of the
       * step. The columns hold differences of images and residuals.
       */
      StateVector previousImage;
      StateVector previousResidual;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> images(x.size(), 0);
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> residuals(x.size(), 0);
      Index iteration = 0;
      bool converged = false;
      while (!converged && iteration < maxIterations)
      {
        if (iteration > 0)
        {
          setState(x);
          projection.assemble(AssemblyTarget::RHS);
          solid.assemble(AssemblyTarget::RHS);
        }
        addLoad(projection, flux);
        projectionSolver.solve();

        pressureLoad.assemble();
        const auto reactionEntries = getEntries(viscousReaction.getVector(), fluidTrace);
        auto traction = getEntries(pressureLoad.getVector(), fluidTrace);
        for (size_t i = 0; i < traction.size(); ++i)
          traction[i] -= reactionEntries[i];
        addLoad(solid, solidHistory.getVector());
        setEntries(solid.getLinearSystem().getVector(), solidTrace, traction, ADD_VALUES);
        setEntries(
          solid.getLinearSystem().getVector(), clampedDOFs, clampedZeros, INSERT_VALUES);
        solidSolver.solve();
        solidVelocity.axpy(1.0 / dt, du.getSolution());
        ++iteration;

        const StateVector image =
          getState(solidVelocity.getData(), p.getSolution().getData());
        const StateVector residual = image - x;
        converged = residual.norm() <= tolerance * image.norm();
        x = image;
        if (!converged && iteration > 1)
        {
          const Eigen::Index columns = images.cols() + 1;
          images.conservativeResize(Eigen::NoChange, columns);
          residuals.conservativeResize(Eigen::NoChange, columns);
          images.col(columns - 1) = image - previousImage;
          residuals.col(columns - 1) = residual - previousResidual;
          // The rank-revealing factorization discards dependent columns.
          x -= images * residuals.colPivHouseholderQr().solve(residual);
        }
        previousImage = image;
        previousResidual = residual;
      }
      setState(x);

      if (!converged)
      {
        Alert::Exception() << "The pressure-solid coupling did not converge in "
                           << maxIterations << " iterations." << Alert::Raise;
      }

      Alert::Info() << "Semi-implicit FSI step " << step << " / " << Nt << ": "
                    << iteration
                    << " coupling iterations, |d| = " << solidDisplacement.norm()
                    << Alert::Raise;

      /*
       * Commit. The fluid mesh of the next step follows the new displacement.
       */
      uOld.setData(u.getSolution().getData());
      pOld.setData(p.getSolution().getData());
      fluidDisplacementOld.setData(fluidDisplacement.getData());
      solidDisplacementOld.setData(solidDisplacement.getData());
      solidVelocityOld.setData(solidVelocity.getData());

      restoreMesh(solidOutputMesh, solidReferenceVertices);
      moveMeshWithDisplacement(
        solidOutputMesh, solidMesh, solidReferenceVertices, solidDisplacement);
      solidOutputDisplacement.setData(solidDisplacement.getData());
      solidOutputVelocity.setData(solidVelocity.getData());

      xdmf.write(t).flush();
    }

    xdmf.close();
  }

  PetscFinalize();

  return 0;
}

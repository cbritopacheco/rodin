/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AtriumShell.cpp
 * @brief Passive left-atrial wall (single wedge layer) inflated and deflated by
 *        a follower pulmonary-venous pressure.
 *
 * Solid-only port of the Atrium wall model (examples/Heart/Atrium/Solid):
 *  - same wedge discretization, Demiray-HGO passive law with Kelvin-Voigt
 *    tissue viscosity, Newmark average acceleration, mm/kPa/s units;
 *  - same harmonic landmark fibers (Atrium::ProblemData);
 *  - NO active contraction: the wall only inflates and deflates;
 *  - endocardial load (label 4) through Rodin::Solid::FollowerPressure{Force,
 *    Tangent} with the exact load stiffness, as in the coronary
 *    poroelastic/FSI solid (model/coronaryPoroelastic);
 *  - Dirichlet u = 0 on the pulmonary-vein rings (labels 1, 2, 3, 5);
 *  - viscoelastic (spring + dashpot) Robin support on the mitral ring
 *    (label 6):  t = -(k_m u + c_m du/dt).
 *
 * Boundary labels of the wedge mesh: 1,2,3,5 PV rim quads, 6 mitral rim quads,
 * 4 endocardium (inner triangles), 7 epicardium (outer triangles, traction free).
 *
 * The run starts from the unloaded reference at rest; the pressure is ramped
 * in with a smoothstep over -shell_ramp_time so that the inertial Newton
 * problem stays in its basin (a static inflation of the thin, exponentially
 * stiffening wall from p = 0 is not Newton-robust).
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <string>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Alert.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/PETSc/Solver/SNES.h>
#include <Rodin/Scotch/MeshPartitioner.h>
#include <Rodin/Solid.h>

#include "Solid/ProblemData.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Rodin::Examples::Heart::Atrium;

namespace
{
  using V3 = Eigen::Matrix<Real, 3, 1>;

  constexpr Real MmHgToKPa = 0.133322387415;
  // 1 kPa s^2/mm^2 = 1e9 kg/m^3.
  constexpr Real DensityConversion = 1e-9;
  constexpr Real NewmarkBeta = 0.25;
  constexpr Real NewmarkGamma = 0.5;
  constexpr size_t QuadratureOrder = 4;

  constexpr Attribute Endocardium = 4;
  constexpr Attribute Mitral = 6;
  constexpr std::array<Attribute, 4> PulmonaryVeins{{1, 2, 3, 5}};

  /// Run configuration, all from PETSc options -shell_*.
  struct Config
  {
    std::string meshPath = "examples/Heart/atriumShell/AtriumShell_Wedges_1mm.mesh";
    std::string output = "output/atriumShell";
    Real dt = 1e-3;          // s
    Real cycles = 2;         // heart cycles (used when -shell_steps is not given)
    size_t steps = 0;        // 0: cycles * period / dt
    size_t outputEvery = 5;

    // Pulmonary-venous (= left-atrial) pressure, mmHg:
    // p(t) = base + Av G(tau; tv, sv) + Aa G(tau; ta, sa), tau = t mod period.
    Real period = 0.8;       // s (75 bpm)
    Real pBase = 5.0;        // diastolic floor (x/y descents)
    Real vAmplitude = 7.0;   // v wave (ventricular systole, atrial filling)
    Real vTime = 0.40;
    Real vWidth = 0.06;
    Real aAmplitude = 5.0;   // a wave (late diastole)
    Real aTime = 0.72;
    Real aWidth = 0.04;
    Real pressureScale = 1.0;

    // Mitral ring viscoelastic support.
    Real mitralStiffness = 10.0; // kPa/mm
    Real mitralDamping = 0.1;    // kPa s/mm

    // Smoothstep ramp of the pressure from 0 (s).
    Real rampTime = 0.2;

    // Newton.
    Real absoluteTolerance = 1e-8;
    Real relativeTolerance = 1e-10;
    size_t maxNewton = 50;
  };

  Real periodicGaussian(Real tau, Real centre, Real width, Real period)
  {
    Real d = std::fmod(tau - centre, period);
    if (d > 0.5 * period)
      d -= period;
    if (d < -0.5 * period)
      d += period;
    return std::exp(-0.5 * d * d / (width * width));
  }

  /// Pulmonary-venous pressure in kPa (without the start-up ramp).
  Real pulmonaryPressure(const Config& c, Real t)
  {
    const Real tau = std::fmod(t, c.period);
    const Real mmHg = c.pBase + c.vAmplitude * periodicGaussian(tau, c.vTime, c.vWidth, c.period) +
      c.aAmplitude * periodicGaussian(tau, c.aTime, c.aWidth, c.period);
    return c.pressureScale * mmHg * MmHgToKPa;
  }

  /// Start-up factor: C1 smoothstep from 0 to 1 over the ramp time.
  Real ramp(const Config& c, Real t)
  {
    if (c.rampTime <= 0 || t >= c.rampTime)
      return 1;
    const Real s = t / c.rampTime;
    return s * s * (3 - 2 * s);
  }

  void setPETScDefault(const char* name, const char* value)
  {
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr = PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name, &set);
    if (ierr == PETSC_SUCCESS && !set)
      ierr = PetscOptionsSetValue(PETSC_NULLPTR, name, value);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  void optReal(const char* name, Real& value)
  {
    PetscReal v = value;
    PetscBool set = PETSC_FALSE;
    PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, name, &v, &set);
    if (set)
      value = v;
  }

  void optSize(const char* name, size_t& value)
  {
    PetscInt v = static_cast<PetscInt>(value);
    PetscBool set = PETSC_FALSE;
    PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, name, &v, &set);
    if (set)
    {
      if (v < 0)
        Alert::Exception() << name << " must be nonnegative" << Alert::Raise;
      value = static_cast<size_t>(v);
    }
  }

  void optString(const char* name, std::string& value)
  {
    char buffer[PETSC_MAX_PATH_LEN];
    PetscBool set = PETSC_FALSE;
    PetscOptionsGetString(PETSC_NULLPTR, PETSC_NULLPTR, name, buffer, sizeof(buffer), &set);
    if (set)
      value = buffer;
  }

  void optVec(const char* name, V3& value)
  {
    PetscReal v[3] = {value(0), value(1), value(2)};
    PetscInt n = 3;
    PetscBool set = PETSC_FALSE;
    PetscOptionsGetRealArray(PETSC_NULLPTR, PETSC_NULLPTR, name, v, &n, &set);
    if (set)
    {
      if (n != 3)
        Alert::Exception() << name << " expects x,y,z" << Alert::Raise;
      value = V3(v[0], v[1], v[2]);
    }
  }

  /// Loads the wedge mesh on rank 0, Scotch-partitions and distributes it.
  MeshType makeMesh(const Context::MPI& context, const std::string& path)
  {
    const auto& comm = context.getCommunicator();
    constexpr int Root = 0;
    LocalMesh local;
    std::string failure;
    if (comm.rank() == Root)
    {
      try
      {
        local.load(path, IO::FileFormat::MEDIT);
        if (local.getDimension() != 3 || local.getCellCount() == 0)
          Alert::Exception() << "Expected a nonempty 3D wedge mesh" << Alert::Raise;
        for (size_t d = 1; d <= 3; ++d)
        {
          local.getConnectivity().compute(d, 0);
          local.getConnectivity().compute(d, d);
          local.getConnectivity().compute(d, d - 1);
          local.getConnectivity().compute(d - 1, d);
        }
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
    }
    boost::mpi::broadcast(comm, failure, Root);
    if (!failure.empty())
      Alert::Exception() << failure << Alert::Raise;
    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == Root)
    {
      Scotch::Partitioner partitioner(local);
      partitioner.partition(static_cast<size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(Root);
    }
    auto mesh = sharder.gather(Root);
    for (size_t d = 1; d <= 3; ++d)
    {
      mesh.getConnectivity().compute(d, 0);
      mesh.getConnectivity().compute(d, d);
      mesh.getConnectivity().compute(d, d - 1);
      mesh.getConnectivity().compute(d - 1, d);
    }
    mesh.reconcile(2);
    mesh.reconcile(1);
    return mesh;
  }

  V3 nodal(const VectorField& u, Index vertex)
  {
    const auto& dofs = u.getFiniteElementSpace().getDOFs(0, vertex);
    return V3(u[dofs(0)], u[dofs(1)], u[dofs(2)]);
  }

  V3 coordinates(const MeshType& mesh, Index vertex)
  {
    const auto x = mesh.getVertexCoordinates(vertex);
    return V3(x(0), x(1), x(2));
  }

  /**
   * Cavity volume (mL) enclosed by the deformed endocardium and cone caps on
   * the five openings.  Wedge vertices 0-2 lie on the endocardium with the
   * triangle oriented away from the cavity (positive wedge Jacobian), so
   *   V = sum_cells x0.(x1 x x2)/6 + sum_rim (x_j.(x_i x c_L))/6,
   * where i->j is the endocardial rim half-edge and c_L the deformed rim
   * centroid of opening L.  Collective.
   */
  struct CavityVolume
  {
    const MeshType& mesh;
    std::map<Attribute, V3> referenceCentroid;

    explicit CavityVolume(const MeshType& m)
      : mesh(m)
    {
      std::map<Attribute, V3> sum;
      std::map<Attribute, Real> count;
      forEachRimEdge([&](Attribute label, Index a, Index b) {
        sum.try_emplace(label, V3::Zero());
        sum[label] += coordinates(mesh, a) + coordinates(mesh, b);
        count[label] += 2;
      });
      const auto& comm = mesh.getContext().getCommunicator();
      for (Attribute label : {Attribute(1), Attribute(2), Attribute(3), Attribute(5), Attribute(6)})
      {
        V3 s = sum.contains(label) ? sum[label] : V3(V3::Zero());
        Real n = count.contains(label) ? count[label] : 0;
        for (size_t k = 0; k < 3; ++k)
          s(k) = boost::mpi::all_reduce(comm, s(k), std::plus<Real>());
        n = boost::mpi::all_reduce(comm, n, std::plus<Real>());
        referenceCentroid[label] = n > 0 ? V3(s / n) : V3(V3::Zero());
      }
    }

    /// Calls f(label, i, j) for every owned rim face with i->j the endocardial
    /// half-edge oriented as in its wedge's inner triangle.
    template <class F>
    void forEachRimEdge(F&& f) const
    {
      const auto& shard = mesh.getShard();
      const auto& conn = mesh.getConnectivity();
      for (auto face = mesh.getFace(); face; ++face)
      {
        const Index fi = face->getIndex();
        if (!shard.isBoundary(fi) || !shard.isOwned(2, fi))
          continue;
        const auto tag = face->getAttribute();
        if (!tag || *tag == Endocardium || *tag == Attribute{7})
          continue;
        const auto& inc = conn.getIncidence({2, 3}, fi);
        const auto cell = mesh.getPolytope(3, *inc.begin());
        const auto& cv = cell->getVertices();
        const auto& fv = face->getVertices();
        std::array<int, 2> pos{{-1, -1}};
        size_t found = 0;
        for (int k = 0; k < 3; ++k)
          for (Index v : fv)
            if (v == cv(k) && found < 2)
              pos[found++] = k;
        if (found != 2)
          continue;
        int p = pos[0], q = pos[1];
        if (!((p + 1) % 3 == q))
          std::swap(p, q);
        f(*tag, cv(p), cv(q));
      }
    }

    Real operator()(const VectorField& u) const
    {
      std::map<Attribute, V3> csum;
      std::map<Attribute, Real> ccount;
      forEachRimEdge([&](Attribute label, Index a, Index b) {
        csum.try_emplace(label, V3::Zero());
        csum[label] += nodal(u, a) + nodal(u, b);
        ccount[label] += 2;
      });
      const auto& comm = mesh.getContext().getCommunicator();
      std::map<Attribute, V3> centre;
      for (const auto& [label, x0] : referenceCentroid)
      {
        V3 s = csum.contains(label) ? csum[label] : V3(V3::Zero());
        Real n = ccount.contains(label) ? ccount[label] : 0;
        for (size_t k = 0; k < 3; ++k)
          s(k) = boost::mpi::all_reduce(comm, s(k), std::plus<Real>());
        n = boost::mpi::all_reduce(comm, n, std::plus<Real>());
        centre[label] = x0 + (n > 0 ? V3(s / n) : V3(V3::Zero()));
      }
      const auto x = [&](Index v) -> V3 { return coordinates(mesh, v) + nodal(u, v); };
      Real volume = 0;
      const auto& shard = mesh.getShard();
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        if (!shard.isOwned(3, cell->getIndex()))
          continue;
        const auto& cv = cell->getVertices();
        volume += x(cv(0)).dot(x(cv(1)).cross(x(cv(2)))) / 6;
      }
      forEachRimEdge([&](Attribute label, Index a, Index b) {
        volume += x(b).dot(x(a).cross(centre.at(label))) / 6;
      });
      volume = boost::mpi::all_reduce(comm, volume, std::plus<Real>());
      return volume * 1e-3; // mm^3 -> mL
    }
  };

  Real maximumNorm(const MeshType& mesh, const VectorField& u)
  {
    Real m = 0;
    for (auto v = mesh.getVertex(); v; ++v)
      m = std::max(m, nodal(u, v->getIndex()).norm());
    return boost::mpi::all_reduce(
      mesh.getContext().getCommunicator(), m, boost::mpi::maximum<Real>());
  }

  /// Mean displacement of the mitral rim nodes (with face multiplicity).
  V3 mitralMean(const MeshType& mesh, const VectorField& u)
  {
    V3 s = V3::Zero();
    Real n = 0;
    const auto& shard = mesh.getShard();
    for (auto face = mesh.getFace(); face; ++face)
    {
      if (!shard.isBoundary(face->getIndex()) || !shard.isOwned(2, face->getIndex()))
        continue;
      if (face->getAttribute() != Mitral)
        continue;
      for (Index v : face->getVertices())
      {
        s += nodal(u, v);
        n += 1;
      }
    }
    const auto& comm = mesh.getContext().getCommunicator();
    for (size_t k = 0; k < 3; ++k)
      s(k) = boost::mpi::all_reduce(comm, s(k), std::plus<Real>());
    n = boost::mpi::all_reduce(comm, n, std::plus<Real>());
    return n > 0 ? V3(s / n) : V3(V3::Zero());
  }
}

int main(int argc, char** argv)
{
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
  // Follower load stiffness is nonsymmetric: GMRES + ASM/ILU (Atrium defaults).
  setPETScDefault("-ksp_type", "gmres");
  setPETScDefault("-pc_type", "asm");
  setPETScDefault("-pc_asm_overlap", "2");
  setPETScDefault("-sub_pc_type", "ilu");
  setPETScDefault("-sub_pc_factor_levels", "1");
  setPETScDefault("-ksp_gmres_restart", "100");
  setPETScDefault("-ksp_rtol", "1e-10");
  setPETScDefault("-ksp_diagonal_scale", "true");
  setPETScDefault("-ksp_diagonal_scale_fix", "true");

  int status = 0;
  {
    boost::mpi::environment env(argc, argv);
    boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Context::MPI context(env, world);
    const bool root = world.rank() == 0;

    try
    {
      // ---------------------------------------------------------------- config
      Config cfg;
      optString("-shell_mesh", cfg.meshPath);
      optString("-shell_output", cfg.output);
      optReal("-shell_dt", cfg.dt);
      optReal("-shell_cycles", cfg.cycles);
      optSize("-shell_steps", cfg.steps);
      optSize("-shell_output_every", cfg.outputEvery);
      optReal("-shell_period", cfg.period);
      optReal("-shell_p_base", cfg.pBase);
      optReal("-shell_p_v", cfg.vAmplitude);
      optReal("-shell_t_v", cfg.vTime);
      optReal("-shell_w_v", cfg.vWidth);
      optReal("-shell_p_a", cfg.aAmplitude);
      optReal("-shell_t_a", cfg.aTime);
      optReal("-shell_w_a", cfg.aWidth);
      optReal("-shell_pressure_scale", cfg.pressureScale);
      optReal("-shell_mitral_stiffness", cfg.mitralStiffness);
      optReal("-shell_mitral_damping", cfg.mitralDamping);
      optReal("-shell_ramp_time", cfg.rampTime);
      optReal("-shell_atol", cfg.absoluteTolerance);
      optReal("-shell_rtol", cfg.relativeTolerance);
      optSize("-shell_newton_max_it", cfg.maxNewton);
      if (cfg.steps == 0)
        cfg.steps = static_cast<size_t>(std::llround(cfg.cycles * cfg.period / cfg.dt));
      if (!(cfg.dt > 0) || !(cfg.period > 0) || cfg.mitralStiffness < 0 ||
        cfg.mitralDamping < 0 || cfg.rampTime < 0)
        Alert::Exception() << "Invalid -shell_* parameters" << Alert::Raise;

      // Wall parameters: same defaults and option names as Atrium::Solid.
      SolidParameters wall;
      optReal("-atrium_solid_matrix_scale", wall.passive.matrixScale);
      optReal("-atrium_solid_matrix_exponent", wall.passive.matrixExponent);
      optReal("-atrium_solid_fiber_scale", wall.passive.fiberScale);
      optReal("-atrium_solid_fiber_exponent", wall.passive.fiberExponent);
      optReal("-atrium_solid_volume_penalty", wall.passive.volumePenalty);
      optReal("-atrium_solid_viscosity", wall.viscosity);
      optReal("-atrium_solid_density", wall.density);
      optReal("-atrium_solid_apex_radius", wall.apexRadius);
      optVec("-atrium_solid_apex", wall.appendageApex);
      wall.baseLabel = Mitral;
      wall = validateParameters(wall);

      if (root)
        std::filesystem::create_directories(cfg.output);
      world.barrier();

      // ------------------------------------------------------- mesh and fibers
      MeshType mesh = makeMesh(context, cfg.meshPath);
      ProblemData data(mesh, wall); // wedge checks + harmonic landmark fibers
      CavityVolume cavity(mesh);
      const size_t cellCount = mesh.getCellCount(); // collective
      if (root)
      {
        Alert::Info() << "AtriumShell: " << cellCount << " wedges, "
                      << "min reference scaled Jacobian " << data.minimumReferenceJacobian
                      << " mm, rim faces " << data.rimFaces << ", apex patch faces "
                      << data.apexPatchFaces << ", fiber fallback cells "
                      << data.fallbackCells << Alert::Raise;
      }

      // ------------------------------------------------------------- spaces
      VectorSpace space(mesh, 3);
      VectorField u(space), velocity(space), acceleration(space);
      VectorField uPred(space), vPred(space);
      const VectorFunction zero(3, [](const Point&) {
        Math::SpatialVector<Real> value(3);
        value.setZero();
        return value;
      });
      u = zero;
      velocity = zero;
      acceleration = zero;
      uPred = zero;
      vPred = zero;
      u.setName("Displacement");
      velocity.setName("Velocity");
      acceleration.setName("Acceleration");

      PETSc::Variational::TrialFunction<VectorField, VectorSpace> du(space);
      PETSc::Variational::TestFunction<VectorSpace> w(space);

      // --------------------------------------------------------- material
      using PassiveMaterial =
        Rodin::Solid::KelvinVoigt<Rodin::Solid::DemirayHolzapfelGasserOgden>;
      const PassiveMaterial law(
        Rodin::Solid::DemirayHolzapfelGasserOgden(wall.passive), wall.viscosity);

      const Real dt = cfg.dt;
      const Real density = wall.density * DensityConversion;
      const Real accelerationCoefficient = 1 / (NewmarkBeta * dt * dt);
      const Real massCoefficient = density * accelerationCoefficient;
      const Real velocityCoefficient = NewmarkGamma / (NewmarkBeta * dt);

      // Dynamic work: Kelvin-Voigt rate from the Newmark velocity.
      Rodin::Solid::InternalVirtualWork dynamicWork(law, u);
      dynamicWork.setQuadratureOrder(QuadratureOrder);
      dynamicWork.setInput([&](Rodin::Solid::ConstitutivePoint& point) {
        using namespace Rodin::Solid;
        const Point& reference = point.getPoint()->get();
        point.set<Tags::FiberDirection>(data.fiberAt(reference));
        point.set<Tags::VelocityGradient>(
          Math::SpatialMatrix<Real>(Jacobian(vPred).getValue(reference) +
            velocityCoefficient *
              (point.getKinematicState().getDisplacementGradient() -
                Jacobian(uPred).getValue(reference))));
        point.set<Tags::VelocityGradientDerivative>(velocityCoefficient);
      });

      // ------------------------------------------------ follower pressure
      // Captured by reference: updating `pressure` updates every copy.
      Real pressure = 0;
      Rodin::Solid::FollowerPressureForce load(pressure, w, u);
      load.over(Endocardium);
      Rodin::Solid::FollowerPressureTangent loadK(pressure, du, w, u);
      loadK.over(Endocardium);

      const Real km = cfg.mitralStiffness;
      const Real cm = cfg.mitralDamping;

      using LinearSystem = PETSc::Math::LinearSystem;

      // ------------------------------------------------------- dynamics
      Problem<LinearSystem, decltype(du), decltype(w)> mechanics(du, w);
      mechanics = dynamicWork(du, w) +
        massCoefficient * Integral(du, w) + massCoefficient * Integral(u, w) -
        massCoefficient * Integral(uPred, w) + loadK + load +
        // Mitral viscoelastic Robin: k u + c v, v = vPred + (gamma/(beta dt)) (u - uPred).
        (km + cm * velocityCoefficient) * BoundaryIntegral(du, w).over(Mitral) +
        (km + cm * velocityCoefficient) * BoundaryIntegral(u, w).over(Mitral) +
        cm * BoundaryIntegral(vPred, w).over(Mitral) -
        (cm * velocityCoefficient) * BoundaryIntegral(uPred, w).over(Mitral) +
        DirichletBC(du, zero).on(
          PulmonaryVeins[0], PulmonaryVeins[1], PulmonaryVeins[2], PulmonaryVeins[3]);

      const auto admissible = [&] {
        const auto minimum = data.minimumDeformedJacobian(u);
        return minimum && *minimum > 0;
      };
      const auto stateUpdate = [&](const PETSc::Math::Vector& values) {
        u.setData(values, 0);
      };

      // ------------------------------------------------------------ output
      IO::XDMF xdmf(world, cfg.output + "/AtriumShell", 0);
      auto grid = xdmf.grid();
      grid.setMesh(mesh);
      grid.add(u);
      grid.add(velocity);
      grid.add(acceleration);
      grid.add(data.fiberField, IO::XDMF::Center::Cell, IO::XDMF::AttributePolicy::Static);
      grid.add(data.normalField, IO::XDMF::Center::Cell, IO::XDMF::AttributePolicy::Static);
      grid.add(data.fiberCoordinate, IO::XDMF::Center::Node, IO::XDMF::AttributePolicy::Static);
      grid.add(
        data.transmuralCoordinate, IO::XDMF::Center::Node, IO::XDMF::AttributePolicy::Static);

      std::ofstream csv;
      if (root)
      {
        csv.open(cfg.output + "/AtriumShell.csv");
        csv << "step,time_s,pressure_kPa,pressure_mmHg,volume_mL,max_displacement_mm,"
               "mitral_mean_ux_mm,mitral_mean_uy_mm,mitral_mean_uz_mm,"
               "min_jacobian_mm,newton_iterations,residual\n";
        csv << std::setprecision(10);
      }
      const auto record = [&](size_t step, Real t, size_t iterations, Real residual) {
        const Real volume = cavity(u);
        const Real umax = maximumNorm(mesh, u);
        const V3 mitral = mitralMean(mesh, u);
        const auto jmin = data.minimumDeformedJacobian(u);
        if (root)
        {
          csv << step << ',' << t << ',' << pressure << ',' << pressure / MmHgToKPa << ','
              << volume << ',' << umax << ',' << mitral(0) << ',' << mitral(1) << ','
              << mitral(2) << ',' << (jmin ? *jmin : std::nan("")) << ',' << iterations
              << ',' << residual << '\n';
          csv.flush();
          Alert::Info() << std::setprecision(5) << "t=" << t << " s  p=" << pressure / MmHgToKPa
                        << " mmHg  V=" << volume << " mL  |u|max=" << umax
                        << " mm  Newton=" << iterations << Alert::Raise;
        }
      };

      if (root)
        Alert::Info() << "Reference cavity volume " << cavity(u) << " mL" << Alert::Raise;
      else
        (void)cavity(u);

      pressure = 0;
      xdmf.write(0).flush();
      record(0, 0, 0, 0);

      // ------------------------------------------------------- time loop
      Solver::KSP linearSolver(mechanics);
      uPred = u;
      vPred = zero;
      du.getSolution() = u;
      mechanics.assemble();
      Solver::SNES newton(linearSolver);
      newton
        .setTolerances(cfg.absoluteTolerance, cfg.relativeTolerance, 0,
          static_cast<PetscInt>(cfg.maxNewton), 10000)
        .setStateUpdate(stateUpdate)
        .setStateValidation(admissible);

      for (size_t step = 1; step <= cfg.steps; ++step)
      {
        const Real t = static_cast<Real>(step) * dt;
        pressure = ramp(cfg, t) * pulmonaryPressure(cfg, t);
        uPred = u + dt * velocity + (dt * dt * (Real(0.5) - NewmarkBeta)) * acceleration;
        vPred = velocity + (dt * (1 - NewmarkGamma)) * acceleration;
        du.getSolution() = u;
        mechanics.assemble();
        newton.solve();
        if (!newton.converged())
        {
          Alert::Exception() << "Newton failed at t=" << t << " s (reason "
                             << SNESConvergedReasons[newton.getConvergedReason()] << ")"
                             << Alert::Raise;
        }
        acceleration = accelerationCoefficient * (u - uPred);
        velocity = vPred + (NewmarkGamma * dt) * acceleration;
        if (cfg.outputEvery == 0 ? step == cfg.steps : step % cfg.outputEvery == 0)
          xdmf.write(t).flush();
        record(step, t, newton.getIterationNumber(), newton.getResidualNorm());
      }
      xdmf.close();
    }
    catch (const std::exception& error)
    {
      std::cerr << "AtriumShell failed on rank " << world.rank() << ": " << error.what()
                << '\n';
      status = 1;
    }
  }
  PetscFinalize();
  return status;
}

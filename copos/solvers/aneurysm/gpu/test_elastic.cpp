/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_elastic.cpp
 * @brief The viscoelastic blood on the moving mesh, which the device solvers of the
 *        atrium did not have: four checks, each with its control.
 *
 * 1. Short relaxation time. An Oldroyd-B blood whose relaxation time is a tenth of the
 *    time step has no memory: its run in the elastic tube must be the Newtonian run of
 *    the total viscosity. It is not to rounding, because the polymer stress comes from
 *    the velocity gradient recovered at the vertices and the Newtonian one from that of
 *    the cells. Control: the Newtonian run of the solvent alone is far from both.
 *    The relaxation time cannot be shorter than 1/32 of the time step: the local update
 *    of the atrium cuts a step in at most 64 parts of half a relaxation time.
 * 2. Positive conformation. In a run of Owens' blood under a strong pulse the
 *    conformation @f$ c = \exp \psi @f$ keeps every eigenvalue positive and finite.
 *    With the logarithm this holds by construction; the control is the update of
 *    @f$ c @f$ itself, explicit, with the velocity gradients and the time step of the
 *    same run, which loses it.
 * 3. Uniform stress, moving mesh. With the blood at rest and the vertices inside moving
 *    back and forth, a uniform conformation stays uniform and relaxes as the exact
 *    solution. Control: the law fed with the velocity relative to the mesh, the mistake
 *    that a moving mesh invites, strains it.
 * 4. Values that ride with the mesh. Blood and mesh in the same rigid translation: each
 *    vertex is a particle, and a conformation that varies in space must stay at its
 *    vertex. Control: the conformation carried by the velocity itself, as on a fixed
 *    mesh, moves through the vertices.
 */
#include <Eigen/Eigenvalues>

#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;
using Copos::Check::larger;
using Copos::Check::smaller;

namespace
{
  /// Radius of the tube of the mesh (m).
  constexpr Real Radius = 2.0e-3;

  /// Length of the tube of the mesh (m).
  constexpr Real Length = 50.0e-3;

  /// @brief Symmetric matrix of a vertex of a field of six components.
  Eigen::Matrix3d getTensor(const std::vector<Real>& field, std::size_t i, std::size_t N)
  {
    Eigen::Matrix3d s;
    s << field[i], field[i + 3 * N], field[i + 4 * N], field[i + 3 * N], field[i + N],
      field[i + 5 * N], field[i + 4 * N], field[i + 5 * N], field[i + 2 * N];
    return s;
  }

  /// @brief Function of a symmetric matrix through its eigenvalues.
  template <class Function>
  Eigen::Matrix3d apply(const Eigen::Matrix3d& s, const Function& function)
  {
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(s);
    Eigen::Vector3d values = solver.eigenvalues();
    for (int k = 0; k < 3; ++k)
      values(k) = function(values(k));
    return solver.eigenvectors() * values.asDiagonal() *
      solver.eigenvectors().transpose();
  }

  /// @brief Writes a symmetric matrix at a vertex of a field of six components.
  void setTensor(
    std::vector<Real>& field, std::size_t i, std::size_t N, const Eigen::Matrix3d& s)
  {
    field[i] = s(0, 0);
    field[i + N] = s(1, 1);
    field[i + 2 * N] = s(2, 2);
    field[i + 3 * N] = s(0, 1);
    field[i + 4 * N] = s(0, 2);
    field[i + 5 * N] = s(1, 2);
  }

  /// @brief What a run of the tube leaves to compare with another.
  struct TubeRun
  {
    std::vector<Real> velocity; ///< Velocity at the end (m/s).
    Real flow = 0; ///< Flow of the inlet at the end (m^3/s).
    Real smallest = 1e300; ///< Smallest eigenvalue of the conformation over the run.
    Real largestTrace = 0; ///< Largest trace of the conformation over the run.
    Real explicitSmallest = 1e300; ///< Smallest eigenvalue of the explicit update.
    std::size_t lost = 0; ///< Vertices and steps where that update is not positive.
    Real largestRate = 0; ///< Largest shear rate times the time step.
  };

  /**
   * @brief Runs the tube under a rise of the pressure of its inlet.
   * @param[in] data Data. @param[in] options Options of the blood.
   * @param[in] rise Rise of the pressure (Pa). @param[in] tracks Whether the
   *            conformation is followed.
   * @return What the run leaves.
   */
  TubeRun runTube(const Case& data, const BloodOptions& options, Real rise, bool tracks)
  {
    RunControls controls;
    controls.isQuiet = true;
    static constexpr Real RiseTime = 5.0e-3;
    controls.inletPressure = [rise](Real t) {
      const Real s = std::min(t / RiseTime, 1.0);
      return Test::ReferencePressure + rise * s * s * (3 - 2 * s);
    };
    Simulation simulation(data, options, controls);
    const std::size_t N = static_cast<std::size_t>(simulation.getMesh().nodes);
    TubeRun result;
    std::vector<Real> before;
    if (tracks)
      before = fetchToHost(simulation.getRheology().getLogConformation());
    for (std::size_t step = 0; step < data.steps; ++step)
    {
      result.flow = simulation.advance().inletFlow;
      if (!tracks)
        continue;
      const auto psi = fetchToHost(simulation.getRheology().getLogConformation());
      const auto gradient = fetchToHost(simulation.getRheology().getGradient());
      const auto relaxation = fetchToHost(simulation.getRheology().getRelaxation());
      for (std::size_t i = 0; i < N; ++i)
      {
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(
          getTensor(psi, i, N), Eigen::EigenvaluesOnly);
        result.smallest = smaller(result.smallest, std::exp(solver.eigenvalues()(0)));
        result.largestTrace =
          larger(result.largestTrace, solver.eigenvalues().array().exp().sum());
        // The control: c + dt (L c + c L^T - (c - I) / lambda), from the conformation
        // that the vertex had and the gradient and the time of this step.
        const Eigen::Matrix3d c =
          apply(getTensor(before, i, N), [](Real v) { return std::exp(v); });
        Eigen::Matrix3d L;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            L(a, b) = gradient[9 * i + 3 * static_cast<std::size_t>(a) +
              static_cast<std::size_t>(b)];
          }
        }
        const Eigen::Matrix3d next = c +
          data.dt *
            (L * c + c * L.transpose() -
              (c - Eigen::Matrix3d::Identity()) / relaxation[i]);
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> control(
          0.5 * (next + next.transpose()), Eigen::EigenvaluesOnly);
        result.explicitSmallest =
          smaller(result.explicitSmallest, control.eigenvalues()(0));
        result.lost += control.eigenvalues()(0) > 0 ? 0 : 1;
        result.largestRate = larger(result.largestRate, data.dt * L.norm());
      }
      before = psi;
    }
    result.velocity = fetchToHost(simulation.getState().velocity);
    return result;
  }

  /// @brief Size of the difference of two fields over that of the second.
  Real getDistance(const std::vector<Real>& a, const std::vector<Real>& b)
  {
    Real difference = 0, size = 0;
    for (std::size_t e = 0; e < b.size(); ++e)
    {
      difference += (a[e] - b[e]) * (a[e] - b[e]);
      size += b[e] * b[e];
    }
    return std::sqrt(difference / size);
  }

  /// @brief Blood for the checks of the transport: one relaxation time, no shear thinning.
  BloodLaw makeMaxwellLaw()
  {
    BloodLaw law;
    law.law = Law::Viscoelastic;
    law.zeroShearViscosity = law.viscosity;
    law.relaxationTime = 0.05;
    return law;
  }

  /// Time step of the checks of the transport (s).
  constexpr Real TransportStep = 1.0e-3;

  /// Steps of the checks of the transport.
  constexpr int TransportSteps = 10;

  /**
   * @brief Moves the mesh of a state to a displacement and sets its velocity.
   * @param[in] state Blood. @param[in] displacement New displacement (m).
   */
  void moveTo(const BloodState& state, const std::vector<Real>& displacement)
  {
    const auto old = fetchToHost(state.displacement);
    const auto reference = fetchToHost(state.reference);
    std::vector<Real> x(reference), w(reference);
    for (std::size_t e = 0; e < x.size(); ++e)
    {
      x[e] = reference[e] + displacement[e];
      w[e] = (displacement[e] - old[e]) / TransportStep;
    }
    sendToDevice(old, state.displacementOld);
    sendToDevice(displacement, state.displacement);
    sendToDevice(x, state.coordinates);
    sendToDevice(w, state.meshVelocity);
  }

  /**
   * @brief Uniform conformation while the vertices inside move.
   * @param[in] mesh Mesh. @param[in] relative Whether the law is fed, wrongly, with the
   *            velocity relative to the mesh.
   * @param[out] moved Vertices that move. @param[out] error Distance of the
   *             conformation to the exact relaxation.
   * @return Largest difference of the logarithm of the conformation between vertices.
   */
  Real runUniform(const BloodMesh& mesh, bool relative, int& moved, Real& error)
  {
    const BloodLaw law = makeMaxwellLaw();
    const BloodState state = makeBloodState(mesh);
    BloodRheology rheology(state, law);
    const std::size_t N = static_cast<std::size_t>(mesh.nodes);
    Eigen::Matrix3d start;
    start << 2.0, 0.5, 0.2, 0.5, 1.5, 0.1, 0.2, 0.1, 1.2;
    std::vector<Real> psi(6 * N);
    for (std::size_t i = 0; i < N; ++i)
      setTensor(psi, i, N, apply(start, [](Real v) { return std::log(v); }));
    sendToDevice(psi, rheology.getLogConformation());
    // A bump inside, away from the wall and from the caps, that goes back and forth.
    static constexpr Real Amplitude = 2.0e-4;
    static constexpr Real Inner = 0.45;
    const Real direction[3] = {1.0, 0.5, 0.3};
    moved = 0;
    for (int step = 1; step <= TransportSteps; ++step)
    {
      std::vector<Real> d(3 * N, 0.0);
      const Real phase = std::sin(2 * std::numbers::pi * step / TransportSteps);
      for (std::size_t i = 0; i < N; ++i)
      {
        const Real r =
          std::hypot(mesh.coordinates[i], mesh.coordinates[i + N]) / (Inner * Radius);
        const Real s = (mesh.coordinates[i + 2 * N] - 0.5 * Length) / (0.3 * Length);
        if (r >= 1 || std::abs(s) >= 1)
          continue;
        const Real bump = (1 - r * r) * (1 - r * r) * (1 - s * s) * (1 - s * s);
        for (std::size_t k = 0; k < 3; ++k)
          d[i + k * N] = Amplitude * phase * bump * direction[k];
        moved += step == 1 ? 1 : 0;
      }
      moveTo(state, d);
      if (relative)
      {
        // The mistake: u - w, which is -w, in the place of the velocity u = 0.
        auto w = fetchToHost(state.meshVelocity);
        for (Real& value : w)
          value = -value;
        sendToDevice(w, state.velocity);
        sendToDevice(w, state.next);
      }
      rheology.predict(state, TransportStep);
      rheology.correct(state, TransportStep);
    }
    psi = fetchToHost(rheology.getLogConformation());
    Real spread = 0;
    error = 0;
    const Real decay = std::exp(-TransportSteps * TransportStep / law.relaxationTime);
    const Eigen::Matrix3d exact =
      Eigen::Matrix3d::Identity() + decay * (start - Eigen::Matrix3d::Identity());
    for (std::size_t i = 0; i < N; ++i)
    {
      for (std::size_t k = 0; k < 6; ++k)
        spread = larger(spread, std::abs(psi[i + k * N] - psi[k * N]));
      error = larger(error,
        (apply(getTensor(psi, i, N), [](Real v) { return std::exp(v); }) - exact).norm());
    }
    return spread;
  }

  /**
   * @brief Conformation that varies in space while blood and mesh translate together.
   * @param[in] mesh Mesh. @param[in] relative Whether the conformation is carried by
   *            the velocity relative to the mesh; false is the control.
   * @return Largest distance of the conformation of a vertex to its exact relaxation.
   */
  Real runRiding(const BloodMesh& mesh, bool relative)
  {
    BloodLaw law = makeMaxwellLaw();
    law.isCarriedRelative = relative;
    const BloodState state = makeBloodState(mesh);
    BloodRheology rheology(state, law);
    const std::size_t N = static_cast<std::size_t>(mesh.nodes);
    std::vector<Real> psi(6 * N);
    std::vector<Eigen::Matrix3d> start(N);
    for (std::size_t i = 0; i < N; ++i)
    {
      const Real a =
        std::sin(400.0 * mesh.coordinates[i] + 150.0 * mesh.coordinates[i + 2 * N]);
      const Real b =
        std::cos(300.0 * mesh.coordinates[i + N] - 200.0 * mesh.coordinates[i + 2 * N]);
      Eigen::Matrix3d s;
      s << 0.6 * a, 0.3 * b, 0.1 * a, 0.3 * b, -0.2 * a, 0.2 * b, 0.1 * a, 0.2 * b,
        0.4 * b;
      setTensor(psi, i, N, s);
      start[i] = apply(s, [](Real v) { return std::exp(v); });
    }
    sendToDevice(psi, rheology.getLogConformation());
    // Across the axis of the tube, so that the caps stay in their planes.
    const Real speed[3] = {0.3, 0.2, 0.0};
    std::vector<Real> u(3 * N);
    for (std::size_t i = 0; i < N; ++i)
    {
      for (std::size_t k = 0; k < 3; ++k)
        u[i + k * N] = speed[k];
    }
    sendToDevice(u, state.velocity);
    sendToDevice(u, state.next);
    for (int step = 1; step <= TransportSteps; ++step)
    {
      std::vector<Real> d(3 * N);
      for (std::size_t e = 0; e < 3 * N; ++e)
        d[e] = step * TransportStep * u[e];
      moveTo(state, d);
      // The velocity of the mesh is that of the blood to the last bit.
      sendToDevice(u, state.meshVelocity);
      rheology.predict(state, TransportStep);
      rheology.correct(state, TransportStep);
    }
    psi = fetchToHost(rheology.getLogConformation());
    const Real decay = std::exp(-TransportSteps * TransportStep / law.relaxationTime);
    Real error = 0;
    for (std::size_t i = 0; i < N; ++i)
    {
      const Eigen::Matrix3d exact =
        Eigen::Matrix3d::Identity() + decay * (start[i] - Eigen::Matrix3d::Identity());
      error = larger(error,
        (apply(getTensor(psi, i, N), [](Real v) { return std::exp(v); }) - exact).norm());
    }
    return error;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv, "Viscoelastic blood on the moving mesh",
    [](const std::string& mesh, const std::string& results) {
      // ---- 1. Short relaxation time against the Newtonian blood ----
      {
        Case data = Test::makeCase(mesh, results, 1);
        data.steps = 30;
        // Ten times the viscosity of blood, so that it shapes the flow in 30 ms.
        static constexpr Real Solvent = 0.012;
        static constexpr Real Polymer = 0.023;
        static constexpr Real PressureRise = 500.0;
        data.outlets[0] = {.proximal = 5e7,
          .distal = 5e7,
          .compliance = 1e-12,
          .venous = Test::ReferencePressure};
        BloodOptions options;
        options.elasticModel = "oldroyd";
        options.solventViscosity = Solvent;
        options.polymerViscosity = Polymer;
        options.relaxation = 0.1 * data.dt;
        data.rheology = Rheology::Viscoelastic;
        const TubeRun elastic = runTube(data, options, PressureRise, false);
        data.rheology = Rheology::Newtonian;
        data.viscosity = Solvent + Polymer;
        const TubeRun total = runTube(data, options, PressureRise, false);
        data.viscosity = Solvent;
        const TubeRun solvent = runTube(data, options, PressureRise, false);
        const Real same = getDistance(elastic.velocity, total.velocity);
        const Real flow = std::abs(elastic.flow / total.flow - 1);
        const Real other = getDistance(elastic.velocity, solvent.velocity);
        const Real apart = getDistance(solvent.velocity, total.velocity);
        static constexpr Real Close = 0.05;
        static constexpr Real Far = 0.25;
        check(same < Close, "short relaxation: velocity against Newtonian (relative)",
          same, Close);
        check(flow < Close, "short relaxation: flow of the inlet against Newtonian", flow,
          Close);
        check(apart > Far, "control: the solvent alone is another flow", apart, Far);
        check(other > Far, "control: and the elastic run is not that one", other, Far);
      }

      // ---- 2. Positive conformation in a run of Owens' blood ----
      {
        Case data = Test::makeCase(mesh, results, 1);
        data.steps = 30;
        data.rheology = Rheology::Viscoelastic;
        data.outlets[0] = {.proximal = 2e8,
          .distal = 2e8,
          .compliance = 1e-12,
          .venous = Test::ReferencePressure};
        static constexpr Real PressureRise = 6000.0;
        const TubeRun run = runTube(data, BloodOptions(), PressureRise, true);
        std::printf("  largest shear rate times the time step %.3g\n", run.largestRate);
        check(run.smallest > 0 && std::isfinite(run.smallest),
          "smallest eigenvalue of the conformation", run.smallest, 0);
        check(run.largestTrace > 3 + 1e-3 && std::isfinite(run.largestTrace),
          "largest trace of the conformation: the blood is stretched", run.largestTrace,
          3);
        static constexpr int Lost = 20;
        check(run.lost > Lost, "control, explicit update of c: vertices not positive",
          static_cast<double>(run.lost), Lost);
        check(run.explicitSmallest < 0, "control: its smallest eigenvalue",
          run.explicitSmallest, 0);
      }

      // ---- 3 and 4. Transport on the moving mesh, without the flow solver ----
      const BloodMesh blood = readBloodMesh(mesh, 1.0e-3, {1, 2}, {4, 5});
      static constexpr Real Rounding = 1e-12;
      static constexpr Real Exact = 1e-9;
      static constexpr Real Seen = 1e-4;
      int moved = 0;
      Real error = 0;
      const Real spread = runUniform(blood, false, moved, error);
      check(moved > 20, "vertices inside that move", moved, 20);
      check(spread < Rounding, "uniform conformation, moving mesh: it stays uniform",
        spread, Rounding);
      check(error < Exact, "and relaxes as the exact solution", error, Exact);
      const Real strained = runUniform(blood, true, moved, error);
      check(
        strained > Seen, "control, law fed with u - w: it is strained", strained, Seen);
      const Real riding = runRiding(blood, true);
      check(riding < Exact, "blood and mesh translate: the values ride with the vertices",
        riding, Exact);
      const Real carried = runRiding(blood, false);
      check(carried > Seen, "control, carried by u: they move through the vertices",
        carried, Seen);
    });
}

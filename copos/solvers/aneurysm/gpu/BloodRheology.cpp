/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodRheology.cpp
 * @brief Stress of the blood on the moving mesh, with the kernels of the fluids of the
 *        atrium: Newtonian, Carreau-Yasuda and Owens' viscoelastic blood.
 */
#include "AtriumPieces.h"

namespace
{
  COPOS_ANEURYSM_ATRIUM_TYPES
  using namespace ::Copos::Aneurysm::Device;

#include "rheology/owens.inc"
#include "ptagx/foot.inc"
#include "rheology/flow.inc"
#include "rheology/transport.inc"

  /// Order of the interpolation at the feet of the characteristics.
  constexpr int TransportOrder = 1;

  /// Fraction of the quadratic term of that interpolation, which order one does not use.
  constexpr Real TransportBlend = 0.8;

  /**
   * Most time steps per relaxation time that the local update of the conformation of
   * the atrium integrates: it cuts the step in at most 64 parts of half a relaxation
   * time each.
   */
  constexpr Real MostStepsPerRelaxation = 32;

  /**
   * @brief Unit normals of the present wall at its vertices, the mean of those of its
   *        faces weighted by their areas; zero at the other vertices.
   * @param[in] state Blood.
   * @param[in] sum Work view, three per vertex.
   * @param[out] normal Normals, three per vertex.
   */
  void setWallNormals(
    const BloodState& state, const RealView& sum, const RealView& normal)
  {
    const int N = state.nodes;
    const auto faceVertices = state.faceVertices;
    const auto faceKind = state.faceKind;
    const auto x = state.coordinates;
    ::Kokkos::deep_copy(sum, Real(0));
    ::Kokkos::parallel_for(
      "Rheology::faceNormals", ::Kokkos::RangePolicy<Exec>(0, state.faces),
      KOKKOS_LAMBDA(const int f) {
        if (faceKind(f) != WallFace)
          return;
        int d[3];
        Real e[2][3];
        for (int a = 0; a < 3; ++a)
          d[a] = faceVertices(3 * f + a);
        for (int k = 0; k < 3; ++k)
        {
          e[0][k] = x(d[1] + k * N) - x(d[0] + k * N);
          e[1][k] = x(d[2] + k * N) - x(d[0] + k * N);
        }
        const Real n[3] = {e[0][1] * e[1][2] - e[0][2] * e[1][1],
          e[0][2] * e[1][0] - e[0][0] * e[1][2], e[0][0] * e[1][1] - e[0][1] * e[1][0]};
        for (int a = 0; a < 3; ++a)
        {
          for (int k = 0; k < 3; ++k)
            ::Kokkos::atomic_add(&sum(d[a] + k * N), n[k]);
        }
      });
    ::Kokkos::parallel_for(
      "Rheology::wallNormals", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        const Real n[3] = {sum(i), sum(i + N), sum(i + 2 * N)};
        const Real length = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int k = 0; k < 3; ++k)
          normal(i + k * N) = length > 0 ? n[k] / length : Real(0);
      });
  }

  /**
   * @brief Gradient along the wall of its velocity, at its vertices: the mean, weighted
   *        by their areas, of the gradients on the faces of the wall of each vertex.
   *
   * It reads the velocity of the mesh at the vertices of the wall alone, where it is
   * that of the wall, so it is zero for a wall at rest and for one that translates,
   * whatever the mesh does inside.
   *
   * @param[in] state Blood.
   * @param[in] area Work view, one per vertex.
   * @param[out] gradient Nine per vertex, by rows; zero off the wall.
   */
  void setWallGradient(
    const BloodState& state, const RealView& area, const RealView& gradient)
  {
    const int N = state.nodes;
    const auto faceVertices = state.faceVertices;
    const auto faceKind = state.faceKind;
    const auto x = state.coordinates;
    const auto w = state.meshVelocity;
    ::Kokkos::deep_copy(gradient, Real(0));
    ::Kokkos::deep_copy(area, Real(0));
    ::Kokkos::parallel_for(
      "Rheology::faceGradient", ::Kokkos::RangePolicy<Exec>(0, state.faces),
      KOKKOS_LAMBDA(const int f) {
        if (faceKind(f) != WallFace)
          return;
        int d[3];
        Real X[3][3];
        for (int a = 0; a < 3; ++a)
        {
          d[a] = faceVertices(3 * f + a);
          for (int k = 0; k < 3; ++k)
            X[a][k] = x(d[a] + k * N);
        }
        Real n[3] = {(X[1][1] - X[0][1]) * (X[2][2] - X[0][2]) -
            (X[1][2] - X[0][2]) * (X[2][1] - X[0][1]),
          (X[1][2] - X[0][2]) * (X[2][0] - X[0][0]) -
            (X[1][0] - X[0][0]) * (X[2][2] - X[0][2]),
          (X[1][0] - X[0][0]) * (X[2][1] - X[0][1]) -
            (X[1][1] - X[0][1]) * (X[2][0] - X[0][0])};
        const Real twice = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int k = 0; k < 3; ++k)
          n[k] /= twice;
        // Twice the area times the gradient of the function of the vertex a: the normal
        // times the edge opposite to it. The area cancels in the sum weighted by it.
        Real G[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        for (int a = 0; a < 3; ++a)
        {
          const int from = (a + 1) % 3, to = (a + 2) % 3;
          const Real e[3] = {
            X[to][0] - X[from][0], X[to][1] - X[from][1], X[to][2] - X[from][2]};
          const Real g[3] = {n[1] * e[2] - n[2] * e[1], n[2] * e[0] - n[0] * e[2],
            n[0] * e[1] - n[1] * e[0]};
          for (int r = 0; r < 3; ++r)
          {
            for (int c = 0; c < 3; ++c)
              G[3 * r + c] += Real(0.5) * w(d[a] + r * N) * g[c];
          }
        }
        for (int a = 0; a < 3; ++a)
        {
          for (int m = 0; m < 9; ++m)
            ::Kokkos::atomic_add(&gradient(9 * d[a] + m), G[m]);
          ::Kokkos::atomic_add(&area(d[a]), twice / 2);
        }
      });
    ::Kokkos::parallel_for(
      "Rheology::wallGradient", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        if (area(i) > 0)
        {
          for (int m = 0; m < 9; ++m)
            gradient(9 * i + m) /= area(i);
        }
      });
  }

  /**
   * @brief Takes the velocity gradient of recoverGradient() at the vertices of the
   *        wall, which is that of a wall at rest, to a wall that moves.
   *
   * Blood that sticks to the wall has the tangential derivatives of the velocity of the
   * wall, @f$ L_w (I - n n^T) @f$ with @f$ L_w @f$ its gradient along the wall
   * (setWallGradient()). Across the wall it keeps the shear
   * @f$ a_t n^T @f$ that recoverGradient() left and takes the stretch that keeps the
   * volume, @f$ -\mathrm{tr}(L_w (I - n n^T)) \, n n^T @f$.
   *
   * @param[in] d Vertex data, with the gradient of recoverGradient().
   * @param[in] onWall One at the vertices of the wall.
   * @param[in] meshGradient That of setWallGradient().
   */
  void moveWallGradient(
    const FlowData& d, const IntView& onWall, const RealView& meshGradient)
  {
    const int N = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto normal = d.wallNormal;
    ::Kokkos::parallel_for(
      "Rheology::moveWallGradient", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        if (!onWall(i))
          return;
        const Real n[3] = {normal(i), normal(i + N), normal(i + 2 * N)};
        Real T[3][3];
        Real trace = 0;
        for (int r = 0; r < 3; ++r)
        {
          Real across = 0;
          for (int k = 0; k < 3; ++k)
            across += meshGradient(9 * i + 3 * r + k) * n[k];
          for (int c = 0; c < 3; ++c)
            T[r][c] = meshGradient(9 * i + 3 * r + c) - across * n[c];
          trace += T[r][r];
        }
        Real L[3][3];
        for (int r = 0; r < 3; ++r)
        {
          for (int c = 0; c < 3; ++c)
          {
            L[r][c] = gradient(9 * i + 3 * r + c) + T[r][c] - trace * n[r] * n[c];
            gradient(9 * i + 3 * r + c) = L[r][c];
          }
        }
        Real s2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real e = 0.5 * (L[a][b] + L[b][a]);
            s2 += e * e;
          }
        }
        shearRate(i) = ::Kokkos::sqrt(2 * s2);
      });
  }

  /**
   * @brief Velocity that carries the values of the vertices over a step.
   * @param[in] state Blood.
   * @param[in] relative Whether it is the velocity relative to the mesh, zero on the
   *            wall; otherwise the velocity itself, which is the control of the checks.
   * @param[out] out Three per vertex.
   */
  void setCarrier(const BloodState& state, bool relative, const RealView& out)
  {
    const int N = state.nodes;
    const auto u = state.velocity;
    const auto w = state.meshVelocity;
    const auto onWall = state.onWall;
    ::Kokkos::parallel_for(
      "Rheology::carrier", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
      KOKKOS_LAMBDA(const int e) {
        if (!relative)
          out(e) = u(e);
        else
          out(e) = onWall(e % N) ? Real(0) : u(e) - w(e);
      });
  }

  /**
   * @brief Normal of the plane of the inlet at its vertices, zero at the others. It is a
   *        function of its own because nvcc takes no kernel inside a constructor.
   * @param[out] normal Three per vertex.
   */
  void setInletNormal(const BloodState& state, const RealView& normal)
  {
    const int N = state.nodes;
    const auto cap = state.cap;
    const auto axes = state.axes;
    ::Kokkos::parallel_for(
      "Rheology::inletNormal", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        for (int k = 0; k < 3; ++k)
          normal(i + k * N) = cap(i) == 0 ? axes(k) : Real(0);
      });
  }

  /**
   * @brief Volume of the cells of each vertex, a fourth of each. @param[out] volume One
   *        per vertex.
   */
  void setLumpedVolume(const BloodState& state, const RealView& volume)
  {
    const int N = state.nodes;
    const auto cv = state.cellVertices;
    const auto offsets = state.nodeOffsets;
    const auto incident = state.nodeCells;
    const auto x = state.coordinates;
    ::Kokkos::parallel_for(
      "Rheology::lumpedVolume", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i) {
        Real sum = 0;
        for (int e = offsets(i); e < offsets(i + 1); ++e)
        {
          const int c = incident(e);
          Real J[3][3];
          for (int k = 0; k < 3; ++k)
          {
            for (int a = 1; a < 4; ++a)
              J[k][a - 1] = x(cv(4 * c + a) + k * N) - x(cv(4 * c) + k * N);
          }
          sum += ::Kokkos::abs(determinant(J)) / 24;
        }
        volume(i) = sum;
      });
  }
}

namespace Copos::Aneurysm::Device
{
  /// @brief Fields of the kernels of the atrium and the constants of the blood.
  struct BloodRheology::Data
  {
    BloodLaw law; ///< Constants of this folder.
    Rheology model; ///< The same for the kernels of the atrium.
    FlowData flow; ///< Vertex data of those kernels.
    RealView meshGradient; ///< Gradient along the wall of its velocity.
    RealView area; ///< Work view, one per vertex.
    RealView work; ///< Work view, three per vertex.
  };

  BloodRheology::BloodRheology(const BloodState& state, const BloodLaw& law)
    : m_data(std::make_unique<Data>())
  {
    m_data->law = law;
    ::Kokkos::deep_copy(state.viscosity, law.viscosity);
    ::Kokkos::deep_copy(state.increment, Real(0));
    if (law.law == Law::Newtonian)
      return;
    Rheology model;
    model.etaZero = law.zeroShearViscosity;
    model.etaInf = law.viscosity;
    model.cyLambda = law.shearTime;
    model.cyN = law.shearIndex;
    model.cyA = law.shearYasuda;
    if (law.law == Law::Viscoelastic && !(law.viscosity > law.plasmaViscosity))
    {
      throw std::invalid_argument(
        "The viscoelastic blood needs a viscosity of high shear rate above that of the "
        "plasma.");
    }
    if (!(law.zeroShearViscosity >= law.viscosity))
    {
      throw std::invalid_argument(
        "The viscosity at rest of the blood is not below that of high shear rate.");
    }
    m_data->model = makeRheology(law.relaxationTime, law.plasmaViscosity, model);

    const size_t nodes = static_cast<size_t>(state.nodes);
    const size_t cells = static_cast<size_t>(state.cells);
    FlowData& d = m_data->flow;
    d.nodes = state.nodes;
    d.cells = state.cells;
    d.cellVertices = state.cellVertices;
    d.coordinates = state.coordinates;
    d.volume = RealView("Rheology::volume", nodes);
    d.cellNeighbours = state.cellNeighbours;
    d.nodeOffsets = state.nodeOffsets;
    d.nodeCells = state.nodeCells;
    d.wallNormal = RealView("Rheology::wallNormal", 3 * nodes);
    // Developed blood enters by the inlet: its vertices take the place of the veins.
    d.veinNormal = RealView("Rheology::inletNormal", 3 * nodes);
    setInletNormal(state, d.veinNormal);
    d.cellGradient = RealView("Rheology::cellGradient", 10 * cells);
    d.velocity = RealView("Rheology::velocity", 3 * nodes);
    d.gradient = RealView("Rheology::gradient", 9 * nodes);
    d.shearRate = RealView("Rheology::shearRate", nodes);
    d.viscosity = state.viscosity;
    d.increment = state.increment;
    d.extra0 = state.extra0;
    d.extra1 = state.extra1;
    d.extra2 = state.extra2;
    d.relaxation = RealView("Rheology::relaxation", nodes);
    d.size = RealView("Rheology::size", nodes);
    d.psi = RealView("Rheology::psi", 6 * nodes);
    d.psiComponents = 6;
    d.sizeAdvected = RealView("Rheology::sizeAdvected", nodes);
    d.psiAdvected = RealView("Rheology::psiAdvected", 6 * nodes);
    d.sizePredicted = RealView("Rheology::sizePredicted", nodes);
    d.psiPredicted = RealView("Rheology::psiPredicted", 6 * nodes);
    d.sizeIn = RealView("Rheology::sizeIn", nodes);
    d.psiIn = RealView("Rheology::psiIn", 6 * nodes);
    d.trace = RealView("Rheology::trace", nodes);
    d.stress = RealView("Rheology::stress", nodes);
    d.polymer = RealView("Rheology::polymer", 6 * nodes);
    d.footCell = IntView("Rheology::footCell", nodes);
    d.footState = IntView("Rheology::footState", nodes);
    d.footWeights = RealView("Rheology::footWeights", 4 * nodes);
    m_data->meshGradient = RealView("Rheology::meshGradient", 9 * nodes);
    m_data->work = RealView("Rheology::work", 3 * nodes);
    m_data->area = RealView("Rheology::area", nodes);
    // Blood at rest: the conformation is the identity and the aggregates are those of
    // no shear.
    ::Kokkos::deep_copy(d.size, m_data->model.steadySize(0));
    ::Kokkos::deep_copy(d.relaxation, m_data->model.steadyRelaxation(0));
    ::Kokkos::deep_copy(d.trace, Real(3));
    ::Kokkos::deep_copy(d.viscosity, m_data->model.viscosity(0));
  }

  BloodRheology::~BloodRheology() = default;

  void BloodRheology::predict(const BloodState& state, Real dt)
  {
    const BloodLaw& law = m_data->law;
    if (law.law == Law::Newtonian)
      return;
    const FlowData& d = m_data->flow;
    const Rheology& model = m_data->model;
    const bool elastic = law.law == Law::Viscoelastic;
    if (elastic && dt > MostStepsPerRelaxation * law.relaxationTime)
    {
      throw std::invalid_argument("The time step is " +
        std::to_string(dt / law.relaxationTime) +
        " relaxation times of the blood, and the update of the conformation integrates "
        "up to 32: shorten the time step, or use the law CY, which this blood is then.");
    }
    setWallNormals(state, m_data->work, d.wallNormal);
    setWallGradient(state, m_data->area, m_data->meshGradient);
    // The gradient of the velocity at the start of the step, which convects.
    ::Kokkos::deep_copy(d.velocity, state.velocity);
    recoverGradient(d);
    moveWallGradient(d, state.onWall, m_data->meshGradient);
    if (elastic)
    {
      inflowValues(d, model, false, true, model.steadySize(0), law.stretchFactor);
      // The values of the vertices ride with them: the blood carries them only by its
      // velocity relative to the mesh.
      setCarrier(state, law.isCarriedRelative, d.velocity);
      locateFeet(d, dt);
      advect(d, TransportOrder, TransportBlend);
      advanceStructure(
        d, d.psiPredicted, d.sizePredicted, model, false, dt, law.stretchFactor);
    }
    momentumStress(d, elastic ? d.psiPredicted : d.psi, model,
      elastic ? Fluid::Viscoelastic : Fluid::CarreauYasuda, law.viscosity, dt,
      law.gradientFactor, law.implicitFactor);
  }

  StressReport BloodRheology::correct(const BloodState& state, Real dt)
  {
    StressReport report;
    const BloodLaw& law = m_data->law;
    report.largestViscosity = report.smallestViscosity = law.viscosity;
    if (law.law == Law::Newtonian)
      return report;
    const FlowData& d = m_data->flow;
    const bool elastic = law.law == Law::Viscoelastic;
    if (elastic)
    {
      // The conformation again, from the values at the feet, with the new velocity.
      ::Kokkos::deep_copy(d.velocity, state.next);
      recoverGradient(d);
      moveWallGradient(d, state.onWall, m_data->meshGradient);
      advanceStructure(d, d.psi, d.size, m_data->model, false, dt, law.stretchFactor);
    }
    setLumpedVolume(state, d.volume);
    const Diagnostics diagnostics = diagnose(d, m_data->model, elastic);
    report.largestTrace = diagnostics.maxTrace;
    report.largestWeissenberg = diagnostics.maxWeissenberg;
    report.elasticEnergy = diagnostics.elasticEnergy;
    const auto shearRate = d.shearRate;
    const auto viscosity = d.viscosity;
    Real rate = 0, most = 0, least = 0;
    ::Kokkos::parallel_reduce(
      "Rheology::report", ::Kokkos::RangePolicy<Exec>(0, d.nodes),
      KOKKOS_LAMBDA(const int i, Real& a, Real& b, Real& c) {
        a = ::Kokkos::max(a, shearRate(i));
        b = ::Kokkos::max(b, viscosity(i));
        c = ::Kokkos::min(c, viscosity(i));
      },
      ::Kokkos::Max<Real>(rate), ::Kokkos::Max<Real>(most), ::Kokkos::Min<Real>(least));
    report.largestShearRate = rate;
    report.largestViscosity = most;
    report.smallestViscosity = least;
    return report;
  }

  RealView BloodRheology::getLogConformation() const
  {
    return m_data->flow.psi;
  }

  RealView BloodRheology::getGradient() const
  {
    return m_data->flow.gradient;
  }

  RealView BloodRheology::getRelaxation() const
  {
    return m_data->flow.relaxation;
  }
}

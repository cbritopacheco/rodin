  // What the flow programs of the atrium on a device share: the fluids and the
  // scalars of a step, the mesh in device memory, the copies between the host and
  // the device, the sums of a step, the lumped ventricle and the labels.
  // Included verbatim inside the anonymous namespace of the drivers, which
  // declare Real, Exec, Memory, RealView, IntView and the alias Ventricle.

  /// @brief Fluid model.
enum class Fluid
{
  Newtonian,
  CarreauYasuda,
  Viscoelastic,
  Thixotropic,
  Multimode
};

  /// @return Whether the fluid carries conformation tensors.
constexpr bool isElastic(Fluid fluid)
{
  return fluid == Fluid::Viscoelastic || fluid == Fluid::Thixotropic ||
    fluid == Fluid::Multimode;
}

  /// @brief A mesh of tetrahedra and its P1 vertices, in device memory.
struct P1Mesh
{
    int nodes = 0;
    int cells = 0;
    IntView cellVertices; ///< Four vertices per cell.
    RealView coordinates; ///< Component k of vertex i at i + k nodes.
    RealView volume;      ///< Lumped volume of a vertex.
};

  /// @brief Uploads host values. @return Device copy.
template <class T>
::Kokkos::View<T*, Memory> upload(const std::string& name, const T* data, size_t n)
{
  ::Kokkos::View<T*, Memory> device(
    ::Kokkos::view_alloc(name, ::Kokkos::WithoutInitializing), n);
  ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(data, n);
  ::Kokkos::deep_copy(device, host);
  return device;
}

  /// @brief Copies host values to a device view of the same size.
void toDevice(const Real* data, const RealView& device)
{
  ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
    data, device.extent(0));
  ::Kokkos::deep_copy(device, host);
}

  /// @brief Copies a device view to the host. @return Host copy.
Rodin::Math::Vector<Real> toHost(const RealView& device)
{
  Rodin::Math::Vector<Real> res(device.extent(0));
  ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
    res.data(), res.size());
  ::Kokkos::deep_copy(host, device);
  return res;
}

  /// @brief Scalars of the flow problem of a step.
struct FlowCoefficients
{
    Real rho;
    Real dtEff;           ///< dt, or 2 dt/3 for BDF2.
    Real pIn, pOut;       ///< Pressures of the veins and the mitral plane.
    Real inletImpedance;  ///< Of the veins.
    Real mitralImpedance; ///< Of the mitral plane; 0 without the ventricle.
    Fluid fluid;
    bool residual;        ///< stab=asgs
    Real tauInertia = 0;  ///< The term (2/dt)^2 of 1/tau^2, where it is taken.
};

  /// @brief out = a x + b y, entry by entry.
void combine(const RealView& out, Real a, const RealView& x, Real b, const RealView& y)
{
  ::Kokkos::parallel_for(
    "Flow::combine", ::Kokkos::RangePolicy<Exec>(0, out.extent(0)),
    KOKKOS_LAMBDA(const int i) { out(i) = a * x(i) + b * y(i); });
}

  /// @return The coefficients of a grid function, in device memory.
template <class GridFunction>
RealView coefficients(GridFunction& f)
{
  return f.getData().getView();
}

  /// @param J Matrix. @return Its determinant.
KOKKOS_INLINE_FUNCTION Real determinant(const Real (&J)[3][3])
{
  return J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
    J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
    J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
}

  /**
   * @brief Adjugate of a matrix, its inverse times its determinant.
   * @param J Matrix.
   * @param[out] A Adjugate.
   */
KOKKOS_INLINE_FUNCTION void adjugate(const Real (&J)[3][3], Real (&A)[3][3])
{
  A[0][0] = J[1][1] * J[2][2] - J[1][2] * J[2][1];
  A[0][1] = J[0][2] * J[2][1] - J[0][1] * J[2][2];
  A[0][2] = J[0][1] * J[1][2] - J[0][2] * J[1][1];
  A[1][0] = J[1][2] * J[2][0] - J[1][0] * J[2][2];
  A[1][1] = J[0][0] * J[2][2] - J[0][2] * J[2][0];
  A[1][2] = J[0][2] * J[1][0] - J[0][0] * J[1][2];
  A[2][0] = J[1][0] * J[2][1] - J[1][1] * J[2][0];
  A[2][1] = J[0][1] * J[2][0] - J[0][0] * J[2][1];
  A[2][2] = J[0][0] * J[1][1] - J[0][1] * J[1][0];
}

  /**
   * @brief Gradients of the barycentric coordinates of a tetrahedron.
   *
   * The rows of the inverse of J are those of the coordinates 1, 2 and 3.
   *
   * @param J Its edges from vertex 0, by columns.
   * @param[out] G Gradient of each coordinate, by rows.
   * @return Determinant of J.
   */
KOKKOS_INLINE_FUNCTION Real barycentricGradients(const Real (&J)[3][3], Real (&G)[4][3])
{
  const Real det = determinant(J);
  Real A[3][3];
  adjugate(J, A);
  for (int k = 0; k < 3; ++k)
  {
    for (int a = 0; a < 3; ++a)
      G[a + 1][k] = A[a][k] / det;
    G[0][k] = -(G[1][k] + G[2][k] + G[3][k]);
  }
  return det;
}

  /**
   * @brief Flow rates, mean pressures, largest velocity component, kinetic
   *        energy and the energy removed by the time scheme, in one pass over
   *        the device data of the step.
   */
struct FlowSums
{
    struct value_type
    {
        Real veinFlux, mitralFlux, veinPressure, mitralPressure, kinetic, jump, speed;
    };

    int nodes;
    bool second; ///< BDF2: the jump is u^{n+1} - 2 u^n + u^{n-1}.
    RealView next, current, previous, pressure, volume;
    RealView veinFlux, mitralFlux, veinMean, mitralMean;

    KOKKOS_INLINE_FUNCTION void init(value_type& v) const
    {
      v = {0, 0, 0, 0, 0, 0, 0};
    }

    KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
    {
      v.veinFlux += w.veinFlux;
      v.mitralFlux += w.mitralFlux;
      v.veinPressure += w.veinPressure;
      v.mitralPressure += w.mitralPressure;
      v.kinetic += w.kinetic;
      v.jump += w.jump;
        // A NaN wins, so that a diverged step is seen.
      v.speed = (v.speed >= w.speed || v.speed != v.speed) ? v.speed : w.speed;
    }

    KOKKOS_INLINE_FUNCTION void operator()(const int i, value_type& v) const
    {
      for (int c = 0; c < 3; ++c)
      {
        const int k = i + c * nodes;
        const Real u = next(k);
        const Real jump = second ? u - 2 * current(k) + previous(k) : u - current(k);
        v.veinFlux += veinFlux(k) * u;
        v.mitralFlux += mitralFlux(k) * u;
        v.kinetic += volume(i) * u * u;
        v.jump += volume(i) * jump * jump;
        const Real a = u < 0 ? -u : u;
        v.speed = (v.speed >= a || v.speed != v.speed) ? v.speed : a;
      }
      v.veinPressure += veinMean(i) * pressure(i);
      v.mitralPressure += mitralMean(i) * pressure(i);
    }
};

#include "../../ventricle.inc"

  /**
   * @brief Lumped ventricle whose atrial pressure is a variable of the driver.
   * @param period Cardiac period.
   * @param atrialPressure Mean pressure of the mitral plane, read at every step.
   * @param stiffness Factor on the diastolic stiffness of the chamber.
   * @return Input of the ventricle.
   */
Ventricle::Input ventricleInput(
  Real period, const Real* atrialPressure, Real stiffness = 1)
{
  return ventricleInput(
    period, [atrialPressure](Real) { return *atrialPressure; }, stiffness);
}

  // Labels of the Atrium meshes.
constexpr Rodin::Geometry::Attribute wall = 4;
constexpr Rodin::Geometry::Attribute mitral = 6;
constexpr std::array<Rodin::Geometry::Attribute, 4> veins{1, 2, 3, 5};

  /**
   * @brief Computes the incidences that the programs read: a cell to its faces,
   *        a face to its edges and an edge to its vertices, which the P1 spaces
   *        ask for, and a face to its cells, which tells the boundary. All the
   *        pairs of dimensions would take most of the memory of a run.
   * @param host Mesh on the host.
   */
template <class Mesh>
void computeIncidences(Mesh& host)
{
  for (size_t d = 1; d <= 3; ++d)
    host.getConnectivity().compute(d, d - 1);
  host.getConnectivity().compute(2, 3);
}

  /// @brief The vertices of a mesh on the host, indexed as those of P1Mesh.
struct HostVertices
{
    std::vector<int> dof; ///< Index in the P1 data of a vertex of the mesh.
    std::vector<int> cellVertices;
    std::vector<Real> coordinates;
    Rodin::Math::Vector<Real> volume;
};

  /**
   * @brief Sends a mesh of tetrahedra to the device, indexed as the data of the
   *        P1 grid functions: by the degree of freedom of the vertex in the
   *        scalar space, which is not the index of the vertex.
   * @param mesh Receives the mesh. @param host Mesh on the host.
   * @param qh Scalar P1 space. @param vh Vector P1 space.
   * @return The same data on the host, or nothing (with a message) if the
   *         spaces do not number the vertices by components.
   */
template <class Mesh, class ScalarSpace, class VectorSpace>
std::optional<HostVertices> setupMesh(
  P1Mesh& mesh, const Mesh& host, const ScalarSpace& qh, const VectorSpace& vh)
{
  const size_t nodes = host.getVertexCount();
  const size_t cells = host.getCellCount();
  HostVertices res;
  std::vector<int>& dof = res.dof;
  std::vector<int>& cv = res.cellVertices;
  std::vector<Real>& x = res.coordinates;
  dof.resize(nodes);
  {
    std::vector<char> taken(nodes, 0);
    for (size_t i = 0; i < nodes; ++i)
    {
      const auto& scalar = qh.getDOFs(0, i);
      const auto& vector = vh.getDOFs(0, i);
      const size_t d = static_cast<size_t>(scalar(0));
      bool valid = scalar.size() == 1 && vector.size() == 3 && d < nodes && !taken[d];
      for (size_t r = 0; valid && r < 3; ++r)
        valid = static_cast<size_t>(vector(r)) == d + r * nodes;
      if (!valid)
      {
        std::cerr << "Unexpected numbering of the P1 spaces at vertex " << i << std::endl;
        return std::nullopt;
      }
      taken[d] = 1;
      dof[i] = static_cast<int>(d);
    }
  }
  cv.resize(4 * cells);
  for (size_t c = 0; c < cells; ++c)
  {
    const auto& key = host.getConnectivity().getPolytope(3, c);
    for (std::uint8_t a = 0; a < 4; ++a)
      cv[4 * c + a] = dof[key(a)];
  }
  x.resize(3 * nodes);
  for (size_t i = 0; i < nodes; ++i)
  {
    const auto X = host.getVertexCoordinates(i);
    for (size_t k = 0; k < 3; ++k)
      x[dof[i] + k * nodes] = X(k);
  }
  res.volume = Rodin::Math::Vector<Real>::Zero(nodes);
  for (size_t c = 0; c < cells; ++c)
  {
    Real e[3][3];
    for (int a = 1; a < 4; ++a)
    {
      for (int k = 0; k < 3; ++k)
        e[a - 1][k] = x[cv[4 * c + a] + k * nodes] - x[cv[4 * c] + k * nodes];
    }
    const Real det = determinant(e);
    for (int a = 0; a < 4; ++a)
      res.volume(cv[4 * c + a]) += std::abs(det) / 24;
  }
  mesh.nodes = static_cast<int>(nodes);
  mesh.cells = static_cast<int>(cells);
  mesh.cellVertices = upload("Flow::cellVertices", cv.data(), cv.size());
  mesh.coordinates = upload("Flow::coordinates", x.data(), x.size());
  mesh.volume = upload("Flow::volume", res.volume.data(), nodes);
  return res;
}

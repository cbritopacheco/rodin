/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodElasticity.cpp
 * @brief Elastic stress of the blood on a moving mesh, with the local functions of
 *        the device program.
 */
#include "BloodElasticity.h"

#include <map>
#include <stdexcept>
#include <string>

// The local functions of the device program, compiled for the host as its own test
// test_owens.cpp compiles them.
#include "../../atrium/gpu/SerialKokkos.h"

namespace Copos::Aneurysm::Owens
{
#include "../../atrium/gpu/rheology/owens.inc"
}

namespace Copos::Aneurysm
{
  namespace
  {
    using Real = BloodMesh::Real;
    using Vector3 = BloodMesh::Vector3;
    using Matrix3 = BloodMesh::Matrix3;

    /// Where the foot of a characteristic is.
    enum class Foot
    {
      Still, ///< The vertex does not move against the mesh.
      Inside, ///< In a cell.
      Opening, ///< Beyond an opening, brought back to its face.
      Wall ///< Beyond the wall, brought back to its face.
    };

    /**
     * @brief A matrix as the device functions take it. @param[in] m Matrix.
     * @return The same values.
     */
    Owens::Tensor toTensor(const Matrix3& m)
    {
      Owens::Tensor t;
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
          t.a[i][j] = m(i, j);
      }
      return t;
    }

    /// @brief A matrix of the device functions. @param[in] t Tensor. @return Matrix.
    Matrix3 toMatrix(const Owens::Tensor& t)
    {
      Matrix3 m;
      for (int i = 0; i < 3; ++i)
      {
        for (int j = 0; j < 3; ++j)
          m(i, j) = t.a[i][j];
      }
      return m;
    }

    /**
     * @brief Shear rate of a gradient. @param[in] L Gradient.
     * @return @f$ \sqrt{2 D : D} @f$.
     */
    Real getShearRate(const Matrix3& L)
    {
      return std::sqrt(0.5 * (L + L.transpose()).squaredNorm());
    }
  }

  /// @brief Topology of the mesh and state of the elastic part.
  struct BloodElasticity::Implementation
  {
    static constexpr int Corners = BloodMesh::CellVertices; ///< Vertices of a cell.

    /// Largest number of pieces in which the local update cuts a step (owens.inc).
    static constexpr Real LargestLoad = 64.0;

    /// A coordinate above this, negative, is taken as on the face of the cell.
    static constexpr Real InsideTolerance = -1.0e-12;

    Parameters parameters; ///< Data.
    Owens::Rheology model; ///< Constants of Owens' blood, as the device has them.
    Real modulus = 0; ///< Elastic modulus (Pa).
    int vertices = 0; ///< Vertices of the mesh.
    std::vector<int> offsets; ///< Start of the cells of each vertex in `incident`.
    std::vector<int> incident; ///< Cells of each vertex.
    std::vector<std::array<int, Corners>> neighbours; ///< Cell across each face, or -1.
    std::vector<std::array<int, Corners>> boundary; ///< Label of each boundary face.
    std::vector<char> onWall; ///< Whether each vertex is on the wall.
    std::vector<char> onOpening; ///< Whether each vertex is on an opening.
    std::vector<char> onInlet; ///< Whether each vertex is on the inlet.
    std::vector<int> wallFaces; ///< Faces of the wall.
    std::vector<int> inletFaces; ///< Faces of the inlet.

    Eigen::VectorXd psi; ///< Logarithm of the conformation, six per vertex.
    Eigen::VectorXd inflow; ///< Values that a foot beyond an opening takes.
    Eigen::VectorXd advected; ///< Values at the feet of the characteristics.
    std::vector<Matrix3> gradient; ///< Gradient of the velocity at the vertices.
    Field oldVelocity; ///< Velocity of the start of the step of the last prediction.
    Field previousVelocity; ///< Velocity of the start of the step before.
    bool hasPrevious = false; ///< Whether a step has ended.
    std::vector<BloodMesh::CellGeometry> geometry; ///< Of the cells, present mesh.
    std::vector<Real> cellViscosity; ///< Added viscosity of each cell (Pa s).
    std::vector<Matrix3> cellStress; ///< Stress of the load of each cell (Pa).

    /// @brief Whether a label is in a list. @return Whether it is.
    static bool has(const std::vector<int>& labels, int label)
    {
      return std::find(labels.begin(), labels.end(), label) != labels.end();
    }

    /**
     * @brief Builds the topology.
     * @param[in] data Data.
     * @param[in] mesh Mesh.
     */
    Implementation(const Parameters& data, const BloodMesh& mesh)
      : parameters(data),
        vertices(mesh.getVertexCount())
    {
      const ElasticLaw& law = data.law;
      if (law.model == ElasticModel::Owens)
      {
        Owens::Rheology constants;
        constants.etaZero = data.carreau.mu0;
        constants.etaInf = data.carreau.muInf;
        constants.cyLambda = data.carreau.lambda;
        constants.cyN = data.carreau.n;
        constants.cyA = data.carreau.yasuda;
        if (!(constants.etaInf > law.solventViscosity))
        {
          throw std::invalid_argument(
            "Owens' blood needs the viscosity of high shear rate above that of the "
            "plasma, -aneurysm_ve_solvent_viscosity.");
        }
        model =
          Owens::makeRheology(law.cellRelaxation, law.solventViscosity, constants);
        modulus = model.modulus;
      }
      else
      {
        modulus = law.polymerViscosity / law.relaxation;
      }

      const int cells = mesh.getCellCount();
      // Cells of each vertex.
      offsets.assign(vertices + 1, 0);
      for (const auto& cell : mesh.cells)
      {
        for (const int v : cell)
          ++offsets[v + 1];
      }
      for (int v = 0; v < vertices; ++v)
        offsets[v + 1] += offsets[v];
      incident.resize(offsets[vertices]);
      std::vector<int> next(offsets.begin(), offsets.end() - 1);
      for (int c = 0; c < cells; ++c)
      {
        for (const int v : mesh.cells[c])
          incident[next[v]++] = c;
      }
      // Cell across the face opposite to each vertex of each cell.
      const auto getFace = [&](int c, int skipped) {
        std::array<int, 3> face{};
        int k = 0;
        for (int a = 0; a < Corners; ++a)
        {
          if (a != skipped)
            face[k++] = mesh.cells[c][a];
        }
        std::sort(face.begin(), face.end());
        return face;
      };
      std::map<std::array<int, 3>, std::pair<int, int>> open;
      neighbours.assign(cells, {-1, -1, -1, -1});
      boundary.assign(cells, {0, 0, 0, 0});
      for (int c = 0; c < cells; ++c)
      {
        for (int a = 0; a < Corners; ++a)
        {
          const auto face = getFace(c, a);
          const auto found = open.find(face);
          if (found == open.end())
          {
            open[face] = {c, a};
            continue;
          }
          neighbours[c][a] = found->second.first;
          neighbours[found->second.first][found->second.second] = c;
          open.erase(found);
        }
      }
      onWall.assign(vertices, 0);
      onOpening.assign(vertices, 0);
      onInlet.assign(vertices, 0);
      for (std::size_t f = 0; f < mesh.faces.size(); ++f)
      {
        std::array<int, 3> face = mesh.faces[f];
        std::sort(face.begin(), face.end());
        const auto found = open.find(face);
        if (found == open.end())
          throw std::runtime_error("A face of the boundary is on no cell.");
        const int label = mesh.labels[f];
        boundary[found->second.first][found->second.second] = label;
        const bool isWall = has(data.walls, label);
        const bool isInlet = label == data.inlet;
        if (!isWall && !isInlet && !has(data.outlets, label))
        {
          throw std::runtime_error("The label " + std::to_string(label) +
            " of a face is not that of the wall or of an opening.");
        }
        if (isWall)
          wallFaces.push_back(static_cast<int>(f));
        if (isInlet)
          inletFaces.push_back(static_cast<int>(f));
        for (const int v : mesh.faces[f])
        {
          (isWall ? onWall : onOpening)[v] = 1;
          if (isInlet)
            onInlet[v] = 1;
        }
      }

      psi.setZero(Components * vertices);
      inflow = psi;
      advected = psi;
      gradient.assign(vertices, Matrix3::Zero());
      oldVelocity.setZero(3 * vertices);
      previousVelocity.setZero(3 * vertices);
      geometry.resize(cells);
      cellViscosity.assign(cells, 0.0);
      cellStress.assign(cells, Matrix3::Zero());
    }

    /// @brief Relaxation time. @param[in] shearRate Shear rate (1/s). @return Time.
    Real getRelaxation(Real shearRate) const
    {
      return parameters.law.model == ElasticModel::Owens
        ? model.steadyRelaxation(shearRate)
        : parameters.law.relaxation;
    }

    /**
     * @brief Gradient of a velocity at the vertices, step 1.
     * @param[in] mesh Mesh with the present positions.
     * @param[in] velocity Velocity.
     * @param[out] result Gradient of each vertex.
     */
    void recoverGradient(
      const BloodMesh& mesh, const Field& velocity, std::vector<Matrix3>& result) const
    {
      std::vector<Real> weight(vertices, 0.0);
      result.assign(vertices, Matrix3::Zero());
      for (int c = 0; c < mesh.getCellCount(); ++c)
      {
        const Matrix3 L = mesh.getGradient(c, geometry[c], velocity);
        for (const int v : mesh.cells[c])
        {
          result[v] += geometry[c].volume * L;
          weight[v] += geometry[c].volume;
        }
      }
      // Normal of each vertex of the wall: that of its faces, weighted by their areas.
      std::vector<Vector3> normal(vertices, Vector3::Zero());
      for (const int f : wallFaces)
      {
        const Vector3 area = mesh.getAreaVector(f);
        for (const int v : mesh.faces[f])
          normal[v] += area;
      }
      for (int v = 0; v < vertices; ++v)
      {
        Matrix3& L = result[v];
        L /= weight[v];
        // The divergence of a stabilised velocity is not zero and would pump the
        // isotropic part of the conformation.
        L -= L.trace() / 3 * Matrix3::Identity();
        if (!onWall[v])
          continue;
        const Vector3 n = normal[v].normalized();
        Vector3 shear = L * n;
        shear -= shear.dot(n) * n;
        L = shear * n.transpose();
      }
    }

    /**
     * @brief Finds the cell of a point by walking from a cell.
     * @param[in] mesh Mesh with the present positions.
     * @param[in] X Point.
     * @param[in,out] cell Cell of the start, and that of the point.
     * @param[out] b Barycentric coordinates of the point in the cell.
     * @return Where the point is; one beyond the boundary is brought back to it.
     */
    Foot locate(
      const BloodMesh& mesh, const Vector3& X, int& cell, std::array<Real, Corners>& b)
    {
      const int limit = mesh.getCellCount();
      for (int walked = 0; walked <= limit; ++walked)
      {
        const auto& g = geometry[cell];
        const Vector3 offset = X - mesh.points[mesh.cells[cell][0]];
        b[0] = 1;
        for (int a = 1; a < Corners; ++a)
        {
          b[a] = g.gradients[a].dot(offset);
          b[0] -= b[a];
        }
        int lowest = 0;
        for (int a = 1; a < Corners; ++a)
        {
          if (b[a] < b[lowest])
            lowest = a;
        }
        if (b[lowest] >= InsideTolerance)
          return Foot::Inside;
        const int across = neighbours[cell][lowest];
        if (across >= 0)
        {
          cell = across;
          continue;
        }
        // Back to the face of the boundary: the coordinates that are left, in scale.
        Real sum = 0;
        for (int a = 0; a < Corners; ++a)
        {
          b[a] = a == lowest ? 0.0 : std::max(b[a], 0.0);
          sum += b[a];
        }
        for (int a = 0; a < Corners; ++a)
          b[a] /= sum;
        return has(parameters.walls, boundary[cell][lowest]) ? Foot::Wall
                                                             : Foot::Opening;
      }
      throw std::runtime_error(
        "The foot of a characteristic of the elastic stress was not found. Reduce "
        "-aneurysm_dt.");
    }

    /**
     * @brief Values that a foot beyond an opening takes: the conformation of the
     *        steady shear of the axial velocity on the inlet, the present one elsewhere.
     * @param[in] mesh Mesh with the present positions.
     */
    void setInflow(const BloodMesh& mesh)
    {
      inflow = psi;
      Vector3 axis = Vector3::Zero();
      for (const int f : inletFaces)
        axis += mesh.getAreaVector(f);
      axis.normalize();
      const Real n[3] = {axis(0), axis(1), axis(2)};
      for (int v = 0; v < vertices; ++v)
      {
        if (!onInlet[v])
          continue;
        // Gradient of the axial speed across the section.
        Vector3 across = gradient[v].transpose() * axis;
        across -= across.dot(axis) * axis;
        const Real shearRate = across.norm();
        Real lambda = getRelaxation(shearRate);
        lambda /= Owens::steadyPTTFactor(lambda * shearRate, parameters.law.ptt);
        const Real g[3] = {across(0), across(1), across(2)};
        Owens::steadyShear(n, g, lambda, &inflow(Components * v));
      }
    }

    /**
     * @brief Values of the logarithm of the conformation at the feet, step 2.
     * @param[in] mesh Mesh with the present positions.
     * @param[in] meshVelocity Velocity of the mesh.
     */
    void transport(const BloodMesh& mesh, const Field& meshVelocity)
    {
      static constexpr Real Extrapolation = 1.5;
      const Real dt = parameters.dt;
      for (int v = 0; v < vertices; ++v)
      {
        advected.segment<Components>(Components * v) =
          psi.segment<Components>(Components * v);
        if (onWall[v])
          continue;
        // Velocity of the middle of the step, relative to the mesh.
        Vector3 relative = oldVelocity.segment<3>(3 * v);
        if (hasPrevious)
        {
          relative = Extrapolation * relative +
            (1 - Extrapolation) * previousVelocity.segment<3>(3 * v);
        }
        if (parameters.usesMeshVelocity)
          relative -= meshVelocity.segment<3>(3 * v);
        if (relative.squaredNorm() == 0)
          continue;
        int cell = incident[offsets[v]];
        std::array<Real, Corners> b{};
        const Foot foot = locate(mesh, mesh.points[v] - dt * relative, cell, b);
        const Eigen::VectorXd& from = foot == Foot::Opening ? inflow : psi;
        Eigen::Matrix<Real, Components, 1> value =
          Eigen::Matrix<Real, Components, 1>::Zero();
        for (int a = 0; a < Corners; ++a)
          value += b[a] * from.segment<Components>(Components * mesh.cells[cell][a]);
        advected.segment<Components>(Components * v) = value;
      }
    }

    /**
     * @brief Local update of the conformation of a vertex over the step, with the
     *        function of the device program (owens.inc).
     * @param[in] vertex Vertex.
     * @param[in] L Gradient of the velocity.
     * @param[out] lambda Relaxation time of the shear rate of the gradient.
     * @return Logarithm of the conformation at the end of the step.
     */
    Eigen::Matrix<Real, Components, 1> update(
      int vertex, const Matrix3& L, Real& lambda)
    {
      const Real dt = parameters.dt;
      lambda = getRelaxation(getShearRate(L));
      if (2 * dt / lambda > LargestLoad)
      {
        throw std::runtime_error("The relaxation time " + std::to_string(lambda) +
          " s of the elastic stress is below a 32nd of the time step, where its local "
          "update is not accurate. Reduce -aneurysm_dt or use the law CY.");
      }
      Eigen::Matrix<Real, Components, 1> value =
        advected.segment<Components>(Components * vertex);
      Owens::advance(value.data(), toTensor(L), lambda, dt, parameters.law.ptt);
      if (!value.allFinite())
      {
        throw std::runtime_error(
          "The conformation of the blood is not a number. Reduce -aneurysm_dt, or "
          "bound the stretch with -aneurysm_ve_ptt.");
      }
      return value;
    }
  };

  BloodElasticity::BloodElasticity(const Parameters& parameters, const BloodMesh& mesh)
    : m_implementation(std::make_unique<Implementation>(parameters, mesh))
  {}

  BloodElasticity::~BloodElasticity() = default;

  void BloodElasticity::predict(
    const BloodMesh& mesh, const Field& oldVelocity, const Field& meshVelocity)
  {
    auto& s = *m_implementation;
    const int cells = mesh.getCellCount();
    const Real dt = s.parameters.dt;
    const ElasticLaw& law = s.parameters.law;
    s.oldVelocity = oldVelocity;
    for (int c = 0; c < cells; ++c)
      s.geometry[c] = mesh.getGeometry(c);
    s.recoverGradient(mesh, oldVelocity, s.gradient);
    s.setInflow(mesh);
    s.transport(mesh, meshVelocity);

    // Step 3 at the vertices, and what the cells take of it.
    std::vector<Matrix3> stress(s.vertices);
    std::vector<Real> devss(s.vertices), response(s.vertices);
    for (int v = 0; v < s.vertices; ++v)
    {
      Real lambda = 0;
      const auto predicted = s.update(v, s.gradient[v], lambda);
      Real largest = 0;
      const Matrix3 c = toMatrix(Owens::conformation(predicted.data(), largest));
      stress[v] = s.modulus * (c - Matrix3::Identity());
      devss[v] = law.devss * s.modulus * lambda;
      response[v] =
        law.implicit * s.modulus * lambda * (1 - std::exp(-dt / lambda)) * largest;
    }
    static constexpr Real Quarter = 0.25;
    for (int c = 0; c < cells; ++c)
    {
      Matrix3 tau = Matrix3::Zero();
      Matrix3 L = Matrix3::Zero();
      Real etaA = 0;
      Real etaD = 0;
      for (const int v : mesh.cells[c])
      {
        tau += Quarter * stress[v];
        L += Quarter * s.gradient[v];
        etaA += Quarter * devss[v];
        etaD += Quarter * response[v];
      }
      const Matrix3 old = mesh.getGradient(c, s.geometry[c], oldVelocity);
      s.cellViscosity[c] = etaA + etaD;
      s.cellStress[c] =
        -tau + etaA * (L + L.transpose()) + etaD * (old + old.transpose());
    }
  }

  void BloodElasticity::correct(const BloodMesh& mesh, const Field& velocity)
  {
    auto& s = *m_implementation;
    const Field middle = 0.5 * (s.oldVelocity + velocity);
    for (int c = 0; c < mesh.getCellCount(); ++c)
      s.geometry[c] = mesh.getGeometry(c);
    std::vector<Matrix3> gradient;
    s.recoverGradient(mesh, middle, gradient);
    for (int v = 0; v < s.vertices; ++v)
    {
      Real lambda = 0;
      s.psi.segment<Components>(Components * v) = s.update(v, gradient[v], lambda);
    }
    s.previousVelocity = s.oldVelocity;
    s.hasPrevious = true;
  }

  const std::vector<BloodElasticity::Real>& BloodElasticity::getCellViscosity() const
  {
    return m_implementation->cellViscosity;
  }

  const std::vector<BloodElasticity::Matrix3>& BloodElasticity::getCellStress() const
  {
    return m_implementation->cellStress;
  }

  const Eigen::VectorXd& BloodElasticity::getLogConformation() const
  {
    return m_implementation->psi;
  }

  void BloodElasticity::setLogConformation(const Eigen::VectorXd& psi)
  {
    if (psi.size() != m_implementation->psi.size())
      throw std::invalid_argument("The logarithm of the conformation has a wrong size.");
    m_implementation->psi = psi;
  }

  BloodElasticity::Matrix3 BloodElasticity::getConformation(int vertex) const
  {
    return toMatrix(Owens::conformation(&m_implementation->psi(Components * vertex)));
  }

  BloodElasticity::Matrix3 BloodElasticity::getStress(int vertex) const
  {
    return m_implementation->modulus * (getConformation(vertex) - Matrix3::Identity());
  }

  BloodElasticity::Matrix3 BloodElasticity::getVertexGradient(int vertex) const
  {
    return m_implementation->gradient[vertex];
  }

  BloodElasticity::Field BloodElasticity::getTrace() const
  {
    Field trace(m_implementation->vertices);
    for (int v = 0; v < m_implementation->vertices; ++v)
      trace(v) = getConformation(v).trace();
    return trace;
  }

  BloodElasticity::Real BloodElasticity::getLargestTrace() const
  {
    return getTrace().maxCoeff();
  }

  BloodElasticity::Real BloodElasticity::getSmallestEigenvalue() const
  {
    Real smallest = std::numeric_limits<Real>::max();
    for (int v = 0; v < m_implementation->vertices; ++v)
    {
      const Eigen::SelfAdjointEigenSolver<Matrix3> solver(
        getConformation(v), Eigen::EigenvaluesOnly);
      const Real lowest = solver.eigenvalues().minCoeff();
      // Written so that a value that is not a number is kept.
      if (!(lowest >= smallest))
        smallest = lowest;
    }
    return smallest;
  }

  BloodElasticity::Real BloodElasticity::getModulus() const
  {
    return m_implementation->modulus;
  }

  BloodElasticity::Real BloodElasticity::getRelaxation(Real shearRate) const
  {
    return m_implementation->getRelaxation(shearRate);
  }

  BloodElasticity::Real BloodElasticity::getSteadyViscosity(Real shearRate) const
  {
    const auto& s = *m_implementation;
    const Real lambda = s.getRelaxation(shearRate);
    return s.parameters.law.solventViscosity +
      s.modulus * lambda /
      Owens::steadyPTTFactor(lambda * shearRate, s.parameters.law.ptt);
  }

  bool BloodElasticity::isOnWall(int vertex) const
  {
    return m_implementation->onWall[vertex] != 0;
  }

  bool BloodElasticity::isOnOpening(int vertex) const
  {
    return m_implementation->onOpening[vertex] != 0;
  }
}

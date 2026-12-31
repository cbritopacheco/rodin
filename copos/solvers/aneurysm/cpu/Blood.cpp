/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Blood.cpp
 * @brief Blood of the artery with an aneurysm: spaces, weak form and solves.
 */
#include "Blood.h"

#include <map>
#include <unordered_map>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "CapLift.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Mesh.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/ReusedSolve.h"

namespace Copos::Aneurysm
{
  namespace
  {
    using namespace Rodin;
    using namespace Rodin::Variational;
    using namespace Rodin::Examples::Heart;
    using Rodin::Geometry::Attribute;

    using Mesh = Run::LocalMesh; ///< Mesh of one process.
    using VectorSpace = H1<1, Math::SpatialVector<Real>, Mesh>; ///< Of the velocity.
    using ScalarSpace = H1<1, Real, Mesh>; ///< Of the pressure.
    using VectorField = PETSc::Variational::GridFunction<VectorSpace>; ///< Vector field.
    using ScalarField = PETSc::Variational::GridFunction<ScalarSpace>; ///< Scalar field.
    using VectorTrial = PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
    using ScalarTrial = PETSc::Variational::TrialFunction<ScalarField, ScalarSpace>;
    using VectorTest = PETSc::Variational::TestFunction<VectorSpace>;
    using ScalarTest = PETSc::Variational::TestFunction<ScalarSpace>;
    using FlowProblem = Problem<PETSc::Math::LinearSystem, VectorTrial, ScalarTrial,
      VectorTest, ScalarTest>; ///< Velocity and pressure.
    using Subscales = SplitSubscales<VectorField, ScalarField, VectorField>;
    using Galerkin = GalerkinStep<VectorField, VectorField>;
    using Oseen = OseenStep<Galerkin, Subscales>;

    const char* const FluidPrefix = "aneurysm_fluid_"; ///< Options of the blood.
    const char* const MeshPrefix = "aneurysm_ale_"; ///< Options of the mesh motion.

    /// @brief Part of the law of the blood that is given cell by cell.
    struct CellLaw
    {
      std::vector<Real> viscosity; ///< Added viscosity of each cell (Pa s).
      std::vector<Eigen::Matrix3d> stress; ///< Stress of the load of each cell (Pa).
    };

    /**
     * @brief Step of the blood with the part of its law given cell by cell.
     *
     * It adds a viscosity to that of the step and the load
     * @f$ \int_K S : \nabla v @f$, which the integrators of FlowIntegrator.h take in
     * the coefficients of a Newton step.
     */
    class LawStep
    {
      public:
        /**
         * @brief Binds the step and the law.
         * @param[in] step Step with the subscales.
         * @param[in] law Law by cell, which outlives this object and may change.
         */
        LawStep(Oseen step, const CellLaw& law)
          : m_step(std::move(step)),
            m_law(law)
        {}

        /// @brief Order of the quadrature. @param[in] cell Cell. @return Order.
        size_t getOrder(const Geometry::Polytope& cell) const
        {
          return m_step.getOrder(cell);
        }

        /**
         * @brief Coefficients at an integration point.
         * @param[in] ip Point.
         * @return Those of the step, with the viscosity and the stress of the cell.
         */
        template <int D>
        NewtonCoefficients<D> getCoefficients(const IntegrationPoint& ip) const
        {
          NewtonCoefficients<D> k;
          static_cast<FlowCoefficients<D>&>(k) = m_step.template getCoefficients<D>(ip);
          const Index cell = ip.getPoint().getPolytope().getIndex();
          const auto& law = m_law.get();
          k.viscosity += law.viscosity[cell];
          k.stress = law.stress[cell].template topLeftCorner<D, D>();
          return k;
        }

      private:
        Oseen m_step; ///< Step with the subscales.
        std::reference_wrapper<const CellLaw> m_law; ///< Law by cell.
    };

    /**
     * @brief Finds the vertex of the mesh of the solver of each vertex of the file.
     *
     * The solver renumbers the vertices when it loads the mesh, so they are matched by
     * their coordinates.
     *
     * @param[in] mesh Mesh of the solver.
     * @param[in] points Vertices of the file, with the same scale.
     * @return Vertex of the mesh of each vertex of the file.
     */
    std::vector<int> matchVertices(
      const Mesh& mesh, const std::vector<Eigen::Vector3d>& points)
    {
      if (mesh.getVertexCount() != points.size())
      {
        throw std::runtime_error("The mesh of the solver has " +
          std::to_string(mesh.getVertexCount()) + " vertices and its file " +
          std::to_string(points.size()) + ".");
      }
      Eigen::Vector3d low = points.front(), high = points.front();
      for (const auto& point : points)
      {
        low = low.cwiseMin(point);
        high = high.cwiseMax(point);
      }
      // Cells of the hash far smaller than any edge and far larger than rounding.
      static constexpr Real Resolution = 1.0e-7;
      const Real size = Resolution * (high - low).norm();
      const auto getKey = [&](const Eigen::Vector3d& x, int shift) {
        std::array<long long, 3> key{};
        for (int c = 0; c < 3; ++c)
        {
          key[c] = static_cast<long long>(std::floor((x(c) - low(c)) / size)) +
            (shift /
              (c == 0      ? 1
                  : c == 1 ? 3
                           : 9)) %
              3 -
            1;
        }
        static constexpr long long Stride = 1LL << 21;
        return (key[0] * Stride + key[1]) * Stride + key[2];
      };
      static constexpr int Centre = 13; // The cell itself among its 27 neighbours.
      static constexpr int Neighbours = 27;
      std::unordered_multimap<long long, int> table;
      for (auto it = mesh.getVertex(); it; ++it)
      {
        const auto x = mesh.getVertexCoordinates(it->getIndex());
        table.emplace(
          getKey({x(0), x(1), x(2)}, Centre), static_cast<int>(it->getIndex()));
      }
      std::vector<int> match(points.size(), -1);
      std::vector<char> taken(points.size(), 0);
      for (std::size_t v = 0; v < points.size(); ++v)
      {
        for (int shift = 0; shift < Neighbours && match[v] < 0; ++shift)
        {
          const auto [first, last] = table.equal_range(getKey(points[v], shift));
          for (auto found = first; found != last; ++found)
          {
            const auto x = mesh.getVertexCoordinates(found->second);
            if ((Eigen::Vector3d(x(0), x(1), x(2)) - points[v]).norm() < size)
            {
              match[v] = found->second;
              break;
            }
          }
        }
        if (match[v] < 0 || taken[match[v]])
        {
          throw std::runtime_error("Vertex " + std::to_string(v + 1) +
            " of the file of the mesh has no twin in the mesh of the solver.");
        }
        taken[match[v]] = 1;
      }
      return match;
    }
  }

  /// @brief Spaces, fields, weak form and solvers of the blood.
  struct Blood::Implementation
  {
    using Labels = FlatSet<Attribute>; ///< Labels of faces.

    Parameters parameters; ///< Data.
    Mesh mesh; ///< Mesh of the solver.
    VectorSpace vectors; ///< Space of the velocity.
    ScalarSpace scalars; ///< Space of the pressure.
    VectorTrial u; ///< Velocity.
    ScalarTrial p; ///< Pressure.
    VectorTest v; ///< Test of the velocity.
    ScalarTest q; ///< Test of the pressure.
    VectorField oldVelocity; ///< Velocity at the start of the step.
    VectorField traction; ///< Traction of the Robin condition at the wall.
    VectorField wallDisplacement; ///< Displacement of the wall at its vertices.
    CapLift<Mesh, VectorSpace> lift; ///< Motion of the mesh.
    std::map<Attribute, Real> facePressure; ///< Pressure of each opening (Pa).
    std::map<Attribute, Real> faceResistance; ///< Resistance of each one (Pa s/m).
    CellLaw law; ///< Part of the law given by cell.
    Subscales subscales; ///< Stabilisation.
    FlowProblem flow; ///< Weak form.
    Solver::KSP solver; ///< Linear solver of the blood.
    Run::ReusedFactors factors; ///< Its factors, kept between solves.
    bool hasFieldSplits = false; ///< Whether the solver knows the two fields.
    std::unique_ptr<IO::XDMF> file; ///< Fields of the output.

    /// Scalar fields of the output, by their names.
    std::map<std::string, std::unique_ptr<ScalarField>> outputs;

    BloodMesh plain; ///< Plain copy of the mesh.
    std::vector<BloodMesh::Vector3> oldPoints; ///< Positions at the start of the step.
    std::vector<Index> vectorRows; ///< Unknowns of the velocity, three per vertex.
    std::vector<Index> scalarRows; ///< Unknown of the pressure of each vertex.
    Field velocity; ///< Velocity of the last solve.
    Field oldVelocityValues; ///< Velocity at the start of the step.
    Field pressure; ///< Pressure of the last solve.
    Field meshVelocity; ///< Velocity of the mesh.

    /// @brief Labels of the wall. @param[in] labels Labels. @return Artery and sac.
    static Labels getWalls(const LumenLabels& labels)
    {
      return Labels{
        static_cast<Attribute>(labels.artery), static_cast<Attribute>(labels.sac)};
    }

    /// @brief Labels of the outlets. @param[in] labels Labels. @return The outlets.
    static Labels getOutlets(const LumenLabels& labels)
    {
      Labels outlets;
      for (const int outlet : labels.outlets)
        outlets.insert(static_cast<Attribute>(outlet));
      return outlets;
    }

    /// @brief Labels of the openings. @param[in] labels Labels. @return All of them.
    static Labels getOpenings(const LumenLabels& labels)
    {
      Labels openings = getOutlets(labels);
      openings.insert(static_cast<Attribute>(labels.inlet));
      return openings;
    }

    /// @brief Data of the subscales. @param[in] data Data. @return Those of Copos.
    static SplitSubscalesParameters getSubscales(const Parameters& data)
    {
      return {.density = data.density,
        .timeStep = data.dt,
        .pressureScale = 1.0, // P1/P1 is not stable without it
        .viscosity =
          data.stabilizationViscosity ? data.stabilizationViscosity : data.viscosity};
    }

    /**
     * @brief Builds the spaces and the weak form.
     * @param[in] data Data.
     * @param[in] faces Faces of the file.
     * @param[in] lumen Wall of the file.
     */
    Implementation(
      const Parameters& data, const BoundaryFaces& faces, const Lumen& lumen)
      : parameters(data),
        mesh(Run::loadMesh(data.mesh, data.meshScale, 3)),
        vectors(std::integral_constant<size_t, 1>{}, mesh, 3),
        scalars(std::integral_constant<size_t, 1>{}, mesh),
        u(vectors),
        p(scalars),
        v(vectors),
        q(scalars),
        oldVelocity(vectors),
        traction(vectors),
        wallDisplacement(vectors),
        lift(mesh, vectors, wallDisplacement, getWalls(data.labels),
          getOpenings(data.labels), data.meshStiffening, MeshPrefix),
        subscales(getSubscales(data), scalars, vectors),
        flow(u, p, v, q),
        solver(flow),
        factors(solver)
    {
      Coronary::requireFaces(mesh, getOpenings(data.labels));
      u.setName("velocity");
      p.setName("pressure");
      copyMesh(faces, lumen);
      const std::size_t cells = plain.cells.size();
      law.viscosity.assign(cells, 0.0);
      law.stress.assign(cells, Eigen::Matrix3d::Zero());
      for (const Attribute opening : getOpenings(data.labels))
      {
        facePressure[opening] = 0;
        faceResistance[opening] = 0;
      }

      const auto& meshVelocityField = lift.getVelocity();
      const Real density = data.density;
      const Labels walls = getWalls(data.labels);
      const Labels outlets = getOutlets(data.labels);
      const Labels openings = getOpenings(data.labels);
      const auto inlet = static_cast<Attribute>(data.labels.inlet);

      const auto n = BoundaryNormal(mesh);
      // Velocity relative to the mesh, averaged over the step as in the cells.
      const auto transport =
        oldVelocity - Flow::meshTransport(meshVelocityField, data.dt);
      const auto backflow = 0.5 * density * Flow::entering(transport, n);
      const auto normalVelocity = Dot(u, n) * n;
      const auto pressureOfFace = Coronary::byLabel(facePressure);
      const auto resistanceOfFace = Coronary::byLabel(faceResistance);

      const LawStep step(Oseen(Galerkin(oldVelocity, meshVelocityField, density,
                                 data.dt, data.viscosity),
                           subscales),
        law);

      // The resistance declares no degree, so both sides get the same order.
      auto outletReaction = BoundaryIntegral(resistanceOfFace * Dot(normalVelocity, v));
      auto outletLoad =
        BoundaryIntegral(resistanceOfFace * Dot(meshVelocityField, n) * n, v);
      outletReaction.over(outlets).setOrder(2);
      outletLoad.over(outlets).setOrder(2);

      // Robin condition of the wall, sigma n + alpha u = alpha w - lambda, over the
      // present area. The other term cancels the flux of the convection.
      auto robinReaction =
        BoundaryIntegral((data.robin - 0.5 * density * Dot(transport, n)) * Dot(u, v));
      auto robinLoad = BoundaryIntegral(data.robin * meshVelocityField - traction, v);
      robinReaction.over(walls).setOrder(3);
      robinLoad.over(walls).setOrder(3);

      flow = FlowBilinearIntegrator(step, u, v) - FlowLinearIntegrator(step, v) -
        Integral(p, Div(v)) + Integral(Div(u), q) +
        BoundaryIntegral(backflow * Dot(u, v)).over(openings) +
        BoundaryIntegral(pressureOfFace * Dot(v, n)).over(openings) + outletReaction -
        outletLoad +
        data.tangentialDamping *
          BoundaryIntegral(Dot(u - normalVelocity, v)).over(inlet) -
        data.tangentialDamping *
          BoundaryIntegral(meshVelocityField - Dot(meshVelocityField, n) * n, v)
            .over(inlet) +
        robinReaction - robinLoad;
      addPressureStabilization(flow, subscales, p, q);
      solver.setPrefix(FluidPrefix);
    }

    /**
     * @brief Copies the cells, the faces and the wall in the numbers of the solver.
     * @param[in] faces Faces of the file.
     * @param[in] lumen Wall of the file.
     */
    void copyMesh(const BoundaryFaces& faces, const Lumen& lumen)
    {
      const std::vector<int> match = matchVertices(mesh, faces.points);
      const std::size_t vertices = mesh.getVertexCount();
      plain.points.resize(vertices);
      vectorRows.resize(3 * vertices);
      scalarRows.resize(vertices);
      for (Index vertex = 0; vertex < vertices; ++vertex)
      {
        scalarRows[vertex] = scalars.getGlobalIndex({0, vertex}, 0);
        for (Index c = 0; c < 3; ++c)
          vectorRows[3 * vertex + c] = vectors.getGlobalIndex({0, vertex}, c);
      }
      readPoints();
      oldPoints = plain.points;
      for (auto it = mesh.getCell(); it; ++it)
      {
        const auto& cell = it->getVertices();
        if (cell.size() != BloodMesh::CellVertices)
          throw std::runtime_error("The mesh of the blood must be of tetrahedra.");
        if (it->getIndex() != plain.cells.size())
          throw std::logic_error("The cells of the mesh are not in order.");
        plain.cells.push_back({static_cast<int>(cell[0]), static_cast<int>(cell[1]),
          static_cast<int>(cell[2]), static_cast<int>(cell[3])});
      }
      if (faces.inside.size() != faces.triangles.size())
        throw std::runtime_error("The file of the mesh has no tetrahedra.");
      for (std::size_t t = 0; t < faces.triangles.size(); ++t)
      {
        std::array<int, 3> face;
        for (int a = 0; a < 3; ++a)
          face[a] = match[faces.triangles[t][a]];
        const auto& x = plain.points;
        const Eigen::Vector3d area =
          (x[face[1]] - x[face[0]]).cross(x[face[2]] - x[face[0]]);
        if (area.dot(x[match[faces.inside[t]]] - x[face[0]]) > 0)
          std::swap(face[1], face[2]);
        plain.faces.push_back(face);
        plain.labels.push_back(faces.labels[t]);
      }
      for (const int vertex : lumen.vertex)
        plain.wall.push_back(match[vertex]);
      const int size = static_cast<int>(vertices);
      velocity.setZero(3 * size);
      oldVelocityValues.setZero(3 * size);
      pressure.setZero(size);
      meshVelocity.setZero(3 * size);
    }

    /// @brief Reads the present positions of the vertices of the mesh.
    void readPoints()
    {
      for (Index vertex = 0; vertex < plain.points.size(); ++vertex)
      {
        const auto x = mesh.getVertexCoordinates(vertex);
        plain.points[vertex] = {x(0), x(1), x(2)};
      }
    }

    /**
     * @brief Copies a vector field of the solver to the values at the vertices.
     * @param[in] field Field of the solver.
     * @param[out] values Three per vertex.
     */
    void read(const VectorField& field, Field& values) const
    {
      for (std::size_t row = 0; row < vectorRows.size(); ++row)
        values(row) = field[vectorRows[row]];
      field.flush();
    }

    /**
     * @brief Writes values of the vertices of the wall into a field of the solver.
     * @param[in] values Three per vertex of the wall.
     * @param[in,out] field Field, which keeps its values away from the wall.
     */
    void writeWall(const Eigen::VectorXd& values, VectorField& field) const
    {
      if (values.size() != 3 * static_cast<Eigen::Index>(plain.wall.size()))
        throw std::invalid_argument("A field of the wall has a wrong size.");
      for (std::size_t k = 0; k < plain.wall.size(); ++k)
      {
        for (Index c = 0; c < 3; ++c)
          field[vectorRows[3 * plain.wall[k] + c]] = values(3 * k + c);
      }
      field.flush();
    }

    /// @brief Copies the unknowns and the velocity of the mesh to the plain fields.
    void readFields()
    {
      read(u.getSolution(), velocity);
      read(lift.getVelocity(), meshVelocity);
      const auto& field = p.getSolution();
      for (std::size_t vertex = 0; vertex < scalarRows.size(); ++vertex)
        pressure(vertex) = field[scalarRows[vertex]];
      field.flush();
    }
  };

  Blood::Blood(
    const Parameters& parameters, const BoundaryFaces& faces, const Lumen& lumen)
  {
    if (!parameters.viscosity)
      throw std::invalid_argument("The blood needs the viscosity of its law.");
    if (!(parameters.robin > 0))
      throw std::invalid_argument("The Robin coefficient must be positive.");
    Run::setFactorizedSolver(FluidPrefix);
    Run::setDirectSolver(MeshPrefix);
    m_implementation = std::make_unique<Implementation>(parameters, faces, lumen);
  }

  Blood::~Blood() = default;

  const BloodMesh& Blood::getMesh() const
  {
    return m_implementation->plain;
  }

  const std::vector<BloodMesh::Vector3>& Blood::getOldPoints() const
  {
    return m_implementation->oldPoints;
  }

  const Blood::Field& Blood::getVelocity() const
  {
    return m_implementation->velocity;
  }

  const Blood::Field& Blood::getOldVelocity() const
  {
    return m_implementation->oldVelocityValues;
  }

  const Blood::Field& Blood::getPressure() const
  {
    return m_implementation->pressure;
  }

  const Blood::Field& Blood::getMeshVelocity() const
  {
    return m_implementation->meshVelocity;
  }

  const Blood::Parameters& Blood::getParameters() const
  {
    return m_implementation->parameters;
  }

  void Blood::start(Real pressure, const Eigen::VectorXd& wallDisplacement,
    const BloodMesh::Vector3& velocity)
  {
    auto& s = *m_implementation;
    s.u.getSolution() = VectorFunction(velocity(0), velocity(1), velocity(2));
    s.oldVelocity = VectorFunction(velocity(0), velocity(1), velocity(2));
    s.p.getSolution() = RealFunction(pressure);
    s.traction = VectorFunction(0.0, 0.0, 0.0);
    s.wallDisplacement = VectorFunction(0.0, 0.0, 0.0);
    for (auto& [name, field] : s.outputs)
      *field = RealFunction(0.0);
    s.writeWall(wallDisplacement, s.wallDisplacement);
    s.lift.start();
    s.readPoints();
    s.oldPoints = s.plain.points;
    s.readFields();
    s.oldVelocityValues = s.velocity;
  }

  void Blood::moveMesh(const Eigen::VectorXd& wallDisplacement)
  {
    auto& s = *m_implementation;
    s.writeWall(wallDisplacement, s.wallDisplacement);
    s.lift.move(s.parameters.dt);
    s.readPoints();
    s.read(s.lift.getVelocity(), s.meshVelocity);
  }

  void Blood::setTraction(const Eigen::VectorXd& traction)
  {
    m_implementation->writeWall(traction, m_implementation->traction);
  }

  void Blood::setOpening(int label, Real pressure, Real resistance)
  {
    auto& s = *m_implementation;
    const auto opening = static_cast<Attribute>(label);
    if (!s.facePressure.contains(opening))
    {
      throw std::invalid_argument(
        "The label " + std::to_string(label) + " is not that of an opening.");
    }
    s.facePressure[opening] = pressure;
    s.faceResistance[opening] = resistance;
  }

  void Blood::setCellLaw(
    const std::vector<Real>& viscosity, const std::vector<BloodMesh::Matrix3>& stress)
  {
    auto& law = m_implementation->law;
    if (viscosity.size() != law.viscosity.size() || stress.size() != law.stress.size())
      throw std::invalid_argument("The law by cell has a wrong size.");
    law.viscosity = viscosity;
    law.stress = stress;
  }

  void Blood::solve()
  {
    auto& s = *m_implementation;
    s.subscales.setTransport(s.oldVelocity, s.lift.getVelocity());
    s.flow.assemble();
    if (!s.hasFieldSplits)
      s.flow.setFieldSplits();
    s.hasFieldSplits = true;
    if (!s.factors.solve())
      Run::checkConverged(s.solver.getHandle());
    s.readFields();
    if (!s.velocity.allFinite() || !s.pressure.allFinite())
    {
      throw std::runtime_error(
        "The blood is not a number after a solve. Reduce -aneurysm_dt, or raise "
        "-aneurysm_coupling_iterations if the wall and the blood drift apart.");
    }
  }

  Blood::Real Blood::getStabilizationPower() const
  {
    static constexpr int Vertices = BloodMesh::CellVertices;
    using Vector3 = BloodMesh::Vector3;
    const auto& s = *m_implementation;
    const BloodMesh& mesh = s.plain;
    Field convection(s.velocity.size());
    Field pressureGradient(s.velocity.size());
    s.read(s.subscales.getConvection(), convection);
    s.read(s.subscales.getPressureGradient(), pressureGradient);
    const auto& divergence = s.subscales.getDivergence();
    const Real density = s.parameters.density;
    Real power = 0;
    for (int c = 0; c < mesh.getCellCount(); ++c)
    {
      const auto geometry = mesh.getGeometry(c);
      const BloodMesh::Matrix3 gradient = mesh.getGradient(c, geometry, s.velocity);
      const auto& stored = s.subscales.getSubscale(c);
      const Vector3 subscale(stored[0], stored[1], stored[2]);

      // The derivative along the flow is linear in the cell, and so is its difference
      // to the projection and to the subscale of the step before.
      Vector3 derivativeSum = Vector3::Zero();
      Vector3 differenceSum = Vector3::Zero();
      Vector3 slope = Vector3::Zero();
      Vector3 slopeMean = Vector3::Zero();
      Real products = 0;
      Real divergenceMean = 0;
      for (int a = 0; a < Vertices; ++a)
      {
        const int v = mesh.cells[c][a];
        const Vector3 derivative = gradient *
          (s.oldVelocityValues.segment<3>(3 * v) - s.meshVelocity.segment<3>(3 * v));
        const Vector3 difference =
          derivative - convection.segment<3>(3 * v) - subscale / s.parameters.dt;
        derivativeSum += derivative;
        differenceSum += difference;
        products += derivative.dot(difference);
        slope += s.pressure(v) * geometry.gradients[a];
        slopeMean += pressureGradient.segment<3>(3 * v) / Vertices;
        divergenceMean += divergence[s.scalarRows[v]] / Vertices;
      }
      // The mass matrix of a tetrahedron is V (1 + delta_ab) / 20.
      static constexpr Real MassFactor = 1.0 / 20.0;
      const Real tau = density * density * s.subscales.getConvectionParameter(c);
      const Real rootOfDivergence = s.subscales.getSqrtDivergenceParameter(c);
      const Real rootOfPressure = s.subscales.getSqrtPressureParameter(c);
      const Real trace = gradient.trace();
      power += geometry.volume *
        (tau * MassFactor * (derivativeSum.dot(differenceSum) + products) +
          rootOfDivergence * (rootOfDivergence * trace - divergenceMean) * trace +
          rootOfPressure * (rootOfPressure * slope - slopeMean).dot(slope));
    }
    return power;
  }

  void Blood::getWallVelocity(Eigen::VectorXd& velocity) const
  {
    const auto& s = *m_implementation;
    velocity.resize(3 * static_cast<Eigen::Index>(s.plain.wall.size()));
    for (std::size_t k = 0; k < s.plain.wall.size(); ++k)
      velocity.segment<3>(3 * k) = s.velocity.segment<3>(3 * s.plain.wall[k]);
  }

  void Blood::commit()
  {
    auto& s = *m_implementation;
    s.subscales.advance(
      s.oldVelocity, s.u.getSolution(), s.p.getSolution(), s.lift.getVelocity());
    s.oldVelocity = s.u.getSolution();
    s.oldVelocityValues = s.velocity;
    s.lift.commit();
    s.oldPoints = s.plain.points;
  }

  void Blood::openOutput(const std::string& path, const std::vector<std::string>& scalars)
  {
    auto& s = *m_implementation;
    s.file = std::make_unique<IO::XDMF>(path);
    s.file->setMesh(s.mesh)
      .add("FluidVelocity", s.u.getSolution())
      .add("FluidPressure", s.p.getSolution())
      .add("ALEDisp", s.lift.getDisplacement());
    s.outputs.clear();
    for (const std::string& name : scalars)
    {
      auto field = std::make_unique<ScalarField>(s.scalars);
      *field = RealFunction(0.0);
      s.file->add(name, *field);
      if (!s.outputs.emplace(name, std::move(field)).second)
      {
        throw std::invalid_argument(
          "Two fields of the output have the name " + name + ".");
      }
    }
  }

  void Blood::openOutput(const std::string& path, bool hasScalar)
  {
    std::vector<std::string> scalars;
    if (hasScalar)
      scalars.emplace_back(DefaultScalar);
    openOutput(path, scalars);
  }

  void Blood::setScalar(const std::string& name, const Field& values)
  {
    auto& s = *m_implementation;
    const auto found = s.outputs.find(name);
    if (found == s.outputs.end())
      throw std::invalid_argument("The output has no field with the name " + name + ".");
    if (values.size() != static_cast<Eigen::Index>(s.scalarRows.size()))
      throw std::invalid_argument("The field " + name + " has a wrong size.");
    ScalarField& field = *found->second;
    for (std::size_t vertex = 0; vertex < s.scalarRows.size(); ++vertex)
      field[s.scalarRows[vertex]] = values(vertex);
    field.flush();
  }

  void Blood::setScalar(const Field& values)
  {
    setScalar(DefaultScalar, values);
  }

  void Blood::write(Real time)
  {
    if (!m_implementation->file)
      throw std::logic_error("The file of the fields is not open.");
    m_implementation->file->write(time).flush();
  }
}

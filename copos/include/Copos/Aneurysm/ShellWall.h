/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ShellWall.h
 * @brief Wall of an artery with an aneurysm: one layer of wedges over the surface of the
 *        lumen, with its supports, its loads and its solver.
 */
#ifndef COPOS_ANEURYSM_SHELLWALL_H
#define COPOS_ANEURYSM_SHELLWALL_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "Copos/Aneurysm/WedgeElement.h"

namespace Copos::Aneurysm
{
  /// @brief Regions of the wall. A triangle of the lumen belongs to one of them.
  enum class Region : int
  {
    Artery = 0, ///< Parent artery and its branches.
    Sac = 1 ///< Sac of the aneurysm.
  };

  /**
   * @brief Surface of the lumen, which is all the wall needs of the mesh of the blood.
   *
   * The triangles are those of the wall of the blood, with the normal
   * @f$ (x_1 - x_0) \times (x_2 - x_0) @f$ out of the lumen. A vertex on the rim of an
   * opening says which one, and each opening has the unit normal of its plane.
   */
  struct LumenSurface
  {
    std::vector<Vector3> points; ///< Vertices of the wall (m).
    std::vector<std::array<int, 3>> triangles; ///< Vertices of each triangle.
    std::vector<Region> region; ///< Region of each triangle.
    std::vector<int> opening; ///< Opening on whose rim each vertex lies, or -1.
    std::vector<Vector3> axes; ///< Unit normal of the plane of each opening.
  };

  /// @brief Integration of the wall in time.
  struct WallScheme
  {
    /// Newmark's @f$ \beta @f$; zero or less is backward Euler.
    Real beta = 0.3025;

    /// Newmark's @f$ \gamma @f$, at least one half.
    Real gamma = 0.6;
  };

  /// @brief Parameters of the wall, in SI units.
  struct ShellParameters
  {
    WallMaterial artery = makeParentArtery(); ///< Law of the parent artery.
    WallMaterial sac = makeStiffSac(); ///< Law of the sac.
    Real arteryThickness = 0.60e-3; ///< Thickness at rest of the artery (m).
    Real sacThickness = 0.38e-3; ///< Thickness at rest of the sac (m).
    Real density = 1100.0; ///< Density of the wall (kg/m^3).

    /// Factor of the stabilisation of the pressure along the layer, see WedgeElement.
    Real stabilization = 0.1;

    /**
     * Factor of the stabilisation of the pressure across the thickness. It stays at
     * zero: the changes of thickness of the wedges make it needless, and a positive
     * value makes the wall too soft in bending.
     */
    Real stabilizationAcross = 0.0;

    /// Stiffness of the supports of a node over @f$ \mu e @f$ of the artery.
    Real supportFactor = 1.0e4;

    Real externalPressure = 0; ///< Pressure on the outer face (Pa).
    Real externalStiffness = 0; ///< Elastic bed of the outer face (Pa/m).
    WallScheme scheme; ///< Integration in time.

    Real displacementTolerance = 1.0e-11; ///< Of the last correction of Newton (m).
    int newtonIterations = 60; ///< Most iterations of Newton of a solve.
  };

  /**
   * @brief Solver of the linear systems of the wall.
   *
   * The matrix is symmetric but for the pressures that follow the faces, and indefinite.
   * A program gives the wall the solver of its library; the default is that of Eigen,
   * which is enough for a few thousand vertices.
   */
  class WallLinearSolver
  {
    public:
      virtual ~WallLinearSolver() = default;

      /**
       * @brief Factors a matrix, whose pattern is always the same.
       * @param[in] matrix Matrix.
       * @return Whether the factors exist.
       */
      virtual bool factorize(const Eigen::SparseMatrix<Real>& matrix) = 0;

      /**
       * @brief Solves with the last factors.
       * @param[in] rhs Right-hand side.
       * @return Solution.
       */
      virtual Eigen::VectorXd solve(const Eigen::VectorXd& rhs) = 0;
  };

  /// @brief Sparse LU factors of Eigen.
  class EigenWallSolver final : public WallLinearSolver
  {
    public:
      bool factorize(const Eigen::SparseMatrix<Real>& matrix) override
      {
        if (!m_isAnalyzed)
          m_factors.analyzePattern(matrix);
        m_isAnalyzed = true;
        m_factors.factorize(matrix);
        return m_factors.info() == Eigen::Success;
      }

      Eigen::VectorXd solve(const Eigen::VectorXd& rhs) override
      {
        return m_factors.solve(rhs);
      }

    private:
      Eigen::SparseLU<Eigen::SparseMatrix<Real>> m_factors; ///< Factors.
      bool m_isAnalyzed = false; ///< Whether the pattern has been ordered.
  };

  /// @brief What a solve of the wall returns.
  struct SolveReport
  {
    bool isConverged = false; ///< Whether Newton reached its tolerance.
    int iterations = 0; ///< Iterations of Newton.
    int factorizations = 0; ///< Matrices factored.
    Real correction = 0; ///< Largest displacement of the last correction (m).
    Real change = 0; ///< Largest change of the displacement in the solve (m).
    Real smallestRatio = 1; ///< Smallest volume ratio of the wall.
  };

  /**
   * @brief Wall of one layer of wedges with displacement and pressure.
   *
   * Vertex i of the lumen is node i of the wall and node i + N stands over it on the
   * outer face, at the thickness at rest of its region along the normal. A rim keeps its
   * outer nodes in the plane of its opening.
   *
   * Supports. Every node of a rim keeps its distance to the plane of its opening, by a
   * stiff spring along the normal of the plane, and is free in it: the ends do not move
   * along their axis and expand radially. What is left free of a rigid motion is taken
   * by three more springs on the first opening: its two mean displacements in the plane
   * and its mean rotation about the axis. Nothing else is held. Each of these three
   * springs joins all the nodes of the rim, which would fill the matrix: its force is
   * one more unknown instead, after those of the nodes.
   *
   * Loads. A pressure that follows the face of the lumen (the load of the start), a
   * pressure and an elastic bed on the outer face, and the Robin condition of the
   * coupling with the blood,
   * @f$ P n + \alpha \dot d = \alpha u + \lambda @f$, integrated over the present area
   * of the face of the lumen with the velocity @f$ \dot d = (d - d^n) / \Delta t @f$
   * that moves the mesh of the blood.
   */
  class ShellWall
  {
    public:
      /// Unknowns of a node: three displacements and the pressure.
      static constexpr int Unknowns = WedgeElement::Unknowns;

      /// Rigid motions that the springs along the axes of the rims leave free.
      static constexpr int RigidModes = 3;

      /**
       * @brief Builds the wall over a surface at rest.
       * @param[in] surface Surface of the lumen at rest.
       * @param[in] parameters Parameters of the wall.
       */
      ShellWall(LumenSurface surface, const ShellParameters& parameters)
        : m_surface(std::move(surface)),
          m_parameters(parameters),
          m_count(static_cast<int>(m_surface.points.size()))
      {
        if (m_surface.region.size() != m_surface.triangles.size() ||
          m_surface.opening.size() != m_surface.points.size())
        {
          throw std::invalid_argument("The surface of the lumen is not complete.");
        }
        const bool hasRim = std::find(m_surface.opening.begin(), m_surface.opening.end(),
                              0) != m_surface.opening.end();
        m_modeCount = hasRim ? RigidModes : 0;
        const int size = getSpringOffset() + m_modeCount;
        m_state.setZero(size);
        m_old.setZero(size);
        m_velocity.setZero(size);
        m_acceleration.setZero(size);
        m_predictor.setZero(size);
        buildPattern();
        setReference(m_surface.points);
      }

      /**
       * @brief Replaces the solver of the linear systems.
       * @param[in] solver Solver, which factors matrices of one pattern.
       */
      void setLinearSolver(std::shared_ptr<WallLinearSolver> solver)
      {
        m_solver = std::move(solver);
        m_hasFactors = false;
      }

      /**
       * @brief Place of the changes of thickness among the unknowns.
       * @return Number of the one of the first vertex; they follow those of the nodes.
       */
      int getThicknessOffset() const
      {
        return Unknowns * 2 * m_count;
      }

      /**
       * @brief Place of the forces of the springs of the rigid motions.
       * @return Number of the first one; they are the last unknowns.
       */
      int getSpringOffset() const
      {
        return getThicknessOffset() + m_count;
      }

      /// @brief Vertices of the lumen. @return Their number; the wall has twice as many.
      int getVertexCount() const
      {
        return m_count;
      }

      /// @brief Surface of the lumen. @return Triangles, regions and openings.
      const LumenSurface& getSurface() const
      {
        return m_surface;
      }

      /// @brief Parameters of the wall. @return Parameters.
      const ShellParameters& getParameters() const
      {
        return m_parameters;
      }

      /**
       * @brief Unknowns of the wall.
       * @return Displacements and pressure, node by node, then the change of thickness
       *         over each vertex and then the forces of the springs.
       */
      const Eigen::VectorXd& getState() const
      {
        return m_state;
      }

      /**
       * @brief Sets the unknowns, as those of the start of a step too.
       * @param[in] state Displacements and pressure, node by node.
       */
      void setState(const Eigen::VectorXd& state)
      {
        m_state = state;
        m_old = state;
      }

      /// @brief Positions at rest. @return Of the nodes of the lumen and then the outer.
      const std::vector<Vector3>& getReference() const
      {
        return m_rest;
      }

      /// @brief Thickness at rest of each vertex. @return Thickness (m).
      const std::vector<Real>& getThickness() const
      {
        return m_thickness;
      }

      /// @brief Vertices whose thickness had to be cut for the layer not to fold.
      int getThinnedCount() const
      {
        return m_thinned;
      }

      /**
       * @brief Moves the position at rest of the lumen and rebuilds the layer over it.
       *
       * The unknowns are kept, so the present position moves with the position at rest.
       *
       * @param[in] lumen Position at rest of each vertex of the lumen (m).
       */
      void setReference(const std::vector<Vector3>& lumen)
      {
        m_surface.points = lumen;
        extrude();
        m_elements.clear();
        m_tau.clear();
        m_mass.assign(2 * m_count, 0.0);
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          const auto nodes = getWedge(t);
          WedgeElement::NodeMatrix rest;
          for (int a = 0; a < WedgeElement::Nodes; ++a)
            rest.row(a) = m_rest[nodes[a]].transpose();
          m_elements.emplace_back(rest);
          m_tau.push_back(WedgeElement::getSizes(rest, m_parameters.stabilization,
                            m_parameters.stabilizationAcross) /
            getMaterial(t).getShearModulus());
          const auto volumes = m_elements.back().getNodeVolumes();
          for (int a = 0; a < WedgeElement::Nodes; ++a)
            m_mass[nodes[a]] += m_parameters.density * volumes(a);
        }
        buildSupports();
      }

      /// @brief Present position of a node. @return Position at rest plus displacement.
      Vector3 getPosition(int node) const
      {
        return m_rest[node] + m_state.segment<3>(Unknowns * node);
      }

      /// @brief Displacement of a node. @return Displacement (m).
      Vector3 getDisplacement(int node) const
      {
        return m_state.segment<3>(Unknowns * node);
      }

      /**
       * @brief Velocity of a node that moves the mesh of the blood.
       * @param[in] node Node.
       * @param[in] dt Time step (s).
       * @return @f$ (d - d^n) / \Delta t @f$ (m/s).
       */
      Vector3 getMeshVelocity(int node, Real dt) const
      {
        return (m_state.segment<3>(Unknowns * node) - m_old.segment<3>(Unknowns * node)) /
          dt;
      }

      /**
       * @brief Equilibrium under a pressure of the lumen, from the present unknowns.
       *
       * The load goes from the last one solved to the new one in increments, which are
       * halved when Newton fails. A solve under the load of the last one has no
       * increments to halve: it fails at once and leaves the unknowns as they were.
       *
       * @param[in] pressure Pressure of the lumen (Pa).
       * @param[in] increments Increments of the load to start with.
       * @return Report of the last increment.
       */
      SolveReport solveStatic(Real pressure, int increments = 1)
      {
        const Real first = m_staticPressure;
        Real done = 0;
        Real step = 1.0 / std::max(increments, 1);
        SolveReport report;
        static constexpr Real SmallestStep = 1.0e-4;
        while (done < 1 - 1e-12)
        {
          step = std::min(step, 1 - done);
          const Eigen::VectorXd saved = m_state;
          Loads loads;
          loads.lumenPressure = first + (done + step) * (pressure - first);
          report = solve(loads);
          if (report.isConverged)
          {
            done += step;
            m_staticPressure = loads.lumenPressure;
            step *= 1.5;
            continue;
          }
          m_state = saved;
          // Without a change of the load a shorter increment is the same solve.
          if (pressure == first)
            return report;
          step *= 0.5;
          if (step < SmallestStep)
            return report;
        }
        m_old = m_state;
        return report;
      }

      /// @brief Pressure of the lumen of the last static solve. @return Pressure (Pa).
      Real getStaticPressure() const
      {
        return m_staticPressure;
      }

      /// @brief Says which pressure the present unknowns balance, after reading them.
      void setStaticPressure(Real pressure)
      {
        m_staticPressure = pressure;
      }

      /**
       * @brief Starts a time step: keeps the unknowns and predicts.
       * @param[in] dt Time step (s).
       */
      void beginStep(Real dt)
      {
        m_dt = dt;
        m_old = m_state;
        const Real beta = m_parameters.scheme.beta;
        m_predictor = m_old + dt * m_velocity;
        if (beta > 0)
          m_predictor += dt * dt * (0.5 - beta) * m_acceleration;
        m_inertia = 1 / ((beta > 0 ? beta : 1.0) * dt * dt);
      }

      /**
       * @brief Solves the wall of a coupling iteration under the Robin condition.
       * @param[in] alpha Robin coefficient (Pa s/m).
       * @param[in] datum @f$ \alpha u + \lambda @f$ at each vertex of the lumen, three
       *            components per vertex (Pa).
       * @return Report; its change is that of the displacement against the last
       *         iteration.
       */
      SolveReport solveStep(Real alpha, const Eigen::VectorXd& datum)
      {
        Loads loads;
        loads.isDynamic = true;
        loads.robinRate = alpha / m_dt;
        loads.datum = &datum;
        return solve(loads);
      }

      /// @brief Ends a time step: velocity and acceleration of the scheme.
      void endStep()
      {
        const auto [beta, gamma] = m_parameters.scheme;
        const Eigen::VectorXd acceleration = m_inertia * (m_state - m_predictor);
        if (beta > 0)
          m_velocity += m_dt * ((1 - gamma) * m_acceleration + gamma * acceleration);
        else
          m_velocity = (m_state - m_old) / m_dt;
        m_acceleration = acceleration;
        // Only the displacements have a velocity.
        for (int n = 0; n < 2 * m_count; ++n)
        {
          m_velocity(Unknowns * n + 3) = 0;
          m_acceleration(Unknowns * n + 3) = 0;
        }
        m_velocity.tail(m_count + m_modeCount).setZero();
        m_acceleration.tail(m_count + m_modeCount).setZero();
      }

      /**
       * @brief Sets the velocity of the scheme, for a start that is not at rest.
       * @param[in] velocity Velocity of each node of the lumen and then of each outer
       *            one, three components per node (m/s).
       */
      void setVelocity(const Eigen::VectorXd& velocity)
      {
        for (int n = 0; n < 2 * m_count; ++n)
          m_velocity.segment<3>(Unknowns * n) = velocity.segment<3>(3 * n);
      }

      /**
       * @brief Power that the blood gives the wall through the Robin condition.
       * @param[in] alpha Robin coefficient (Pa s/m).
       * @param[in] datum @f$ \alpha u + \lambda @f$ at each vertex of the lumen (Pa).
       * @return @f$ \int (\alpha u + \lambda - \alpha \dot d) \cdot \dot d @f$ over the
       *         face of the lumen of the last solve (W).
       */
      Real getInterfacePower(Real alpha, const Eigen::VectorXd& datum) const
      {
        Real power = 0;
        for (const auto& lumen : m_surface.triangles)
        {
          const Real area = 0.5 *
            (m_faces[lumen[1]] - m_faces[lumen[0]])
              .cross(m_faces[lumen[2]] - m_faces[lumen[0]])
              .norm();
          for (int a = 0; a < 3; ++a)
          {
            const Vector3 rate = getMeshVelocity(lumen[a], m_dt);
            for (int b = 0; b < 3; ++b)
            {
              const Vector3 traction =
                datum.segment<3>(3 * lumen[b]) - alpha * getMeshVelocity(lumen[b], m_dt);
              power += getFaceMass(area, a, b) * rate.dot(traction);
            }
          }
        }
        return power;
      }

      /// @brief Elastic energy of the present unknowns. @return Energy (J).
      Real getElasticEnergy() const
      {
        Real energy = 0;
        forEachWedge(m_state,
          [&](std::size_t, const auto&, const auto& measures, const auto&, const auto*) {
            energy += measures.energy;
          });
        return energy;
      }

      /// @brief Kinetic energy of the velocity of the scheme. @return Energy (J).
      Real getKineticEnergy() const
      {
        Real energy = 0;
        for (int n = 0; n < 2 * m_count; ++n)
          energy += 0.5 * m_mass[n] * m_velocity.segment<3>(Unknowns * n).squaredNorm();
        return energy;
      }

      /// @brief Largest displacement. @return Norm of the largest one (m).
      Real getLargestDisplacement() const
      {
        Real largest = 0;
        for (int n = 0; n < 2 * m_count; ++n)
          largest = std::max(largest, m_state.segment<3>(Unknowns * n).norm());
        return largest;
      }

      /**
       * @brief Volume of the lumen inside the sac, closed at its neck.
       *
       * The neck is closed by the fan of its loop about the centre of the loop, so the
       * volume is the flux of a third of the position from that centre through the
       * triangles of the sac.
       *
       * @param[in] positions Position of each vertex of the lumen (m).
       * @return Volume (m^3), zero without a sac.
       */
      Real getSacVolume(const std::vector<Vector3>& positions) const
      {
        std::vector<char> inSac(m_count, 0);
        std::vector<char> inArtery(m_count, 0);
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          for (const int v : m_surface.triangles[t])
            (m_surface.region[t] == Region::Sac ? inSac : inArtery)[v] = 1;
        }
        Vector3 centre = Vector3::Zero();
        int neck = 0;
        for (int v = 0; v < m_count; ++v)
        {
          if (inSac[v] && inArtery[v])
          {
            centre += positions[v];
            ++neck;
          }
        }
        if (neck == 0)
          return 0;
        centre /= neck;
        Real volume = 0;
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          if (m_surface.region[t] != Region::Sac)
            continue;
          const auto& [a, b, c] = m_surface.triangles[t];
          volume += (positions[a] - centre)
                      .dot((positions[b] - centre).cross(positions[c] - centre)) /
            6;
        }
        return volume;
      }

      /// @brief Present positions of the vertices of the lumen. @return Positions (m).
      std::vector<Vector3> getLumen() const
      {
        std::vector<Vector3> positions(m_count);
        for (int v = 0; v < m_count; ++v)
          positions[v] = getPosition(v);
        return positions;
      }

      /// @brief Mass of the wall. @return Mass (kg).
      Real getMass() const
      {
        Real mass = 0;
        for (const Real m : m_mass)
          mass += m;
        return mass;
      }

      /**
       * @brief Residual of the equilibrium under a pressure, and its tangent, for checks.
       * @param[in] state Unknowns.
       * @param[in] pressure Pressure of the lumen (Pa).
       * @param[out] residual Residual.
       * @param[out] tangent Tangent, or null to skip it.
       */
      void getStaticSystem(const Eigen::VectorXd& state, Real pressure,
        Eigen::VectorXd& residual, Eigen::SparseMatrix<Real>* tangent)
      {
        Loads loads;
        loads.lumenPressure = pressure;
        m_faces = getLumen();
        assemble(state, loads, residual, tangent != nullptr);
        if (tangent)
          *tangent = m_matrix;
      }

      /**
       * @brief Residual of a coupling iteration and its tangent, for checks.
       * @param[in] state Unknowns.
       * @param[in] alpha Robin coefficient (Pa s/m).
       * @param[in] datum @f$ \alpha u + \lambda @f$ at each vertex of the lumen (Pa).
       * @param[out] residual Residual.
       * @param[out] tangent Tangent, or null to skip it.
       */
      void getStepSystem(const Eigen::VectorXd& state, Real alpha,
        const Eigen::VectorXd& datum, Eigen::VectorXd& residual,
        Eigen::SparseMatrix<Real>* tangent)
      {
        Loads loads;
        loads.isDynamic = true;
        loads.robinRate = alpha / m_dt;
        loads.datum = &datum;
        m_faces = getLumen();
        assemble(state, loads, residual, tangent != nullptr);
        if (tangent)
          *tangent = m_matrix;
      }

      /// @brief Words on the layer for the start of a run. @return Text of a few lines.
      std::string describe() const
      {
        Real volume = 0;
        Real thinnest = std::numeric_limits<Real>::infinity();
        Real thickest = 0;
        for (const auto& element : m_elements)
          volume += element.getVolume();
        for (const Real t : m_thickness)
        {
          thinnest = std::min(thinnest, t);
          thickest = std::max(thickest, t);
        }
        std::ostringstream out;
        out << "wall of " << m_elements.size() << " wedges over " << m_count
            << " vertices, thickness " << thinnest << " to " << thickest << " m, volume "
            << volume << " m^3, " << m_axial.size() << " nodes on "
            << m_surface.axes.size() << " rims";
        if (m_thinned > 0)
          out << ", " << m_thinned << " vertices thinned at creases";
        return out.str();
      }

    private:
      /// @brief Loads of a solve.
      struct Loads
      {
        bool isDynamic = false; ///< Whether the inertia of the step is in.
        Real lumenPressure = 0; ///< Pressure that follows the face of the lumen (Pa).
        Real robinRate = 0; ///< @f$ \alpha / \Delta t @f$ (Pa s/m^2).
        const Eigen::VectorXd* datum = nullptr; ///< @f$ \alpha u + \lambda @f$ (Pa).
      };

      /// @brief A spring along a direction on one node.
      struct AxialSupport
      {
        int node; ///< Node.
        Vector3 axis; ///< Unit direction.
      };

      /// @brief A spring on a combination of the displacements of some nodes.
      struct ModeSupport
      {
        std::vector<int> nodes; ///< Nodes.
        std::vector<Vector3> weights; ///< Weight of each one; unit norm as a whole.
      };

      /// @brief Nodes of the wedge of a triangle. @return Lumen first, then outer.
      std::array<int, WedgeElement::Nodes> getWedge(std::size_t triangle) const
      {
        const auto& [a, b, c] = m_surface.triangles[triangle];
        return {a, b, c, a + m_count, b + m_count, c + m_count};
      }

      /// @brief Law of a triangle. @return That of its region.
      const WallMaterial& getMaterial(std::size_t triangle) const
      {
        return m_surface.region[triangle] == Region::Sac ? m_parameters.sac
                                                         : m_parameters.artery;
      }

      /// @brief Normal and thickness of each vertex, and the outer nodes over them.
      void extrude()
      {
        const auto& points = m_surface.points;
        std::vector<Vector3> normals(m_count, Vector3::Zero());
        std::vector<Real> weight(m_count, 0.0);
        m_thickness.assign(m_count, 0.0);
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          const auto& triangle = m_surface.triangles[t];
          const Vector3 area = (points[triangle[1]] - points[triangle[0]])
                                 .cross(points[triangle[2]] - points[triangle[0]]);
          const Real thickness = m_surface.region[t] == Region::Sac
            ? m_parameters.sacThickness
            : m_parameters.arteryThickness;
          for (int a = 0; a < 3; ++a)
          {
            // The angle at the vertex weighs the normal, so that it does not depend on
            // how the surface is cut into triangles.
            const Vector3 e1 = points[triangle[(a + 1) % 3]] - points[triangle[a]];
            const Vector3 e2 = points[triangle[(a + 2) % 3]] - points[triangle[a]];
            const Real angle = std::atan2(e1.cross(e2).norm(), e1.dot(e2));
            normals[triangle[a]] += angle * area.normalized();
            m_thickness[triangle[a]] += area.norm() * thickness;
            weight[triangle[a]] += area.norm();
          }
        }
        for (int v = 0; v < m_count; ++v)
        {
          m_thickness[v] /= weight[v];
          const int opening = m_surface.opening[v];
          if (opening >= 0)
          {
            const Vector3& axis = m_surface.axes[opening];
            normals[v] -= normals[v].dot(axis) * axis;
          }
          normals[v].normalize();
        }

        // A layer thicker than the radius of a crease folds there: its thickness is cut
        // where a wedge has no volume.
        static constexpr int Attempts = 30;
        static constexpr Real Cut = 0.8;
        std::vector<char> isThinned(m_count, 0);
        m_rest.resize(2 * m_count);
        for (int attempt = 0; attempt < Attempts; ++attempt)
        {
          for (int v = 0; v < m_count; ++v)
          {
            m_rest[v] = points[v];
            m_rest[v + m_count] = points[v] + m_thickness[v] * normals[v];
          }
          bool isFolded = false;
          for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
          {
            const auto nodes = getWedge(t);
            WedgeElement::NodeMatrix rest;
            for (int a = 0; a < WedgeElement::Nodes; ++a)
              rest.row(a) = m_rest[nodes[a]].transpose();
            const WedgeElement element(rest);
            static constexpr Real SmallestShare = 0.02;
            if (element.getSmallestWeight() > SmallestShare * element.getVolume() / 6 &&
              element.getVolume() > 0)
            {
              continue;
            }
            isFolded = true;
            for (const int v : m_surface.triangles[t])
            {
              m_thickness[v] *= Cut;
              isThinned[v] = 1;
            }
          }
          if (!isFolded)
          {
            m_thinned =
              static_cast<int>(std::count(isThinned.begin(), isThinned.end(), 1));
            return;
          }
        }
        throw std::runtime_error(
          "The wall folds over the surface of the lumen: its triangles are not oriented "
          "out of the lumen, or a crease is sharper than any thickness.");
      }

      /// @brief Springs of the rims and of the rigid motions left.
      void buildSupports()
      {
        m_axial.clear();
        m_modes.clear();
        std::vector<int> first;
        for (int v = 0; v < m_count; ++v)
        {
          const int opening = m_surface.opening[v];
          if (opening < 0)
            continue;
          for (const int node : {v, v + m_count})
          {
            m_axial.push_back({node, m_surface.axes[opening]});
            if (opening == 0)
              first.push_back(node);
          }
        }
        m_stiffness = m_parameters.supportFactor * m_parameters.artery.getShearModulus() *
          m_parameters.arteryThickness;
        if (first.empty())
          return;
        const Vector3& axis = m_surface.axes[0];
        Vector3 centre = Vector3::Zero();
        for (const int node : first)
          centre += m_rest[node];
        centre /= static_cast<Real>(first.size());
        // Two directions of the plane, from the axis of the frame least aligned with it.
        Vector3 seed = Vector3::Zero();
        int least = 0;
        axis.cwiseAbs().minCoeff(&least);
        seed(least) = 1;
        const Vector3 e1 = (seed - seed.dot(axis) * axis).normalized();
        const Vector3 e2 = axis.cross(e1);
        for (int mode = 0; mode < 3; ++mode)
        {
          ModeSupport support;
          support.nodes = first;
          Real norm = 0;
          for (const int node : first)
          {
            const Vector3 weight =
              mode == 0 ? e1 : (mode == 1 ? e2 : axis.cross(m_rest[node] - centre));
            support.weights.push_back(weight);
            norm += weight.squaredNorm();
          }
          for (auto& weight : support.weights)
            weight /= std::sqrt(norm);
          m_modes.push_back(std::move(support));
        }
      }

      /**
       * @brief Pattern of the matrix: the nodes of a wedge, and the forces of the three
       *        springs of the first rim with its nodes.
       */
      void buildPattern()
      {
        std::vector<std::set<int>> neighbours(2 * m_count);
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          const auto nodes = getWedge(t);
          for (const int a : nodes)
            neighbours[a].insert(nodes.begin(), nodes.end());
        }
        std::vector<Eigen::Triplet<Real>> entries;
        const int tail = getSpringOffset();
        const int thickness = getThicknessOffset();
        for (int v = 0; v < m_count; ++v)
        {
          // The change of thickness over a vertex meets every unknown of its wedges.
          for (const int b : neighbours[v])
          {
            if (b < m_count)
              entries.emplace_back(thickness + v, thickness + b, 0.0);
            for (int j = 0; j < Unknowns; ++j)
            {
              entries.emplace_back(thickness + v, Unknowns * b + j, 0.0);
              entries.emplace_back(Unknowns * b + j, thickness + v, 0.0);
            }
          }
        }
        for (int mode = 0; mode < m_modeCount; ++mode)
        {
          entries.emplace_back(tail + mode, tail + mode, 0.0);
          for (int v = 0; v < m_count; ++v)
          {
            if (m_surface.opening[v] != 0)
              continue;
            for (const int node : {v, v + m_count})
            {
              for (int i = 0; i < 3; ++i)
              {
                entries.emplace_back(tail + mode, Unknowns * node + i, 0.0);
                entries.emplace_back(Unknowns * node + i, tail + mode, 0.0);
              }
            }
          }
        }
        for (int a = 0; a < 2 * m_count; ++a)
        {
          for (const int b : neighbours[a])
          {
            for (int i = 0; i < Unknowns; ++i)
            {
              for (int j = 0; j < Unknowns; ++j)
                entries.emplace_back(Unknowns * a + i, Unknowns * b + j, 0.0);
            }
          }
        }
        m_matrix.resize(tail + m_modeCount, tail + m_modeCount);
        m_matrix.setFromTriplets(entries.begin(), entries.end());
        m_matrix.makeCompressed();
      }

      /**
       * @brief Runs a function over the wedges with their residual and tangent.
       * @param[in] state Unknowns.
       * @param[in] use Function of the triangle, its nodes, its measures, its residual
       *            and its tangent.
       * @param[in] withTangent Whether the tangent is computed.
       */
      template <class Use>
      void forEachWedge(
        const Eigen::VectorXd& state, const Use& use, bool withTangent = false) const
      {
        static constexpr std::ptrdiff_t Chunk = 2048;
        const std::ptrdiff_t count = static_cast<std::ptrdiff_t>(m_elements.size());
        std::vector<WedgeElement::Residual> residuals(std::min(Chunk, count));
        std::vector<WedgeElement::Tangent> tangents(withTangent ? residuals.size() : 0);
        std::vector<WedgeElement::Measures> measures(residuals.size());
        for (std::ptrdiff_t begin = 0; begin < count; begin += Chunk)
        {
          const std::ptrdiff_t end = std::min(begin + Chunk, count);
#pragma omp parallel for schedule(static)
          for (std::ptrdiff_t t = begin; t < end; ++t)
          {
            const auto nodes = getWedge(t);
            WedgeElement::NodeMatrix d;
            WedgeElement::NodeVector p;
            WedgeElement::ModeVector theta;
            for (int a = 0; a < WedgeElement::Nodes; ++a)
            {
              d.row(a) = state.segment<3>(Unknowns * nodes[a]).transpose();
              p(a) = state(Unknowns * nodes[a] + 3);
            }
            for (int a = 0; a < WedgeElement::Modes; ++a)
              theta(a) = state(getThicknessOffset() + nodes[a]);
            measures[t - begin] = m_elements[t].compute(getMaterial(t), m_tau[t], d, p,
              theta, residuals[t - begin], withTangent ? &tangents[t - begin] : nullptr);
          }
          for (std::ptrdiff_t t = begin; t < end; ++t)
          {
            use(static_cast<std::size_t>(t), getWedge(t), measures[t - begin],
              residuals[t - begin], withTangent ? &tangents[t - begin] : nullptr);
          }
        }
      }

      /**
       * @brief Adds the load of a face to the system.
       * @param[in] nodes Nodes of the face.
       * @param[in] force Residual of the face.
       * @param[in] slope Its tangent, or null.
       * @param[in,out] residual Residual of the wall.
       */
      void addFace(const std::array<int, 3>& nodes, const FaceVector& force,
        const FaceTangent* slope, Eigen::VectorXd& residual)
      {
        for (int a = 0; a < 3; ++a)
        {
          residual.segment<3>(Unknowns * nodes[a]) += force.segment<3>(3 * a);
          if (!slope)
            continue;
          for (int b = 0; b < 3; ++b)
          {
            for (int i = 0; i < 3; ++i)
            {
              for (int j = 0; j < 3; ++j)
              {
                m_matrix.coeffRef(Unknowns * nodes[a] + i, Unknowns * nodes[b] + j) +=
                  (*slope)(3 * a + i, 3 * b + j);
              }
            }
          }
        }
      }

      /**
       * @brief Residual of the wall and, when asked, its tangent in the matrix.
       * @param[in] state Unknowns.
       * @param[in] loads Loads.
       * @param[out] residual Residual.
       * @param[in] withTangent Whether the matrix is filled.
       * @return Smallest volume ratio of the wall.
       */
      Real assemble(const Eigen::VectorXd& state, const Loads& loads,
        Eigen::VectorXd& residual, bool withTangent)
      {
        residual.setZero(state.size());
        if (withTangent)
          std::fill(m_matrix.valuePtr(), m_matrix.valuePtr() + m_matrix.nonZeros(), 0.0);
        Real smallest = std::numeric_limits<Real>::infinity();
        forEachWedge(
          state,
          [&](std::size_t, const auto& nodes, const auto& measures, const auto& force,
            const auto* slope) {
            smallest = std::min(smallest, measures.smallestRatio);
            std::array<int, WedgeElement::Size> rows;
            for (int a = 0; a < WedgeElement::Size; ++a)
            {
              static constexpr int OfNodes = WedgeElement::Nodes * Unknowns;
              rows[a] = a < OfNodes ? Unknowns * nodes[a / Unknowns] + a % Unknowns
                                    : getThicknessOffset() + nodes[a - OfNodes];
              residual(rows[a]) += force(a);
            }
            if (!slope)
              return;
            for (int a = 0; a < WedgeElement::Size; ++a)
            {
              for (int b = 0; b < WedgeElement::Size; ++b)
                m_matrix.coeffRef(rows[a], rows[b]) += (*slope)(a, b);
            }
          },
          withTangent);

        const auto position = [&](int node) -> Vector3 {
          return m_rest[node] + state.template segment<3>(Unknowns * node);
        };
        const bool hasFacePressure =
          loads.lumenPressure != 0 || m_parameters.externalPressure != 0;
        for (std::size_t t = 0; t < m_surface.triangles.size(); ++t)
        {
          const auto& lumen = m_surface.triangles[t];
          const std::array<int, 3> outer{
            lumen[0] + m_count, lumen[1] + m_count, lumen[2] + m_count};
          if (hasFacePressure)
          {
            // The pressure of the lumen pushes along the normal of its face, out of the
            // lumen, and that of the outside against the normal of the outer face.
            for (const auto& [nodes, pressure] : {std::pair{lumen, loads.lumenPressure},
                   std::pair{outer, -m_parameters.externalPressure}})
            {
              if (pressure == 0)
                continue;
              FaceMatrix x;
              for (int a = 0; a < 3; ++a)
                x.row(a) = position(nodes[a]).transpose();
              FaceVector force = FaceVector::Zero();
              FaceTangent slope = FaceTangent::Zero();
              addFollowerPressure(x, pressure, force, withTangent ? &slope : nullptr);
              addFace(nodes, force, withTangent ? &slope : nullptr, residual);
            }
          }
          if (loads.datum || m_parameters.externalStiffness > 0)
          {
            // Robin condition over the area of the face of the last coupling iteration,
            // and the elastic bed over the area at rest of the outer face.
            const Real area = 0.5 *
              (m_faces[lumen[1]] - m_faces[lumen[0]])
                .cross(m_faces[lumen[2]] - m_faces[lumen[0]])
                .norm();
            const Real outerArea = 0.5 *
              (m_rest[outer[1]] - m_rest[outer[0]])
                .cross(m_rest[outer[2]] - m_rest[outer[0]])
                .norm();
            for (int a = 0; a < 3; ++a)
            {
              for (int b = 0; b < 3; ++b)
              {
                if (loads.datum)
                {
                  const Real mass = getFaceMass(area, a, b);
                  const Vector3 rate = loads.robinRate *
                    (state.segment<3>(Unknowns * lumen[b]) -
                      m_old.segment<3>(Unknowns * lumen[b]));
                  residual.segment<3>(Unknowns * lumen[a]) +=
                    mass * (rate - loads.datum->segment<3>(3 * lumen[b]));
                  if (withTangent)
                  {
                    for (int i = 0; i < 3; ++i)
                    {
                      m_matrix.coeffRef(Unknowns * lumen[a] + i,
                        Unknowns * lumen[b] + i) += mass * loads.robinRate;
                    }
                  }
                }
                if (m_parameters.externalStiffness > 0)
                {
                  const Real bed =
                    m_parameters.externalStiffness * getFaceMass(outerArea, a, b);
                  residual.segment<3>(Unknowns * outer[a]) +=
                    bed * state.segment<3>(Unknowns * outer[b]);
                  if (withTangent)
                  {
                    for (int i = 0; i < 3; ++i)
                    {
                      m_matrix.coeffRef(
                        Unknowns * outer[a] + i, Unknowns * outer[b] + i) += bed;
                    }
                  }
                }
              }
            }
          }
        }

        if (loads.isDynamic)
        {
          for (int n = 0; n < 2 * m_count; ++n)
          {
            const Real mass = m_mass[n] * m_inertia;
            residual.segment<3>(Unknowns * n) += mass *
              (state.segment<3>(Unknowns * n) - m_predictor.segment<3>(Unknowns * n));
            if (withTangent)
            {
              for (int i = 0; i < 3; ++i)
                m_matrix.coeffRef(Unknowns * n + i, Unknowns * n + i) += mass;
            }
          }
        }

        for (const auto& [node, axis] : m_axial)
        {
          const Real stretch = axis.dot(state.segment<3>(Unknowns * node));
          residual.segment<3>(Unknowns * node) += m_stiffness * stretch * axis;
          if (!withTangent)
            continue;
          for (int i = 0; i < 3; ++i)
          {
            for (int j = 0; j < 3; ++j)
            {
              m_matrix.coeffRef(Unknowns * node + i, Unknowns * node + j) +=
                m_stiffness * axis(i) * axis(j);
            }
          }
        }
        // Force f of each spring of a rigid motion: f m on the nodes, and m . d = f / k.
        const int tail = getSpringOffset();
        for (std::size_t k = 0; k < m_modes.size(); ++k)
        {
          const auto& mode = m_modes[k];
          const int row = tail + static_cast<int>(k);
          const Real softness = 1 / (m_stiffness * static_cast<Real>(mode.nodes.size()));
          const Real force = state(row);
          residual(row) -= softness * force;
          if (withTangent)
            m_matrix.coeffRef(row, row) -= softness;
          for (std::size_t l = 0; l < mode.nodes.size(); ++l)
          {
            const int node = Unknowns * mode.nodes[l];
            residual.segment<3>(node) += force * mode.weights[l];
            residual(row) += mode.weights[l].dot(state.segment<3>(node));
            if (!withTangent)
              continue;
            for (int i = 0; i < 3; ++i)
            {
              m_matrix.coeffRef(node + i, row) += mode.weights[l](i);
              m_matrix.coeffRef(row, node + i) += mode.weights[l](i);
            }
          }
        }
        return smallest;
      }

      /**
       * @brief Newton from the present unknowns.
       *
       * The factors of a matrix are kept from one iteration to the next, and from one
       * solve to the next, while the corrections fall to less than a share of the last
       * one: between two coupling iterations the wall hardly changes, and factoring is
       * most of the cost. With new factors the step is halved until no wedge folds and
       * the work of the residual on the correction falls; that work has the same units
       * for the displacement and for the pressure.
       *
       * @param[in] loads Loads.
       * @return Report.
       */
      SolveReport solve(const Loads& loads)
      {
        SolveReport report;
        const Eigen::VectorXd start = m_state;
        m_faces = getLumen();
        Eigen::VectorXd residual;
        Eigen::VectorXd trialResidual;
        Eigen::VectorXd trial;
        static constexpr Real SmallestRatio = 0.05;
        static constexpr int Halvings = 8;
        static constexpr Real KeptShare = 0.3; // largest fall that keeps the factors
        Real last = std::numeric_limits<Real>::infinity();
        bool isFresh = false;
        bool mustFactor = !m_hasFactors;
        for (int it = 0; it < m_parameters.newtonIterations; ++it)
        {
          if (mustFactor)
          {
            assemble(m_state, loads, residual, true);
            m_hasFactors = m_solver->factorize(m_matrix);
            if (!m_hasFactors)
              return report;
            ++report.factorizations;
            isFresh = true;
            mustFactor = false;
          }
          else
          {
            assemble(m_state, loads, residual, false);
          }
          const Eigen::VectorXd correction = m_solver->solve(-residual);
          if (!correction.allFinite())
          {
            if (isFresh)
              return report;
            mustFactor = true;
            continue;
          }
          const Real work = std::abs(correction.dot(residual));
          Real length = 1;
          bool isAccepted = false;
          for (int halving = 0; halving < (isFresh ? Halvings : 1); ++halving)
          {
            trial = m_state + length * correction;
            const Real ratio = assemble(trial, loads, trialResidual, false);
            static constexpr int Unconditional = 4; // halvings after which only the
            // fold of a wedge rejects a step
            if (ratio > SmallestRatio &&
              (std::abs(correction.dot(trialResidual)) <= work ||
                (isFresh && halving >= Unconditional)))
            {
              report.smallestRatio = ratio;
              isAccepted = true;
              break;
            }
            length *= 0.5;
          }
          if (!isAccepted)
          {
            if (isFresh)
              return report;
            mustFactor = true;
            continue;
          }
          m_state = trial;
          report.iterations = it + 1;
          Real largest = 0;
          for (int n = 0; n < 2 * m_count; ++n)
          {
            largest =
              std::max(largest, length * correction.segment<3>(Unknowns * n).norm());
          }
          report.correction = largest;
          if (largest < m_parameters.displacementTolerance)
          {
            report.isConverged = true;
            break;
          }
          mustFactor = !isFresh && largest > KeptShare * last;
          last = largest;
          isFresh = false;
        }
        for (int n = 0; n < 2 * m_count; ++n)
        {
          report.change = std::max(report.change,
            (m_state.segment<3>(Unknowns * n) - start.segment<3>(Unknowns * n)).norm());
        }
        return report;
      }

      LumenSurface m_surface; ///< Surface of the lumen at rest.
      ShellParameters m_parameters; ///< Parameters.
      int m_count; ///< Vertices of the lumen.
      int m_thinned = 0; ///< Vertices whose thickness was cut.
      int m_modeCount = 0; ///< Springs of rigid motions, with their force as unknown.
      std::vector<Vector3> m_rest; ///< Positions at rest of the nodes (m).
      std::vector<Vector3> m_faces; ///< Positions that give the areas of the faces (m).
      std::vector<Real> m_thickness; ///< Thickness at rest of each vertex (m).
      std::vector<WedgeElement> m_elements; ///< Wedge of each triangle.
      std::vector<Matrix3> m_tau; ///< Stabilisation of each wedge (m^2/Pa).
      std::vector<Real> m_mass; ///< Mass of each node (kg).
      std::vector<AxialSupport> m_axial; ///< Springs of the rims.
      std::vector<ModeSupport> m_modes; ///< Springs of the rigid motions left.
      Real m_stiffness = 0; ///< Stiffness of the spring of a node (N/m).
      Eigen::VectorXd m_state; ///< Unknowns.
      Eigen::VectorXd m_old; ///< Unknowns at the start of the step.
      Eigen::VectorXd m_velocity; ///< Velocity of the scheme (m/s).
      Eigen::VectorXd m_acceleration; ///< Acceleration of the scheme (m/s^2).
      Eigen::VectorXd m_predictor; ///< Displacement without the new acceleration (m).
      Real m_dt = 0; ///< Time step (s).
      Real m_inertia = 0; ///< Factor of the acceleration, @f$ 1 / (\beta \Delta t^2) @f$.
      Real m_staticPressure = 0; ///< Pressure of the last static solve (Pa).
      Eigen::SparseMatrix<Real> m_matrix; ///< Tangent.
      std::shared_ptr<WallLinearSolver> m_solver =
        std::make_shared<EigenWallSolver>(); ///< Solver of the linear systems.
      bool m_hasFactors = false; ///< Whether a matrix has been factored.
  };
}

#endif

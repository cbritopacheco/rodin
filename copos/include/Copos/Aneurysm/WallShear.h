/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallShear.h
 * @brief Shear stress of the blood on the wall of the artery with an aneurysm, its
 *        indices over a beat and the sums that tell one law of the blood from another,
 *        on plain arrays: the CPU and the device programs call the same code.
 */
#ifndef COPOS_ANEURYSM_WALLSHEAR_H
#define COPOS_ANEURYSM_WALLSHEAR_H

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "Copos/Aneurysm/ShellWall.h"

namespace Copos::Aneurysm
{
  /// Shear stress below which a piece of wall counts as of low shear (Pa).
  inline constexpr Real LowShearStress = 0.4;

  /**
   * Floor of a shear stress in the quotients of the indices (Pa), the one of the atrium
   * programs (rheology/indices.inc): it keeps RRT and ECAP finite where the wall saw no
   * stress.
   */
  inline constexpr Real ShearStressFloor = 1.0e-9;

  /**
   * Part of the area of the sac that has an index below the high value that is written
   * next to its median: the 90th percentile, as in the atrium programs.
   */
  inline constexpr Real HighQuantile = 0.9;

  /// Number of regions of the wall: the artery and the sac.
  inline constexpr int RegionCount = 2;

  /**
   * @brief Shear rate of a gradient of the velocity.
   * @param[in] gradient @f$ L_{ij} = \partial u_i / \partial x_j @f$ (1/s).
   * @return @f$ \dot\gamma = \sqrt{2 D : D} @f$ with @f$ D = (L + L^T) / 2 @f$ (1/s).
   */
  inline Real getShearRate(const Matrix3& gradient)
  {
    return std::sqrt(0.5 * (gradient + gradient.transpose()).squaredNorm());
  }

  /**
   * @brief Gradient of a field of degree one in a tetrahedron, which is constant.
   * @param[in] points Positions of its four vertices (m).
   * @param[in] values Values of the field at them.
   * @param[out] volume Volume of the tetrahedron (m^3), when asked for.
   * @return @f$ L_{ij} = \partial u_i / \partial x_j @f$.
   */
  inline Matrix3 getGradient(const std::array<Vector3, 4>& points,
    const std::array<Vector3, 4>& values, Real* volume = nullptr)
  {
    static constexpr Real Sixth = 1.0 / 6.0;
    Matrix3 edges;
    Matrix3 changes;
    for (int a = 1; a < 4; ++a)
    {
      edges.col(a - 1) = points[a] - points[0];
      changes.col(a - 1) = values[a] - values[0];
    }
    if (volume)
      *volume = Sixth * std::abs(edges.determinant());
    return changes * edges.inverse();
  }

  /**
   * @brief Stress of the blood without its pressure.
   * @param[in] gradient Gradient of the velocity (1/s).
   * @param[in] viscosity Viscosity of the viscous part (Pa s): that of the law for the
   *            Newtonian and the Carreau-Yasuda bloods, the solvent of the viscoelastic.
   * @param[in] elastic Elastic stress @f$ G (c - I) @f$ (Pa), zero without it.
   * @return @f$ \sigma_d = 2 \mu D(u) + G (c - I) @f$ (Pa).
   */
  inline Matrix3 getBloodStress(
    const Matrix3& gradient, Real viscosity, const Matrix3& elastic)
  {
    return viscosity * (gradient + gradient.transpose()) + elastic;
  }

  /**
   * @brief Part of the traction of a stress that lies in a face.
   * @param[in] stress Stress (Pa).
   * @param[in] normal Unit normal of the face, out of the blood.
   * @return @f$ (I - n n^T) \sigma n @f$ (Pa): the traction along the wall that the wall
   *         puts on the blood. The drag of the blood on the wall is its opposite.
   */
  inline Vector3 getTangentialTraction(const Matrix3& stress, const Vector3& normal)
  {
    const Vector3 traction = stress * normal;
    return traction - traction.dot(normal) * normal;
  }

  /**
   * @brief Finds the cell that has each face of a list.
   * @tparam GetVertex Callable with a cell and one of its four corners that returns the
   *         vertex of the mesh there.
   * @param[in] cellCount Number of tetrahedra.
   * @param[in] getVertex Vertices of the cells.
   * @param[in] faces Three vertices of the mesh per face, in any order.
   * @return Cell of each face. A face that is on no cell throws.
   */
  template <class GetVertex>
  std::vector<int> findCellsOfFaces(int cellCount, const GetVertex& getVertex,
    const std::vector<std::array<int, 3>>& faces)
  {
    std::map<std::array<int, 3>, int> wanted;
    for (std::size_t f = 0; f < faces.size(); ++f)
    {
      std::array<int, 3> key = faces[f];
      std::sort(key.begin(), key.end());
      wanted[key] = static_cast<int>(f);
    }
    std::vector<int> cells(faces.size(), -1);
    for (int c = 0; c < cellCount; ++c)
    {
      for (int skipped = 0; skipped < 4; ++skipped)
      {
        std::array<int, 3> key{};
        int k = 0;
        for (int a = 0; a < 4; ++a)
        {
          if (a != skipped)
            key[k++] = static_cast<int>(getVertex(c, a));
        }
        std::sort(key.begin(), key.end());
        const auto found = wanted.find(key);
        if (found != wanted.end())
          cells[found->second] = c;
      }
    }
    for (std::size_t f = 0; f < faces.size(); ++f)
    {
      if (cells[f] < 0)
      {
        throw std::runtime_error(
          "The face " + std::to_string(f) + " of the wall is on no cell of the blood.");
      }
    }
    return cells;
  }

  /**
   * @brief Shear stress of the blood at the vertices of the wall.
   *
   * The velocity has degree one, so its gradient is constant in the cell of each face
   * of the wall, and the shear stress of the face is
   * @f[
   *   \tau_f = (I - n n^T) \, \sigma_d \, n, \qquad
   *   \sigma_d = 2 \mu D(u) + \frac13 \sum_{v \in f} G (c_v - I),
   * @f]
   * with @f$ n @f$ the unit normal of the face out of the blood and the elastic stress
   * at its three vertices. A vertex takes the mean of its faces weighted by their
   * areas, and the part of it that the elastic stress carries is kept apart. The
   * method is of first order: the gradient is that of a point a quarter of a cell
   * inside the blood.
   *
   * A mean over a region is the integral of the field of degree one of the vertices
   * over the faces of the region, over their area: a vertex weighs a third of the area
   * of its faces of that region.
   */
  class WallShear
  {
    public:
      /// @brief What the blood has at the wall in a step.
      struct Input
      {
        /// Gradient of the velocity in the cell of each triangle of the wall (1/s).
        std::vector<Matrix3> gradients;

        /// Viscosity of the viscous part of the stress in that cell (Pa s).
        std::vector<Real> viscosity;

        /**
         * Viscosity of the law at the shear rate of that cell (Pa s), which is written
         * and not used in the stress: for the viscoelastic blood it is that of its
         * steady shear and not the solvent. Empty takes `viscosity`.
         */
        std::vector<Real> lawViscosity;

        /// Elastic stress at each vertex of the wall (Pa); empty without it.
        std::vector<Matrix3> elastic;
      };

      /**
       * @brief Takes the triangles of the wall.
       * @param[in] surface Wall, with its triangles turned out of the blood.
       */
      explicit WallShear(const LumenSurface& surface)
        : m_triangles(surface.triangles),
          m_regions(surface.region),
          m_vertices(static_cast<int>(surface.points.size()))
      {
        if (m_regions.size() != m_triangles.size())
          throw std::invalid_argument("Each triangle of the wall needs its region.");
        m_stress.assign(m_vertices, Vector3::Zero());
        m_elastic.assign(m_vertices, Vector3::Zero());
        m_viscosity.assign(m_vertices, 0.0);
        for (auto& weights : m_weights)
          weights.assign(m_vertices, 0.0);
      }

      /// @brief Number of vertices of the wall. @return Vertices.
      int getVertexCount() const
      {
        return m_vertices;
      }

      /// @brief Number of triangles of the wall. @return Triangles.
      std::size_t getTriangleCount() const
      {
        return m_triangles.size();
      }

      /// @brief Triangles of the wall. @return Three vertices of the wall for each.
      const std::vector<std::array<int, 3>>& getTriangles() const
      {
        return m_triangles;
      }

      /// @brief Region of each triangle. @return Artery or sac.
      const std::vector<Region>& getRegions() const
      {
        return m_regions;
      }

      /**
       * @brief Computes the shear stress of a step.
       * @param[in] points Present position of each vertex of the wall (m).
       * @param[in] input Gradients, viscosities and elastic stress at the wall.
       */
      void update(const std::vector<Vector3>& points, const Input& input)
      {
        static constexpr Real Third = 1.0 / 3.0;
        const std::size_t triangles = m_triangles.size();
        const bool isElastic = !input.elastic.empty();
        const auto& law =
          input.lawViscosity.empty() ? input.viscosity : input.lawViscosity;
        if (static_cast<int>(points.size()) != m_vertices ||
          input.gradients.size() != triangles || input.viscosity.size() != triangles ||
          law.size() != triangles ||
          (isElastic && static_cast<int>(input.elastic.size()) != m_vertices))
        {
          throw std::invalid_argument("A field of the wall shear has a wrong size.");
        }
        std::vector<Real> area(m_vertices, 0.0);
        std::fill(m_stress.begin(), m_stress.end(), Vector3::Zero());
        std::fill(m_elastic.begin(), m_elastic.end(), Vector3::Zero());
        std::fill(m_viscosity.begin(), m_viscosity.end(), 0.0);
        for (auto& weights : m_weights)
          std::fill(weights.begin(), weights.end(), 0.0);
        m_areas = {0.0, 0.0};
        for (std::size_t t = 0; t < triangles; ++t)
        {
          const auto& [a, b, c] = m_triangles[t];
          const Vector3 areaVector =
            0.5 * (points[b] - points[a]).cross(points[c] - points[a]);
          const Real faceArea = areaVector.norm();
          if (!(faceArea > 0))
            throw std::runtime_error("A triangle of the wall has no area.");
          const Vector3 normal = areaVector / faceArea;
          Vector3 elastic = Vector3::Zero();
          if (isElastic)
          {
            const Matrix3 mean =
              Third * (input.elastic[a] + input.elastic[b] + input.elastic[c]);
            elastic = getTangentialTraction(mean, normal);
          }
          const Vector3 stress = elastic +
            getTangentialTraction(
              getBloodStress(input.gradients[t], input.viscosity[t], Matrix3::Zero()),
              normal);
          const int region = static_cast<int>(m_regions[t]);
          m_areas[region] += faceArea;
          for (const int v : m_triangles[t])
          {
            area[v] += faceArea;
            m_stress[v] += faceArea * stress;
            m_elastic[v] += faceArea * elastic;
            m_viscosity[v] += faceArea * law[t];
            m_weights[region][v] += Third * faceArea;
          }
        }
        for (int v = 0; v < m_vertices; ++v)
        {
          if (!(area[v] > 0))
            continue;
          m_stress[v] /= area[v];
          m_elastic[v] /= area[v];
          m_viscosity[v] /= area[v];
        }
      }

      /// @brief Shear stress at the vertices. @return @f$ \tau @f$ of each one (Pa).
      const std::vector<Vector3>& getStress() const
      {
        return m_stress;
      }

      /**
       * @brief Part of the shear stress that the elastic stress carries.
       * @return At each vertex (Pa); zero for a blood without elastic stress.
       */
      const std::vector<Vector3>& getElasticStress() const
      {
        return m_elastic;
      }

      /// @brief Viscosity of the law at the wall. @return At each vertex (Pa s).
      const std::vector<Real>& getViscosity() const
      {
        return m_viscosity;
      }

      /// @brief Modulus of the shear stress. @return @f$ |\tau| @f$ at each vertex (Pa).
      std::vector<Real> getMagnitude() const
      {
        std::vector<Real> magnitude(m_vertices);
        for (int v = 0; v < m_vertices; ++v)
          magnitude[v] = m_stress[v].norm();
        return magnitude;
      }

      /// @brief Present area of a region. @param[in] region Region. @return Area (m^2).
      Real getArea(Region region) const
      {
        return m_areas[static_cast<int>(region)];
      }

      /**
       * @brief Area of a region that each vertex weighs in a mean.
       * @param[in] region Region.
       * @return A third of the area of the triangles of the region at each vertex (m^2).
       */
      const std::vector<Real>& getVertexArea(Region region) const
      {
        return m_weights[static_cast<int>(region)];
      }

      /**
       * @brief Mean of a field of the vertices over a region.
       * @param[in] region Region.
       * @param[in] values Value at each vertex of the wall.
       * @return Mean weighted by the area; zero for a region without triangles.
       */
      Real getMean(Region region, const std::vector<Real>& values) const
      {
        const auto& weights = getVertexArea(region);
        Real sum = 0;
        for (int v = 0; v < m_vertices; ++v)
          sum += weights[v] * values[v];
        return getArea(region) > 0 ? sum / getArea(region) : 0.0;
      }

      /**
       * @brief Largest value of a field of the vertices on a region.
       * @param[in] region Region.
       * @param[in] values Value at each vertex of the wall.
       * @return Largest one; zero for a region without triangles.
       */
      Real getLargest(Region region, const std::vector<Real>& values) const
      {
        const auto& weights = getVertexArea(region);
        Real largest = std::numeric_limits<Real>::lowest();
        for (int v = 0; v < m_vertices; ++v)
        {
          if (weights[v] > 0 && !(values[v] <= largest))
            largest = values[v];
        }
        return getArea(region) > 0 ? largest : 0.0;
      }

      /**
       * @brief Smallest value of a field of the vertices on a region.
       * @param[in] region Region.
       * @param[in] values Value at each vertex of the wall.
       * @return Smallest one; zero for a region without triangles.
       */
      Real getSmallest(Region region, const std::vector<Real>& values) const
      {
        const auto& weights = getVertexArea(region);
        Real smallest = std::numeric_limits<Real>::max();
        for (int v = 0; v < m_vertices; ++v)
        {
          if (weights[v] > 0 && !(values[v] >= smallest))
            smallest = values[v];
        }
        return getArea(region) > 0 ? smallest : 0.0;
      }

      /**
       * @brief Part of the area of a region where a field is below a threshold.
       * @param[in] region Region.
       * @param[in] values Value at each vertex of the wall.
       * @param[in] threshold Threshold.
       * @return Area of the vertices below it over that of the region, 0 to 1.
       */
      Real getFractionBelow(
        Region region, const std::vector<Real>& values, Real threshold) const
      {
        const auto& weights = getVertexArea(region);
        Real below = 0;
        for (int v = 0; v < m_vertices; ++v)
        {
          if (values[v] < threshold)
            below += weights[v];
        }
        return getArea(region) > 0 ? below / getArea(region) : 0.0;
      }

      /**
       * @brief Value of a field below which a part of the area of a region lies.
       *
       * Each vertex stands for the area that it weighs, as in getFractionBelow(). It is
       * the area statistic of the atrium programs (rheology/indices.inc).
       *
       * @param[in] region Region.
       * @param[in] values Value at each vertex of the wall.
       * @param[in] fraction Part of the area, 0 to 1: a half is the median.
       * @return Smallest value of a vertex with that part of the area at or below it;
       *         zero for a region without triangles.
       */
      Real getQuantile(
        Region region, const std::vector<Real>& values, Real fraction) const
      {
        const auto& weights = getVertexArea(region);
        std::vector<std::pair<Real, Real>> samples;
        for (int v = 0; v < m_vertices; ++v)
        {
          if (weights[v] > 0)
            samples.emplace_back(values[v], weights[v]);
        }
        if (samples.empty())
          return 0.0;
        std::sort(samples.begin(), samples.end());
        const Real wanted = fraction * getArea(region);
        Real below = 0;
        for (const auto& [value, weight] : samples)
        {
          below += weight;
          if (below >= wanted)
            return value;
        }
        return samples.back().first;
      }

      /**
       * @brief Share of the shear stress of a region that the elastic stress carries.
       * @param[in] region Region.
       * @return @f$ \int \tau_e \cdot \tau / |\tau| \, / \int |\tau| @f$ over the
       *         region: the solvent carries the rest. Zero where there is no shear.
       */
      Real getElasticShare(Region region) const
      {
        const auto& weights = getVertexArea(region);
        Real carried = 0;
        Real whole = 0;
        for (int v = 0; v < m_vertices; ++v)
        {
          const Real magnitude = m_stress[v].norm();
          if (!(magnitude > 0))
            continue;
          carried += weights[v] * m_elastic[v].dot(m_stress[v]) / magnitude;
          whole += weights[v] * magnitude;
        }
        return whole > 0 ? carried / whole : 0.0;
      }

    private:
      std::vector<std::array<int, 3>> m_triangles; ///< Vertices of each triangle.
      std::vector<Region> m_regions; ///< Region of each triangle.
      int m_vertices; ///< Number of vertices of the wall.
      std::vector<Vector3> m_stress; ///< Shear stress at the vertices (Pa).
      std::vector<Vector3> m_elastic; ///< Its part of the elastic stress (Pa).
      std::vector<Real> m_viscosity; ///< Viscosity of the law at the vertices (Pa s).

      /// Area of each region that each vertex weighs (m^2).
      std::array<std::vector<Real>, RegionCount> m_weights;

      std::array<Real, RegionCount> m_areas{0.0, 0.0}; ///< Area of each region (m^2).
  };

  /// @brief Indices of the shear stress of a window of time at a point of the wall.
  struct ShearIndex
  {
    Real tawss = 0; ///< Mean of the modulus of the shear stress (Pa).
    Real osi = 0; ///< Oscillatory shear index, 0 to 1/2.
    Real rrt = 0; ///< Relative residence time (1/Pa).
    Real ecap = 0; ///< Endothelial cell activation potential (1/Pa).
  };

  /**
   * @brief Indices of a point from the integrals of its shear stress.
   *
   * They are those of the atrium programs of COPOS (Copos/Flow/PlanarWallShear.h and
   * rheology/indices.inc):
   * @f[
   *   \mathrm{TAWSS} = \frac1T \int |\tau| \, dt, \quad
   *   \mathrm{OSI} = \frac12 \left(1 - \frac{|\int \tau \, dt|}{\int |\tau| \, dt}\right),
   *   \quad \mathrm{RRT} = \frac{1}{(1 - 2 \, \mathrm{OSI}) \, \mathrm{TAWSS}}, \quad
   *   \mathrm{ECAP} = \frac{\mathrm{OSI}}{\mathrm{TAWSS}} .
   * @f]
   * Both integrals are those of the same vectors of the point, so TAWSS is never
   * negative and OSI stays between 0 and 1/2. OSI is zero where the wall saw no stress,
   * which has no direction, and ShearStressFloor keeps the two quotients finite there.
   *
   * @param[in] net @f$ \int \tau \, dt @f$ (Pa s).
   * @param[in] gross @f$ \int |\tau| \, dt @f$ (Pa s).
   * @param[in] time Length of the window (s).
   * @return The four indices; zeros for an empty window.
   */
  inline ShearIndex getShearIndex(const Vector3& net, Real gross, Real time)
  {
    static constexpr Real Half = 0.5;
    ShearIndex index;
    if (!(time > 0))
      return index;
    index.tawss = gross / time;
    index.osi = gross > 0 ? std::clamp(Half * (1 - net.norm() / gross), 0.0, Half) : 0.0;
    index.rrt = 1 / std::max((1 - 2 * index.osi) * index.tawss, ShearStressFloor);
    index.ecap = index.osi / std::max(index.tawss, ShearStressFloor);
    return index;
  }

  /**
   * @brief Integrals of the shear stress of the vertices of the wall over a window of
   *        time, and their indices.
   *
   * Each step adds its vectors times its length. The window is closed by reading the
   * indices and calling reset().
   */
  class ShearIndices
  {
    public:
      /// @brief Starts an empty window. @param[in] vertices Vertices of the wall.
      explicit ShearIndices(int vertices)
        : m_net(vertices, Vector3::Zero()),
          m_gross(vertices, 0.0),
          m_peak(vertices, 0.0),
          m_carried(vertices, 0.0),
          m_viscosity(vertices, 0.0)
      {}

      /**
       * @brief Adds a step.
       * @param[in] dt Length of the step (s).
       * @param[in] stress Shear stress at each vertex (Pa).
       * @param[in] elastic Its part of the elastic stress (Pa), or empty.
       * @param[in] viscosity Viscosity of the law at each vertex (Pa s), or empty.
       */
      void add(Real dt, const std::vector<Vector3>& stress,
        const std::vector<Vector3>& elastic = {}, const std::vector<Real>& viscosity = {})
      {
        const std::size_t vertices = m_net.size();
        if (stress.size() != vertices ||
          (!elastic.empty() && elastic.size() != vertices) ||
          (!viscosity.empty() && viscosity.size() != vertices))
        {
          throw std::invalid_argument("A field of the shear indices has a wrong size.");
        }
        for (std::size_t v = 0; v < vertices; ++v)
        {
          const Real magnitude = stress[v].norm();
          m_net[v] += dt * stress[v];
          m_gross[v] += dt * magnitude;
          m_peak[v] = std::max(m_peak[v], magnitude);
          if (!elastic.empty() && magnitude > 0)
            m_carried[v] += dt * elastic[v].dot(stress[v]) / magnitude;
          if (!viscosity.empty())
            m_viscosity[v] += dt * viscosity[v];
        }
        m_time += dt;
        ++m_steps;
      }

      /// @brief Adds a step. @param[in] dt Its length (s). @param[in] shear Its shear.
      void add(Real dt, const WallShear& shear)
      {
        add(dt, shear.getStress(), shear.getElasticStress(), shear.getViscosity());
      }

      /// @brief Empties the window.
      void reset()
      {
        std::fill(m_net.begin(), m_net.end(), Vector3::Zero());
        std::fill(m_gross.begin(), m_gross.end(), 0.0);
        std::fill(m_peak.begin(), m_peak.end(), 0.0);
        std::fill(m_carried.begin(), m_carried.end(), 0.0);
        std::fill(m_viscosity.begin(), m_viscosity.end(), 0.0);
        m_time = 0;
        m_steps = 0;
      }

      /// @brief Number of vertices. @return Vertices of the wall.
      int getVertexCount() const
      {
        return static_cast<int>(m_net.size());
      }

      /// @brief Length of the window so far. @return Seconds.
      Real getTime() const
      {
        return m_time;
      }

      /// @brief Steps of the window so far. @return Steps.
      std::size_t getSteps() const
      {
        return m_steps;
      }

      /// @brief Indices of a vertex. @param[in] vertex Vertex. @return The four of them.
      ShearIndex getIndex(int vertex) const
      {
        return getShearIndex(m_net[vertex], m_gross[vertex], m_time);
      }

      /// @brief Mean vector. @param[in] vertex Vertex. @return Time mean (Pa).
      Vector3 getMeanStress(int vertex) const
      {
        return m_time > 0 ? Vector3(m_net[vertex] / m_time) : Vector3(Vector3::Zero());
      }

      /// @brief Peak. @param[in] vertex Vertex. @return Largest modulus (Pa).
      Real getPeak(int vertex) const
      {
        return m_peak[vertex];
      }

      /// @brief Viscosity. @param[in] vertex Vertex. @return Time mean (Pa s).
      Real getMeanViscosity(int vertex) const
      {
        return m_time > 0 ? m_viscosity[vertex] / m_time : 0.0;
      }

      /**
       * @brief Shear stress along the whole one that the elastic stress carried.
       * @param[in] vertex Vertex.
       * @return Time mean of @f$ \tau_e \cdot \tau / |\tau| @f$ (Pa).
       */
      Real getMeanElastic(int vertex) const
      {
        return m_time > 0 ? m_carried[vertex] / m_time : 0.0;
      }

      /**
       * @brief One index at every vertex.
       * @param[in] member Member of ShearIndex, such as `&ShearIndex::tawss`.
       * @return Its value at each vertex.
       */
      std::vector<Real> getField(Real ShearIndex::*member) const
      {
        std::vector<Real> field(m_net.size());
        for (std::size_t v = 0; v < field.size(); ++v)
          field[v] = getIndex(static_cast<int>(v)).*member;
        return field;
      }

    private:
      std::vector<Vector3> m_net; ///< Integral of the vector of each vertex (Pa s).
      std::vector<Real> m_gross; ///< Integral of its modulus (Pa s).
      std::vector<Real> m_peak; ///< Largest modulus (Pa).
      std::vector<Real> m_carried; ///< Integral of the elastic part along it (Pa s).
      std::vector<Real> m_viscosity; ///< Integral of the viscosity (Pa s^2).
      Real m_time = 0; ///< Length of the window (s).
      std::size_t m_steps = 0; ///< Steps of the window.
  };

  /**
   * @brief Sums over the cells of the blood in a step: shear rate, viscosity,
   *        dissipation and elastic stress.
   */
  struct BulkRheology
  {
    Real volume = 0; ///< Volume of the blood (m^3).
    Real shearRate = 0; ///< Integral of the shear rate (m^3/s).
    Real largestShearRate = 0; ///< Largest shear rate of a cell (1/s).
    Real viscosity = 0; ///< Integral of the viscosity of the law (Pa s m^3).

    /// Smallest viscosity of the law in a cell (Pa s).
    Real smallestViscosity = std::numeric_limits<Real>::max();

    Real largestViscosity = 0; ///< Largest one (Pa s).
    Real stressPower = 0; ///< @f$ \int \sigma_d : D @f$ (W).
    Real squaredShearRate = 0; ///< @f$ \int 2 D : D @f$ (m^3/s^2).
    Real elasticEnergy = 0; ///< @f$ \int \frac{G}{2} (\mathrm{tr}\, c - 3) @f$ (J).
    Real largestElasticStress = 0; ///< Largest norm of @f$ G (c - I) @f$ (Pa).
    Real largestWeissenberg = 0; ///< Largest @f$ \lambda(\dot\gamma) \dot\gamma @f$.

    /**
     * @brief Adds a cell.
     * @param[in] cellVolume Volume of the cell (m^3).
     * @param[in] gradient Gradient of the velocity in it (1/s).
     * @param[in] stressViscosity Viscosity of the viscous part of its stress (Pa s).
     * @param[in] lawViscosity Viscosity of the law at its shear rate (Pa s).
     * @param[in] elastic Mean of the elastic stress of its vertices (Pa), or zero.
     * @param[in] relaxation Relaxation time at its shear rate (s), or zero.
     */
    void add(Real cellVolume, const Matrix3& gradient, Real stressViscosity,
      Real lawViscosity, const Matrix3& elastic = Matrix3::Zero(), Real relaxation = 0)
    {
      static constexpr Real Half = 0.5;
      const Matrix3 rate = Half * (gradient + gradient.transpose());
      const Real squared = 2 * rate.squaredNorm();
      const Real shear = std::sqrt(squared);
      volume += cellVolume;
      shearRate += cellVolume * shear;
      largestShearRate = std::max(largestShearRate, shear);
      viscosity += cellVolume * lawViscosity;
      smallestViscosity = std::min(smallestViscosity, lawViscosity);
      largestViscosity = std::max(largestViscosity, lawViscosity);
      stressPower +=
        cellVolume * (stressViscosity * squared + elastic.cwiseProduct(rate).sum());
      squaredShearRate += cellVolume * squared;
      elasticEnergy += cellVolume * Half * elastic.trace();
      largestWeissenberg = std::max(largestWeissenberg, relaxation * shear);
    }

    /// @brief Takes the elastic stress of a vertex. @param[in] stress It (Pa).
    void addElasticStress(const Matrix3& stress)
    {
      largestElasticStress = std::max(largestElasticStress, stress.norm());
    }

    /// @brief Mean shear rate. @return Mean over the volume (1/s).
    Real getMeanShearRate() const
    {
      return volume > 0 ? shearRate / volume : 0.0;
    }

    /// @brief Mean viscosity of the law. @return Mean over the volume (Pa s).
    Real getMeanViscosity() const
    {
      return volume > 0 ? viscosity / volume : 0.0;
    }

    /// @brief Smallest viscosity of the law. @return It, zero without cells (Pa s).
    Real getSmallestViscosity() const
    {
      return volume > 0 ? smallestViscosity : 0.0;
    }

    /**
     * @brief Viscosity of a Newtonian blood that would dissipate the same power with
     *        the same velocity.
     * @return @f$ \int \sigma_d : D \, / \int 2 D : D @f$ (Pa s), zero at rest. An
     *         elastic stress that gives energy back lowers it, below zero when it gives
     *         more than the solvent takes.
     */
    Real getApparentViscosity() const
    {
      return squaredShearRate > 0 ? stressPower / squaredShearRate : 0.0;
    }
  };

  /// @brief What a step leaves in `rheology_<case>.csv`, in SI units.
  struct RheologyRecord
  {
    Real time = 0; ///< Time (s).
    Real sacShear = 0; ///< Mean modulus of the shear stress on the sac (Pa).
    Real sacLargestShear = 0; ///< Largest one on the sac (Pa).
    Real arteryShear = 0; ///< Mean modulus of the shear stress on the artery (Pa).
    Real arteryLargestShear = 0; ///< Largest one on the artery (Pa).
    Real lowShearArea = 0; ///< Part of the area of the sac below the threshold.
    Real shearRate = 0; ///< Mean shear rate of the blood (1/s).
    Real largestShearRate = 0; ///< Largest shear rate of a cell (1/s).
    Real viscosity = 0; ///< Mean viscosity of the law (Pa s).
    Real smallestViscosity = 0; ///< Smallest one of a cell (Pa s).
    Real largestViscosity = 0; ///< Largest one of a cell (Pa s).
    Real apparentViscosity = 0; ///< BulkRheology::getApparentViscosity() (Pa s).
    Real elasticEnergy = 0; ///< Elastic energy of the blood (J).
    Real largestElasticStress = 0; ///< Largest norm of the elastic stress (Pa).
    Real largestWeissenberg = 0; ///< Largest Weissenberg number of a cell.
    Real elasticShare = 0; ///< Share of the shear of the sac of the elastic stress.
  };

  /**
   * @brief Record of a step.
   * @param[in] time Time of the end of the step (s).
   * @param[in] shear Shear stress of the wall in the step.
   * @param[in] bulk Sums over the cells in the step.
   * @param[in] lowShear Threshold of the low shear (Pa).
   * @return What the step leaves in its file.
   */
  inline RheologyRecord makeRheologyRecord(
    Real time, const WallShear& shear, const BulkRheology& bulk, Real lowShear)
  {
    const std::vector<Real> magnitude = shear.getMagnitude();
    RheologyRecord r;
    r.time = time;
    r.sacShear = shear.getMean(Region::Sac, magnitude);
    r.sacLargestShear = shear.getLargest(Region::Sac, magnitude);
    r.arteryShear = shear.getMean(Region::Artery, magnitude);
    r.arteryLargestShear = shear.getLargest(Region::Artery, magnitude);
    r.lowShearArea = shear.getFractionBelow(Region::Sac, magnitude, lowShear);
    r.shearRate = bulk.getMeanShearRate();
    r.largestShearRate = bulk.largestShearRate;
    r.viscosity = bulk.getMeanViscosity();
    r.smallestViscosity = bulk.getSmallestViscosity();
    r.largestViscosity = bulk.largestViscosity;
    r.apparentViscosity = bulk.getApparentViscosity();
    r.elasticEnergy = bulk.elasticEnergy;
    r.largestElasticStress = bulk.largestElasticStress;
    r.largestWeissenberg = bulk.largestWeissenberg;
    r.elasticShare = shear.getElasticShare(Region::Sac);
    return r;
  }

  /// @brief Sums of the blood over a window of time.
  struct BeatSums
  {
    Real time = 0; ///< Length of the window (s).
    Real volume = 0; ///< Integral of the volume of the blood (m^3 s).
    Real viscosity = 0; ///< Integral of the viscosity of the law (Pa s m^3 s).
    Real shearRate = 0; ///< Integral of the shear rate (m^3).
    Real elasticEnergy = 0; ///< Integral of the elastic energy (J s).
    Real largestElasticEnergy = 0; ///< Largest elastic energy of a step (J).

    /// @brief Adds a step. @param[in] dt Its length (s). @param[in] bulk Its sums.
    void add(Real dt, const BulkRheology& bulk)
    {
      time += dt;
      volume += dt * bulk.volume;
      viscosity += dt * bulk.viscosity;
      shearRate += dt * bulk.shearRate;
      elasticEnergy += dt * bulk.elasticEnergy;
      largestElasticEnergy = std::max(largestElasticEnergy, bulk.elasticEnergy);
    }
  };

  /// @brief What a window of time leaves in `beats_<case>.csv`, in SI units.
  struct BeatRecord
  {
    std::size_t beat = 0; ///< Number of the window, from one.
    Real seconds = 0; ///< Length of the window (s).
    bool isComplete = false; ///< Whether the window has all its steps.
    Real tawss[RegionCount] = {0, 0}; ///< Mean TAWSS of the artery and the sac (Pa).
    Real osi[RegionCount] = {0, 0}; ///< Mean OSI of each one.
    Real rrt[RegionCount] = {0, 0}; ///< Mean RRT of each one (1/Pa).
    Real ecap[RegionCount] = {0, 0}; ///< Mean ECAP of each one (1/Pa).

    /**
     * Median over the area of the sac of its RRT (1/Pa). The mean is carried by the few
     * vertices where the TAWSS is almost zero, and the median is not.
     */
    Real rrtMedian = 0;

    Real rrtHigh = 0; ///< RRT that HighQuantile of the area of the sac is below (1/Pa).
    Real ecapMedian = 0; ///< Median over the area of the sac of its ECAP (1/Pa).
    Real ecapHigh = 0; ///< ECAP that HighQuantile of that area is below (1/Pa).
    Real smallestTawss = 0; ///< Smallest TAWSS of a vertex of the sac (Pa).
    Real largestTawss = 0; ///< Largest one (Pa).
    Real lowShearArea = 0; ///< Part of the area of the sac with a low TAWSS.
    Real viscosity = 0; ///< Mean viscosity of the law, in volume and time (Pa s).
    Real shearRate = 0; ///< Mean shear rate over the volume and the time (1/s).
    Real elasticEnergy = 0; ///< Mean elastic energy of the blood (J).
    Real largestElasticEnergy = 0; ///< Largest one of a step (J).
    Real elasticShare = 0; ///< Share of the shear of the sac of the elastic stress.
  };

  /**
   * @brief Record of a window of time.
   *
   * The means over the wall take the areas of the last step of the window, which are
   * those of @p shear.
   *
   * @param[in] beat Number of the window, from one.
   * @param[in] isComplete Whether the window has all its steps.
   * @param[in] indices Integrals of the shear stress of the window.
   * @param[in] sums Sums of the blood over the window.
   * @param[in] shear Wall of the last step, which gives the areas.
   * @param[in] lowShear Threshold of the low shear (Pa).
   * @return What the window leaves in its file.
   */
  inline BeatRecord makeBeatRecord(std::size_t beat, bool isComplete,
    const ShearIndices& indices, const BeatSums& sums, const WallShear& shear,
    Real lowShear)
  {
    BeatRecord r;
    r.beat = beat;
    r.seconds = indices.getTime();
    r.isComplete = isComplete;
    const std::vector<Real> tawss = indices.getField(&ShearIndex::tawss);
    const std::vector<Real> osi = indices.getField(&ShearIndex::osi);
    const std::vector<Real> rrt = indices.getField(&ShearIndex::rrt);
    const std::vector<Real> ecap = indices.getField(&ShearIndex::ecap);
    for (const Region region : {Region::Artery, Region::Sac})
    {
      const int k = static_cast<int>(region);
      r.tawss[k] = shear.getMean(region, tawss);
      r.osi[k] = shear.getMean(region, osi);
      r.rrt[k] = shear.getMean(region, rrt);
      r.ecap[k] = shear.getMean(region, ecap);
    }
    static constexpr Real Median = 0.5;
    r.rrtMedian = shear.getQuantile(Region::Sac, rrt, Median);
    r.rrtHigh = shear.getQuantile(Region::Sac, rrt, HighQuantile);
    r.ecapMedian = shear.getQuantile(Region::Sac, ecap, Median);
    r.ecapHigh = shear.getQuantile(Region::Sac, ecap, HighQuantile);
    r.smallestTawss = shear.getSmallest(Region::Sac, tawss);
    r.largestTawss = shear.getLargest(Region::Sac, tawss);
    r.lowShearArea = shear.getFractionBelow(Region::Sac, tawss, lowShear);
    if (sums.volume > 0)
    {
      r.viscosity = sums.viscosity / sums.volume;
      r.shearRate = sums.shearRate / sums.volume;
    }
    if (sums.time > 0)
      r.elasticEnergy = sums.elasticEnergy / sums.time;
    r.largestElasticEnergy = sums.largestElasticEnergy;
    // Share of the elastic stress in the shear of the sac over the whole window.
    const auto& weights = shear.getVertexArea(Region::Sac);
    Real carried = 0;
    Real whole = 0;
    for (int v = 0; v < indices.getVertexCount(); ++v)
    {
      carried += weights[v] * indices.getMeanElastic(v);
      whole += weights[v] * tawss[v];
    }
    r.elasticShare = whole > 0 ? carried / whole : 0.0;
    return r;
  }
}

#endif

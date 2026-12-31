/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodMesh.h
 * @brief Plain copy of the mesh of the blood and exact integrals of fields of degree one
 *        on it, for the balances of a run and for the elastic stress of the blood.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOODMESH_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOODMESH_H

#include <array>
#include <cmath>
#include <vector>

#include <Eigen/Dense>

namespace Copos::Aneurysm
{
  /**
   * @brief Tetrahedra and boundary faces of the blood, with the present positions.
   *
   * The vertices have the numbers of the mesh of the solver, which are not those of the
   * file. A field is a vector with the values of vertex @f$ v @f$ at @f$ 3 v @f$,
   * @f$ 3 v + 1 @f$ and @f$ 3 v + 2 @f$, or at @f$ v @f$ for a scalar.
   */
  struct BloodMesh
  {
    using Real = double; ///< Real number.
    using Vector3 = Eigen::Vector3d; ///< Vector of space.
    using Matrix3 = Eigen::Matrix3d; ///< Tensor of space.
    using Field = Eigen::VectorXd; ///< Values at the vertices.

    static constexpr int CellVertices = 4; ///< Vertices of a tetrahedron.
    static constexpr int FaceVertices = 3; ///< Vertices of a face.

    std::vector<Vector3> points; ///< Present positions of the vertices (m).
    std::vector<std::array<int, CellVertices>> cells; ///< Vertices of each tetrahedron.
    std::vector<std::array<int, FaceVertices>> faces; ///< Boundary faces, outwards.
    std::vector<int> labels; ///< Label of each face of the boundary.
    std::vector<int> wall; ///< Vertex of the mesh of each vertex of the wall.

    /// @brief Gradients of the four functions of a cell, and its volume.
    struct CellGeometry
    {
      std::array<Vector3, CellVertices> gradients; ///< Of each function (1/m).
      Real volume = 0; ///< Volume (m^3).
    };

    /// @brief Number of vertices. @return Vertices of the mesh.
    int getVertexCount() const
    {
      return static_cast<int>(points.size());
    }

    /// @brief Number of cells. @return Tetrahedra of the mesh.
    int getCellCount() const
    {
      return static_cast<int>(cells.size());
    }

    /**
     * @brief Geometry of a cell at given positions.
     * @param[in] cell Cell.
     * @param[in] positions Positions of the vertices.
     * @return Gradients of its functions and its volume.
     */
    CellGeometry getGeometry(int cell, const std::vector<Vector3>& positions) const
    {
      static constexpr Real Sixth = 1.0 / 6.0;
      const auto& v = cells[cell];
      Matrix3 edges;
      for (int a = 1; a < CellVertices; ++a)
        edges.col(a - 1) = positions[v[a]] - positions[v[0]];
      const Matrix3 inverse = edges.inverse();
      CellGeometry geometry;
      geometry.gradients[0].setZero();
      for (int a = 1; a < CellVertices; ++a)
      {
        geometry.gradients[a] = inverse.row(a - 1).transpose();
        geometry.gradients[0] -= geometry.gradients[a];
      }
      geometry.volume = Sixth * std::abs(edges.determinant());
      return geometry;
    }

    /// @brief Geometry of a cell now. @param[in] cell Cell. @return Its geometry.
    CellGeometry getGeometry(int cell) const
    {
      return getGeometry(cell, points);
    }

    /**
     * @brief Gradient of a vector field in a cell.
     * @param[in] cell Cell.
     * @param[in] geometry Geometry of the cell.
     * @param[in] field Vector field.
     * @return @f$ L_{ij} = \partial u_i / \partial x_j @f$.
     */
    Matrix3 getGradient(
      int cell, const CellGeometry& geometry, const Field& field) const
    {
      Matrix3 gradient = Matrix3::Zero();
      for (int a = 0; a < CellVertices; ++a)
      {
        gradient +=
          field.segment<3>(3 * cells[cell][a]) * geometry.gradients[a].transpose();
      }
      return gradient;
    }

    /**
     * @brief Integral of the product of two vector fields over a cell, exact.
     * @param[in] cell Cell.
     * @param[in] volume Volume of the cell.
     * @param[in] first First field.
     * @param[in] second Second field.
     * @return @f$ \int_K a \cdot b @f$.
     */
    Real getProduct(
      int cell, Real volume, const Field& first, const Field& second) const
    {
      // The mass matrix of a tetrahedron is V (1 + delta_ab) / 20.
      static constexpr Real Twentieth = 1.0 / 20.0;
      Vector3 sumFirst = Vector3::Zero();
      Vector3 sumSecond = Vector3::Zero();
      Real diagonal = 0;
      for (const int v : cells[cell])
      {
        sumFirst += first.segment<3>(3 * v);
        sumSecond += second.segment<3>(3 * v);
        diagonal += first.segment<3>(3 * v).dot(second.segment<3>(3 * v));
      }
      return Twentieth * volume * (sumFirst.dot(sumSecond) + diagonal);
    }

    /// @brief Area of a face times its outward normal. @param[in] face Face. @return It.
    Vector3 getAreaVector(int face) const
    {
      const auto& [a, b, c] = faces[face];
      return 0.5 * (points[b] - points[a]).cross(points[c] - points[a]);
    }

    /**
     * @brief Integral over a face of a function of the barycentric coordinates.
     *
     * The rule has six points and is exact for degree four, which covers the products
     * of three fields of degree one of the balances.
     *
     * @tparam Function Callable with the three coordinates that returns a real.
     * @param[in] face Face.
     * @param[in] function Integrand.
     * @return Integral over the present face.
     */
    template <class Function>
    Real integrate(int face, const Function& function) const
    {
      // Dunavant's rule of degree four.
      static constexpr Real NearWeight = 0.223381589678011;
      static constexpr Real NearSide = 0.445948490915965;
      static constexpr Real FarWeight = 0.109951743655322;
      static constexpr Real FarSide = 0.091576213509771;
      const Real area = getAreaVector(face).norm();
      Real sum = 0;
      for (const auto& [weight, side] :
        {std::pair{NearWeight, NearSide}, std::pair{FarWeight, FarSide}})
      {
        for (int k = 0; k < FaceVertices; ++k)
        {
          std::array<Real, FaceVertices> l{side, side, side};
          l[k] = 1 - 2 * side;
          sum += weight * function(l);
        }
      }
      return area * sum;
    }

    /**
     * @brief Value of a vector field at a point of a face.
     * @param[in] face Face.
     * @param[in] l Barycentric coordinates.
     * @param[in] field Vector field.
     * @return Its value.
     */
    Vector3 getValue(
      int face, const std::array<Real, FaceVertices>& l, const Field& field) const
    {
      Vector3 value = Vector3::Zero();
      for (int a = 0; a < FaceVertices; ++a)
        value += l[a] * field.segment<3>(3 * faces[face][a]);
      return value;
    }

    /// @brief Volume of the mesh. @return A third of the flux of the position (m^3).
    Real getVolume() const
    {
      Real volume = 0;
      for (std::size_t f = 0; f < faces.size(); ++f)
        volume += getAreaVector(static_cast<int>(f)).dot(points[faces[f][0]]) / 3;
      return volume;
    }

    /// @brief Area of the faces of a label. @param[in] label Label. @return Area (m^2).
    Real getArea(int label) const
    {
      Real area = 0;
      for (std::size_t f = 0; f < faces.size(); ++f)
      {
        if (labels[f] == label)
          area += getAreaVector(static_cast<int>(f)).norm();
      }
      return area;
    }
  };
}

#endif

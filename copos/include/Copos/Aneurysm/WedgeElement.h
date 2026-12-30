/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WedgeElement.h
 * @brief Wedge of a shell with displacement and pressure, and the terms of its faces.
 */
#ifndef COPOS_ANEURYSM_WEDGEELEMENT_H
#define COPOS_ANEURYSM_WEDGEELEMENT_H

#include <array>
#include <limits>

#include "Copos/Aneurysm/WallLaw.h"

namespace Copos::Aneurysm
{
  /**
   * @brief One layer of a shell: a wedge of six nodes, linear in its triangle and across
   *        the thickness, with the displacement and the pressure at every node and a
   *        quadratic change of thickness over every vertex of its triangle.
   *
   * Nodes 0, 1 and 2 are the face of the lumen and 3, 4 and 5 stand over them on the
   * outer face. The kinematics are those of a solid, without rotations, so the wall
   * carries bending through the two faces and the thickness may change.
   *
   * A layer that is linear across the thickness cannot bend without changing its
   * volume: bending stretches one face and shortens the other, so the strain across has
   * to change linearly from face to face, and a linear displacement gives a constant
   * one. Such a layer locks when it is nearly incompressible. So over each vertex
   * @f$ a @f$ of the triangle the displacement has one more unknown @f$ \theta_a @f$,
   * @f[
   *   d = \sum_{b=0}^{5} N_b d_b
   *     + \sum_{a=0}^{2} \theta_a N_a^{\triangle} (1 - \zeta^2) \, t_a ,
   * @f]
   * with @f$ \zeta \in [-1, 1] @f$ across the thickness and @f$ t_a @f$ the unit vector
   * from the node of the lumen to the outer one at rest. It vanishes on both faces, so
   * the faces are those of the nodes, and it is continuous from wedge to wedge.
   *
   * With @f$ F = I + \nabla d @f$, @f$ J = \det F @f$ and the isochoric law
   * @f$ \bar W @f$ of WallLaw.h the equations of a wedge @f$ K @f$ are
   * @f[
   *   \int_K (\partial_F \bar W + p J F^{-T}) : \nabla w = \ldots , \qquad
   *   \int_K \Bigl( J - 1 - \frac{p}{\kappa} \Bigr) q
   *     - \int_K \nabla p \cdot T_K \nabla q = 0 ,
   * @f]
   * in the position at rest. They are the stationary point of
   * @f$ \int \bar W + p (J - 1) - p^2 / (2 \kappa) @f$ when @f$ \tau_K = 0 @f$, so the
   * pressure is @f$ p = \kappa (J - 1) @f$, positive in tension, and the volumetric
   * energy is @f$ U(J) = \kappa (J - 1)^2 / 2 @f$. Both unknowns have the same degree,
   * which is not stable alone: the last term, of Brezzi and Pitkaranta, stabilises it.
   * A wedge has two sizes, that of its triangle and its thickness, so @f$ T_K @f$ is a
   * matrix: @f$ (c_t h_t^2 (I - n \otimes n) + c_n h_n^2 \, n \otimes n) / \mu @f$ with
   * the normal @f$ n @f$ of the layer. The matrix of the wedge is symmetric.
   *
   * With the unknowns @f$ \theta @f$ the stabilisation is needed along the layer only,
   * and @f$ c_n = 0 @f$: a positive @f$ c_n @f$ lets the volume change across the
   * thickness and makes the layer up to three times too soft in bending.
   *
   * The unknowns of a node are its three displacements and then its pressure; the
   * unknowns @f$ \theta @f$ of the three vertices come after those of the six nodes.
   */
  class WedgeElement
  {
    public:
      static constexpr int Nodes = 6; ///< Nodes of a wedge.
      static constexpr int Points = 6; ///< Points of the quadrature.
      static constexpr int Unknowns = 4; ///< Unknowns of a node.
      static constexpr int Modes = 3; ///< Quadratic changes of thickness of a wedge.
      static constexpr int Size = Nodes * Unknowns + Modes; ///< Unknowns of a wedge.

      /// Positions or displacements of the nodes, one per row.
      using NodeMatrix = Eigen::Matrix<Real, Nodes, 3>;

      /// A value per node.
      using NodeVector = Eigen::Matrix<Real, Nodes, 1>;

      /// A value per vertex of the triangle.
      using ModeVector = Eigen::Matrix<Real, Modes, 1>;

      /// A vector per vertex of the triangle, one per row.
      using ModeMatrix = Eigen::Matrix<Real, Modes, 3>;

      /// Residual of a wedge.
      using Residual = Eigen::Matrix<Real, Size, 1>;

      /// Tangent of a wedge.
      using Tangent = Eigen::Matrix<Real, Size, Size>;

      /// @brief What a wedge returns besides its residual.
      struct Measures
      {
        Real energy = 0; ///< Elastic energy, isochoric and volumetric (J).
        Real volume = 0; ///< Present volume (m^3).
        Real smallestRatio = std::numeric_limits<Real>::infinity(); ///< Of the volume.
      };

      /**
       * @brief Builds the wedge of a position at rest.
       * @param[in] rest Positions at rest of the nodes (m).
       */
      explicit WedgeElement(const NodeMatrix& rest)
      {
        static constexpr Real Sixth = 1.0 / 6.0;
        static constexpr Real TwoThirds = 2.0 / 3.0;
        static constexpr std::array<std::array<Real, 2>, 3> Triangle{
          {{Sixth, Sixth}, {TwoThirds, Sixth}, {Sixth, TwoThirds}}};
        const Real gauss = 1.0 / std::sqrt(3.0);
        int q = 0;
        for (const Real zeta : {-gauss, gauss})
        {
          for (const auto& [xi, eta] : Triangle)
          {
            const std::array<Real, 3> area{1 - xi - eta, xi, eta};
            static constexpr std::array<std::array<Real, 2>, 3> AreaGradient{
              {{-1.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}}};
            NodeMatrix local;
            ModeMatrix localMode;
            for (int a = 0; a < 3; ++a)
            {
              const Real bubble = 1 - zeta * zeta;
              localMode.row(a) << AreaGradient[a][0] * bubble,
                AreaGradient[a][1] * bubble, -2 * zeta * area[a];
              const Real lower = 0.5 * (1 - zeta);
              const Real upper = 0.5 * (1 + zeta);
              m_shape[q](a) = area[a] * lower;
              m_shape[q](a + 3) = area[a] * upper;
              local.row(a) << AreaGradient[a][0] * lower, AreaGradient[a][1] * lower,
                -0.5 * area[a];
              local.row(a + 3) << AreaGradient[a][0] * upper, AreaGradient[a][1] * upper,
                0.5 * area[a];
            }
            const Matrix3 jacobian = rest.transpose() * local;
            m_weight[q] = jacobian.determinant() * Sixth;
            m_gradient[q] = local * jacobian.inverse();
            m_modeGradient[q] = localMode * jacobian.inverse();
            ++q;
          }
        }
        for (int a = 0; a < Modes; ++a)
          m_director.row(a) = (rest.row(a + 3) - rest.row(a)).normalized();
      }

      /**
       * @brief Squares of the two sizes of a wedge, as a matrix.
       * @param[in] rest Positions at rest of the nodes (m).
       * @param[in] inPlane Factor @f$ c_t @f$ of the size of the triangle.
       * @param[in] across Factor @f$ c_n @f$ of the thickness.
       * @return @f$ c_t h_t^2 (I - n \otimes n) + c_n h_n^2 \, n \otimes n @f$ (m^2),
       *         with @f$ h_t @f$ the edge of the regular triangle of the area of the
       *         middle surface, @f$ h_n @f$ the mean thickness and @f$ n @f$ the normal
       *         of the middle surface.
       */
      static Matrix3 getSizes(const NodeMatrix& rest, Real inPlane, Real across)
      {
        Eigen::Matrix<Real, 3, 3> middle;
        Vector3 thickness = Vector3::Zero();
        for (int a = 0; a < 3; ++a)
        {
          middle.row(a) = 0.5 * (rest.row(a) + rest.row(a + 3));
          thickness += (rest.row(a + 3) - rest.row(a)).transpose() / 3;
        }
        const Vector3 area = 0.5 *
          (middle.row(1) - middle.row(0))
            .transpose()
            .cross((middle.row(2) - middle.row(0)).transpose());
        const Vector3 normal = area.normalized();
        static constexpr Real RegularTriangle = 2.309401076758503; // 4 / sqrt(3)
        const Real triangle = RegularTriangle * area.norm();
        const Real height = thickness.dot(normal);
        const Matrix3 along = normal * normal.transpose();
        return inPlane * triangle * (Matrix3::Identity() - along) +
          across * height * height * along;
      }

      /// @brief Volume at rest. @return Sum of the weights (m^3); negative when inverted.
      Real getVolume() const
      {
        Real volume = 0;
        for (const Real weight : m_weight)
          volume += weight;
        return volume;
      }

      /// @brief Smallest weight of the quadrature. @return Negative for a folded wedge.
      Real getSmallestWeight() const
      {
        Real smallest = m_weight[0];
        for (const Real weight : m_weight)
          smallest = std::min(smallest, weight);
        return smallest;
      }

      /// @brief Integral of each shape function. @return Volume of each node (m^3).
      NodeVector getNodeVolumes() const
      {
        NodeVector volumes = NodeVector::Zero();
        for (int q = 0; q < Points; ++q)
          volumes += m_weight[q] * m_shape[q];
        return volumes;
      }

      /**
       * @brief Residual of the internal forces, with its tangent when asked.
       * @param[in] material Coefficients of the wall of this wedge.
       * @param[in] stabilization Matrix @f$ T_K @f$ of the stabilisation (m^2/Pa).
       * @param[in] displacement Displacement of the nodes (m).
       * @param[in] pressure Pressure of the nodes (Pa).
       * @param[in] thickness Quadratic change of thickness over each vertex (m).
       * @param[out] residual Residual, with the unknowns of each node together and then
       *             those of the thickness.
       * @param[out] tangent Derivative of the residual, or null to skip it.
       * @return Energy, present volume and smallest volume ratio.
       */
      Measures compute(const WallMaterial& material, const Matrix3& stabilization,
        const NodeMatrix& displacement, const NodeVector& pressure,
        const ModeVector& thickness, Residual& residual, Tangent* tangent) const
      {
        Measures measures;
        residual.setZero();
        if (tangent)
          tangent->setZero();
        const Real compressibility = material.bulk > 0 ? 1 / material.bulk : 0;
        for (int q = 0; q < Points; ++q)
        {
          const NodeMatrix& g = m_gradient[q];
          const NodeVector& n = m_shape[q];
          const Real weight = m_weight[q];
          const ModeMatrix& gm = m_modeGradient[q];
          // Gradient of the displacement per unit of each unknown of the displacement:
          // three per node and one per change of thickness.
          std::array<Matrix3, Kinematic> shapes;
          for (int a = 0; a < Nodes; ++a)
          {
            for (int c = 0; c < 3; ++c)
            {
              shapes[3 * a + c].setZero();
              shapes[3 * a + c].row(c) = g.row(a);
            }
          }
          for (int a = 0; a < Modes; ++a)
            shapes[3 * Nodes + a] = m_director.row(a).transpose() * gm.row(a);
          Matrix3 f = Matrix3::Identity() + displacement.transpose() * g;
          for (int a = 0; a < Modes; ++a)
            f += thickness(a) * shapes[3 * Nodes + a];
          const WallPoint point(material, f);
          const Real j = point.getVolumeRatio();
          const Real p = n.dot(pressure);
          const NodeMatrix smooth = g * stabilization; // row a: T grad N_a
          const Vector3 pressureGradient = g.transpose() * pressure;
          const Matrix3 cofactor = j * point.getInverseTranspose();
          const Matrix3 stress = point.getStress() + p * cofactor;

          measures.energy += weight * (point.getEnergy() + 0.5 * compressibility * p * p);
          measures.volume += weight * j;
          measures.smallestRatio = std::min(measures.smallestRatio, j);

          const Real constraint = j - 1 - compressibility * p;
          std::array<Real, Kinematic> volumeChange;
          for (int k = 0; k < Kinematic; ++k)
          {
            residual(getUnknown(k)) += weight * stress.cwiseProduct(shapes[k]).sum();
            volumeChange[k] = cofactor.cwiseProduct(shapes[k]).sum();
          }
          for (int a = 0; a < Nodes; ++a)
          {
            residual(Unknowns * a + 3) +=
              weight * (constraint * n(a) - pressureGradient.dot(smooth.row(a)));
          }
          if (!tangent)
            continue;
          for (int l = 0; l < Kinematic; ++l)
          {
            const Matrix3 change =
              point.getStressChange(shapes[l]) + p * point.getCofactorChange(shapes[l]);
            const int column = getUnknown(l);
            for (int k = 0; k < Kinematic; ++k)
            {
              (*tangent)(getUnknown(k), column) +=
                weight * change.cwiseProduct(shapes[k]).sum();
            }
            for (int a = 0; a < Nodes; ++a)
            {
              const Real coupling = weight * n(a) * volumeChange[l];
              (*tangent)(column, Unknowns* a + 3) += coupling;
              (*tangent)(Unknowns* a + 3, column) += coupling;
            }
          }
          for (int a = 0; a < Nodes; ++a)
          {
            for (int b = 0; b < Nodes; ++b)
            {
              (*tangent)(Unknowns* a + 3, Unknowns * b + 3) -=
                weight * (compressibility * n(a) * n(b) + smooth.row(a).dot(g.row(b)));
            }
          }
        }
        return measures;
      }

    private:
      /// Unknowns of the displacement: three per node and one per change of thickness.
      static constexpr int Kinematic = 3 * Nodes + Modes;

      /**
       * @brief Place in the wedge of an unknown of the displacement.
       * @param[in] k Its number among the unknowns of the displacement.
       * @return Its number among all the unknowns of the wedge.
       */
      static constexpr int getUnknown(int k)
      {
        return k < 3 * Nodes ? Unknowns * (k / 3) + k % 3
                             : Nodes * Unknowns + (k - 3 * Nodes);
      }

      std::array<NodeVector, Points> m_shape; ///< Shape functions at the points.
      std::array<NodeMatrix, Points> m_gradient; ///< Their gradients at rest (1/m).

      /// Gradients at rest of the functions of the changes of thickness (1/m).
      std::array<ModeMatrix, Points> m_modeGradient;

      ModeMatrix m_director; ///< Unit vector across the layer over each vertex.
      std::array<Real, Points> m_weight; ///< Volume of each point (m^3).
  };

  /// Positions of the three vertices of a face, one per row.
  using FaceMatrix = Eigen::Matrix<Real, 3, 3>;

  /// Force or residual of a face, three components per vertex.
  using FaceVector = Eigen::Matrix<Real, 9, 1>;

  /// Tangent of a face.
  using FaceTangent = Eigen::Matrix<Real, 9, 9>;

  /**
   * @brief Twice the area of a triangle, as a vector along its normal.
   * @param[in] x Positions of the vertices (m).
   * @return @f$ (x_1 - x_0) \times (x_2 - x_0) @f$ (m^2).
   */
  inline Vector3 getAreaVector(const FaceMatrix& x)
  {
    const Vector3 e1 = (x.row(1) - x.row(0)).transpose();
    const Vector3 e2 = (x.row(2) - x.row(0)).transpose();
    return e1.cross(e2);
  }

  /**
   * @brief Matrix of the cross product by a vector.
   * @param[in] a Vector.
   * @return Matrix @f$ S @f$ with @f$ S b = a \times b @f$.
   */
  inline Matrix3 getCrossMatrix(const Vector3& a)
  {
    Matrix3 s;
    s << 0, -a(2), a(1), a(2), 0, -a(0), -a(1), a(0), 0;
    return s;
  }

  /**
   * @brief Adds to a residual the load of a pressure that follows a face.
   *
   * The pressure pushes along @f$ (x_1 - x_0) \times (x_2 - x_0) @f$ of the present
   * position, so the order of the vertices says which side it is on. The force of each
   * vertex is a third of the pressure times the area, and the residual is the internal
   * force minus it.
   *
   * @param[in] x Present positions of the vertices (m).
   * @param[in] pressure Pressure (Pa).
   * @param[in,out] residual Residual of the face.
   * @param[in,out] tangent Its derivative in the positions, or null to skip it.
   */
  inline void addFollowerPressure(
    const FaceMatrix& x, Real pressure, FaceVector& residual, FaceTangent* tangent)
  {
    static constexpr Real Sixth = 1.0 / 6.0;
    const Vector3 force = pressure * Sixth * getAreaVector(x);
    for (int a = 0; a < 3; ++a)
      residual.segment<3>(3 * a) -= force;
    if (!tangent)
      return;
    const Vector3 e1 = (x.row(1) - x.row(0)).transpose();
    const Vector3 e2 = (x.row(2) - x.row(0)).transpose();
    const Matrix3 d1 = -getCrossMatrix(e2); // derivative of the area vector in x_1
    const Matrix3 d2 = getCrossMatrix(e1); // and in x_2
    const std::array<Matrix3, 3> derivative{-d1 - d2, d1, d2};
    for (int a = 0; a < 3; ++a)
    {
      for (int b = 0; b < 3; ++b)
        tangent->block<3, 3>(3 * a, 3 * b) -= pressure * Sixth * derivative[b];
    }
  }

  /**
   * @brief Integral of the product of two linear functions over a triangle.
   * @param[in] area Area of the triangle (m^2).
   * @param[in] a First vertex.
   * @param[in] b Second vertex.
   * @return @f$ \int N_a N_b @f$ (m^2).
   */
  inline Real getFaceMass(Real area, int a, int b)
  {
    static constexpr Real Twelfth = 1.0 / 12.0;
    return area * Twelfth * (a == b ? 2 : 1);
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FollowerPressure.h
 * @brief Follower (deformation-dependent) pressure load with consistent
 *        tangent, for total-Lagrangian hyperelastic formulations.
 *
 * A pressure @f$ p @f$ acting on the CURRENT configuration of a boundary
 * surface contributes the external virtual work
 * @f[
 *   \delta W_{\text{ext}}
 *     = -p \int_{\Gamma(t)} \mathbf{n} \cdot \mathbf{w} \, da
 *     = -p \int_{\hat{K}}
 *         (\mathbf{x}_{,\xi} \times \mathbf{x}_{,\eta}) \cdot \mathbf{w}
 *         \, d\xi \, d\eta ,
 * @f]
 * where @f$ \mathbf{x}(\xi,\eta) = \mathbf{X}(\xi,\eta) + \mathbf{d} @f$ is
 * the deformed surface and the cross product carries BOTH the outward normal
 * direction and the current area element (Nanson).  In residual convention
 * (R = internal - external), the load term and its EXACT linearization are
 * @f[
 *   R_p(\mathbf{w}) = +p \int_{\hat{K}}
 *       (\mathbf{x}_{,\xi} \times \mathbf{x}_{,\eta}) \cdot \mathbf{w} ,
 *   \qquad
 *   K_p(\delta\mathbf{d}, \mathbf{w}) = +p \int_{\hat{K}}
 *       (\delta\mathbf{d}_{,\xi} \times \mathbf{x}_{,\eta}
 *        + \mathbf{x}_{,\xi} \times \delta\mathbf{d}_{,\eta})
 *       \cdot \mathbf{w} ,
 * @f]
 * (cf. Bonet & Wood, Nonlinear Continuum Mechanics for Finite Element
 * Analysis, ch. 8).  Only SURFACE-parametric derivatives appear. The
 * operators are assembled face-locally, with no volume trace required.  The
 * load-stiffness @f$ K_p @f$ is generally NONSYMMETRIC; use a direct solver
 * or a nonsymmetric Krylov method.
 *
 * At @f$ \mathbf{d} = 0 @f$ the residual reduces EXACTLY to the dead load
 * @f$ +p \int_{\Gamma_0} \mathbf{N} \cdot \mathbf{w} \, dA @f$ (the classic
 * @c BoundaryIntegral(p * Dot(w, N)) term), which both fixes the sign
 * convention (positive p pushes AGAINST the outward normal of the solid,
 * as a pressure must; for a lumen pressure on an inner wall, whose outward
 * normal points INTO the lumen, this pushes the wall outward) and gives
 * a built-in verification limit.
 *
 * Both integrators support the standard @c .over(attribute) restriction.
 * Supported spaces are the vector ones with the components of a node consecutive,
 * @f$ \text{local} = \text{node} \cdot d_v + \text{component} @f$, that is, P1 and H1
 * of any degree, on straight or curved faces. The dimension is three, or two, where the
 * "cross product" is the +90-degree rotation of the tangent.
 *
 * Usage (static prestress with FULL Newton convergence).
 * @code
 * Real p = 0.0; // ramped externally
 * Solid::FollowerPressureForce   load(p, w, dState);    // residual, "+"
 * Solid::FollowerPressureTangent loadK(p, d, w, dState); // tangent,  "+"
 * problem = tangent + internal
 *         + loadK + load // note: both PLUS, matching internal/tangent
 *         + DirichletBC(...);
 * @endcode
 * The pressure is captured BY REFERENCE (the integrators are copied into the
 * Problem, and all copies read the same variable), so ramping the original
 * variable between solves updates the load with no reassembly bookkeeping.
 */
#ifndef RODIN_SOLID_INTEGRATORS_FOLLOWERPRESSURE_H
#define RODIN_SOLID_INTEGRATORS_FOLLOWERPRESSURE_H

#include <algorithm>
#include <array>
#include <cassert>
#include <functional>

#include "Rodin/Types.h"
#include "Rodin/Math/Matrix.h"
#include "Rodin/Math/SpatialMatrix.h"
#include "Rodin/Math/SpatialVector.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/Geometry/Point.h"
#include "Rodin/Geometry/Polytope.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "Rodin/Variational/LinearFormIntegrator.h"
#include "Rodin/Variational/BilinearFormIntegrator.h"
#include "Rodin/Variational/GridFunction.h"
#include "Rodin/Variational/TrialFunction.h"
#include "Rodin/Variational/TestFunction.h"

namespace Rodin::Solid
{
  namespace Internal
  {
    /**
     * @brief Value on a face of the scalar function of a node.
     *
     * The linear functions of a segment and a triangle are written out: they are the
     * common case and their derivatives have no rounding.
     *
     * @param fe Vector finite element of the face.
     * @param node Node of the element.
     * @param vdim Number of components of the vector.
     * @param rc Reference coordinates in the face.
     * @returns Value.
     */
    template <class Element>
    Real getFaceBasis(
      const Element& fe, size_t node, size_t vdim, const Math::SpatialVector<Real>& rc)
    {
      if (fe.getCount() == (rc.size() + 1) * vdim)
      {
        if (node > 0)
          return rc(node - 1);
        return rc.size() == 1 ? 1.0 - rc(0) : 1.0 - rc(0) - rc(1);
      }
      return fe.getBasis(node * vdim)(rc)(0);
    }

    /**
     * @brief Reference derivative of a scalar face basis function.
     * @param fe Vector finite element of the face.
     * @param node Node of the element.
     * @param vdim Number of components of the vector.
     * @param rc Reference coordinates in the face.
     * @param direction Reference coordinate of the derivative.
     * @returns Derivative.
     */
    template <class Element>
    Real getFaceBasisDerivative(const Element& fe, size_t node, size_t vdim,
      const Math::SpatialVector<Real>& rc, size_t direction)
    {
      if (fe.getCount() == (rc.size() + 1) * vdim)
      {
        if (node == 0)
          return -1.0;
        return node == direction + 1 ? 1.0 : 0.0;
      }
      return fe.getBasis(node * vdim).template getDerivative<1>(0, direction)(rc);
    }

    /**
     * "Cross product" carrying normal direction and area element.
     * Uses t1 x t2 in 3D and a +90-degree rotation of t1 in 2D, where t2 is ignored.
     * @param out Storage for the computed result.
     * @param sdim Dimension of the embedding space.
     * @param t1 First tangent vector.
     * @param t2 Second tangent vector.
     */
    inline void surfaceCross(Math::SpatialVector<Real>& out,
      const Math::SpatialVector<Real>& t1, const Math::SpatialVector<Real>& t2,
      size_t sdim)
    {
      out.resize(sdim);
      if (sdim == 3)
      {
        out(0) = t1(1) * t2(2) - t1(2) * t2(1);
        out(1) = t1(2) * t2(0) - t1(0) * t2(2);
        out(2) = t1(0) * t2(1) - t1(1) * t2(0);
      }
      else
      {
        out(0) = t1(1);
        out(1) = -t1(0);
      }
    }

    /**
     * @brief Deformed tangents @f$ \mathbf{x}_{,\xi_j} = \mathbf{X}_{,\xi_j}
     *        + \sum_a \mathbf{d}_a \phi_{a,\xi_j} @f$ of a boundary face, and the side
     *        that their cross product looks to.
     * @tparam StateFES Vector space of the displacement.
     * @tparam State Displacement.
     */
    template <class StateFES, class State>
    class FaceKinematics
    {
      public:
        /**
         * @brief Binds a boundary face.
         * @param face Face, with the incidence to its cell.
         */
        void setFace(const Geometry::Polytope& face)
        {
          m_face = face;
          const auto& mesh = face.getMesh();
          m_spaceDimension = mesh.getSpaceDimension();
          m_faceDimension = face.getDimension();

          // The sign that makes the product point away from the cell, before the
          // deformation: it belongs to the numbering of the vertices.
          const Geometry::Point middle(
            face, Geometry::Polytope::Traits(face.getGeometry()).getCentroid());
          setTangents(middle.getJacobian());
          Math::SpatialVector<Real> area;
          surfaceCross(area, m_tangents[0], m_tangents[1], m_spaceDimension);
          const auto& cells = mesh.getConnectivity().getIncidence(
            {m_faceDimension, m_faceDimension + 1}, face.getIndex());
          assert(cells.size() == 1);
          const auto cell = mesh.getPolytope(m_faceDimension + 1, *cells.begin());
          const Geometry::Point inside(
            *cell, Geometry::Polytope::Traits(cell->getGeometry()).getCentroid());
          Real product = 0.0;
          for (size_t c = 0; c < m_spaceDimension; ++c)
          {
            product += area(c) *
              (inside.getPhysicalCoordinates()(c) - middle.getPhysicalCoordinates()(c));
          }
          m_orientation = (product > 0.0) ? -1.0 : 1.0;
        }

        /**
         * @brief Computes the deformed tangents at a point of the face.
         * @param fes Space of the displacement.
         * @param displacement Displacement.
         * @param rc Reference coordinates in the face.
         */
        void setPoint(const StateFES& fes, const State& displacement,
          const Math::SpatialVector<Real>& rc)
        {
          const Geometry::Polytope& face = m_face->get();
          Math::SpatialMatrix<Real> tangents = Geometry::Point(face, rc).getJacobian();
          const size_t vdim = fes.getVectorDimension();
          const auto& fe = fes.getFiniteElement(m_faceDimension, face.getIndex());
          for (size_t j = 0; j < m_faceDimension; ++j)
          {
            for (size_t a = 0; a < fe.getCount() / vdim; ++a)
            {
              const Real derivative = getFaceBasisDerivative(fe, a, vdim, rc, j);
              if (derivative == 0.0)
                continue;
              for (size_t c = 0; c < m_spaceDimension; ++c)
              {
                tangents(c, j) += derivative *
                  displacement[fes.getGlobalIndex(
                    {m_faceDimension, face.getIndex()}, a * vdim + c)];
              }
            }
          }
          setTangents(tangents);
        }

        /**
         * @brief Returns a tangent, zero for the second one of a segment.
         * @param[in] j Reference coordinate index.
         * @return Tangent vector in the selected direction.
         */
        const Math::SpatialVector<Real>& getTangent(size_t j) const
        {
          return m_tangents[j];
        }

        /// @return Sign that orients the cross product outwards.
        Real getOrientation() const
        {
          return m_orientation;
        }

        /// @return Dimension of the face.
        size_t getFaceDimension() const
        {
          return m_faceDimension;
        }

        /// @return Dimension of the embedding space.
        size_t getSpaceDimension() const
        {
          return m_spaceDimension;
        }

      private:
        /**
         * @brief Keeps the columns of the Jacobian of the face.
         * @param[in] jacobian Jacobian of the face transformation.
         */
        void setTangents(const Math::SpatialMatrix<Real>& jacobian)
        {
          for (size_t j = 0; j < 2; ++j)
          {
            m_tangents[j].resize(m_spaceDimension);
            for (size_t c = 0; c < m_spaceDimension; ++c)
              m_tangents[j](c) = j < m_faceDimension ? jacobian(c, j) : 0.0;
          }
        }

        Optional<std::reference_wrapper<const Geometry::Polytope>> m_face;
        size_t m_spaceDimension = 0;
        size_t m_faceDimension = 0;
        std::array<Math::SpatialVector<Real>, 2> m_tangents;
        Real m_orientation = 1.0;
    };

    /**
     * @brief Returns a quadrature that is exact for the load of a straight face.
     *
     * The test function has the degree K of the element and the product of the tangents
     * at most 2 (K - 1).
     *
     * @param face Boundary face.
     * @param degree Degree of the element.
     * @returns Quadrature on the reference face.
     */
    inline const QF::QuadratureFormula& getFollowerQuadrature(
      const Geometry::Polytope& face, size_t degree)
    {
      const size_t order = std::max<size_t>(2, 3 * degree - 2);
      return QF::QuadratureFormula::get(order, face.getGeometry());
    }
  }

  /**
   * @brief Integrates the follower-pressure residual as a linear form.
   * @f$ +p \int (\mathbf{x}_{,\xi} \times \mathbf{x}_{,\eta})
   *      \cdot \mathbf{w} @f$. Add it with "+" to the Problem (it already
   * carries the residual-convention sign of a pressure pushing along the
   * outward normal).
   */
  template <class TestFunctionType, class DisplacementType>
  class FollowerPressureForce final : public Variational::LinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;
      /// @brief Parent class type.
      using Parent = Variational::LinearFormIntegratorBase<ScalarType>;
      /// @brief Test function type.
      using TestType = TestFunctionType;
      /// @brief Current displacement state type.
      using StateType = DisplacementType;
      /// @brief Test finite element space type.
      using TestFESType = typename FormLanguage::Traits<TestType>::FESType;
      /// @brief Displacement state finite element space type.
      using StateFESType = typename FormLanguage::Traits<StateType>::FESType;

      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::FollowerPressureForce expects a Rodin test function.");

      /**
       * Pressure is captured BY REFERENCE, so all copies follow the variable.
       * @param displacement Displacement field.
       * @param pressure Pressure applied on the surface.
       * @param v Test shape-function expression.
       */
      FollowerPressureForce(
        const Real& pressure, const TestType& v, const StateType& displacement)
        : Parent(v),
          m_pressure(pressure),
          m_test(v),
          m_displacement(displacement),
          m_testfes(v.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace())
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      FollowerPressureForce(const FollowerPressureForce& other) = default;

      /**
       * @brief Sets the current face and assembles the element residual.
       * @param face Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      FollowerPressureForce& setPolytope(const Geometry::Polytope& face) final override
      {
        m_polytope = face;
        m_kin.setFace(face);
        const size_t faceDimension = m_kin.getFaceDimension();
        const size_t vdim = m_testfes.get().getVectorDimension();
        assert(vdim == m_kin.getSpaceDimension());
        const auto& fe = m_testfes.get().getFiniteElement(faceDimension, face.getIndex());
        const size_t nodes = fe.getCount() / vdim;

        m_elemVec.resize(fe.getCount());
        m_elemVec.setZero();

        const Real p = m_pressure.get();
        const auto& qf = Internal::getFollowerQuadrature(face, fe.getOrder());
        const size_t nqp = qf.getSize();

        Math::SpatialVector<Real> cr;
        for (size_t q = 0; q < nqp; ++q)
        {
          const Real wq = qf.getWeight(q);
          const auto& rc = qf.getPoint(q);
          m_kin.setPoint(m_statefes.get(), m_displacement.get(), rc);
          Internal::surfaceCross(
            cr, m_kin.getTangent(0), m_kin.getTangent(1), m_kin.getSpaceDimension());
          for (size_t a = 0; a < nodes; ++a)
          {
            const Real phi = Internal::getFaceBasis(fe, a, vdim, rc);
            for (size_t c = 0; c < vdim; ++c)
              m_elemVec(a * vdim + c) += wq * m_kin.getOrientation() * p * cr(c) * phi;
          }
        }
        return *this;
      }

      /**
       * @brief Returns an entry of the current element residual vector.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t te) final override
      {
        return m_elemVec(te);
      }

      /**
       * @brief Returns the current face polytope.
       * @returns The current face polytope.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return m_polytope->get();
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Boundary;
      }

      /**
       * @brief Polymorphically copies this follower-pressure residual.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      FollowerPressureForce* copy() const noexcept final override
      {
        return new FollowerPressureForce(*this);
      }

    private:
      std::reference_wrapper<const Real> m_pressure;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;

      Internal::FaceKinematics<StateFESType, StateType> m_kin;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Vector<ScalarType> m_elemVec;
  };

  /**
   * @brief CTAD guide for the follower-pressure residual.
   * @param pressure Pressure applied on the surface.
   * @param v Test shape-function expression.
   * @param displacement Displacement field.
   */
  template <class TestFunctionType, class DisplacementType>
  FollowerPressureForce(
    const Real& pressure, const TestFunctionType& v, const DisplacementType& displacement)
    -> FollowerPressureForce<std::decay_t<TestFunctionType>,
      std::decay_t<DisplacementType>>;

  /**
   * @brief Integrates the EXACT load stiffness of the
   * follower pressure,
   * @f$ +p \int (\delta\mathbf{d}_{,\xi} \times \mathbf{x}_{,\eta}
   *    + \mathbf{x}_{,\xi} \times \delta\mathbf{d}_{,\eta})
   *    \cdot \mathbf{w} @f$.  Add it with "+" alongside the material
   * tangent.  NONSYMMETRIC.
   */
  template <class TrialFunctionType, class TestFunctionType, class DisplacementType>
  class FollowerPressureTangent final
    : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;
      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;
      /// @brief Trial function type.
      using TrialType = TrialFunctionType;
      /// @brief Test function type.
      using TestType = TestFunctionType;
      /// @brief Current displacement state type.
      using StateType = DisplacementType;
      /// @brief Trial finite element space type.
      using TrialFESType = typename FormLanguage::Traits<TrialType>::FESType;
      /// @brief Test finite element space type.
      using TestFESType = typename FormLanguage::Traits<TestType>::FESType;
      /// @brief Displacement state finite element space type.
      using StateFESType = typename FormLanguage::Traits<StateType>::FESType;

      static_assert(Variational::IsTrialFunction<TrialType>::Value,
        "Solid::FollowerPressureTangent expects a Rodin trial function.");
      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::FollowerPressureTangent expects a Rodin test function.");

      /**
       * @brief Constructs the follower-pressure tangent integrator.
       * @param pressure The applied pressure, captured by reference
       * @param u The trial displacement function
       * @param v The test displacement function
       * @param displacement The current displacement state
       */
      FollowerPressureTangent(const Real& pressure, const TrialType& u, const TestType& v,
        const StateType& displacement)
        : Parent(u, v),
          m_pressure(pressure),
          m_trial(u),
          m_test(v),
          m_displacement(displacement),
          m_trialfes(u.getFiniteElementSpace()),
          m_testfes(v.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace())
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      FollowerPressureTangent(const FollowerPressureTangent& other) = default;

      /**
       * @brief Sets the current face and assembles the element tangent.
       * @param face Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      FollowerPressureTangent& setPolytope(const Geometry::Polytope& face) final override
      {
        m_polytope = face;
        m_kin.setFace(face);
        const size_t sdim = m_kin.getSpaceDimension();
        const size_t faceDimension = m_kin.getFaceDimension();
        const size_t vdim = m_testfes.get().getVectorDimension();
        assert(vdim == sdim);
        const auto& testFE =
          m_testfes.get().getFiniteElement(faceDimension, face.getIndex());
        const auto& trialFE =
          m_trialfes.get().getFiniteElement(faceDimension, face.getIndex());

        m_matrix.resize(testFE.getCount(), trialFE.getCount());
        m_matrix.setZero();

        const Real p = m_pressure.get();
        const auto& qf = Internal::getFollowerQuadrature(
          face, std::max(testFE.getOrder(), trialFE.getOrder()));
        const size_t nqp = qf.getSize();

        Math::SpatialVector<Real> d1(sdim), d2(sdim), c1, c2, dcr(sdim);
        for (size_t q = 0; q < nqp; ++q)
        {
          const Real wq = qf.getWeight(q);
          const auto& rc = qf.getPoint(q);
          m_kin.setPoint(m_statefes.get(), m_displacement.get(), rc);
          for (size_t tr = 0; tr < trialFE.getCount(); ++tr)
          {
            // delta x_{,j} = phi_{,j} e_c
            const size_t component = tr % vdim;
            d1.setZero();
            d2.setZero();
            d1(component) =
              Internal::getFaceBasisDerivative(trialFE, tr / vdim, vdim, rc, 0);
            if (faceDimension == 2)
            {
              d2(component) =
                Internal::getFaceBasisDerivative(trialFE, tr / vdim, vdim, rc, 1);
            }
            Internal::surfaceCross(c1, d1, m_kin.getTangent(1), sdim);
            Internal::surfaceCross(c2, m_kin.getTangent(0), d2, sdim);
            for (size_t c = 0; c < sdim; ++c)
              dcr(c) = c1(c) + ((faceDimension == 2) ? c2(c) : 0.0);

            for (size_t a = 0; a < testFE.getCount() / vdim; ++a)
            {
              const Real phi = Internal::getFaceBasis(testFE, a, vdim, rc);
              for (size_t c = 0; c < vdim; ++c)
              {
                m_matrix(a * vdim + c, tr) +=
                  wq * m_kin.getOrientation() * p * dcr(c) * phi;
              }
            }
          }
        }
        return *this;
      }

      /**
       * @brief Returns an entry of the current element tangent matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the current face polytope.
       * @returns The current face polytope.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return m_polytope->get();
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Boundary;
      }

      /**
       * @brief Polymorphically copies this follower-pressure tangent.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      FollowerPressureTangent* copy() const noexcept final override
      {
        return new FollowerPressureTangent(*this);
      }

    private:
      std::reference_wrapper<const Real> m_pressure;
      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const TrialFESType> m_trialfes;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;

      Internal::FaceKinematics<StateFESType, StateType> m_kin;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief CTAD guide for the follower-pressure tangent.
   * @param pressure The applied pressure, captured by reference
   * @param u The trial displacement function
   * @param v The test displacement function
   * @param displacement The current displacement state
   */
  template <class TrialFunctionType, class TestFunctionType, class DisplacementType>
  FollowerPressureTangent(const Real& pressure, const TrialFunctionType& u,
    const TestFunctionType& v, const DisplacementType& displacement)
    -> FollowerPressureTangent<std::decay_t<TrialFunctionType>,
      std::decay_t<TestFunctionType>, std::decay_t<DisplacementType>>;
}

#endif

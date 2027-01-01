/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file QuadratureRule.h
 * @brief Optimized quadrature rules for P1 finite element spaces.
 *
 * This file provides specialized quadrature rules for P1 spaces that exploit
 * the constant gradient property of P1 basis functions to achieve exact
 * integration with minimal quadrature points.
 *
 * # Quadrature Strategies
 * - **Centroid quadrature**: Uses single point at element barycenter
 * - **Exact for P1 bilinear forms**: @f$ \int \nabla \phi_i \cdot \nabla \phi_j @f$
 * - **Reduced integration**: Enables efficient assembly
 *
 * # Supported Integrands
 * - Scalar P1 shape functions: @f$ \int v \, dx @f$
 * - Dot products: @f$ \int f \cdot v \, dx @f$
 * - Mass forms: @f$ \int (Au) \cdot v \, dx @f$
 * - Stiffness forms: @f$ \int \nabla u \cdot \nabla v \, dx @f$
 * - Anisotropic stiffness: @f$ \int (A\nabla u) \cdot \nabla v \, dx @f$
 * - Jacobian forms: @f$ \int \mathbf{J}u : \mathbf{J}v \, dx @f$
 * - Potential operators for boundary elements
 *
 * These specializations mirror the generic quadrature rules in
 * `Rodin/Variational/QuadratureRule.h` but collapse to a single centroid
 * evaluation when possible. Mixed trial/test P1 spaces are supported for the
 * mass, stiffness, and Jacobian forms.
 *
 * @see <a href="class_rodin_1_1_variational_1_1_p1.html">P1</a>
 * @see <a href="_quadrature_formula_8h.html">QuadratureFormula</a>
 * @see @ref Rodin/Variational/Integral.h "Integral"
 */
#ifndef RODIN_VARIATIONAL_P1_QUADRATURERULE_H
#define RODIN_VARIATIONAL_P1_QUADRATURERULE_H

#include "Rodin/FormLanguage/Traits.h"
#include "Rodin/Geometry/Region.h"
#include "Rodin/Math/Common.h"
#include "Rodin/Math/SpatialMatrix.h"
#include "Rodin/Variational/IntegrationPoint.h"
#include "Rodin/Variational/Integrator.h"
#include "Rodin/Variational/ShapeFunction.h"
#include "Rodin/QF/Centroid.h"
#include "Rodin/QF/GaussLegendre.h"
#include "Rodin/QF/QuadratureFormula.h"

#include "P1.h"
#include "Rodin/Math/Traits.h"

namespace Rodin::Variational
{
  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of a P1 ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int v \ dx \: ,
   * @f]
   * where @f$ v \in \mathbb{P}_1 @f$.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash v : \mathbb{P}_1}
   * @f]
   */
  template <class NestedDerived, class Range, class Mesh>
  class QuadratureRule<ShapeFunctionBase<
    ShapeFunction<NestedDerived, P1<Range, Mesh>, TestSpace>, P1<Range, Mesh>, TestSpace>>
    : public LinearFormIntegratorBase<typename FormLanguage::Traits<
        ShapeFunctionBase<ShapeFunction<NestedDerived, P1<Range, Mesh>, TestSpace>,
          P1<Range, Mesh>, TestSpace>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type.
      using FESType = P1<Range, Mesh>;

      /// @brief Integrand expression type.
      using IntegrandType =
        ShapeFunctionBase<ShapeFunction<NestedDerived, FESType, TestSpace>>;

      /// @brief Range type of the integrand.
      using IntegrandRangeType = typename FormLanguage::Traits<IntegrandType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_vec(std::move(other.m_vec))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        static_assert(std::is_same_v<IntegrandRangeType, ScalarType>);

        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        auto& integrand = *m_integrand;
        const auto& fes = integrand.getFiniteElementSpace();
        const auto& fe = fes.getFiniteElement(d, idx);

        const size_t order =
          this->getOrder(polytope).value_or(integrand.getOrder(polytope).value_or(
            fe.getDegree().value_or(2 * fe.getOrder())));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t nte = integrand.getDOFs(polytope);
        assert(nte == fe.getCount());

        m_vec.resize(static_cast<Eigen::Index>(nte));
        m_vec.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());
          const auto& rc = m_qf->getPoint(qp);
          for (size_t local = 0; local < fe.getCount(); ++local)
            m_vec(local) += wdet * fe.getBasis(local)(rc);
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element vector.
       * @param local Index in the local numbering.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t local) final override
      {
        return m_vec(local);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      Math::Vector<ScalarType> m_vec;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @ingroup RodinCTAD
   * @param integrand Expression to integrate.
   */
  template <class NestedDerived, class Range, class Mesh>
  QuadratureRule(
    const ShapeFunctionBase<ShapeFunction<NestedDerived, P1<Range, Mesh>, TestSpace>>&
      integrand)
    -> QuadratureRule<
      ShapeFunctionBase<ShapeFunction<NestedDerived, P1<Range, Mesh>, TestSpace>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the Dot product of some coefficient function and a
   * P1 ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int f \cdot v \ dx \: ,
   * @f]
   * where @f$ v \in \mathbb{P}_1 @f$.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int f \cdot v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash v : \mathbb{P}_1}
   * @f]
   */
  template <class LHSDerived, class RHSDerived, class Range, class Mesh>
  class QuadratureRule<ShapeFunctionBase<
    Dot<FunctionBase<LHSDerived>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>,
        P1<Range, Mesh>, TestSpace>>,
    P1<Range, Mesh>, TestSpace>>
    : public LinearFormIntegratorBase<
        typename FormLanguage::Traits<ShapeFunctionBase<Dot<FunctionBase<LHSDerived>,
          ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>::
          ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type.
      using FESType = P1<Range, Mesh>;

      /// @brief Left-hand side operand type.
      using LHSType = FunctionBase<LHSDerived>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, FESType, TestSpace>,
        FESType, TestSpace>;

      /// @brief Range type of the left-hand side operand.
      using LHSRangeType = typename FormLanguage::Traits<LHSType>::RangeType;

      /// @brief Range type of the right-hand side operand.
      using RHSRangeType = typename FormLanguage::Traits<RHSType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = ShapeFunctionBase<Dot<LHSType, RHSType>>;

      /// @brief Range type of the integrand.
      using IntegrandRangeType = typename FormLanguage::Traits<IntegrandType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSRangeType, RHSRangeType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_vec(std::move(other.m_vec))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        static thread_local LHSRangeType s_v;
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        auto& integrand = *m_integrand;
        const auto& f = integrand.getDerived().getLHS();
        const auto& fes = integrand.getFiniteElementSpace();
        const auto& fe = fes.getFiniteElement(d, idx);

        const size_t order =
          this->getOrder(polytope).value_or(integrand.getOrder(polytope).value_or(
            fe.getDegree().value_or(2 * fe.getOrder())));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t nte = integrand.getDOFs(polytope);
        assert(nte == fe.getCount());

        m_vec.resize(static_cast<Eigen::Index>(nte));
        m_vec.setZero();

        if constexpr (std::is_same_v<RHSRangeType, ScalarType>)
        {
          assert(m_quadrature);
          const auto& q = *m_quadrature;
          for (size_t qp = 0; qp < q.getSize(); ++qp)
          {
            const auto& p = q.getPoint(qp);
            const IntegrationPoint ip(q, qp);
            const ScalarType wdet =
              static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

            const auto& rc = m_qf->getPoint(qp);
            const ScalarType fval = f(ip);

            for (size_t local = 0; local < nte; ++local)
              m_vec(local) += wdet * fval * fe.getBasis(local)(rc);
          }
        }
        else if constexpr (FormLanguage::IsVectorRange<RHSRangeType>::Value ||
          FormLanguage::IsMatrixRange<RHSRangeType>::Value)
        {
          assert(m_quadrature);
          const auto& q = *m_quadrature;
          for (size_t qp = 0; qp < q.getSize(); ++qp)
          {
            const auto& p = q.getPoint(qp);
            const IntegrationPoint ip(q, qp);
            const ScalarType wdet =
              static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

            const auto& rc = m_qf->getPoint(qp);
            s_v = f(ip);

            for (size_t local = 0; local < nte; ++local)
              m_vec(local) += wdet * Math::dot(s_v, fe.getBasis(local)(rc));
          }
        }
        else
        {
          static_assert(std::is_same_v<RHSRangeType, ScalarType> ||
              FormLanguage::IsVectorRange<RHSRangeType>::Value ||
              FormLanguage::IsMatrixRange<RHSRangeType>::Value,
            "Unsupported P1 Integral(f.v) range type.");
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element vector.
       * @param local Index in the local numbering.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t local) final override
      {
        return m_vec(local);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      Math::Vector<ScalarType> m_vec;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @ingroup RodinCTAD
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class Range, class Mesh>
  QuadratureRule(const ShapeFunctionBase<Dot<FunctionBase<LHSDerived>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>&
      integrand)
    -> QuadratureRule<ShapeFunctionBase<Dot<FunctionBase<LHSDerived>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the isotropic Dot product of two instances of the
   * P1 ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int u \cdot v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in \mathbb{P}_1 @f$.
   *
   * The specialization evaluates the selected quadrature formula and supports
   * distinct P1 trial and test spaces.
   *
   * # Architecture
   *
   * Binding selects the formula, owns its mapped samples and sizes the local
   * matrix before scalar reference preparation. Zero components give a
   * @f$0\times0@f$ matrix without dividing by that count. Reference values
   * depend on geometry and order, not component count. A replacement cache
   * is marked ready only after all scalar values have been prepared; an empty
   * binding cannot publish an unprepared entry for a later nonempty binding.
   */
  template <class LHSDerived, class RHSDerived, class LHSRange, class RHSRange,
    class LHSMesh, class RHSMesh>
  class QuadratureRule<
    Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<Dot<
        ShapeFunctionBase<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>>>::
          ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Range type of the left-hand side operand.
      using LHSRangeType = typename FormLanguage::Traits<LHSType>::RangeType;

      /// @brief Range type of the right-hand side operand.
      using RHSRangeType = typename FormLanguage::Traits<RHSType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSRangeType, RHSRangeType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      constexpr QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy())
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      constexpr QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_basis(other.m_basis)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      constexpr QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_polytope(std::move(other.m_polytope)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_matrix(std::move(other.m_matrix)),
          m_basis(std::move(other.m_basis)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::move(other.m_geometry))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        return m_polytope.value().get();
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;
        const auto& geometry = polytope.getGeometry();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe =
          trialfes.getFiniteElement(polytope.getDimension(), polytope.getIndex());
        const auto& testfe =
          testfes.getFiniteElement(polytope.getDimension(), polytope.getIndex());

        // The integrand knows its own degree, coefficient included; the sum of
        // the two shape function orders is only the degree of the product of
        // the bases, and using it alone under-integrates any form carrying a
        // non-constant coefficient. The generic handler asks the integrand
        // first and this must agree with it, an optimized path being obliged
        // to compute the same thing faster, not something else.
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            trialfe.getDegree().value_or(2 * trialfe.getOrder()) +
            testfe.getDegree().value_or(2 * testfe.getOrder())));
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = false;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t ntr = lhs.getDOFs(polytope);
        const size_t nte = rhs.getDOFs(polytope);

        assert(ntr == trialfe.getCount());
        assert(nte == testfe.getCount());

        const bool symmetric =
          (&trialfes.getMesh() == &testfes.getMesh()) && (ntr == nte);
        const size_t vdim = [&]() {
          if constexpr (FormLanguage::IsVectorRange<LHSRangeType>::Value ||
            FormLanguage::IsMatrixRange<LHSRangeType>::Value)
          {
            const size_t trialVdim = trialfes.getVectorDimension();
            assert(trialVdim == testfes.getVectorDimension());
            return trialVdim;
          }
          else
          {
            return size_t(1);
          }
        }();
        m_matrix.resize(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        m_matrix.setZero();
        if (vdim == 0)
          return *this;

        assert(ntr % vdim == 0);
        assert(nte % vdim == 0);
        if (recompute)
        {
          const P1Element<ScalarType> scalarfe(geometry);
          const size_t nv = scalarfe.getCount();
          m_basis.resize(
            static_cast<Eigen::Index>(m_qf->getSize()), static_cast<Eigen::Index>(nv));
          for (size_t qp = 0; qp < m_qf->getSize(); ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);
            for (size_t a = 0; a < nv; ++a)
              m_basis(qp, a) = scalarfe.getBasis(a)(rc);
          }
          m_set = true;
        }
        assert(static_cast<size_t>(m_basis.cols()) == ntr / vdim);
        assert(static_cast<size_t>(m_basis.cols()) == nte / vdim);

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          if constexpr (std::is_same_v<LHSRangeType, ScalarType>)
          {
            if (symmetric)
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const ScalarType phi_te = m_basis(qp, ib);

                {
                  const ScalarType kii = wdet * phi_te * m_basis(qp, ib);
                  m_matrix(ib, ib) += kii;
                }

                for (size_t ia = 0; ia < ib; ++ia)
                {
                  const ScalarType kij = wdet * phi_te * m_basis(qp, ia);
                  m_matrix(ib, ia) += kij;
                }
              }
            }
            else
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const ScalarType phi_te = m_basis(qp, ib);
                for (size_t ia = 0; ia < ntr; ++ia)
                {
                  const ScalarType kij = wdet * phi_te * m_basis(qp, ia);
                  m_matrix(ib, ia) += kij;
                }
              }
            }
          }
          else if constexpr (FormLanguage::IsVectorRange<LHSRangeType>::Value ||
            FormLanguage::IsMatrixRange<LHSRangeType>::Value)
          {
            if (symmetric)
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const size_t vb = ib / vdim;
                const size_t cb = ib % vdim;
                const ScalarType phi_te = m_basis(qp, vb);

                {
                  const ScalarType kii = wdet * phi_te * phi_te;
                  m_matrix(ib, ib) += kii;
                }

                for (size_t ia = 0; ia < ib; ++ia)
                {
                  if (ia % vdim == cb)
                  {
                    const ScalarType phi_tr = m_basis(qp, ia / vdim);
                    m_matrix(ib, ia) += wdet * phi_te * phi_tr;
                  }
                }
              }
            }
            else
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const size_t vb = ib / vdim;
                const size_t cb = ib % vdim;
                const ScalarType phi_te = m_basis(qp, vb);
                for (size_t ia = 0; ia < ntr; ++ia)
                {
                  if (ia % vdim == cb)
                  {
                    const ScalarType phi_tr = m_basis(qp, ia / vdim);
                    m_matrix(ib, ia) += wdet * phi_te * phi_tr;
                  }
                }
              }
            }
          }
        }

        if (symmetric)
        {
          m_matrix.template triangularView<Eigen::Upper>() =
            m_matrix.transpose().template triangularView<Eigen::Upper>();
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      const QF::QuadratureFormula* m_qf = nullptr;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      Math::Matrix<ScalarType> m_matrix;
      Math::Matrix<ScalarType> m_basis;

      bool m_set = false;
      size_t m_order = 0;
      Optional<Geometry::Polytope::Type> m_geometry;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class Range, class Mesh>
  QuadratureRule(
    const Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>&
      integrand)
    -> QuadratureRule<
      Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the anisotropic Dot product of two instances of the
   * P1 ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int (A u) \cdot v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in \mathbb{P}_1 @f$, and @f$
   * A @f$ is a coefficient function.
   *
   * # Architecture
   *
   * Scalar reference values are owned by this rule and keyed by geometry and
   * integration order. The ready flag is published after complete preparation.
   * Empty component ranges retain mapped-sample ownership and a
   * @f$0\times0@f$ matrix, without scalar preparation or coefficient evaluation.
   * This contract does not require a component count to serve as a divisor.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int (A u) \cdot v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * The specialization evaluates the integrand at the element centroid and
   * supports distinct P1 trial and test spaces while keeping the coefficient
   * evaluation to a single point. This specialization only applies to P1
   * finite element spaces by construction.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(!FormLanguage::IsTensorRange<typename FormLanguage::Traits<
               FunctionBase<CoefficientDerived>>::RangeType>::Value)
  class QuadratureRule<Dot<
    ShapeFunctionBase<
      Mult<FunctionBase<CoefficientDerived>,
        ShapeFunctionBase<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>,
          P1<LHSRange, LHSMesh>, TrialSpace>>,
      P1<LHSRange, LHSMesh>, TrialSpace>,
    ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>,
      P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<Dot<
        ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
          ShapeFunctionBase<
            ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>>>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>>>::
          ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Coefficient type appearing in the integrand.
      using CoefficientType = FunctionBase<CoefficientDerived>;

      /// @brief Type of the multiplicand in the integrand.
      using MultiplicandType =
        ShapeFunctionBase<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>;

      /// @brief Left-hand side operand type.
      using LHSType = ShapeFunctionBase<Mult<CoefficientType, MultiplicandType>>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Range type of the coefficient.
      using CoefficientRangeType =
        typename FormLanguage::Traits<CoefficientType>::RangeType;

      /// @brief Range type of the multiplicand.
      using MultiplicandRangeType =
        typename FormLanguage::Traits<MultiplicandType>::RangeType;

      /// @brief Range type of the left-hand side operand.
      using LHSRangeType = typename FormLanguage::Traits<LHSType>::RangeType;

      /// @brief Range type of the right-hand side operand.
      using RHSRangeType = typename FormLanguage::Traits<RHSType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSRangeType, RHSRangeType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_matrix(std::move(other.m_matrix)),
          m_basis(std::move(other.m_basis))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& coeff = lhs.getDerived().getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            trialfe.getDegree().value_or(2 * trialfe.getOrder()) +
            testfe.getDegree().value_or(2 * testfe.getOrder())));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = false;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t ntr = lhs.getDOFs(polytope);
        const size_t nte = rhs.getDOFs(polytope);

        assert(ntr == trialfe.getCount());
        assert(nte == testfe.getCount());

        const size_t vdim = [&]() {
          if constexpr (FormLanguage::IsVectorRange<MultiplicandRangeType>::Value ||
            FormLanguage::IsMatrixRange<MultiplicandRangeType>::Value)
          {
            const size_t trialVdim = trialfes.getVectorDimension();
            assert(trialVdim == testfes.getVectorDimension());
            return trialVdim;
          }
          else
          {
            return size_t(1);
          }
        }();
        m_matrix.resize(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        m_matrix.setZero();
        if (vdim == 0)
          return *this;

        assert(ntr % vdim == 0);
        assert(nte % vdim == 0);
        if (recompute)
        {
          const P1Element<ScalarType> scalarfe(geometry);
          const size_t nv = scalarfe.getCount();
          m_basis.resize(
            static_cast<Eigen::Index>(m_qf->getSize()), static_cast<Eigen::Index>(nv));
          for (size_t qp = 0; qp < m_qf->getSize(); ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);
            for (size_t a = 0; a < nv; ++a)
              m_basis(qp, a) = scalarfe.getBasis(a)(rc);
          }
          m_set = true;
        }
        assert(static_cast<size_t>(m_basis.cols()) == ntr / vdim);
        assert(static_cast<size_t>(m_basis.cols()) == nte / vdim);

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          if constexpr (std::is_same_v<CoefficientRangeType, ScalarType> ||
            std::is_same_v<CoefficientRangeType, Real>)
          {
            const ScalarType csv = coeff.getValue(ip);

            if constexpr (std::is_same_v<MultiplicandRangeType, ScalarType>)
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const ScalarType phi_te = m_basis(qp, ib);
                for (size_t ia = 0; ia < ntr; ++ia)
                {
                  const ScalarType kij = wdet * csv * phi_te * m_basis(qp, ia);
                  m_matrix(ib, ia) += kij;
                }
              }
            }
            else
            {
              for (size_t ib = 0; ib < nte; ++ib)
              {
                const size_t vb = ib / vdim;
                const size_t cb = ib % vdim;
                const ScalarType phi_te = m_basis(qp, vb);
                for (size_t ia = 0; ia < ntr; ++ia)
                {
                  if (ia % vdim == cb)
                  {
                    const ScalarType phi_tr = m_basis(qp, ia / vdim);
                    m_matrix(ib, ia) += wdet * csv * phi_te * phi_tr;
                  }
                }
              }
            }
          }
          else if constexpr (FormLanguage::IsMatrixRange<CoefficientRangeType>::Value)
          {
            static_assert(FormLanguage::IsVectorRange<MultiplicandRangeType>::Value ||
              FormLanguage::IsMatrixRange<MultiplicandRangeType>::Value);
            static_assert(FormLanguage::IsVectorRange<RHSRangeType>::Value ||
              FormLanguage::IsMatrixRange<RHSRangeType>::Value);

            Math::SpatialMatrix<ScalarType> cmv;
            cmv = coeff.getValue(ip);

            for (size_t ib = 0; ib < nte; ++ib)
            {
              const size_t vb = ib / vdim;
              const size_t cb = ib % vdim;
              const ScalarType phi_te = m_basis(qp, vb);
              for (size_t ia = 0; ia < ntr; ++ia)
              {
                const size_t ca = ia % vdim;
                const ScalarType phi_tr = m_basis(qp, ia / vdim);
                if constexpr (FormLanguage::IsMatrixRange<MultiplicandRangeType>::Value)
                {
                  const size_t cols = trialfes.getColumns();
                  assert(
                    cmv.rows() == trialfes.getRows() && cmv.cols() == trialfes.getRows());
                  if (cb % cols == ca % cols)
                  {
                    m_matrix(ib, ia) +=
                      wdet * phi_te * cmv(cb / cols, ca / cols) * phi_tr;
                  }
                }
                else
                  m_matrix(ib, ia) += wdet * phi_te * cmv(cb, ca) * phi_tr;
              }
            }
          }
          else
          {
            assert(false);
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      Math::Matrix<ScalarType> m_matrix;
      Math::Matrix<ScalarType> m_basis;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class Number,
    class Mesh>
  QuadratureRule(const Dot<
    ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
      ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Number, Mesh>, TrialSpace>>>>,
    ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Number, Mesh>, TestSpace>>>& integrand)
    -> QuadratureRule<
      Dot<ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
            ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Number, Mesh>, TrialSpace>>>>,
        ShapeFunctionBase<

          ShapeFunction<RHSDerived, P1<Number, Mesh>, TestSpace>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the isotropic Dot product of two instances of the P1
   * Grad of ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int \nabla u \cdot \nabla v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in \mathbb{P}_1 @f$, and @f$ A
   * @f$ is a coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int \nabla u \cdot \nabla v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * A single centroid evaluation is used and mixed P1 trial/test spaces are
   * accommodated.
   */
  template <class LHSDerived, class RHSDerived, class LHSRange, class RHSRange,
    class LHSMesh, class RHSMesh>
    requires(!FormLanguage::IsMatrixRange<LHSRange>::Value)
  class QuadratureRule<Dot<
    ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
      P1<LHSRange, LHSMesh>, TrialSpace>,
    ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
      P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<
        Dot<ShapeFunctionBase<
              Grad<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
              P1<LHSRange, LHSMesh>, TrialSpace>,
          ShapeFunctionBase<
            Grad<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
            P1<RHSRange, RHSMesh>, TestSpace>>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>>;

      /// @brief Type of the left-hand side operand.
      using LHSOperandType = ShapeFunction<LHSDerived, LHSFESType, TrialSpace>;

      /// @brief Range type of the left-hand side operand.
      using LHSOperandRangeType =
        typename FormLanguage::Traits<LHSOperandType>::RangeType;

      /// @brief Right-hand side operand type.
      using RHSType =
        ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>>;

      /// @brief Type of the right-hand side operand.
      using RHSOperandType = ShapeFunction<RHSDerived, RHSFESType, TestSpace>;

      /// @brief Range type of the right-hand side operand.
      using RHSOperandRangeType =
        typename FormLanguage::Traits<RHSOperandType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSOperandRangeType, ScalarType>);
      static_assert(std::is_same_v<RHSOperandRangeType, ScalarType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_refGrad(std::move(other.m_refGrad)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          const size_t n = trialfe.getCount();

          // Cached per quadrature point, not at the first one: reference
          // gradients are constant only on a simplex, so freezing them at one
          // point is exact only there, or when the rule has a single point.
          const size_t nqp = m_qf->getSize();
          m_refGrad.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);
            m_refGrad[qp].resize(n);
            for (size_t local = 0; local < n; ++local)
            {
              auto& g = m_refGrad[qp][local];
              g.resize(d);
              const auto& basis = trialfe.getBasis(local);
              for (size_t j = 0; j < d; ++j)
                g(j) = basis.template getDerivative<1>(j)(rc);
            }
          }

          m_matrix.resize(n, n);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t n = m_refGrad.empty() ? 0 : m_refGrad.front().size();

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto G = Jinv * Jinv.transpose();

          const auto& refGrad = m_refGrad[qp];
          for (size_t i = 0; i < n; ++i)
          {
            const auto Ggi = G * refGrad[i];
            m_matrix(i, i) += wdet * Math::dot(refGrad[i], Ggi);
            for (size_t j = 0; j < i; ++j)
              m_matrix(i, j) += wdet * Math::dot(refGrad[j], Ggi);
          }
        }

        m_matrix.template triangularView<Eigen::Upper>() =
          m_matrix.template triangularView<Eigen::Lower>().transpose();

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference gradients per quadrature point and dof.
      std::vector<std::vector<Math::SpatialVector<ScalarType>>> m_refGrad;
      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class Range, class Mesh>
  QuadratureRule(const Dot<
    ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>,
    ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>&
      integrand)
    -> QuadratureRule<
      Dot<ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>,
        ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the anisotropic Dot product of two instances of the
   * P1 Grad of ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int (A \nabla u) \cdot \nabla v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in \mathbb{P}_1 @f$, and @f$ A
   * @f$ is a coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int (A \nabla u) \cdot \nabla v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * The rule evaluates the coefficient and gradients at the centroid and
   * permits distinct P1 trial and test spaces.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(((!FormLanguage::IsMatrixRange<LHSRange>::Value)) &&
      (!FormLanguage::IsTensorRange<typename FormLanguage::Traits<
          FunctionBase<CoefficientDerived>>::RangeType>::Value))
  class QuadratureRule<
    Dot<ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
                            ShapeFunctionBase<Grad<ShapeFunction<LHSDerived,
                                                P1<LHSRange, LHSMesh>, TrialSpace>>,
                              P1<LHSRange, LHSMesh>, TrialSpace>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<
        Dot<ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
                                ShapeFunctionBase<Grad<ShapeFunction<LHSDerived,
                                                    P1<LHSRange, LHSMesh>, TrialSpace>>,
                                  P1<LHSRange, LHSMesh>, TrialSpace>>,
              P1<LHSRange, LHSMesh>, TrialSpace>,
          ShapeFunctionBase<
            Grad<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
            P1<RHSRange, RHSMesh>, TestSpace>>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Coefficient type appearing in the integrand.
      using CoefficientType = FunctionBase<CoefficientDerived>;

      /// @brief Type of the multiplicand in the integrand.
      using MultiplicandType =
        ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>>;

      /// @brief Type of the multiplicand operand.
      using MultiplicandOperandType = ShapeFunction<LHSDerived, LHSFESType, TrialSpace>;

      /// @brief Range type of the coefficient.
      using CoefficientRangeType =
        typename FormLanguage::Traits<CoefficientType>::RangeType;

      /// @brief Range type of the multiplicand.
      using MultiplicandRangeType =
        typename FormLanguage::Traits<MultiplicandType>::RangeType;

      /// @brief Left-hand side operand type.
      using LHSType = ShapeFunctionBase<Mult<CoefficientType, MultiplicandType>>;

      /// @brief Range type of the multiplicand operand.
      using MultiplicandOperandRangeType =
        typename FormLanguage::Traits<MultiplicandOperandType>::RangeType;

      /// @brief Right-hand side operand type.
      using RHSType =
        ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>>;

      /// @brief Type of the right-hand side operand.
      using RHSOperandType = ShapeFunction<RHSDerived, RHSFESType, TestSpace>;

      /// @brief Range type of the right-hand side operand.
      using RHSOperandRangeType =
        typename FormLanguage::Traits<RHSOperandType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<MultiplicandOperandRangeType, ScalarType>);
      static_assert(std::is_same_v<RHSOperandRangeType, ScalarType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_trialRefGrad(std::move(other.m_trialRefGrad)),
          m_testRefGrad(std::move(other.m_testRefGrad)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& coeff = lhs.getDerived().getLHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Cached per quadrature point, not at the first one: reference
          // gradients are constant only on a simplex, so freezing them at one
          // point is exact only there, or when the rule has a single point.
          const size_t nqp = m_qf->getSize();
          m_trialRefGrad.assign(nqp, {});
          m_testRefGrad.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_trialRefGrad[qp].resize(trialfe.getCount());
            for (size_t local = 0; local < trialfe.getCount(); ++local)
            {
              auto& g = m_trialRefGrad[qp][local];
              g.resize(d);
              const auto& basis = trialfe.getBasis(local);
              for (size_t j = 0; j < d; ++j)
                g(j) = basis.template getDerivative<1>(j)(rc);
            }

            if (trialfes == testfes)
            {
              m_testRefGrad[qp] = m_trialRefGrad[qp];
            }
            else
            {
              m_testRefGrad[qp].resize(testfe.getCount());
              for (size_t local = 0; local < testfe.getCount(); ++local)
              {
                auto& g = m_testRefGrad[qp][local];
                g.resize(d);
                const auto& basis = testfe.getBasis(local);
                for (size_t j = 0; j < d; ++j)
                  g(j) = basis.template getDerivative<1>(j)(rc);
              }
            }
          }

          m_matrix.resize(testfe.getCount(), trialfe.getCount());
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto G = Jinv * Jinv.transpose();
          const auto& trialRefGrad = m_trialRefGrad[qp];
          const auto& testRefGrad = m_testRefGrad[qp];

          if constexpr (std::is_same_v<CoefficientRangeType, ScalarType> ||
            std::is_same_v<CoefficientRangeType, Real>)
          {
            const ScalarType csv = coeff.getValue(ip);

            if (trialfes == testfes)
            {
              const size_t n = trialRefGrad.size();
              for (size_t i = 0; i < n; ++i)
              {
                const auto Ggi = G * trialRefGrad[i];
                m_matrix(i, i) += wdet * csv * Math::dot(trialRefGrad[i], Ggi);
                for (size_t j = 0; j < i; ++j)
                  m_matrix(i, j) += wdet * csv * Math::dot(trialRefGrad[j], Ggi);
              }
            }
            else
            {
              const size_t ntr = trialRefGrad.size();
              const size_t nte = testRefGrad.size();

              for (size_t te = 0; te < nte; ++te)
              {
                const auto Ggte = G * testRefGrad[te];
                for (size_t tr = 0; tr < ntr; ++tr)
                  m_matrix(te, tr) += wdet * csv * Math::dot(trialRefGrad[tr], Ggte);
              }
            }
          }
          else if constexpr (FormLanguage::IsMatrixRange<CoefficientRangeType>::Value)
          {
            const Math::SpatialMatrix<ScalarType> coefficient = coeff.getValue(ip);
            const size_t spaceDimension = polytope.getMesh().getSpaceDimension();
            if (coefficient.rows() != spaceDimension ||
              coefficient.cols() != spaceDimension)
            {
              Alert::MemberFunctionException(*this, __func__)
                << "Diffusion tensor dimensions must match the ambient dimension."
                << Alert::Raise;
            }
            // For J: R^d -> R^s, physical gradients are J^{+T} grad_ref.
            // Pull the ambient tensor back on both sides before contraction.
            const auto pullback = Jinv * coefficient * Jinv.transpose();
            for (size_t trial = 0; trial < trialRefGrad.size(); ++trial)
            {
              const auto weightedGradient = pullback * trialRefGrad[trial];
              for (size_t test = 0; test < testRefGrad.size(); ++test)
              {
                m_matrix(test, trial) +=
                  wdet * Math::dot(weightedGradient, testRefGrad[test]);
              }
            }
          }
          else
          {
            assert(false);
          }
        }

        if constexpr (std::is_same_v<CoefficientRangeType, ScalarType> ||
          std::is_same_v<CoefficientRangeType, Real>)
        {
          if (trialfes == testfes)
          {
            m_matrix.template triangularView<Eigen::Upper>() =
              m_matrix.template triangularView<Eigen::Lower>().transpose();
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Trial reference gradients per quadrature point and dof.
      std::vector<std::vector<Math::SpatialVector<ScalarType>>> m_trialRefGrad;

      /// @brief Test reference gradients per quadrature point and dof.
      std::vector<std::vector<Math::SpatialVector<ScalarType>>> m_testRefGrad;

      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @ingroup RodinCTAD
   * @param integrand Expression to integrate.
   */
  template <class LHSFunctionDerived, class LHSDerived, class RHSDerived, class Range,
    class Mesh>
  QuadratureRule(const Dot<
    ShapeFunctionBase<Mult<FunctionBase<LHSFunctionDerived>,
      ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>>>,
    ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>&
      integrand)
    -> QuadratureRule<Dot<
      ShapeFunctionBase<Mult<FunctionBase<LHSFunctionDerived>,
        ShapeFunctionBase<Grad<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>>>,
      ShapeFunctionBase<Grad<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Specialization for @f$\int c \, (u \cdot v) \ dx@f$ in the case of P1 shape functions.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int c \, (u \cdot v) \ dx \: ,
   * @f]
   * where @f$ u, v \in \mathbb{P}_1 @f$ and @f$ c @f$ is a coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int c \, (u \cdot v) \ dx : \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(!FormLanguage::IsTensorRange<typename FormLanguage::Traits<
               FunctionBase<CoefficientDerived>>::RangeType>::Value)
  class QuadratureRule<Mult<FunctionBase<CoefficientDerived>,
    Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>,
        P1<RHSRange, RHSMesh>, TestSpace>>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<Dot<
        ShapeFunctionBase<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>>>::
          ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Coefficient type appearing in the integrand.
      using CoefficientType = FunctionBase<CoefficientDerived>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>;

      /// @brief Type of the inner integrand.
      using InnerIntegrandType = Dot<LHSType, RHSType>;

      /// @brief Integrand expression type.
      using IntegrandType = Mult<CoefficientType, InnerIntegrandType>;

      /// @brief Range type of the left-hand side operand.
      using LHSRangeType = typename FormLanguage::Traits<LHSType>::RangeType;

      /// @brief Range type of the right-hand side operand.
      using RHSRangeType = typename FormLanguage::Traits<RHSType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<InnerIntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSRangeType, RHSRangeType>);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(
            integrand.getRHS().getLHS().getLeaf(), integrand.getRHS().getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& coeff = integrand.getLHS();
        const auto& inner = integrand.getRHS();
        const auto& lhs = inner.getLHS();
        const auto& rhs = inner.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            trialfe.getDegree().value_or(2 * trialfe.getOrder()) +
            testfe.getDegree().value_or(2 * testfe.getOrder())));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t ntr = lhs.getDOFs(polytope);
        const size_t nte = rhs.getDOFs(polytope);

        assert(ntr == trialfe.getCount());
        assert(nte == testfe.getCount());

        m_matrix.resize(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& rc = m_qf->getPoint(qp);

          const ScalarType csv = coeff(ip);

          if constexpr (std::is_same_v<LHSRangeType, ScalarType>)
          {
            for (size_t ib = 0; ib < nte; ++ib)
            {
              const ScalarType phi_te = testfe.getBasis(ib)(rc);
              for (size_t ia = 0; ia < ntr; ++ia)
              {
                const ScalarType kij = wdet * csv * phi_te * trialfe.getBasis(ia)(rc);
                m_matrix(ib, ia) += kij;
              }
            }
          }
          else if constexpr (FormLanguage::IsVectorRange<LHSRangeType>::Value ||
            FormLanguage::IsMatrixRange<LHSRangeType>::Value)
          {
            for (size_t ib = 0; ib < nte; ++ib)
            {
              const auto phi_te = testfe.getBasis(ib)(rc);
              for (size_t ia = 0; ia < ntr; ++ia)
              {
                const auto phi_tr = trialfe.getBasis(ia)(rc);
                const ScalarType kij = wdet * csv * Math::dot(phi_te, phi_tr);
                m_matrix(ib, ia) += kij;
              }
            }
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;
      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class Range,
    class Mesh>
  QuadratureRule(const Mult<FunctionBase<CoefficientDerived>,
    Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>&
      integrand)
    -> QuadratureRule<Mult<FunctionBase<CoefficientDerived>,
      Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Specialization for @f$\int (\nabla \cdot u)\, q \ dx@f$ in the case of P1 shape functions.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int (\nabla \cdot u)\, q \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ (vector-valued) and @f$ q \in \mathbb{P}_1 @f$ (scalar-valued).
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int (\nabla \cdot u)\, q \ dx : \texttt{QuadratureRule}}
   * {\vdash u, q : \mathbb{P}_1}
   * @f]
   */
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  class QuadratureRule<Dot<
    ShapeFunctionBase<
      Div<ShapeFunction<LHSDerived, P1<Math::SpatialVector<Real>, LHSMesh>, TrialSpace>>,
      P1<Math::SpatialVector<Real>, LHSMesh>, TrialSpace>,
    ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Real, RHSMesh>, TestSpace>,
      P1<Real, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<
        typename FormLanguage::Traits<P1<Real, LHSMesh>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<P1<Real, LHSMesh>>::ScalarType;

      /// @brief Trial finite element space type.
      using TrialFESType = P1<Math::SpatialVector<Real>, LHSMesh>;

      /// @brief Test finite element space type.
      using TestFESType = P1<Real, RHSMesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<Div<ShapeFunction<LHSDerived, TrialFESType, TrialSpace>>,
          TrialFESType, TrialSpace>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, TestFESType, TestSpace>,
        TestFESType, TestSpace>;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_refGrad(std::move(other.m_refGrad)),
          m_test(std::move(other.m_test)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Cached per quadrature point, not at the first one: the basis
          // values vary within every element, and the reference gradients
          // vary within every element that is not a simplex. Freezing either
          // at one point is exact only when the rule has a single point.
          const size_t nqp = m_qf->getSize();

          m_test.assign(nqp, {});
          m_refGrad.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_test[qp].resize(testfe.getCount());
            for (size_t i = 0; i < testfe.getCount(); ++i)
              m_test[qp][i] = testfe.getBasis(i)(rc);

            m_refGrad[qp].resize(trialfe.getCount());
            for (size_t i = 0; i < trialfe.getCount(); ++i)
            {
              auto& refg = m_refGrad[qp][i];
              refg.resize(trialfes.getVectorDimension());
              for (size_t comp = 0; comp < trialfes.getVectorDimension(); ++comp)
              {
                refg[comp].resize(d);
                const auto& basis = trialfe.getBasis(i);
                for (size_t j = 0; j < d; ++j)
                  refg[comp](j) = basis.template getDerivative<1>(comp, j)(rc);
              }
            }
          }

          m_matrix.resize(testfe.getCount(), trialfe.getCount());
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto& refGrad = m_refGrad[qp];
          const auto& testBasis = m_test[qp];
          const size_t vdim = refGrad.empty() ? 0 : refGrad.front().size();

          for (size_t i = 0; i < refGrad.size(); ++i)
          {
            ScalarType div = 0;
            for (size_t comp = 0; comp < std::min(vdim, static_cast<size_t>(Jinv.cols()));
                 ++comp)
            {
              ScalarType physComp = 0;
              for (size_t j = 0; j < d; ++j)
                physComp += Jinv(j, comp) * refGrad[i][comp](j);
              div += physComp;
            }

            const size_t nte = testBasis.size();
            for (size_t te = 0; te < nte; ++te)
              m_matrix(te, i) += wdet * testBasis[te] * div;
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;
      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference gradients per quadrature point, dof and component.
      std::vector<std::vector<std::vector<Math::SpatialVector<ScalarType>>>> m_refGrad;

      /// @brief Test basis values per quadrature point and dof.
      std::vector<std::vector<ScalarType>> m_test;
      Math::Matrix<ScalarType> m_matrix;
  };

  /// @brief Integrand type of the P1 divergence trial term.
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  using P1DivTrialIntegrand = Dot<
    ShapeFunctionBase<
      Div<ShapeFunction<LHSDerived, P1<Math::SpatialVector<Real>, LHSMesh>, TrialSpace>>,
      P1<Math::SpatialVector<Real>, LHSMesh>, TrialSpace>,
    ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Real, RHSMesh>, TestSpace>,
      P1<Real, RHSMesh>, TestSpace>>;

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  QuadratureRule(
    const P1DivTrialIntegrand<LHSDerived, RHSDerived, LHSMesh, RHSMesh>& integrand)
    -> QuadratureRule<P1DivTrialIntegrand<LHSDerived, RHSDerived, LHSMesh, RHSMesh>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Specialization for @f$\int p \, (\nabla \cdot v)\, dx@f$ in the case of P1 shape functions.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int p \, (\nabla \cdot v)\, dx \: ,
   * @f]
   * where @f$ p \in \mathbb{P}_1 @f$ (scalar-valued) and @f$ v \in \mathbb{P}_1 @f$ (vector-valued).
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int p \, (\nabla \cdot v)\, dx : \texttt{QuadratureRule}}
   * {\vdash p, v : \mathbb{P}_1}
   * @f]
   */
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  class QuadratureRule<
    Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Real, LHSMesh>, TrialSpace>,
          P1<Real, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<
        Div<ShapeFunction<RHSDerived, P1<Math::SpatialVector<Real>, RHSMesh>, TestSpace>>,
        P1<Math::SpatialVector<Real>, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<
        typename FormLanguage::Traits<P1<Real, LHSMesh>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<P1<Real, LHSMesh>>::ScalarType;

      /// @brief Trial finite element space type.
      using TrialFESType = P1<Real, LHSMesh>;

      /// @brief Test finite element space type.
      using TestFESType = P1<Math::SpatialVector<Real>, RHSMesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<ShapeFunction<LHSDerived, TrialFESType, TrialSpace>,
          TrialFESType, TrialSpace>;

      /// @brief Right-hand side operand type.
      using RHSType =
        ShapeFunctionBase<Div<ShapeFunction<RHSDerived, TestFESType, TestSpace>>,
          TestFESType, TestSpace>;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_refGrad(std::move(other.m_refGrad)),
          m_trialBasis(std::move(other.m_trialBasis)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Cached per quadrature point, not at the first one: the basis
          // values vary within every element, and the reference gradients
          // vary within every element that is not a simplex. Freezing either
          // at one point is exact only when the rule has a single point.
          const size_t nqp = m_qf->getSize();

          m_trialBasis.assign(nqp, {});
          m_refGrad.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_trialBasis[qp].resize(trialfe.getCount());
            for (size_t i = 0; i < trialfe.getCount(); ++i)
              m_trialBasis[qp][i] = trialfe.getBasis(i)(rc);

            m_refGrad[qp].resize(testfe.getCount());
            for (size_t i = 0; i < testfe.getCount(); ++i)
            {
              auto& refg = m_refGrad[qp][i];
              refg.resize(testfes.getVectorDimension());
              for (size_t comp = 0; comp < testfes.getVectorDimension(); ++comp)
              {
                refg[comp].resize(d);
                const auto& basis = testfe.getBasis(i);
                for (size_t j = 0; j < d; ++j)
                  refg[comp](j) = basis.template getDerivative<1>(comp, j)(rc);
              }
            }
          }

          m_matrix.resize(testfe.getCount(), trialfe.getCount());
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto& refGrad = m_refGrad[qp];
          const auto& trialBasis = m_trialBasis[qp];
          const size_t vdim = refGrad.empty() ? 0 : refGrad.front().size();

          for (size_t i = 0; i < refGrad.size(); ++i)
          {
            ScalarType div = 0;
            for (size_t comp = 0; comp < std::min(vdim, static_cast<size_t>(Jinv.cols()));
                 ++comp)
            {
              ScalarType physComp = 0;
              for (size_t j = 0; j < d; ++j)
                physComp += Jinv(j, comp) * refGrad[i][comp](j);
              div += physComp;
            }

            const size_t ntr = trialBasis.size();
            for (size_t tr = 0; tr < ntr; ++tr)
              m_matrix(i, tr) += wdet * trialBasis[tr] * div;
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;
      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference gradients per quadrature point, dof and component.
      std::vector<std::vector<std::vector<Math::SpatialVector<ScalarType>>>> m_refGrad;

      /// @brief Trial basis values per quadrature point and dof.
      std::vector<std::vector<ScalarType>> m_trialBasis;
      Math::Matrix<ScalarType> m_matrix;
  };

  /// @brief Integrand type of the P1 divergence test term.
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  using P1DivTestIntegrand =
    Dot<ShapeFunctionBase<ShapeFunction<LHSDerived, P1<Real, LHSMesh>, TrialSpace>,
          P1<Real, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<
        Div<ShapeFunction<RHSDerived, P1<Math::SpatialVector<Real>, RHSMesh>, TestSpace>>,
        P1<Math::SpatialVector<Real>, RHSMesh>, TestSpace>>;

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class LHSMesh, class RHSMesh>
  QuadratureRule(
    const P1DivTestIntegrand<LHSDerived, RHSDerived, LHSMesh, RHSMesh>& integrand)
    -> QuadratureRule<P1DivTestIntegrand<LHSDerived, RHSDerived, LHSMesh, RHSMesh>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the isotropic Frobenius inner product two instances
   * of the P1 Jacobian of ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int \mathbf{J} \: u : \mathbf{J} \: v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in
   * \mathbb{P}_1 @f$, and @f$ A @f$ is coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int \mathbf{J} \: u : \mathbf{J} \: v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   */
  template <class LHSDerived, class RHSDerived, class LHSRange, class RHSRange,
    class LHSMesh, class RHSMesh>
    requires(FormLanguage::IsVectorRange<LHSRange>::Value &&
      FormLanguage::IsVectorRange<RHSRange>::Value)
  class QuadratureRule<
    Dot<ShapeFunctionBase<
          Jacobian<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<
        Jacobian<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<
        Dot<ShapeFunctionBase<
              Jacobian<ShapeFunction<LHSDerived, P1<LHSRange, LHSMesh>, TrialSpace>>,
              P1<LHSRange, LHSMesh>, TrialSpace>,
          ShapeFunctionBase<
            Jacobian<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
            P1<RHSRange, RHSMesh>, TestSpace>>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>>;

      /// @brief Type of the left-hand side operand.
      using LHSOperandType = ShapeFunction<LHSDerived, LHSFESType, TrialSpace>;

      /// @brief Range type of the left-hand side operand.
      using LHSOperandRangeType =
        typename FormLanguage::Traits<LHSOperandType>::RangeType;

      /// @brief Right-hand side operand type.
      using RHSType =
        ShapeFunctionBase<Jacobian<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>>;

      /// @brief Type of the right-hand side operand.
      using RHSOperandType = ShapeFunction<RHSDerived, RHSFESType, TestSpace>;

      /// @brief Range type of the right-hand side operand.
      using RHSOperandRangeType =
        typename FormLanguage::Traits<RHSOperandType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Range type of the integrand.
      using IntegrandRangeType = typename FormLanguage::Traits<IntegrandType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(FormLanguage::IsVectorRange<LHSOperandRangeType>::Value);
      static_assert(FormLanguage::IsVectorRange<RHSOperandRangeType>::Value);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_trialRefJac(std::move(other.m_trialRefJac)),
          m_testRefJac(std::move(other.m_testRefJac)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Cached per quadrature point, not at the first one: reference
          // derivatives are constant only on a simplex, so freezing them at
          // one point is exact only there, or for a single-point rule.
          const size_t nqp = m_qf->getSize();
          m_trialRefJac.assign(nqp, {});
          m_testRefJac.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_trialRefJac[qp].resize(trialfe.getCount());
            for (size_t local = 0; local < trialfe.getCount(); ++local)
            {
              auto& J = m_trialRefJac[qp][local];
              J.resize(trialfes.getVectorDimension(), d);
              const auto& basis = trialfe.getBasis(local);
              for (size_t i = 0; i < trialfes.getVectorDimension(); ++i)
              {
                for (size_t j = 0; j < d; ++j)
                  J(i, j) = basis.template getDerivative<1>(i, j)(rc);
              }
            }

            if (trialfes == testfes)
            {
              m_testRefJac[qp] = m_trialRefJac[qp];
            }
            else
            {
              m_testRefJac[qp].resize(testfe.getCount());
              for (size_t local = 0; local < testfe.getCount(); ++local)
              {
                auto& J = m_testRefJac[qp][local];
                J.resize(testfes.getVectorDimension(), d);
                const auto& basis = testfe.getBasis(local);
                for (size_t i = 0; i < testfes.getVectorDimension(); ++i)
                {
                  for (size_t j = 0; j < d; ++j)
                    J(i, j) = basis.template getDerivative<1>(i, j)(rc);
                }
              }
            }
          }

          m_matrix.resize(testfe.getCount(), trialfe.getCount());
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto& trialRefJac = m_trialRefJac[qp];
          const auto& testRefJac = m_testRefJac[qp];

          if (trialfes == testfes)
          {
            const size_t n = trialRefJac.size();
            for (size_t i = 0; i < n; ++i)
            {
              const auto Ji = trialRefJac[i] * Jinv;
              m_matrix(i, i) += wdet * Ji.squaredNorm();

              for (size_t j = 0; j < i; ++j)
                m_matrix(i, j) += wdet * Math::dot(trialRefJac[j] * Jinv, Ji);
            }
          }
          else
          {
            const size_t ntr = trialRefJac.size();
            const size_t nte = testRefJac.size();

            for (size_t te = 0; te < nte; ++te)
            {
              const auto Jte = testRefJac[te] * Jinv;
              for (size_t tr = 0; tr < ntr; ++tr)
                m_matrix(te, tr) += wdet * Math::dot(trialRefJac[tr] * Jinv, Jte);
            }
          }
        }

        if (trialfes == testfes)
        {
          m_matrix.template triangularView<Eigen::Upper>() =
            m_matrix.template triangularView<Eigen::Lower>().transpose();
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference Jacobians per quadrature point and dof.
      std::vector<std::vector<Math::SpatialMatrix<ScalarType>>> m_trialRefJac,
        m_testRefJac;

      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @ingroup RodinCTAD
   * @param integrand Expression to integrate.
   */
  template <class LHSDerived, class RHSDerived, class Range, class Mesh>
  QuadratureRule(const Dot<
    ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>,
    ShapeFunctionBase<Jacobian<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>&
      integrand)
    -> QuadratureRule<Dot<
      ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, P1<Range, Mesh>, TrialSpace>>>,
      ShapeFunctionBase<
        Jacobian<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of a rank-one form in the P1 Jacobian of ShapeFunction.
   *
   * Assembles
   * @f[
   *   \int_K (A : \mathbf{J}\,u)\,\overline{(B : \mathbf{J}\,v)}\ dx,
   * @f]
   * the outer product of Frobenius contractions of matrix coefficients @f$A@f$
   * and @f$B@f$ against the Jacobians of the trial and test functions.
   * Barrier and hinge metrics take this shape. The constraint gradient of a
   * scalar margin @f$m(F)@f$ is @f$\partial_F m : \nabla v@f$, so its
   * Gauss-Newton Hessian is the square of that contraction.
   *
   * The coefficient is evaluated once per quadrature point rather than once per
   * basis pair, and the reference-space basis Jacobians are tabulated once per
   * geometry and quadrature rule, shared by every physical cell.
   */
  template <class CoeffDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(FormLanguage::IsVectorRange<LHSRange>::Value &&
      FormLanguage::IsVectorRange<RHSRange>::Value)
  class QuadratureRule<
    Dot<ShapeFunctionBase<Dot<FunctionBase<CoeffDerived>,
                            ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                P1<LHSRange, LHSMesh>, TrialSpace>>,
                              P1<LHSRange, LHSMesh>, TrialSpace>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<Dot<FunctionBase<CoeffDerived>,
                          ShapeFunctionBase<Jacobian<ShapeFunction<RHSDerived,
                                              P1<RHSRange, RHSMesh>, TestSpace>>,
                            P1<RHSRange, RHSMesh>, TestSpace>>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<
        typename FormLanguage::Traits<FunctionBase<CoeffDerived>>::ScalarType>
  {
    public:
      /// @brief Left-hand finite element space type.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Right-hand finite element space type.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Scalar coefficient expression type.
      using CoefficientType = FunctionBase<CoeffDerived>;

      /// @brief Scalar type of the coefficient expression.
      using ScalarType = typename FormLanguage::Traits<CoefficientType>::ScalarType;

      /// @brief Left-hand shape-function expression type.
      using LHSType = ShapeFunctionBase<
        Dot<CoefficientType,
          ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>,
            LHSFESType, TrialSpace>>,
        LHSFESType, TrialSpace>;

      /// @brief Right-hand shape-function expression type.
      using RHSType = ShapeFunctionBase<
        Dot<CoefficientType,
          ShapeFunctionBase<Jacobian<ShapeFunction<RHSDerived, RHSFESType, TestSpace>>,
            RHSFESType, TestSpace>>,
        RHSFESType, TestSpace>;

      /// @brief Rank-one Jacobian integrand type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Base local bilinear-form integrator type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      /// @brief Marks this specialization for compile-time selection tests.
      static constexpr bool IsRankOneJacobianForm = true;

      /**
       * @brief Constructs an integrator for @p integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0)
      {}

      /**
       * @brief Copy-constructs the integrator from @p other.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0)
      {}

      /**
       * @brief Move-constructs the integrator from @p other.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(other.m_qf),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(other.m_polytope),
          m_set(other.m_set),
          m_order(other.m_order),
          m_geometry(other.m_geometry),
          m_trialRefJac(std::move(other.m_trialRefJac)),
          m_testRefJac(std::move(other.m_testRefJac)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Returns the stored integrand.
       * @returns The stored integrand.
       */
      const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialCoefficient = lhs.getDerived().getLHS();
        const auto& testCoefficient = rhs.getDerived().getLHS();
        const bool sharedCoefficient =
          trialCoefficient.getUUID() == testCoefficient.getUUID();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();
        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(integrand.getOrder(polytope).value_or(
            (k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2)));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;
        if (recompute)
        {
          m_set = false;
          m_order = order;
          m_geometry = geometry;
          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Affine simplex reference derivatives are constant. Tensor-product
          // and other nonsimplex bases require their actual sample coordinates.
          using GeometryType = Geometry::Polytope::Type;
          const bool simplex = geometry == GeometryType::Point ||
            geometry == GeometryType::Segment || geometry == GeometryType::Triangle ||
            geometry == GeometryType::Tetrahedron;
          const size_t sampleCount = simplex ? 1 : m_qf->getSize();
          m_trialRefJac.assign(sampleCount, {});
          m_testRefJac.assign(sampleCount, {});
          for (size_t sample = 0; sample < sampleCount; ++sample)
          {
            const auto& rc = m_qf->getPoint(sample);
            auto& trialJacobians = m_trialRefJac[sample];
            trialJacobians.resize(trialfe.getCount());
            for (size_t local = 0; local < trialfe.getCount(); ++local)
            {
              auto& jacobian = trialJacobians[local];
              jacobian.resize(trialfes.getVectorDimension(), d);
              const auto& basis = trialfe.getBasis(local);
              for (size_t component = 0; component < trialfes.getVectorDimension();
                   ++component)
              {
                for (size_t axis = 0; axis < d; ++axis)
                {
                  jacobian(component, axis) =
                    basis.template getDerivative<1>(component, axis)(rc);
                }
              }
            }
            if (trialfes == testfes)
              m_testRefJac[sample] = trialJacobians;
            else
            {
              auto& testJacobians = m_testRefJac[sample];
              testJacobians.resize(testfe.getCount());
              for (size_t local = 0; local < testfe.getCount(); ++local)
              {
                auto& jacobian = testJacobians[local];
                jacobian.resize(testfes.getVectorDimension(), d);
                const auto& basis = testfe.getBasis(local);
                for (size_t component = 0; component < testfes.getVectorDimension();
                     ++component)
                {
                  for (size_t axis = 0; axis < d; ++axis)
                  {
                    jacobian(component, axis) =
                      basis.template getDerivative<1>(component, axis)(rc);
                  }
                }
              }
            }
          }
          m_set = true;
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);
        const auto& q = *m_quadrature;

        const size_t ntr = trialfe.getCount();
        const size_t nte = testfe.getCount();
        m_matrix.resize(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        m_matrix.setZero();

        m_trialAction.resize(ntr);
        m_testAction.resize(nte);

        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const size_t sample = m_trialRefJac.size() == 1 ? 0 : qp;
          const auto& trialJacobians = m_trialRefJac[sample];
          const auto& testJacobians = m_testRefJac[sample];
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());
          const auto& Jinv = p.getJacobianInverse();
          const size_t spaceDimension = Jinv.cols();

          // Hoisted: one coefficient evaluation for each side of the basis-pair loop.
          const auto A = trialCoefficient.getValue(ip);

          for (size_t tr = 0; tr < ntr; ++tr)
          {
            ScalarType action = 0;
            const auto& Jref = trialJacobians[tr];
            for (size_t i = 0; i < trialfes.getVectorDimension(); ++i)
            {
              for (size_t j = 0; j < spaceDimension; ++j)
              {
                ScalarType physicalDerivative = 0;
                for (size_t r = 0; r < d; ++r)
                  physicalDerivative += Jref(i, r) * Jinv(r, j);
                action += A(i, j) * physicalDerivative;
              }
            }
            m_trialAction[tr] = action;
          }
          if (trialfes == testfes && sharedCoefficient)
          {
            m_testAction = m_trialAction;
          }
          else
          {
            const auto B = testCoefficient.getValue(ip);
            for (size_t te = 0; te < nte; ++te)
            {
              ScalarType action = 0;
              const auto& Jref = testJacobians[te];
              for (size_t i = 0; i < testfes.getVectorDimension(); ++i)
              {
                for (size_t j = 0; j < spaceDimension; ++j)
                {
                  ScalarType physicalDerivative = 0;
                  for (size_t r = 0; r < d; ++r)
                    physicalDerivative += Jref(i, r) * Jinv(r, j);
                  action += B(i, j) * physicalDerivative;
                }
              }
              m_testAction[te] = action;
            }
          }

          if (trialfes == testfes && sharedCoefficient)
          {
            for (size_t te = 0; te < nte; ++te)
            {
              const ScalarType at = wdet * Math::conj(m_trialAction[te]);
              for (size_t tr = 0; tr <= te; ++tr)
                m_matrix(te, tr) += at * m_trialAction[tr];
            }
          }
          else
          {
            for (size_t te = 0; te < nte; ++te)
            {
              const ScalarType at = wdet * Math::conj(m_testAction[te]);
              for (size_t tr = 0; tr < ntr; ++tr)
                m_matrix(te, tr) += at * m_trialAction[tr];
            }
          }
        }

        if (trialfes == testfes && sharedCoefficient)
        {
          m_matrix.template triangularView<Eigen::Upper>() =
            m_matrix.adjoint().template triangularView<Eigen::Upper>();
        }

        return *this;
      }

      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;
      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;
      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Optional<Geometry::Polytope::Type> m_geometry;
      std::vector<std::vector<Math::SpatialMatrix<ScalarType>>> m_trialRefJac;
      std::vector<std::vector<Math::SpatialMatrix<ScalarType>>> m_testRefJac;
      std::vector<ScalarType> m_trialAction;
      std::vector<ScalarType> m_testAction;
      Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_matrix;
  };

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Integration of the anisotropic Frobenius inner product two
   * instances of the P1 Jacobian of ShapeFunction.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int (A \: \mathbf{J} \: u) : \mathbf{J} \: v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in
   * \mathbb{P}_1 @f$, and @f$ A @f$ is a coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int (A \: \mathbf{J} \: u) : \mathbf{J} \: v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * Uses a single centroid quadrature point and supports different P1 trial
   * and test spaces.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(!FormLanguage::IsTensorRange<typename FormLanguage::Traits<
               FunctionBase<CoefficientDerived>>::RangeType>::Value &&
      !FormLanguage::IsMatrixRange<LHSRange>::Value &&
      !FormLanguage::IsMatrixRange<RHSRange>::Value)
  class QuadratureRule<
    Dot<ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
                            ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                P1<LHSRange, LHSMesh>, TrialSpace>>,
                              P1<LHSRange, LHSMesh>, TrialSpace>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<
        Jacobian<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<
        Dot<ShapeFunctionBase<Mult<FunctionBase<CoefficientDerived>,
                                ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                    P1<LHSRange, LHSMesh>, TrialSpace>>,
                                  P1<LHSRange, LHSMesh>, TrialSpace>>,
              P1<LHSRange, LHSMesh>, TrialSpace>,
          ShapeFunctionBase<
            Jacobian<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>,
            P1<RHSRange, RHSMesh>, TestSpace>>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Finite element space type of the left-hand side operand.
      using LHSFESType = P1<LHSRange, LHSMesh>;

      /// @brief Finite element space type of the right-hand side operand.
      using RHSFESType = P1<RHSRange, RHSMesh>;

      /// @brief Coefficient type appearing in the integrand.
      using CoefficientType = FunctionBase<CoefficientDerived>;

      /// @brief Range type of the coefficient.
      using CoefficientRangeType =
        typename FormLanguage::Traits<CoefficientType>::RangeType;

      /// @brief Type of the multiplicand in the integrand.
      using MultiplicandType =
        ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, LHSFESType, TrialSpace>>>;

      /// @brief Left-hand side operand type.
      using LHSType = ShapeFunctionBase<Mult<CoefficientType, MultiplicandType>>;

      /// @brief Type of the left-hand side operand.
      using LHSOperandType = ShapeFunction<LHSDerived, LHSFESType, TrialSpace>;

      /// @brief Range type of the left-hand side operand.
      using LHSOperandRangeType =
        typename FormLanguage::Traits<LHSOperandType>::RangeType;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<
        Jacobian<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>>>;

      /// @brief Type of the right-hand side operand.
      using RHSOperandType = ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>;

      /// @brief Range type of the right-hand side operand.
      using RHSOperandRangeType =
        typename FormLanguage::Traits<RHSOperandType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Range type of the integrand.
      using IntegrandRangeType = typename FormLanguage::Traits<IntegrandType>::RangeType;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      static_assert(FormLanguage::IsVectorRange<LHSOperandRangeType>::Value);
      static_assert(FormLanguage::IsVectorRange<RHSOperandRangeType>::Value);

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_trialRefJac(std::move(other.m_trialRefJac)),
          m_testRefJac(std::move(other.m_testRefJac)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& coeff = lhs.getDerived().getLHS();
        const auto& trialfes = lhs.getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = testfes.getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        if (recompute)
        {
          m_set = true;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);

          // Cached per quadrature point, not at the first one: reference
          // derivatives are constant only on a simplex, so freezing them at
          // one point is exact only there, or for a single-point rule.
          const size_t nqp = m_qf->getSize();
          m_trialRefJac.assign(nqp, {});
          m_testRefJac.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_trialRefJac[qp].resize(trialfe.getCount());
            for (size_t local = 0; local < trialfe.getCount(); ++local)
            {
              auto& J = m_trialRefJac[qp][local];
              J.resize(trialfes.getVectorDimension(), d);
              const auto& basis = trialfe.getBasis(local);
              for (size_t i = 0; i < trialfes.getVectorDimension(); ++i)
              {
                for (size_t j = 0; j < d; ++j)
                  J(i, j) = basis.template getDerivative<1>(i, j)(rc);
              }
            }

            if (trialfes == testfes)
            {
              m_testRefJac[qp] = m_trialRefJac[qp];
            }
            else
            {
              m_testRefJac[qp].resize(testfe.getCount());
              for (size_t local = 0; local < testfe.getCount(); ++local)
              {
                auto& J = m_testRefJac[qp][local];
                J.resize(testfes.getVectorDimension(), d);
                const auto& basis = testfe.getBasis(local);
                for (size_t i = 0; i < testfes.getVectorDimension(); ++i)
                {
                  for (size_t j = 0; j < d; ++j)
                    J(i, j) = basis.template getDerivative<1>(i, j)(rc);
                }
              }
            }
          }

          m_matrix.resize(testfe.getCount(), trialfe.getCount());
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        m_matrix.setZero();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto& trialRefJac = m_trialRefJac[qp];
          const auto& testRefJac = m_testRefJac[qp];

          if constexpr (std::is_same_v<CoefficientRangeType, ScalarType> ||
            std::is_same_v<CoefficientRangeType, Real>)
          {
            const ScalarType csv = coeff.getValue(ip);

            if (trialfes == testfes)
            {
              const size_t n = trialRefJac.size();
              for (size_t i = 0; i < n; ++i)
              {
                const auto Ji = trialRefJac[i] * Jinv;
                m_matrix(i, i) += wdet * csv * Ji.squaredNorm();

                for (size_t j = 0; j < i; ++j)
                  m_matrix(i, j) += wdet * csv * Math::dot(trialRefJac[j] * Jinv, Ji);
              }
            }
            else
            {
              const size_t ntr = trialRefJac.size();
              const size_t nte = testRefJac.size();

              for (size_t te = 0; te < nte; ++te)
              {
                const auto Jte = testRefJac[te] * Jinv;
                for (size_t tr = 0; tr < ntr; ++tr)
                  m_matrix(te, tr) += wdet * csv * Math::dot(trialRefJac[tr] * Jinv, Jte);
              }
            }
          }
          else if constexpr (FormLanguage::IsMatrixRange<CoefficientRangeType>::Value)
          {
            Math::SpatialMatrix<ScalarType> cmv;
            cmv = coeff.getValue(ip);

            if (trialfes == testfes)
            {
              const size_t n = trialRefJac.size();
              for (size_t i = 0; i < n; ++i)
              {
                const auto Ji = trialRefJac[i] * Jinv;
                m_matrix(i, i) += wdet * Math::dot(cmv * Ji, Ji);

                for (size_t j = 0; j < i; ++j)
                  m_matrix(i, j) += wdet * Math::dot(cmv * (trialRefJac[j] * Jinv), Ji);
              }

              for (size_t i = 0; i < n; ++i)
              {
                for (size_t j = i + 1; j < n; ++j)
                {
                  m_matrix(i, j) += wdet *
                    Math::dot(cmv * (trialRefJac[j] * Jinv), trialRefJac[i] * Jinv);
                }
              }
            }
            else
            {
              const size_t ntr = trialRefJac.size();
              const size_t nte = testRefJac.size();

              for (size_t te = 0; te < nte; ++te)
              {
                const auto Jte = testRefJac[te] * Jinv;
                for (size_t tr = 0; tr < ntr; ++tr)
                {
                  m_matrix(te, tr) +=
                    wdet * Math::dot(cmv * (trialRefJac[tr] * Jinv), Jte);
                }
              }
            }
          }
          else
          {
            assert(false);
          }
        }

        if constexpr (std::is_same_v<CoefficientRangeType, ScalarType> ||
          std::is_same_v<CoefficientRangeType, Real>)
        {
          if (trialfes == testfes)
          {
            m_matrix.template triangularView<Eigen::Upper>() =
              m_matrix.template triangularView<Eigen::Lower>().transpose();
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference Jacobians per quadrature point and dof.
      std::vector<std::vector<Math::SpatialMatrix<ScalarType>>> m_trialRefJac,
        m_testRefJac;

      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Deduction guide for @c QuadratureRule.
   * @ingroup RodinCTAD
   * @param integrand Expression to integrate.
   */
  template <class LHSFunctionDerived, class LHSDerived, class RHSDerived, class Mesh>
  QuadratureRule(const Dot<ShapeFunctionBase<Mult<FunctionBase<LHSFunctionDerived>,
                             ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                               P1<Math::SpatialVector<Real>, Mesh>, TrialSpace>>>>>,
    ShapeFunctionBase<Jacobian<ShapeFunction<RHSDerived,
      P1<Math::SpatialVector<Real>, Mesh>, TestSpace>>>>& integrand)
    -> QuadratureRule<Dot<ShapeFunctionBase<Mult<FunctionBase<LHSFunctionDerived>,
                            ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                              P1<Math::SpatialVector<Real>, Mesh>, TrialSpace>>>>>,
      ShapeFunctionBase<Jacobian<
        ShapeFunction<RHSDerived, P1<Math::SpatialVector<Real>, Mesh>, TestSpace>>>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Specialization for @f$ \int (\nabla u \cdot f) \cdot v @f$ in the case of P1 shape functions
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int (\mathbf{J} \: u \cdot f) \cdot v \ dx \: ,
   * @f]
   * where @f$ u \in \mathbb{P}_1 @f$ and @f$ v \in \mathbb{P}_1 @f$, and
   * @f$ f @f$ is a coefficient function.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int (\mathbf{J} \: u \cdot f) \cdot v \ dx :
   * \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * Evaluates at every sample of the selected quadrature formula. Supports
   * distinct P1 trial and test spaces and implements the linearized convection
   * term for Navier-Stokes.
   *
   * # Architecture
   *
   * Reference derivatives of the trial scalar basis and values of the test
   * scalar basis are prepared directly in their respective scalar fields.
   * Their counts do not require division by a vector component count or access
   * to a component-zero vector basis. The cache is marked ready only after the
   * complete sample collection is filled. Empty ranges retain mapped quadrature
   * and a @f$0\times0@f$ local matrix, but perform no scalar preparation or
   * coefficient evaluation. Mapping and contraction are recomputed on each bind.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class LHSRange,
    class RHSRange, class LHSMesh, class RHSMesh>
    requires(!FormLanguage::IsTensorRange<typename FormLanguage::Traits<
               FunctionBase<CoefficientDerived>>::RangeType>::Value &&
      !FormLanguage::IsMatrixRange<LHSRange>::Value &&
      !FormLanguage::IsMatrixRange<RHSRange>::Value)
  class QuadratureRule<
    Dot<ShapeFunctionBase<Mult<ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                   P1<LHSRange, LHSMesh>, TrialSpace>>,
                                 P1<LHSRange, LHSMesh>, TrialSpace>,
                            FunctionBase<CoefficientDerived>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>,
        P1<RHSRange, RHSMesh>, TestSpace>>>
    : public LocalBilinearFormIntegratorBase<typename FormLanguage::Traits<Dot<
        ShapeFunctionBase<Mult<ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                   P1<LHSRange, LHSMesh>, TrialSpace>>,
                                 P1<LHSRange, LHSMesh>, TrialSpace>,
                            FunctionBase<CoefficientDerived>>,
          P1<LHSRange, LHSMesh>, TrialSpace>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<RHSRange, RHSMesh>, TestSpace>,
          P1<RHSRange, RHSMesh>, TestSpace>>>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Trial finite element space type.
      using TrialFESType = P1<LHSRange, LHSMesh>;

      /// @brief Test finite element space type.
      using TestFESType = P1<RHSRange, RHSMesh>;

      /// @brief Trial shape function type.
      using TrialSFType =
        ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived, TrialFESType, TrialSpace>>,
          TrialFESType, TrialSpace>;

      /// @brief Coefficient type appearing in the integrand.
      using CoefficientType = FunctionBase<CoefficientDerived>;

      /// @brief Left-hand side operand type.
      using LHSType =
        ShapeFunctionBase<Mult<TrialSFType, CoefficientType>, TrialFESType, TrialSpace>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<ShapeFunction<RHSDerived, TestFESType, TestSpace>,
        TestFESType, TestSpace>;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<IntegrandType>::ScalarType;

      /// @brief Parent class type.
      using Parent = LocalBilinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qf(nullptr),
          m_quadrature(nullptr),
          m_polytope(nullptr),
          m_set(false),
          m_order(0),
          m_geometry(Geometry::Polytope::Type::Point)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_qf(std::exchange(other.m_qf, nullptr)),
          m_quadrature(std::move(other.m_quadrature)),
          m_polytope(std::exchange(other.m_polytope, nullptr)),
          m_set(std::exchange(other.m_set, false)),
          m_order(std::exchange(other.m_order, 0)),
          m_geometry(std::exchange(other.m_geometry, Geometry::Polytope::Type::Point)),
          m_refGrad(std::move(other.m_refGrad)),
          m_basis(std::move(other.m_basis)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Returns the polytope the integrator is bound to.
       * @returns The polytope the integrator is bound to.
       */
      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& trialfes = lhs.getFiniteElementSpace();

        const auto& trialfe = trialfes.getFiniteElement(d, idx);
        const auto& testfe = rhs.getFiniteElementSpace().getFiniteElement(d, idx);

        const size_t k_tr = trialfe.getDegree().value_or(2 * trialfe.getOrder());
        const size_t k_te = testfe.getDegree().value_or(2 * testfe.getOrder());
        const size_t order =
          this->getOrder(polytope).value_or(getIntegrand().getOrder(polytope).value_or(
            ((k_tr == 0 || k_te == 0) ? 0 : (k_tr + k_te - 2))));

        const auto geometry = polytope.getGeometry();
        const bool recompute = !m_set || m_order != order || m_geometry != geometry;

        // The coefficient is the RHS of the Mult node
        const auto& coeff = lhs.getDerived().getRHS();

        if (recompute)
        {
          m_set = false;
          m_order = order;
          m_geometry = geometry;

          m_qf = &QF::QuadratureFormula::get(order, geometry);
        }

        assert(m_qf);
        if (m_quadrature)
          m_quadrature->assign(polytope, *m_qf);
        else
          m_quadrature = std::make_unique<Geometry::PolytopeQuadrature>(polytope, *m_qf);

        const size_t vdim = trialfes.getVectorDimension();
        assert(vdim == rhs.getFiniteElementSpace().getVectorDimension());
        const size_t ntr = lhs.getDOFs(polytope);
        const size_t nte = rhs.getDOFs(polytope);
        m_matrix.resize(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        m_matrix.setZero();
        if (vdim == 0)
          return *this;

        if (recompute)
        {
          using TrialScalar = typename FormLanguage::Traits<TrialFESType>::ScalarType;
          using TestScalar = typename FormLanguage::Traits<TestFESType>::ScalarType;
          const P1Element<TrialScalar> trialScalar(trialfe.getGeometry());
          const P1Element<TestScalar> testScalar(testfe.getGeometry());
          const size_t scalarCount = trialScalar.getCount();
          assert(scalarCount == testScalar.getCount());
          const size_t nqp = m_qf->getSize();
          m_refGrad.assign(nqp, {});
          m_basis.assign(nqp, {});
          for (size_t qp = 0; qp < nqp; ++qp)
          {
            const auto& rc = m_qf->getPoint(qp);

            m_refGrad[qp].resize(scalarCount);
            m_basis[qp].resize(scalarCount);
            for (size_t a = 0; a < scalarCount; ++a)
            {
              m_refGrad[qp][a].resize(d);
              const auto& basisFn = trialScalar.getBasis(a);
              for (size_t j = 0; j < d; ++j)
                m_refGrad[qp][a](j) = basisFn.template getDerivative<1>(j)(rc);
              m_basis[qp][a] = testScalar.getBasis(a)(rc);
            }
          }
          m_set = true;
        }

        const size_t n = m_refGrad.empty() ? 0 : m_refGrad.front().size();

        assert(m_quadrature);
        const auto& q = *m_quadrature;
        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const IntegrationPoint ip(q, qp);
          const ScalarType wdet =
            static_cast<ScalarType>(m_qf->getWeight(qp) * p.getDistortion());

          const auto& Jinv = p.getJacobianInverse();
          const auto fval = coeff.getValue(ip);
          const auto& refGrad = m_refGrad[qp];
          const auto& basis = m_basis[qp];

          for (size_t a = 0; a < n; ++a)
          {
            const auto physGrad = Jinv.transpose() * refGrad[a];
            // Scalar nodal bases and geometric pullbacks are real-valued.
            // Conjugate the gradient slot, not the direction coefficient.
            const ScalarType gradDotF = Math::dot(fval, physGrad);

            for (size_t b = 0; b < n; ++b)
            {
              const ScalarType val = wdet * gradDotF * basis[b];

              for (size_t c = 0; c < vdim; ++c)
              {
                const size_t row = b * vdim + c;
                const size_t col = a * vdim + c;
                m_matrix(
                  static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(col)) += val;
              }
            }
          }
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      /**
       * @brief Returns the integration region.
       * @returns The integration region.
       */
      virtual Geometry::Region getRegion() const override = 0;
      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      const QF::QuadratureFormula* m_qf;
      std::unique_ptr<Geometry::PolytopeQuadrature> m_quadrature;

      const Geometry::Polytope* m_polytope;
      bool m_set;
      size_t m_order;
      Geometry::Polytope::Type m_geometry;

      /// @brief Reference gradients per quadrature point and dof.
      std::vector<std::vector<Math::SpatialVector<ScalarType>>> m_refGrad;

      /// @brief Test basis values per quadrature point and dof.
      std::vector<std::vector<ScalarType>> m_basis;

      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @ingroup RodinCTAD
   * @brief Deduction guide for @c QuadratureRule.
   * @param integrand Expression to integrate.
   */
  template <class CoefficientDerived, class LHSDerived, class RHSDerived, class Range,
    class Mesh>
  QuadratureRule(
    const Dot<ShapeFunctionBase<Mult<ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                         P1<Range, Mesh>, TrialSpace>>,
                                       P1<Range, Mesh>, TrialSpace>,
                                  FunctionBase<CoefficientDerived>>,
                P1<Range, Mesh>, TrialSpace>,
      ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>,
        P1<Range, Mesh>, TestSpace>>& integrand)
    -> QuadratureRule<
      Dot<ShapeFunctionBase<Mult<ShapeFunctionBase<Jacobian<ShapeFunction<LHSDerived,
                                                     P1<Range, Mesh>, TrialSpace>>,
                                   P1<Range, Mesh>, TrialSpace>,
                              FunctionBase<CoefficientDerived>>,
            P1<Range, Mesh>, TrialSpace>,
        ShapeFunctionBase<ShapeFunction<RHSDerived, P1<Range, Mesh>, TestSpace>,
          P1<Range, Mesh>, TestSpace>>>;

  /**
   * @ingroup QuadratureRuleSpecializations
   * @brief Specialization for @f$\int \mathcal{K}(u) \cdot v@f$ in the case of P1 trial/test shape functions.
   *
   * This class provides class template argument deduction for the following expression.
   * @f[
   * \int \mathcal{K}(u) \cdot v \: ,
   * @f]
   * where @f$ u, v \in \mathbb{P}_1 @f$ and @f$\mathcal{K}@f$ is a potential kernel operator.
   *
   * # Judgement
   *
   * The following judgement specifies that the expression is a well formed type
   * of QuadratureRule.
   * @f[
   * \dfrac
   * {\vdash \int \mathcal{K}(u) \cdot v : \texttt{QuadratureRule}}
   * {\vdash u, v : \mathbb{P}_1}
   * @f]
   *
   * When the trial and test polytopes coincide, triangles use the optimized
   * six-point construction; all other geometries fall back to a single centroid
   * pairing consistent with the generic QuadratureRule.
   */
  template <class Kernel, class Range, class Mesh, class LHSDerived, class RHSDerived>
  class QuadratureRule<
    Dot<Potential<Kernel, ShapeFunctionBase<LHSDerived, P1<Range, Mesh>, TrialSpace>>,
      ShapeFunctionBase<RHSDerived, P1<Range, Mesh>, TestSpace>>>
    : public GlobalBilinearFormIntegratorBase<
        typename FormLanguage::Traits<Range>::ScalarType>
  {
    public:
      /// @brief Reports this handler as an optimized specialization.
      static constexpr bool Specialized = true;

      /// @brief Scalar value type.
      using ScalarType = typename FormLanguage::Traits<Range>::ScalarType;

      /// @brief Cell kernel type.
      using KernelType = Kernel;

      /// @brief Kernel action on a matrix range, or the existing vector action.
      using KernelValue = std::conditional_t<FormLanguage::IsMatrixRange<Range>::Value &&
          std::is_invocable_v<const KernelType&, Math::SpatialTensor<ScalarType, 4>&,
            const Geometry::Point&, const Geometry::Point&>,
        Math::SpatialTensor<ScalarType, 4>, Math::SpatialMatrix<ScalarType>>;

      /// @brief Trial finite element space type.
      using TrialFESType = P1<Range, Mesh>;

      /// @brief Test finite element space type.
      using TestFESType = P1<Range, Mesh>;

      /// @brief Left-hand side operand type.
      using LHSType =
        Potential<KernelType, ShapeFunctionBase<LHSDerived, TrialFESType, TrialSpace>>;

      /// @brief Right-hand side operand type.
      using RHSType = ShapeFunctionBase<RHSDerived, TestFESType, TestSpace>;

      /// @brief Range type of the left-hand side operand.
      using LHSRangeType = typename FormLanguage::Traits<LHSType>::RangeType;

      /// @brief Range type of the right-hand side operand.
      using RHSRangeType = typename FormLanguage::Traits<RHSType>::RangeType;

      /// @brief Integrand expression type.
      using IntegrandType = Dot<LHSType, RHSType>;

      /// @brief Parent class type.
      using Parent = GlobalBilinearFormIntegratorBase<ScalarType>;

      static_assert(std::is_same_v<LHSRangeType, RHSRangeType>);

      /**
       * @brief Constructs the expression from its left and right operands.
       * @param lhs Left operand.
       * @param rhs Right operand.
       */
      constexpr QuadratureRule(const LHSType& lhs, const RHSType& rhs)
        : QuadratureRule(Dot(lhs, rhs))
      {}

      /**
       * @brief Constructs the integrator for the given integrand.
       * @param integrand Expression to integrate.
       */
      constexpr QuadratureRule(const IntegrandType& integrand)
        : Parent(integrand.getLHS().getOperand().getLeaf(), integrand.getRHS().getLeaf()),
          m_integrand(integrand.copy()),
          m_qfs(Geometry::Polytope::Type::Segment)
      {}

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      constexpr QuadratureRule(const QuadratureRule& other)
        : Parent(other),
          m_integrand(other.m_integrand->copy()),
          m_qfs(other.m_qfs)
      {}

      /**
       * @brief Move constructor.
       * @param other Object to move from.
       */
      constexpr QuadratureRule(QuadratureRule&& other)
        : Parent(std::move(other)),
          m_integrand(std::move(other.m_integrand)),
          m_trp(std::move(other.m_trp)),
          m_tep(std::move(other.m_tep)),
          m_qfs(std::move(other.m_qfs)),
          m_qftr(std::move(other.m_qftr)),
          m_qfte(std::move(other.m_qfte)),
          m_weight(std::move(other.m_weight)),
          m_distortion(std::move(other.m_distortion)),
          m_sk(std::move(other.m_sk)),
          m_mk(std::move(other.m_mk)),
          m_trv(std::move(other.m_trv)),
          m_tev(std::move(other.m_tev)),
          m_k0(std::move(other.m_k0)),
          m_k1(std::move(other.m_k1)),
          m_k2(std::move(other.m_k2)),
          m_k3(std::move(other.m_k3)),
          m_k4(std::move(other.m_k4)),
          m_k5(std::move(other.m_k5)),
          m_matrix(std::move(other.m_matrix))
      {}

      /**
       * @brief Gets the integrand.
       * @returns The integrand.
       */
      constexpr const IntegrandType& getIntegrand() const
      {
        assert(m_integrand);
        return *m_integrand;
      }

      /**
       * @brief Binds the integrator to a polytope and tabulates the quadrature on it.
       * @param trp Mesh entity used by this operation.
       * @param tep Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      QuadratureRule& setPolytope(
        const Geometry::Polytope& trp, const Geometry::Polytope& tep) override
      {
        m_trp = trp;
        m_tep = tep;

        const auto& integrand = getIntegrand();
        const auto& lhs = integrand.getLHS();
        const auto& rhs = integrand.getRHS();
        const auto& kernel = lhs.getKernel();
        const auto& trialfes = lhs.getOperand().getFiniteElementSpace();
        const auto& testfes = rhs.getFiniteElementSpace();

        const auto& trg = trp.getGeometry();
        const auto& teg = tep.getGeometry();

        const auto& trialfe =
          trialfes.getFiniteElement(trp.getDimension(), trp.getIndex());
        const auto& testfe = testfes.getFiniteElement(tep.getDimension(), tep.getIndex());

        // The regularised integrand is smooth but not polynomial for the
        // singular kernels this exists for, so the order is an accuracy
        // choice rather than a degree that can be inferred. Seven is exact
        // for the Jacobian and the first-order bases over it, and is the
        // default when the caller states nothing.
        {
          const size_t order = this->getOrder(trp).value_or(7);
          const size_t n = std::max<size_t>(1, (order + 2) / 2);
          if (m_collapsed.size() != n)
          {
            std::vector<Real> nodes, weights;
            QF::GaussLegendre::gl1dUnit(n, nodes, weights);
            m_collapsed.clear();
            m_collapsed.reserve(n);
            for (size_t i = 0; i < n; ++i)
              m_collapsed.emplace_back(nodes[i], weights[i]);
          }
        }

        if constexpr (std::is_same_v<Range, ScalarType> ||
          (FormLanguage::IsMatrixRange<Range>::Value &&
            std::is_invocable_v<const KernelType&, const Geometry::Point&,
              const Geometry::Point&>))
        {
          if (trp == tep)
          {
            const auto& polytope = trp;
            switch (polytope.getGeometry())
            {
              case Geometry::Polytope::Type::Triangle:
              {
                Math::SpatialPoint rx0(2), rz0(2), rx1(2), rz1(2), rx2(2), rz2(2), rx3(2),
                  rz3(2), rx4(2), rz4(2), rx5(2), rz5(2);

                // Sauter-Schwab for coincident panels: the four-dimensional
                // integral is regularised onto the unit cube in the collapsed
                // variables, and what remains is smooth and integrated by a
                // tensor Gauss rule --- the same rule in each direction, as
                // the construction intends.
                //
                // Evaluating it at one point instead, as this did, does not
                // integrate even the Jacobian: xi^3 eta1^2 eta2 has midpoint
                // value 1/64 against an exact 1/24 over the cube, so a
                // constant kernel came out at three eighths of its value on
                // every coincident pair. The transformation was never the
                // problem.
                m_matrix.setZero(testfe.getCount(), trialfe.getCount());
                for (size_t i3 = 0; i3 < m_collapsed.size(); ++i3)
                {
                  const Real eta3 = m_collapsed[i3].first;
                  const Real w3 = m_collapsed[i3].second;
                  for (size_t i2 = 0; i2 < m_collapsed.size(); ++i2)
                  {
                    const Real eta2 = m_collapsed[i2].first;
                    const Real w2 = m_collapsed[i2].second;
                    for (size_t i1 = 0; i1 < m_collapsed.size(); ++i1)
                    {
                      const Real eta1 = m_collapsed[i1].first;
                      const Real w1 = m_collapsed[i1].second;
                      for (size_t i0 = 0; i0 < m_collapsed.size(); ++i0)
                      {
                        const Real xi = m_collapsed[i0].first;
                        const Real w0 = m_collapsed[i0].second;
                        const Real jacobian = xi * xi * xi * eta1 * eta1 * eta2;
                        const Real factor = w0 * w1 * w2 * w3 * jacobian;

                        // The six sub-domains of the identical-panel case,
                        // in the variables of Sauter and Schwab. Written as
                        // they appear there: the first coordinate carries
                        // 1 - xi and the second carries xi, which a symmetric
                        // one-point rule cannot tell apart and a real rule
                        // can. Getting these the wrong way round leaves the
                        // Jacobian integrating correctly, so the entries sum
                        // to the right total while being distributed wrongly
                        // among the basis functions.
                        const Real a = xi - xi * eta1;
                        const Real b = xi - xi * eta1 * eta2 * eta3;
                        const Real c = xi - xi * eta1 * eta2;
                        const Real d = xi * eta1 * (1 - eta2);
                        const Real e = xi * eta1 * (1 - eta2 * eta3);
                        const Real f = xi * eta1 * (1 - eta2 + eta2 * eta3);
                        const Real g = xi - xi * eta1 + xi * eta1 * eta2;

                        rx0[0] = 1 - xi;
                        rx0[1] = g;
                        rz0[0] = 1 - b;
                        rz0[1] = a;

                        rx1[0] = 1 - b;
                        rx1[1] = a;
                        rz1[0] = 1 - xi;
                        rz1[1] = g;

                        rx2[0] = 1 - xi;
                        rx2[1] = f;
                        rz2[0] = 1 - c;
                        rz2[1] = d;

                        rx3[0] = 1 - c;
                        rx3[1] = d;
                        rz3[0] = 1 - xi;
                        rz3[1] = f;

                        rx4[0] = 1 - b;
                        rx4[1] = e;
                        rz4[0] = 1 - xi;
                        rz4[1] = d;

                        rx5[0] = 1 - xi;
                        rx5[1] = d;
                        rz5[0] = 1 - b;
                        rz5[1] = e;

                        const Geometry::Point x0(polytope, rx0);
                        const Geometry::Point x1(polytope, rx1);
                        const Geometry::Point x2(polytope, rx2);
                        const Geometry::Point x3(polytope, rx3);
                        const Geometry::Point x4(polytope, rx4);
                        const Geometry::Point x5(polytope, rx5);

                        const Geometry::Point z0(polytope, rz0);
                        const Geometry::Point z1(polytope, rz1);
                        const Geometry::Point z2(polytope, rz2);
                        const Geometry::Point z3(polytope, rz3);
                        const Geometry::Point z4(polytope, rz4);
                        const Geometry::Point z5(polytope, rz5);

                        const Real s0 = x0.getDistortion() * z0.getDistortion();
                        const Real s1 = x1.getDistortion() * z1.getDistortion();
                        const Real s2 = x2.getDistortion() * z2.getDistortion();
                        const Real s3 = x3.getDistortion() * z3.getDistortion();
                        const Real s4 = x4.getDistortion() * z4.getDistortion();
                        const Real s5 = x5.getDistortion() * z5.getDistortion();

                        assert(std::isfinite(s0));
                        assert(std::isfinite(s1));
                        assert(std::isfinite(s2));
                        assert(std::isfinite(s3));
                        assert(std::isfinite(s4));
                        assert(std::isfinite(s5));

                        for (size_t l = 0; l < testfe.getCount(); ++l)
                        {
                          const auto& teb = testfe.getBasis(l);
                          for (size_t m = 0; m < trialfe.getCount(); ++m)
                          {
                            const auto& trb = trialfe.getBasis(m);
                            m_matrix(l, m) += factor * s0 * kernel(x0, z0) *
                              Math::dot(trb(rx0), teb(rz0));
                            m_matrix(l, m) += factor * s1 * kernel(x1, z1) *
                              Math::dot(trb(rx1), teb(rz1));
                            m_matrix(l, m) += factor * s2 * kernel(x2, z2) *
                              Math::dot(trb(rx2), teb(rz2));
                            m_matrix(l, m) += factor * s3 * kernel(x3, z3) *
                              Math::dot(trb(rx3), teb(rz3));
                            m_matrix(l, m) += factor * s4 * kernel(x4, z4) *
                              Math::dot(trb(rx4), teb(rz4));
                            m_matrix(l, m) += factor * s5 * kernel(x5, z5) *
                              Math::dot(trb(rx5), teb(rz5));
                          }
                        }
                      }
                    }
                  }
                }
                m_distortion = 1;
                m_weight = 1;
                break;
              }
              default:
              {
                m_qftr.emplace(polytope.getGeometry());
                assert(m_qftr->getSize() == 1);
                m_qfte.emplace(polytope.getGeometry());
                assert(m_qfte->getSize() == 1);

                const auto& rx = m_qftr->getPoint(0);
                const auto& ry = m_qfte->getPoint(0);

                const Geometry::Point x(polytope, std::cref(rx));
                const Geometry::Point y(polytope, std::cref(ry));

                m_distortion = x.getDistortion() * y.getDistortion();
                m_weight = m_qftr->getWeight(0) * m_qfte->getWeight(0);
                m_matrix.resize(testfe.getCount(), trialfe.getCount());

                m_sk = kernel(x, y);
                for (size_t l = 0; l < testfe.getCount(); ++l)
                {
                  const auto teb = testfe.getBasis(l)(ry);
                  for (size_t m = 0; m < trialfe.getCount(); ++m)
                  {
                    const auto trb = trialfe.getBasis(m)(rx);
                    m_matrix(l, m) = m_sk * Math::dot(trb, teb);
                  }
                }
                break;
              }
            }
          }
          else
          {
            m_qftr.emplace(trg);
            assert(m_qftr->getSize() == 1);
            m_qfte.emplace(teg);
            assert(m_qfte->getSize() == 1);

            const auto& rx = m_qftr->getPoint(0);
            const auto& ry = m_qfte->getPoint(0);

            const Geometry::Point x(trp, std::cref(rx));
            const Geometry::Point y(tep, std::cref(ry));

            m_distortion = x.getDistortion() * y.getDistortion();
            m_weight = m_qftr->getWeight(0) * m_qfte->getWeight(0);
            m_matrix.resize(testfe.getCount(), trialfe.getCount());

            m_sk = kernel(x, y);
            for (size_t l = 0; l < testfe.getCount(); ++l)
            {
              const auto teb = testfe.getBasis(l)(ry);
              for (size_t m = 0; m < trialfe.getCount(); ++m)
              {
                const auto trb = trialfe.getBasis(m)(rx);
                m_matrix(l, m) = m_sk * Math::dot(trb, teb);
              }
            }
          }
        }
        else if constexpr (FormLanguage::IsVectorRange<Range>::Value ||
          FormLanguage::IsMatrixRange<Range>::Value)
        {
          if (trp == tep)
          {
            const auto& polytope = trp;
            switch (polytope.getGeometry())
            {
              case Geometry::Polytope::Type::Triangle:
              {
                Math::SpatialPoint rx0(2), rz0(2), rx1(2), rz1(2), rx2(2), rz2(2), rx3(2),
                  rz3(2), rx4(2), rz4(2), rx5(2), rz5(2);

                // The vector-valued counterpart of the scalar case above, and
                // the same two corrections: a tensor Gauss rule over the
                // collapsed variables rather than a single point, and the
                // sub-domain maps written as Sauter and Schwab give them.
                m_matrix.setZero(testfe.getCount(), trialfe.getCount());
                for (size_t i3 = 0; i3 < m_collapsed.size(); ++i3)
                {
                  const Real eta3 = m_collapsed[i3].first;
                  const Real w3 = m_collapsed[i3].second;
                  for (size_t i2 = 0; i2 < m_collapsed.size(); ++i2)
                  {
                    const Real eta2 = m_collapsed[i2].first;
                    const Real w2 = m_collapsed[i2].second;
                    for (size_t i1 = 0; i1 < m_collapsed.size(); ++i1)
                    {
                      const Real eta1 = m_collapsed[i1].first;
                      const Real w1 = m_collapsed[i1].second;
                      for (size_t i0 = 0; i0 < m_collapsed.size(); ++i0)
                      {
                        const Real xi = m_collapsed[i0].first;
                        const Real w0 = m_collapsed[i0].second;
                        const Real jacobian = xi * xi * xi * eta1 * eta1 * eta2;
                        const Real factor = w0 * w1 * w2 * w3 * jacobian;

                        const Real a = xi - xi * eta1;
                        const Real b = xi - xi * eta1 * eta2 * eta3;
                        const Real c = xi - xi * eta1 * eta2;
                        const Real d = xi * eta1 * (1 - eta2);
                        const Real e = xi * eta1 * (1 - eta2 * eta3);
                        const Real f = xi * eta1 * (1 - eta2 + eta2 * eta3);
                        const Real g = xi - xi * eta1 + xi * eta1 * eta2;

                        rx0[0] = 1 - xi;
                        rx0[1] = g;
                        rz0[0] = 1 - b;
                        rz0[1] = a;

                        rx1[0] = 1 - b;
                        rx1[1] = a;
                        rz1[0] = 1 - xi;
                        rz1[1] = g;

                        rx2[0] = 1 - xi;
                        rx2[1] = f;
                        rz2[0] = 1 - c;
                        rz2[1] = d;

                        rx3[0] = 1 - c;
                        rx3[1] = d;
                        rz3[0] = 1 - xi;
                        rz3[1] = f;

                        rx4[0] = 1 - b;
                        rx4[1] = e;
                        rz4[0] = 1 - xi;
                        rz4[1] = d;

                        rx5[0] = 1 - xi;
                        rx5[1] = d;
                        rz5[0] = 1 - b;
                        rz5[1] = e;

                        const Geometry::Point x0(polytope, rx0);
                        const Geometry::Point x1(polytope, rx1);
                        const Geometry::Point x2(polytope, rx2);
                        const Geometry::Point x3(polytope, rx3);
                        const Geometry::Point x4(polytope, rx4);
                        const Geometry::Point x5(polytope, rx5);

                        const Geometry::Point z0(polytope, rz0);
                        const Geometry::Point z1(polytope, rz1);
                        const Geometry::Point z2(polytope, rz2);
                        const Geometry::Point z3(polytope, rz3);
                        const Geometry::Point z4(polytope, rz4);
                        const Geometry::Point z5(polytope, rz5);

                        const Real s0 = x0.getDistortion() * z0.getDistortion();
                        const Real s1 = x1.getDistortion() * z1.getDistortion();
                        const Real s2 = x2.getDistortion() * z2.getDistortion();
                        const Real s3 = x3.getDistortion() * z3.getDistortion();
                        const Real s4 = x4.getDistortion() * z4.getDistortion();
                        const Real s5 = x5.getDistortion() * z5.getDistortion();

                        assert(std::isfinite(s0));
                        assert(std::isfinite(s1));
                        assert(std::isfinite(s2));
                        assert(std::isfinite(s3));
                        assert(std::isfinite(s4));
                        assert(std::isfinite(s5));

                        kernel(m_k0, x0, z0);
                        kernel(m_k1, x1, z1);
                        kernel(m_k2, x2, z2);
                        kernel(m_k3, x3, z3);
                        kernel(m_k4, x4, z4);
                        kernel(m_k5, x5, z5);

                        for (size_t l = 0; l < testfe.getCount(); ++l)
                        {
                          const auto& teb = testfe.getBasis(l);
                          for (size_t m = 0; m < trialfe.getCount(); ++m)
                          {
                            const auto& trb = trialfe.getBasis(m);
                            const auto trv0 = trb(rx0);
                            const auto tev0 = teb(rz0);
                            const auto trv1 = trb(rx1);
                            const auto tev1 = teb(rz1);
                            const auto trv2 = trb(rx2);
                            const auto tev2 = teb(rz2);
                            const auto trv3 = trb(rx3);
                            const auto tev3 = teb(rz3);
                            const auto trv4 = trb(rx4);
                            const auto tev4 = teb(rz4);
                            const auto trv5 = trb(rx5);
                            const auto tev5 = teb(rz5);

                            m_matrix(l, m) += factor * s0 * Math::dot(m_k0 * trv0, tev0);
                            m_matrix(l, m) += factor * s1 * Math::dot(m_k1 * trv1, tev1);
                            m_matrix(l, m) += factor * s2 * Math::dot(m_k2 * trv2, tev2);
                            m_matrix(l, m) += factor * s3 * Math::dot(m_k3 * trv3, tev3);
                            m_matrix(l, m) += factor * s4 * Math::dot(m_k4 * trv4, tev4);
                            m_matrix(l, m) += factor * s5 * Math::dot(m_k5 * trv5, tev5);
                          }
                        }
                      }
                    }
                  }
                }
                m_distortion = 1;
                m_weight = 1;
                break;
              }
              default:
              {
                m_qftr.emplace(polytope.getGeometry());
                assert(m_qftr->getSize() == 1);
                m_qfte.emplace(polytope.getGeometry());
                assert(m_qfte->getSize() == 1);

                const auto& rx = m_qftr->getPoint(0);
                const auto& ry = m_qfte->getPoint(0);

                const Geometry::Point x(polytope, std::cref(rx));
                const Geometry::Point y(polytope, std::cref(ry));

                m_distortion = x.getDistortion() * y.getDistortion();
                m_weight = m_qftr->getWeight(0) * m_qfte->getWeight(0);
                m_matrix.resize(testfe.getCount(), trialfe.getCount());

                kernel(m_mk, x, y);
                for (size_t l = 0; l < testfe.getCount(); ++l)
                {
                  m_tev = testfe.getBasis(l)(ry);
                  for (size_t m = 0; m < trialfe.getCount(); ++m)
                  {
                    m_trv = trialfe.getBasis(m)(rx);
                    m_matrix(l, m) = Math::dot(m_mk * m_trv, m_tev);
                  }
                }
                break;
              }
            }
          }
          else
          {
            m_qftr.emplace(trg);
            assert(m_qftr->getSize() == 1);
            m_qfte.emplace(teg);
            assert(m_qfte->getSize() == 1);

            const auto& rx = m_qftr->getPoint(0);
            const auto& ry = m_qfte->getPoint(0);

            const Geometry::Point x(trp, std::cref(rx));
            const Geometry::Point y(tep, std::cref(ry));

            m_distortion = x.getDistortion() * y.getDistortion();
            m_weight = m_qftr->getWeight(0) * m_qfte->getWeight(0);
            m_matrix.resize(testfe.getCount(), trialfe.getCount());

            kernel(m_mk, x, y);
            for (size_t l = 0; l < testfe.getCount(); ++l)
            {
              m_tev = testfe.getBasis(l)(ry);
              for (size_t m = 0; m < trialfe.getCount(); ++m)
              {
                m_trv = trialfe.getBasis(m)(rx);
                m_matrix(l, m) = Math::dot(m_mk * m_trv, m_tev);
              }
            }
          }
        }
        else
        {
          assert(false);
        }

        return *this;
      }

      /**
       * @brief Returns an entry of the element matrix.
       * @param tr Trial shape-function expression.
       * @param te Test shape-function expression.
       * @returns Integral computed by the quadrature rule.
       */
      ScalarType integrate(size_t tr, size_t te) override
      {
        return m_distortion * m_weight * m_matrix(te, tr);
      }

      /**
       * @brief Returns the region the trial function is integrated over.
       * @returns The region the trial function is integrated over.
       */
      Geometry::Region getTrialRegion() const override
      {
        return getIntegrand().getLHS().getRegion();
      }

      /**
       * @brief Returns the region the test function is integrated over.
       * @returns The region the test function is integrated over.
       */
      virtual Geometry::Region getTestRegion() const override = 0;

      virtual QuadratureRule* copy() const noexcept override = 0;

    private:
      std::unique_ptr<IntegrandType> m_integrand;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_trp;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_tep;

      /**
       * @brief Points and weights on @f$ [0, 1] @f$ for the collapsed
       * variables of a Sauter--Schwab transformation.
       *
       * One rule, applied in each of the four directions as a tensor product.
       * Its size follows from the integrator's order, so setOrder() controls
       * how finely the regularised integrand is resolved --- which is the only
       * knob that matters once the transformation has removed the singularity.
       */
      std::vector<std::pair<Real, Real>> m_collapsed;

      const QF::Centroid m_qfs;
      Optional<QF::Centroid> m_qftr;
      Optional<QF::Centroid> m_qfte;

      Real m_weight;
      Real m_distortion;

      ScalarType m_sk;
      KernelValue m_mk;

      Range m_trv, m_tev;
      KernelValue m_k0, m_k1, m_k2, m_k3, m_k4, m_k5;

      Math::Matrix<ScalarType> m_matrix;
  };
}

#endif

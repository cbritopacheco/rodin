/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_HEART_FLOWINTEGRATOR_H
#define RODIN_EXAMPLES_HEART_FLOWINTEGRATOR_H

/**
 * @file FlowIntegrator.h
 * @brief Velocity block of a stabilized Oseen step in one cell integrator.
 *
 * With coefficients given at each quadrature point the integrators assemble
 *
 * @f[
 *   \int_K m\,u\cdot v+(\nabla u)c\cdot v
 *   +\mu(\nabla u+\nabla u^T):\nabla v
 *   +\sigma\,(\nabla u)a\cdot(\nabla v)a
 *   +\delta\,(\nabla\cdot u)(\nabla\cdot v)\,dx
 * @f]
 *
 * and the load
 *
 * @f[
 *   \int_K f\cdot v+s\cdot(\nabla v)a+g\,\nabla\cdot v\,dx .
 * @f]
 *
 * One integrator per term evaluates the state again and inserts the same
 * entries again. Here the state is evaluated once per point, the products run
 * over the scalar basis, and every entry is inserted once.
 */

#include <array>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <functional>
#include <type_traits>

#include <Eigen/Dense>

#include <Rodin/Geometry.h>
#include <Rodin/QF/QuadratureFormula.h>
#include <Rodin/Variational.h>

#include "PETSc/PDEs/TabulatedBasis.h"

namespace Rodin::Examples::Heart
{
  /// @brief Coefficients of the velocity block at one quadrature point.
  template <int D>
  struct FlowCoefficients
  {
    /// @brief Spatial vector type.
    using Vector = Eigen::Matrix<Real, D, 1>;

    Real mass = 0;                             ///< @f$m@f$
    Vector convection = Vector::Zero();        ///< @f$c@f$, density included.
    Real viscosity = 0;                        ///< @f$\mu@f$
    Vector streamline = Vector::Zero();        ///< @f$a@f$
    Real streamlineWeight = 0;                 ///< @f$\sigma@f$
    Real divergenceWeight = 0;                 ///< @f$\delta@f$
    Vector source = Vector::Zero();            ///< @f$f@f$
    Vector streamlineSource = Vector::Zero();  ///< @f$s@f$
    Real divergenceSource = 0;                 ///< @f$g@f$
  };

  /**
   * @brief Coefficients of a Newton step.
   *
   * The matrix has three more terms, the derivatives of the convecting velocity and of a
   * viscosity that depends on the shear rate, and the load has one more:
   * @f[
   *   \int_K v\cdot R\,u+(\nabla\cdot u)\,b\cdot v
   *     +\kappa\,(D:\nabla u)(D:\nabla v)\,dx ,\qquad \int_K S:\nabla v\,dx .
   * @f]
   */
  template <int D>
  struct NewtonCoefficients : FlowCoefficients<D>
  {
    /// @brief Spatial vector type.
      using Vector = typename FlowCoefficients<D>::Vector;

    /// @brief Spatial matrix type.
      using Matrix = Eigen::Matrix<Real, D, D>;

      Matrix reaction = Matrix::Zero();       ///< @f$R@f$
      Vector divergenceMass = Vector::Zero(); ///< @f$b@f$
      Matrix strain = Matrix::Zero();         ///< @f$D@f$, symmetric.
      Real strainWeight = 0;                  ///< @f$\kappa@f$
      Matrix stress = Matrix::Zero();         ///< @f$S@f$
  };

  /**
   * @brief Matrix of the velocity block.
   *
   * @tparam Model Copyable type with `getOrder(polytope)` and
   * `getCoefficients<D>(ip)`, which returns @ref FlowCoefficients or @ref
   * NewtonCoefficients. Each worker owns a copy.
   * @tparam Trial Trial velocity type.
   * @tparam Test Test velocity type.
   */
  template <class Model, class Trial, class Test>
  class FlowBilinearIntegrator final
    : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<Real>;

      /**
       * @brief Constructs the integrator.
       * @param model Coefficient evaluator.
       * @param u Trial velocity.
       * @param v Test velocity in the same space.
       */
      FlowBilinearIntegrator(const Model& model, const Trial& u, const Test& v)
        : Parent(u, v),
          m_model(model),
          m_space(v.getFiniteElementSpace())
      {}

      FlowBilinearIntegrator& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;
        if (polytope.getDimension() == 2)
          compute<2>(polytope);
        else
          compute<3>(polytope);
        return *this;
      }

      ScalarType integrate(size_t tr, size_t te) final override
      {
        return m_matrix(te, tr);
      }

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return m_polytope->get();
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      FlowBilinearIntegrator* copy() const noexcept final override
      {
        return new FlowBilinearIntegrator(*this);
      }

    private:
      using FESType = typename FormLanguage::Traits<Test>::FESType;
      using Matrix = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;

      template <int D>
      void compute(const Geometry::Polytope& polytope)
      {
        const auto& qf =
          QF::QuadratureFormula::get(m_model.getOrder(polytope), polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const auto& fe =
          m_space.get().getFiniteElement(polytope.getDimension(), polytope.getIndex());
        m_basis.setFormula(fe, qf);
        const Eigen::Index count = fe.getCount() / D;
        m_component.setZero(count, count);
        for (int i = 0; i < D * D; ++i)
          m_mixed[i].setZero(count, count);

        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const auto& point = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const Real weight = qf.getWeight(q) * point.getDistortion();
          const auto k = m_model.template getCoefficients<D>(ip);
          constexpr bool isNewton =
            std::same_as<std::remove_const_t<decltype(k)>, NewtonCoefficients<D>>;
          m_basis.setPoint(q, point.getJacobianInverse());
          const auto& phi = m_basis.getValues();
          const auto& grad = m_basis.getGradients();

          // Terms that act on one component. The factor of each test function
          // collects everything that multiplies its value and its gradient.
          m_trial.noalias() = grad * k.convection;
          m_trial += k.mass * phi;
          m_component.noalias() += (weight * phi) * m_trial.transpose();
          m_component.noalias() += (weight * k.viscosity) * grad * grad.transpose();
          m_trial.noalias() = grad * k.streamline;
          m_component.noalias() +=
            (weight * k.streamlineWeight) * m_trial * m_trial.transpose();

          if constexpr (isNewton)
            m_strained.noalias() = grad * k.strain;

          // Terms that couple test component c with trial component d.
          for (int c = 0; c < D; ++c)
          {
            for (int d = 0; d < D; ++d)
            {
              auto& block = m_mixed[c * D + d];
              block.noalias() +=
                (weight * k.viscosity) * grad.col(d) * grad.col(c).transpose();
              block.noalias() +=
                (weight * k.divergenceWeight) * grad.col(c) * grad.col(d).transpose();
              if constexpr (isNewton)
              {
                block.noalias() += (weight * phi) *
                  (k.reaction(c, d) * phi + k.divergenceMass(c) * grad.col(d))
                    .transpose();
                if (k.strainWeight != 0)
                {
                  block.noalias() += (weight * k.strainWeight) * m_strained.col(c) *
                    m_strained.col(d).transpose();
                }
              }
            }
          }
        }

        m_matrix.resize(count * D, count * D);
        for (Eigen::Index b = 0; b < count; ++b)
        {
          for (Eigen::Index a = 0; a < count; ++a)
          {
            for (int c = 0; c < D; ++c)
            {
              for (int d = 0; d < D; ++d)
                m_matrix(b * D + c, a * D + d) = m_mixed[c * D + d](b, a);
              m_matrix(b * D + c, a * D + c) += m_component(b, a);
            }
          }
        }
      }

      Model m_model;
      std::reference_wrapper<const FESType> m_space;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      TabulatedBasis m_basis;
      TabulatedBasis::Values m_trial;
      Matrix m_strained;
      Matrix m_component;
      std::array<Matrix, 9> m_mixed;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_matrix;
  };

  /**
   * @brief Load of the velocity block.
   *
   * @tparam Model Coefficient evaluator, see @ref FlowBilinearIntegrator.
   * @tparam Test Test velocity type.
   */
  template <class Model, class Test>
  class FlowLinearIntegrator final : public Variational::LinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LinearFormIntegratorBase<Real>;

      /**
       * @brief Constructs the integrator.
       * @param model Coefficient evaluator.
       * @param v Test velocity.
       */
      FlowLinearIntegrator(const Model& model, const Test& v)
        : Parent(v),
          m_model(model),
          m_space(v.getFiniteElementSpace())
      {}

      FlowLinearIntegrator& setPolytope(const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;
        if (polytope.getDimension() == 2)
          compute<2>(polytope);
        else
          compute<3>(polytope);
        return *this;
      }

      ScalarType integrate(size_t te) final override
      {
        return m_vector(te);
      }

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return m_polytope->get();
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      FlowLinearIntegrator* copy() const noexcept final override
      {
        return new FlowLinearIntegrator(*this);
      }

    private:
      using FESType = typename FormLanguage::Traits<Test>::FESType;

      template <int D>
      void compute(const Geometry::Polytope& polytope)
      {
        const auto& qf =
          QF::QuadratureFormula::get(m_model.getOrder(polytope), polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const auto& fe =
          m_space.get().getFiniteElement(polytope.getDimension(), polytope.getIndex());
        m_basis.setFormula(fe, qf);
        const Eigen::Index count = fe.getCount() / D;
        m_vector.setZero(count * D);
        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const auto& point = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const Real weight = qf.getWeight(q) * point.getDistortion();
          const auto k = m_model.template getCoefficients<D>(ip);
          m_basis.setPoint(q, point.getJacobianInverse());
          const auto& phi = m_basis.getValues();
          const auto& grad = m_basis.getGradients();
          // The gradient of the test function multiplies s a^T + g I.
          Eigen::Matrix<Real, D, D> flux = k.streamlineSource * k.streamline.transpose();
          flux.diagonal().array() += k.divergenceSource;
          if constexpr (std::same_as<std::remove_const_t<decltype(k)>,
                          NewtonCoefficients<D>>)
          {
            flux += k.stress;
          }
          for (Eigen::Index b = 0; b < count; ++b)
          {
            for (int c = 0; c < D; ++c)
            {
              Real sum = k.source(c) * phi(b);
              for (int j = 0; j < D; ++j)
                sum += flux(c, j) * grad(b, j);
              m_vector(b * D + c) += weight * sum;
            }
          }
        }
      }

      Model m_model;
      std::reference_wrapper<const FESType> m_space;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      TabulatedBasis m_basis;
      Eigen::Matrix<Real, Eigen::Dynamic, 1> m_vector;
  };
}

#endif

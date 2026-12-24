/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_PETSC_PDES_REFERENCEALEFLUID_H
#define RODIN_EXAMPLES_PETSC_PDES_REFERENCEALEFLUID_H

/**
 * @file
 * @brief ALE Navier--Stokes residual and exact tangent on the reference domain.
 *
 * Let @f$d@f$ be the mesh displacement, @f$F=I+\nabla d@f$, @f$J=\det F@f$ and
 * @f$C=JF^{-T}@f$, with every derivative taken on the fixed reference mesh. For
 * the time step @f$t^n\to t^{n+1}@f$ the residual is
 *
 * @f[
 * \begin{aligned}
 * R(v,q)={}&\int\frac{\rho J^n}{\Delta t}(u-u^n)\cdot v
 *   +\rho\,\nabla u\,(C^T u-\bar C^T w)\cdot v
 *   +\frac{\rho}{2}(C:\nabla u)\,u\cdot v\\
 *  &+\int J\sigma F^{-T}:\nabla v+(C:\nabla u)\,q,
 * \end{aligned}
 * @f]
 *
 * where @f$w=(d^{n+1}-d^n)/\Delta t@f$,
 * @f$\sigma=-pI+\mu(\nabla uF^{-1}+F^{-T}\nabla u^T)@f$ and
 * @f$\bar C=\int_0^1 C(F^n+s(F^{n+1}-F^n))\,ds@f$.
 *
 * # Geometric conservation
 *
 * @f$\bar C:\nabla w=(J^{n+1}-J^n)/\Delta t@f$ holds pointwise, because
 * @f$C=\partial J/\partial F@f$. Together with the Piola identity it gives
 *
 * - preservation of uniform flows for every mesh motion, and
 * - the kinetic energy balance
 *   @f$\frac{\rho}{2\Delta t}\left(\|u\|^2_{\Omega^{n+1}}-\|u^n\|^2_{\Omega^n}
 *   +\|u-u^n\|^2_{\Omega^n}\right)@f$ plus boundary fluxes when @f$v=u@f$.
 *
 * The factor one half multiplies @f$\operatorname{div}u@f$ only. Applying it to
 * @f$\operatorname{div}(u-w)@f$ in this nonconservative form would add the
 * spurious reaction @f$-\frac{\rho}{2}(\operatorname{div}w)u@f$.
 */

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

#include <Eigen/Core>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/QF.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

namespace Rodin::Examples::ALE
{
  /// @brief Unknown to which a trial function is a Newton correction.
  enum class Field
  {
    Velocity,
    Pressure,
    Displacement
  };

  /**
   * @brief Linearization point and physical parameters shared by all blocks.
   *
   * Fields are borrowed. They must live on the undeformed reference mesh and
   * outlive every integrator built from this state.
   */
  template <class Velocity, class Pressure, class Displacement>
  struct ReferenceFluidState
  {
    std::reference_wrapper<const Velocity> velocity;         ///< @f$u^{n+1}@f$.
    std::reference_wrapper<const Velocity> velocityOld;      ///< @f$u^n@f$.
    std::reference_wrapper<const Pressure> pressure;         ///< @f$p^{n+1}@f$.
    std::reference_wrapper<const Displacement> displacement; ///< @f$d^{n+1}@f$.
    std::reference_wrapper<const Displacement> displacementOld; ///< @f$d^n@f$.
    Real density;                                               ///< Fluid density.
    Real viscosity; ///< Dynamic viscosity.
    Real timeStep;  ///< Time step size.
  };

  /**
   * @brief Pointwise residual densities and their exact directional derivatives.
   *
   * Each evaluation returns a momentum source paired with @f$v@f$, a stress
   * paired with @f$\nabla v@f$ and a mass residual paired with @f$q@f$.
   *
   * @tparam D Spatial dimension, two or three.
   */
  template <int D>
  class ReferenceFluidKernel
  {
    static_assert(D == 2 || D == 3);

    public:
      /// @brief Vector in the reference or current frame.
      using Vector = Eigen::Matrix<Real, D, 1>;

      /// @brief Two-point or spatial tensor.
      using Matrix = Eigen::Matrix<Real, D, D>;

      /// @brief Fields evaluated at one quadrature point.
      struct Input
      {
        Matrix gradU;     ///< Reference velocity gradient.
        Matrix gradD;     ///< Current displacement gradient.
        Matrix gradDOld;  ///< Previous displacement gradient.
        Vector u;         ///< Current velocity.
        Vector uOld;      ///< Previous velocity.
        Vector increment; ///< Displacement increment over the step.
        Real p;           ///< Current pressure.
      };

      /// @brief Densities paired with @f$v@f$, @f$\nabla v@f$ and @f$q@f$.
      struct Density
      {
        Vector source; ///< Paired with the velocity test value.
        Matrix stress; ///< Paired with the velocity test gradient.
        Real mass;     ///< Paired with the pressure test value.
      };

      /**
       * @brief Evaluates the geometric quantities of one quadrature point.
       * @param rho Fluid density.
       * @param mu Dynamic viscosity.
       * @param dt Time step size.
       * @param in Fields at the point.
       */
      ReferenceFluidKernel(Real rho, Real mu, Real dt, const Input& in)
        : m_rho(rho),
          m_mu(mu),
          m_dt(dt),
          m_in(in)
      {
        const Matrix FOld = Matrix::Identity() + in.gradDOld;
        m_F = Matrix::Identity() + in.gradD;
        m_FMid = Real(0.5) * (FOld + m_F);
        m_C = cofactor(m_F);
        // Simpson's rule on the segment: exact because cofactors have degree D-1.
        m_CBar = (cofactor(FOld) + 4 * cofactor(m_FMid) + m_C) / 6;
        m_JOld = FOld.determinant();
        m_J = m_F.determinant();
        m_w = in.increment / dt;
        m_transport = m_C.transpose() * in.u - m_CBar.transpose() * m_w;
        m_divU = m_C.cwiseProduct(in.gradU).sum();
        m_strain = strain(in.gradU, m_C);
      }

      /**
       * @brief Returns the residual densities.
       * @returns Source, stress and mass residual.
       */
      Density getResidual() const
      {
        Density out;
        out.source = (m_rho * m_JOld / m_dt) * (m_in.u - m_in.uOld) +
          m_rho * m_in.gradU * m_transport + Real(0.5) * m_rho * m_divU * m_in.u;
        out.stress = (m_mu / m_J) * m_strain * m_C - m_in.p * m_C;
        out.mass = m_divU;
        return out;
      }

      /**
       * @brief Differentiates the residual with respect to the velocity.
       * @param du Velocity direction.
       * @param gradDu Reference gradient of the direction.
       * @returns Directional derivative of the densities.
       */
      Density getVelocityTangent(const Vector& du, const Matrix& gradDu) const
      {
        const Real divDu = m_C.cwiseProduct(gradDu).sum();
        Density out;
        out.source = (m_rho * m_JOld / m_dt + Real(0.5) * m_rho * m_divU) * du +
          m_rho * (gradDu * m_transport + m_in.gradU * (m_C.transpose() * du)) +
          Real(0.5) * m_rho * divDu * m_in.u;
        out.stress = (m_mu / m_J) * strain(gradDu, m_C) * m_C;
        out.mass = divDu;
        return out;
      }

      /**
       * @brief Differentiates the residual with respect to the pressure.
       * @param dp Pressure direction.
       * @returns Directional derivative of the densities.
       */
      Density getPressureTangent(Real dp) const
      {
        Density out;
        out.source.setZero();
        out.stress = -dp * m_C;
        out.mass = 0;
        return out;
      }

      /**
       * @brief Differentiates the residual with respect to the displacement.
       *
       * Includes the mesh velocity and all shape derivatives of the metric.
       * @param dd Displacement direction.
       * @param gradDd Reference gradient of the direction.
       * @returns Directional derivative of the densities.
       */
      Density getDisplacementTangent(const Vector& dd, const Matrix& gradDd) const
      {
        const Real dJ = m_C.cwiseProduct(gradDd).sum();
        const Matrix dC = cofactorTangent(m_F, gradDd);
        // Chain rule of the Simpson average; the midpoint moves by half the direction.
        const Matrix dCBar = (2 * cofactorTangent(m_FMid, gradDd) + dC) / 6;
        const Real dDivU = dC.cwiseProduct(m_in.gradU).sum();
        const Vector dTransport = dC.transpose() * m_in.u - dCBar.transpose() * m_w -
          m_CBar.transpose() * dd / m_dt;
        Density out;
        out.source = m_rho * m_in.gradU * dTransport + Real(0.5) * m_rho * dDivU * m_in.u;
        out.stress = (m_mu / m_J) *
            (strain(m_in.gradU, dC) * m_C + m_strain * dC - (dJ / m_J) * m_strain * m_C) -
          m_in.p * dC;
        out.mass = dDivU;
        return out;
      }

      /**
       * @brief Computes @f$\operatorname{cof}A=\partial\det A/\partial A@f$.
       * @param A Square matrix.
       * @returns Cofactor matrix.
       */
      static Matrix cofactor(const Matrix& A)
      {
        Matrix C;
        if constexpr (D == 2)
          C << A(1, 1), -A(1, 0), -A(0, 1), A(0, 0);
        else
        {
          C.row(0) = A.row(1).cross(A.row(2));
          C.row(1) = A.row(2).cross(A.row(0));
          C.row(2) = A.row(0).cross(A.row(1));
        }
        return C;
      }

      /**
       * @brief Differentiates the cofactor matrix.
       * @param A Linearization point.
       * @param dA Direction.
       * @returns Directional derivative of @f$\operatorname{cof}@f$ at @f$A@f$.
       */
      static Matrix cofactorTangent(const Matrix& A, const Matrix& dA)
      {
        if constexpr (D == 2)
          return cofactor(dA);
        else
        {
          Matrix C;
          C.row(0) = dA.row(1).cross(A.row(2)) + A.row(1).cross(dA.row(2));
          C.row(1) = dA.row(2).cross(A.row(0)) + A.row(2).cross(dA.row(0));
          C.row(2) = dA.row(0).cross(A.row(1)) + A.row(0).cross(dA.row(1));
          return C;
        }
      }

    private:
      /// @brief Computes @f$GC^T+CG^T@f$, that is @f$2J\varepsilon(u)@f$.
      static Matrix strain(const Matrix& G, const Matrix& C)
      {
        const Matrix A = G * C.transpose();
        return A + A.transpose();
      }

      Real m_rho;
      Real m_mu;
      Real m_dt;
      Input m_in;
      Matrix m_F;
      Matrix m_FMid;
      Matrix m_C;
      Matrix m_CBar;
      Matrix m_strain;
      Vector m_w;
      Vector m_transport;
      Real m_J;
      Real m_JOld;
      Real m_divU;
  };

  /**
   * @brief Evaluates the state at an integration point.
   * @tparam D Spatial dimension.
   * @param state Linearization point.
   * @param ip Integration point on the reference mesh.
   * @returns Kernel bound to the point.
   */
  template <int D, class State>
  ReferenceFluidKernel<D> makeReferenceFluidKernel(
    const State& state, const Variational::IntegrationPoint& ip)
  {
    typename ReferenceFluidKernel<D>::Input in;
    const auto gradU = Variational::Jacobian(state.velocity.get()).getValue(ip);
    const auto gradD = Variational::Jacobian(state.displacement.get()).getValue(ip);
    const auto gradDOld = Variational::Jacobian(state.displacementOld.get()).getValue(ip);
    const auto u = state.velocity.get().getValue(ip);
    const auto uOld = state.velocityOld.get().getValue(ip);
    const auto d = state.displacement.get().getValue(ip);
    const auto dOld = state.displacementOld.get().getValue(ip);
    for (int i = 0; i < D; ++i)
    {
      in.u(i) = u(i);
      in.uOld(i) = uOld(i);
      in.increment(i) = d(i) - dOld(i);
      for (int j = 0; j < D; ++j)
      {
        in.gradU(i, j) = gradU(i, j);
        in.gradD(i, j) = gradD(i, j);
        in.gradDOld(i, j) = gradDOld(i, j);
      }
    }
    in.p = state.pressure.get().getValue(ip);
    return {state.density, state.viscosity, state.timeStep, in};
  }

  /**
   * @brief Selects a rule exact for the inertial and pressure terms.
   *
   * On affine reference cells the mass and mesh transport terms have degree
   * @f$2k_u+D(k_d-1)@f$ and the convective term has degree
   * @f$3k_u-1+(D-1)(k_d-1)@f$. The energy balance needs both to be exact. The
   * viscous term is rational because of
   * @f$J^{-1}@f$ and only polynomial when the cell deforms affinely.
   * @param state Linearization point.
   * @param polytope Reference cell.
   * @returns Persistent quadrature formula.
   */
  template <class State>
  const QF::QuadratureFormula& getReferenceFluidFormula(
    const State& state, const Geometry::Polytope& polytope)
  {
    const auto ku = state.velocity.get().getOrder(polytope);
    const auto kd = state.displacement.get().getOrder(polytope);
    if (!ku || !kd || *ku == 0 || *kd == 0)
    {
      Alert::Exception() << "The ALE fluid requires polynomial velocity and "
                            "displacement fields."
                         << Alert::Raise;
    }
    const size_t dim = polytope.getDimension();
    const size_t transport = 2 * *ku + dim * (*kd - 1);
    const size_t convection = 3 * *ku - 1 + (dim - 1) * (*kd - 1);
    return QF::QuadratureFormula::get(
      std::max(transport, convection), polytope.getGeometry());
  }

  /**
   * @brief Residual row of the reference ALE fluid.
   *
   * A vector test function selects the momentum row and a scalar one the mass
   * row.
   */
  template <class State, class Test>
  class ReferenceFluidResidual final : public Variational::LinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LinearFormIntegratorBase<Real>;

      /// @brief Test finite element space type.
      using FESType = typename FormLanguage::Traits<Test>::FESType;

      /// @brief Whether this is the mass row.
      static constexpr bool IsMass =
        std::is_same_v<typename FormLanguage::Traits<FESType>::RangeType, Real>;

      /**
       * @brief Constructs one residual row.
       * @param state Borrowed linearization point.
       * @param v Velocity or pressure test function.
       */
      ReferenceFluidResidual(const State& state, const Test& v)
        : Parent(v),
          m_state(state),
          m_test(v)
      {}

      /// @copydoc ReferenceFluidResidual(const State&, const Test&)
      ReferenceFluidResidual(const ReferenceFluidResidual& other)
        : Parent(other),
          m_state(other.m_state),
          m_test(other.m_test)
      {}

      ReferenceFluidResidual& setPolytope(
        const Geometry::Polytope& polytope) final override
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

      ReferenceFluidResidual* copy() const noexcept final override
      {
        return new ReferenceFluidResidual(*this);
      }

    private:
      template <int D>
      void compute(const Geometry::Polytope& polytope)
      {
        const auto& qf = getReferenceFluidFormula(m_state, polytope);
        const auto& quadrature = polytope.getQuadrature(qf);
        const auto& test = m_test.get();
        const size_t nte =
          test.getFiniteElementSpace()
            .getFiniteElement(polytope.getDimension(), polytope.getIndex())
            .getCount();
        m_vector.setZero(nte);

        const std::unique_ptr<Test> value(new Test(test));
        value->setPolytope(polytope);
        auto gradient = [&]() {
          if constexpr (IsMass)
            return 0;
          else
            return Variational::Jacobian(test);
        }();
        if constexpr (!IsMass)
          gradient.setPolytope(polytope);

        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const Variational::IntegrationPoint ip(quadrature, q);
          const Real weight = qf.getWeight(q) * quadrature.getPoint(q).getDistortion();
          const auto density = makeReferenceFluidKernel<D>(m_state, ip).getResidual();
          value->setIntegrationPoint(ip);
          if constexpr (!IsMass)
            gradient.setIntegrationPoint(ip);
          for (size_t te = 0; te < nte; ++te)
          {
            const auto phi = value->getBasis(te);
            if constexpr (IsMass)
              m_vector(te) += weight * density.mass * phi;
            else
            {
              const auto grad = gradient.getBasis(te);
              Real sum = 0;
              for (int i = 0; i < D; ++i)
              {
                sum += density.source(i) * phi(i);
                for (int j = 0; j < D; ++j)
                  sum += density.stress(i, j) * grad(i, j);
              }
              m_vector(te) += weight * sum;
            }
          }
        }
      }

      State m_state;
      std::reference_wrapper<const Test> m_test;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Eigen::Matrix<Real, Eigen::Dynamic, 1> m_vector;
  };

  /**
   * @brief Exact tangent block of @ref ReferenceFluidResidual.
   */
  template <class State, class Trial, class Test>
  class ReferenceFluidTangent final
    : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<Real>;

      /// @brief Trial finite element space type.
      using TrialFESType = typename FormLanguage::Traits<Trial>::FESType;

      /// @brief Test finite element space type.
      using TestFESType = typename FormLanguage::Traits<Test>::FESType;

      /// @brief Whether the block belongs to the mass row.
      static constexpr bool IsMass =
        std::is_same_v<typename FormLanguage::Traits<TestFESType>::RangeType, Real>;

      /// @brief Whether the correction is the pressure.
      static constexpr bool IsPressure =
        std::is_same_v<typename FormLanguage::Traits<TrialFESType>::RangeType, Real>;

      /**
       * @brief Constructs one tangent block.
       * @param state Borrowed linearization point.
       * @param field Unknown corrected by @p u.
       * @param u Trial correction.
       * @param v Velocity or pressure test function.
       */
      ReferenceFluidTangent(
        const State& state, Field field, const Trial& u, const Test& v)
        : Parent(u, v),
          m_state(state),
          m_field(field),
          m_trial(u),
          m_test(v)
      {
        assert(IsPressure == (field == Field::Pressure));
      }

      /// @copydoc ReferenceFluidTangent(const State&, Field, const Trial&, const Test&)
      ReferenceFluidTangent(const ReferenceFluidTangent& other)
        : Parent(other),
          m_state(other.m_state),
          m_field(other.m_field),
          m_trial(other.m_trial),
          m_test(other.m_test)
      {}

      ReferenceFluidTangent& setPolytope(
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

      ReferenceFluidTangent* copy() const noexcept final override
      {
        return new ReferenceFluidTangent(*this);
      }

    private:
      template <int D>
      void compute(const Geometry::Polytope& polytope)
      {
        using Kernel = ReferenceFluidKernel<D>;
        const auto& qf = getReferenceFluidFormula(m_state, polytope);
        const auto& quadrature = polytope.getQuadrature(qf);
        const auto& trial = m_trial.get();
        const auto& test = m_test.get();
        const size_t ntr =
          trial.getFiniteElementSpace()
            .getFiniteElement(polytope.getDimension(), polytope.getIndex())
            .getCount();
        const size_t nte =
          test.getFiniteElementSpace()
            .getFiniteElement(polytope.getDimension(), polytope.getIndex())
            .getCount();
        m_matrix.setZero(nte, ntr);

        // A copied trial leaf is a light reference that carries its own binding.
        const auto trialValue = makeCopy(trial);
        const std::unique_ptr<Test> testValue(new Test(test));
        trialValue->setPolytope(polytope);
        testValue->setPolytope(polytope);
        auto trialGradient = makeGradient<IsPressure>(trial, polytope);
        auto testGradient = makeGradient<IsMass>(test, polytope);

        std::vector<typename Kernel::Density> columns(ntr);
        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const Variational::IntegrationPoint ip(quadrature, q);
          const Real weight = qf.getWeight(q) * quadrature.getPoint(q).getDistortion();
          const auto kernel = makeReferenceFluidKernel<D>(m_state, ip);
          trialValue->setIntegrationPoint(ip);
          testValue->setIntegrationPoint(ip);
          if constexpr (!IsPressure)
            trialGradient.setIntegrationPoint(ip);
          if constexpr (!IsMass)
            testGradient.setIntegrationPoint(ip);

          for (size_t tr = 0; tr < ntr; ++tr)
          {
            const auto phi = trialValue->getBasis(tr);
            if constexpr (IsPressure)
              columns[tr] = kernel.getPressureTangent(phi);
            else
            {
              const auto grad = trialGradient.getBasis(tr);
              typename Kernel::Vector value;
              typename Kernel::Matrix derivative;
              for (int i = 0; i < D; ++i)
              {
                value(i) = phi(i);
                for (int j = 0; j < D; ++j)
                  derivative(i, j) = grad(i, j);
              }
              columns[tr] = m_field == Field::Velocity
                ? kernel.getVelocityTangent(value, derivative)
                : kernel.getDisplacementTangent(value, derivative);
            }
          }

          for (size_t te = 0; te < nte; ++te)
          {
            const auto phi = testValue->getBasis(te);
            if constexpr (IsMass)
            {
              for (size_t tr = 0; tr < ntr; ++tr)
                m_matrix(te, tr) += weight * columns[tr].mass * phi;
            }
            else
            {
              const auto grad = testGradient.getBasis(te);
              for (size_t tr = 0; tr < ntr; ++tr)
              {
                Real sum = 0;
                for (int i = 0; i < D; ++i)
                {
                  sum += columns[tr].source(i) * phi(i);
                  for (int j = 0; j < D; ++j)
                    sum += columns[tr].stress(i, j) * grad(i, j);
                }
                m_matrix(te, tr) += weight * sum;
              }
            }
          }
        }
      }

      static auto makeCopy(const Trial& trial)
      {
        using Copy = std::remove_pointer_t<decltype(trial.copy())>;
        return std::unique_ptr<Copy>(trial.copy());
      }

      template <bool IsScalar, class Shape>
      static auto makeGradient(const Shape& shape, const Geometry::Polytope& polytope)
      {
        if constexpr (IsScalar)
          return 0;
        else
        {
          auto gradient = Variational::Jacobian(shape);
          gradient.setPolytope(polytope);
          return gradient;
        }
      }

      State m_state;
      Field m_field;
      std::reference_wrapper<const Trial> m_trial;
      std::reference_wrapper<const Test> m_test;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_matrix;
  };
}

#endif

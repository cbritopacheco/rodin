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
 *
 * # Rheology
 *
 * The viscosity may depend on the squared shear rate
 * @f$\dot\gamma^2=2\varepsilon:\varepsilon@f$ with
 * @f$2\varepsilon=\nabla uF^{-1}+F^{-T}\nabla u^T@f$. The tangents differentiate
 * it with respect to the velocity and the displacement.
 */

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <tuple>
#include <type_traits>
#include <utility>

#include <Eigen/Core>

#include <Rodin/Alert.h>
#include <Rodin/Geometry.h>
#include <Rodin/QF.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "TabulatedBasis.h"

namespace Rodin::Examples::ALE
{
  /// @brief Unknown to which a trial function is a Newton correction.
  enum class Field
  {
    Velocity,
    Pressure,
    Displacement
  };

  /// @brief Dynamic viscosity as a function of the squared shear rate.
  class ViscosityLaw
  {
    public:
      /// @brief Viscosity and its derivative with respect to the squared shear rate.
      struct Value
      {
        Real viscosity; ///< @f$\mu@f$
        Real derivative; ///< @f$d\mu/d\dot\gamma^2@f$
      };

      /// @brief Evaluator of a law that depends on the shear rate.
      using Function = std::function<Value(Real)>;

      /// @brief Newtonian fluid.
      ViscosityLaw(Real viscosity)
        : m_constant(viscosity)
      {}

      /// @brief Generalized Newtonian fluid.
      ViscosityLaw(Function function)
        : m_constant(0),
          m_function(std::move(function))
      {}

      /// @brief Evaluates the law at a squared shear rate.
      Value operator()(Real squaredShear) const
      {
        return m_function ? m_function(squaredShear) : Value{m_constant, 0};
      }

    private:
      Real m_constant;
      Function m_function;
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
    ViscosityLaw viscosity; ///< Dynamic viscosity.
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
       * @param law Dynamic viscosity.
       * @param dt Time step size.
       * @param in Fields at the point.
       */
      ReferenceFluidKernel(Real rho, const ViscosityLaw& law, Real dt, const Input& in)
        : m_rho(rho),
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
        m_squaredShear = m_strain.squaredNorm() / (2 * m_J * m_J);
        const auto value = law(m_squaredShear);
        m_mu = value.viscosity;
        m_dmu = value.derivative;
        m_viscousStress = m_strain * m_C / m_J;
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
        out.stress = m_mu * m_viscousStress - m_in.p * m_C;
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
        const Matrix dStrain = strain(gradDu, m_C);
        const Real dShear = m_strain.cwiseProduct(dStrain).sum() / (m_J * m_J);
        out.stress = (m_mu / m_J) * dStrain * m_C + (m_dmu * dShear) * m_viscousStress;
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
        const Matrix dStrain = strain(m_in.gradU, dC);
        const Real dShear = m_strain.cwiseProduct(dStrain).sum() / (m_J * m_J) -
          2 * m_squaredShear * dJ / m_J;
        out.stress = (m_mu / m_J) * (dStrain * m_C + m_strain * dC) +
          (m_dmu * dShear - m_mu * dJ / m_J) * m_viscousStress - m_in.p * dC;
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
      Real m_dmu;
      Real m_dt;
      Input m_in;
      Matrix m_F;
      Matrix m_FMid;
      Matrix m_C;
      Matrix m_CBar;
      Matrix m_strain;
      Matrix m_viscousStress;
      Vector m_w;
      Vector m_transport;
      Real m_J;
      Real m_JOld;
      Real m_divU;
      Real m_squaredShear;
  };

  /**
   * @brief Linearization point restricted to one cell.
   *
   * Fields of one space share the tabulated basis.
   * @tparam D Spatial dimension.
   */
  template <int D>
  class ReferenceFluidCell
  {
    public:
      /// @brief Reads the state on a cell.
      template <class State>
      void setPolytope(const State& state, const Geometry::Polytope& polytope,
        const QF::QuadratureFormula& qf)
      {
        read(state.velocity.get(), polytope, qf, m_velocityBasis, m_velocity);
        read(state.velocityOld.get(), polytope, qf, m_velocityBasis, m_velocityOld);
        read(state.pressure.get(), polytope, qf, m_pressureBasis, m_pressure);
        read(state.displacement.get(), polytope, qf, m_displacementBasis, m_displacement);
        read(state.displacementOld.get(), polytope, qf, m_displacementBasis,
          m_displacementOld);
      }

      /**
       * @brief Evaluates the state at a sample.
       * @param state Linearization point.
       * @param q Sample index.
       * @param inverse Inverse Jacobian of the reference cell map.
       * @returns Kernel bound to the sample.
       */
      template <class State, class Inverse>
      ReferenceFluidKernel<D> getKernel(
        const State& state, size_t q, const Inverse& inverse)
      {
        m_velocityBasis.setPoint(q, inverse);
        m_displacementBasis.setPoint(q, inverse);
        const auto& phi = m_velocityBasis.getValues();
        const auto& psi = m_displacementBasis.getValues();
        const auto& grad = m_velocityBasis.getGradients();
        const auto& gradPsi = m_displacementBasis.getGradients();
        typename ReferenceFluidKernel<D>::Input in;
        in.gradU.noalias() = m_velocity.transpose() * grad;
        in.gradD.noalias() = m_displacement.transpose() * gradPsi;
        in.gradDOld.noalias() = m_displacementOld.transpose() * gradPsi;
        in.u.noalias() = m_velocity.transpose() * phi;
        in.uOld.noalias() = m_velocityOld.transpose() * phi;
        in.increment.noalias() = (m_displacement - m_displacementOld).transpose() * psi;
        in.p = m_pressure.col(0).dot(m_pressureBasis.getValues(q));
        return {state.density, state.viscosity, state.timeStep, in};
      }

    private:
      /// @brief One row per scalar basis function, one column per component.
      template <int N>
      using Coefficients = Eigen::Matrix<Real, Eigen::Dynamic, N>;

      template <int N, class GridFunction>
      static void read(const GridFunction& field, const Geometry::Polytope& polytope,
        const QF::QuadratureFormula& qf, TabulatedBasis& basis,
        Coefficients<N>& coefficients)
      {
        const size_t dim = polytope.getDimension();
        const Index index = polytope.getIndex();
        const auto& space = field.getFiniteElementSpace();
        const auto& fe = space.getFiniteElement(dim, index);
        basis.setFormula(fe, qf);
        const Index count = fe.getCount() / N;
        coefficients.resize(count, N);
        for (Index a = 0; a < count; ++a)
        {
          for (Index c = 0; c < N; ++c)
            coefficients(a, c) = field[space.getGlobalIndex({dim, index}, a * N + c)];
        }
      }

      TabulatedBasis m_velocityBasis;
      TabulatedBasis m_pressureBasis;
      TabulatedBasis m_displacementBasis;
      Coefficients<D> m_velocity;
      Coefficients<D> m_velocityOld;
      Coefficients<1> m_pressure;
      Coefficients<D> m_displacement;
      Coefficients<D> m_displacementOld;
  };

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
        const auto& fe = m_test.get().getFiniteElementSpace().getFiniteElement(
          polytope.getDimension(), polytope.getIndex());
        constexpr int components = IsMass ? 1 : D;
        const Eigen::Index count = fe.getCount() / components;
        m_basis.setFormula(fe, qf);
        auto& cell = std::get<ReferenceFluidCell<D>>(m_cells);
        cell.setPolytope(m_state, polytope, qf);

        // Row a holds the entries of the test functions phi_a e_c.
        Eigen::Matrix<Real, Eigen::Dynamic, components> rows;
        rows.setZero(count, components);
        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const auto& point = quadrature.getPoint(q);
          const Real weight = qf.getWeight(q) * point.getDistortion();
          const auto& inverse = point.getJacobianInverse();
          const auto density = cell.getKernel(m_state, q, inverse).getResidual();
          m_basis.setPoint(q, inverse);
          if constexpr (IsMass)
            rows.noalias() += (weight * density.mass) * m_basis.getValues();
          else
          {
            rows.noalias() += (weight * m_basis.getValues()) * density.source.transpose();
            rows.noalias() +=
              weight * m_basis.getGradients() * density.stress.transpose();
          }
        }
        m_vector = rows.template reshaped<Eigen::RowMajor>();
      }

      State m_state;
      std::reference_wrapper<const Test> m_test;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      std::tuple<ReferenceFluidCell<2>, ReferenceFluidCell<3>> m_cells;
      TabulatedBasis m_basis;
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
        const auto& trialElement = m_trial.get().getFiniteElementSpace().getFiniteElement(
          polytope.getDimension(), polytope.getIndex());
        const auto& testElement = m_test.get().getFiniteElementSpace().getFiniteElement(
          polytope.getDimension(), polytope.getIndex());
        constexpr int trialComponents = IsPressure ? 1 : D;
        constexpr int testComponents = IsMass ? 1 : D;
        const Eigen::Index ntr = trialElement.getCount();
        const Eigen::Index count = testElement.getCount() / testComponents;
        m_trialBasis.setFormula(trialElement, qf);
        m_testBasis.setFormula(testElement, qf);
        auto& cell = std::get<ReferenceFluidCell<D>>(m_cells);
        cell.setPolytope(m_state, polytope, qf);

        // Column tr * testComponents + c holds the entries of the trial function
        // tr against the test functions phi_a e_c.
        m_columns.setZero(count, ntr * testComponents);
        m_sources.resize(1, ntr * testComponents);
        m_stresses.resize(D, ntr * testComponents);
        for (size_t q = 0; q < quadrature.getSize(); ++q)
        {
          const auto& point = quadrature.getPoint(q);
          const Real weight = qf.getWeight(q) * point.getDistortion();
          const auto& inverse = point.getJacobianInverse();
          const auto kernel = cell.getKernel(m_state, q, inverse);
          m_trialBasis.setPoint(q, inverse);
          m_testBasis.setPoint(q, inverse);

          for (Eigen::Index tr = 0; tr < ntr; ++tr)
          {
            const Real phi = m_trialBasis.getValues()(tr / trialComponents);
            typename Kernel::Density density;
            if constexpr (IsPressure)
              density = kernel.getPressureTangent(phi);
            else
            {
              typename Kernel::Vector value = Kernel::Vector::Zero();
              typename Kernel::Matrix derivative = Kernel::Matrix::Zero();
              value(tr % D) = phi;
              derivative.row(tr % D) = m_trialBasis.getGradients().row(tr / D);
              density = m_field == Field::Velocity
                ? kernel.getVelocityTangent(value, derivative)
                : kernel.getDisplacementTangent(value, derivative);
            }
            if constexpr (IsMass)
              m_sources(tr) = weight * density.mass;
            else
            {
              m_sources.template segment<D>(tr * D) = weight * density.source;
              m_stresses.template middleCols<D>(tr * D) =
                weight * density.stress.transpose();
            }
          }

          m_columns.noalias() += m_testBasis.getValues() * m_sources;
          if constexpr (!IsMass)
            m_columns.noalias() += m_testBasis.getGradients() * m_stresses;
        }

        m_matrix.resize(count * testComponents, ntr);
        for (Eigen::Index a = 0; a < count; ++a)
        {
          for (Eigen::Index c = 0; c < testComponents; ++c)
          {
            for (Eigen::Index tr = 0; tr < ntr; ++tr)
            {
              m_matrix(a * testComponents + c, tr) =
                m_columns(a, tr * testComponents + c);
            }
          }
        }
      }

      State m_state;
      Field m_field;
      std::reference_wrapper<const Trial> m_trial;
      std::reference_wrapper<const Test> m_test;
      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      std::tuple<ReferenceFluidCell<2>, ReferenceFluidCell<3>> m_cells;
      TabulatedBasis m_trialBasis;
      TabulatedBasis m_testBasis;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> m_columns;
      Eigen::Matrix<Real, 1, Eigen::Dynamic> m_sources;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> m_stresses;
      Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_matrix;
  };
}

#endif

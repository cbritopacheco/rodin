/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_HEART_VMSCONVECTIONINTEGRATOR_H
#define RODIN_EXAMPLES_HEART_VMSCONVECTIONINTEGRATOR_H

/**
 * @file VMSConvectionIntegrator.h
 * @brief Dynamic projected-VMS convective stabilization integrators.
 *
 * This file defines custom cell integrators for the convection and the grad-div term
 * of the Navier--Stokes equations. SplitSubscales.h holds these terms together with
 * the others of the step; StabilizedFlowTest compares the two.
 *
 * The stabilized weak contribution implemented here is:
 *
 * @f[
 *   \sum_K
 *   \int_K
 *     \tau_K \rho^2
 *     \left(
 *       (\nabla u_h^{n+1})a
 *       -
 *       \Pi_h[(\nabla u_h^n)a]
 *       -
 *       \frac{1}{\Delta t} u_h^{\prime,n}
 *     \right)
 *     \cdot
 *     \bigl((\nabla v_h)a\bigr)
 *   \, dx ,
 * @f]
 *
 * with the frozen convective velocity @f$a@f$. The bilinear integrator holds
 * the first term and the linear integrator, which is subtracted, the others.
 * This is @f$-\rho\,u_h^{\prime,n+1}\cdot(\nabla v_h)a@f$ for the dynamic
 * subscale
 *
 * @f[
 *   u_h^{\prime,n+1}
 *   =
 *   \tau_K \rho
 *   \left(
 *     \frac{1}{\Delta t} u_h^{\prime,n}
 *     -
 *     (\nabla u_h^{n+1})a
 *     +
 *     \Pi_h[(\nabla u_h^n)a]
 *   \right),
 *   \qquad
 *   \tau_K = \frac{\texttt{vmsScale}}{\rho/\Delta t+\rho/\tau_1}.
 * @f]
 *
 * The caller owns @f$u_h^{\prime,n}@f$ and updates it after the flow solve.
 * The subscale is orthogonal to the finite element space: store it per cell or
 * per quadrature point, because its projection onto that space vanishes.
 *
 * This implementation is intentionally specialized:
 *
 * - cell integrals in the mesh spatial dimension,
 * - vector-valued velocity fields whose basis functions provide Jacobians,
 * - explicit frozen convective velocity @f$u_h^n@f$,
 * - projected stabilization parameter @f$\tau_K@f$,
 * - local stabilization length @f$h_K = |K|^{1/d}@f$ for cell dimension
 *   @f$d@f$, computed outside this header as part of @f$\tau_K@f$.
 *
 * The integrators below do not implement a full residual-based VMS
 * Navier--Stokes method. They implement only two projected terms, one by one:
 * the convective one and the grad-div one (VMSGradDiv*). The advection velocity,
 * projected convective acceleration, projected tau, and dynamic subscale are treated
 * as already known fields. Consequently this contribution is suitable as a lagged
 * Oseen/Picard stabilization term. If it is used inside a Newton solve, it should be
 * understood as a frozen stabilization contribution unless the caller also
 * differentiates these external projected fields.
 */

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <stdexcept>

#include <Eigen/Dense>

#include <Rodin/Geometry.h>
#include <Rodin/Math/SpatialVector.h>
#include <Rodin/QF/QuadratureFormula.h>
#include <Rodin/Variational.h>

#include "PETSc/PDEs/TabulatedBasis.h"

namespace Rodin::Examples::Heart
{
  /**
   * @brief Cell integrator for the bilinear projected-VMS convective term.
   *
   * This class adds streamline-oriented dissipation in the direction of the
   * frozen velocity @f$u_h^n@f$. For @f$\tau_K \ge 0@f$, the square case
   * satisfies:
   *
   * @f[
   *   A_K(w_h,w_h)
   *   =
   *   \int_K
   *     \tau_K \rho^2
   *     \left|(\nabla w_h)u_h^n\right|^2
   *   \, dx
   *   \ge 0 .
   * @f]
   *
   * Thus the term damps unresolved convective derivatives without adding
   * isotropic viscosity. It is not a pressure, divergence, or viscous residual
   * stabilization.
   *
   * This assembles:
   *
   * @f[
   *   A_K(u_h, v_h)
   *   =
   *   \int_K
   *     \tau_K \rho^2
   *     \bigl((\nabla u_h)u_h^n\bigr)
   *     \cdot
   *     \bigl((\nabla v_h)u_h^n\bigr)
   *   \, dx .
   * @f]
   *
   * For vector basis functions @f$\Phi_a@f$ and @f$\Psi_b@f$, the local entry is:
   *
   * @f[
   *   A_{ba}
   *   =
   *   \int_K
   *     \tau_K \rho^2
   *     \left((\nabla \Phi_a)u_h^n\right)
   *     \cdot
   *     \left((\nabla \Psi_b)u_h^n\right)
   *   \, dx .
   * @f]
   *
   * The implementation is finite-element-order independent for vector finite
   * elements whose basis functions expose a Jacobian. Local entries are formed
   * directly from @f$(\nabla \Phi_a)u_h^n@f$ rather than by assuming a scalar
   * P2 block structure.
   *
   * @tparam TrialFunction Trial velocity field type.
   * @tparam TestFunction Test velocity field type.
   * @tparam OldVelocity Frozen convective velocity field type.
   * @tparam ProjectedTau Projected stabilization parameter field type.
   */
  template <class TrialFunction, class TestFunction, class OldVelocity,
    class ProjectedTau>
  class VMSConvectionBilinearIntegrator final
    : public Variational::LocalBilinearFormIntegratorBase<
        typename TrialFunction::ScalarType>
  {
    public:
      using ScalarType = typename TrialFunction::ScalarType;
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructor.
       *
       * @param[in] u Trial velocity @f$u_h@f$.
       * @param[in] v Test velocity @f$v_h@f$.
       * @param[in] uOld Frozen convective velocity @f$u_h^n@f$.
       * @param[in] rho Fluid density @f$\rho@f$.
       * @param[in] tau Projected stabilization parameter @f$\tau_K@f$.
       */
      VMSConvectionBilinearIntegrator(const TrialFunction& u, const TestFunction& v,
        const OldVelocity& uOld, const ProjectedTau& tau, ScalarType rho)
        : Parent(u.getLeaf(), v.getLeaf()),
          m_u(u),
          m_v(v),
          m_uOld(uOld),
          m_tau(tau),
          m_polytope(nullptr),
          m_rho(rho)
      {}

      VMSConvectionBilinearIntegrator(const VMSConvectionBilinearIntegrator&) = default;

      VMSConvectionBilinearIntegrator(VMSConvectionBilinearIntegrator&&) = default;

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Builds the local matrix on one cell.
       */
      VMSConvectionBilinearIntegrator& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const auto geometry = polytope.getGeometry();
        const auto idx = polytope.getIndex();

        const auto& trialFES = m_u.getFiniteElementSpace();
        const auto& testFES = m_v.getFiniteElementSpace();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);

        const size_t ntr = m_u.getDOFs(polytope);
        const size_t nte = m_v.getDOFs(polytope);
        const size_t vdim = trialFES.getVectorDimension();

        if (vdim == 0 || vdim != testFES.getVectorDimension())
        {
          throw std::runtime_error(
            "VMSConvectionBilinearIntegrator expects matching vector-valued spaces.");
        }

        if (ntr != trialFE.getCount() || nte != testFE.getCount())
        {
          throw std::runtime_error(
            "VMSConvectionBilinearIntegrator expects element-local DOFs to match "
            "finite-element basis count.");
        }

        /*
         * Conservative quadrature choice for
         *
         *   tau (grad Phi uOld) . (grad Psi uOld).
         *
         * The tau field is often projected from a non-polynomial expression,
         * so exactness is not guaranteed. This still integrates the polynomial
         * part of the lagged convective stabilization without the old P2
         * underintegration.
         */
        const size_t uOldOrder = getFunctionOrder(m_uOld, polytope, trialFE.getOrder());
        const size_t tauOrder = getFunctionOrder(m_tau, polytope, size_t(0));
        const size_t qOrder = tauOrder + derivativeOrder(trialFE.getOrder()) +
          derivativeOrder(testFE.getOrder()) + 2 * uOldOrder;

        const auto& qf = QF::QuadratureFormula::get(qOrder, geometry);

        const auto& q = polytope.getQuadrature(qf);

        m_trial.setFormula(trialFE, qf);
        m_test.setFormula(testFE, qf);
        // Both factors act on one component, so the block is the same for each.
        m_block.setZero(
          static_cast<Eigen::Index>(nte / vdim), static_cast<Eigen::Index>(ntr / vdim));

        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const Variational::IntegrationPoint ip(p, &qf, qp);

          const ScalarType wdet =
            static_cast<ScalarType>(qf.getWeight(qp) * p.getDistortion());

          const auto Jinv = p.getJacobianInverse();
          const auto uOld = m_uOld.getValue(ip);
          const auto tau = m_tau.getValue(ip);

          if (uOld.size() != d)
          {
            throw std::runtime_error("VMSConvectionBilinearIntegrator expects the frozen "
                                     "velocity dimension to match the cell dimension.");
          }

          // Derivatives along the frozen velocity of the scalar basis.
          m_trial.setPoint(qp, Jinv);
          m_test.setPoint(qp, Jinv);
          m_trialDerivative.setZero(m_trial.getCount());
          m_testDerivative.setZero(m_test.getCount());
          for (size_t j = 0; j < d; ++j)
          {
            const auto component = uOld(static_cast<std::uint8_t>(j));
            m_trialDerivative += component * m_trial.getGradients().col(j);
            m_testDerivative += component * m_test.getGradients().col(j);
          }
          m_block.noalias() += (wdet * tau * m_rho * m_rho) * m_testDerivative *
            m_trialDerivative.transpose();
        }

        m_mat.setZero(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));
        for (Eigen::Index b = 0; b < m_block.rows(); ++b)
        {
          for (Eigen::Index a = 0; a < m_block.cols(); ++a)
          {
            for (size_t c = 0; c < vdim; ++c)
              m_mat(b * vdim + c, a * vdim + c) = m_block(b, a);
          }
        }

        return *this;
      }

      ScalarType integrate(size_t trial, size_t test) final override
      {
        return m_mat(static_cast<Eigen::Index>(test), static_cast<Eigen::Index>(trial));
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      VMSConvectionBilinearIntegrator* copy() const noexcept final override
      {
        return new VMSConvectionBilinearIntegrator(*this);
      }

    private:
      static size_t derivativeOrder(size_t order) noexcept
      {
        return order == 0 ? 0 : order - 1;
      }

      template <class Function>
      static size_t getFunctionOrder(
        const Function& f, const Geometry::Polytope& polytope, size_t fallback)
      {
        if constexpr (requires { f.getOrder(polytope); })
        {
          const auto order = f.getOrder(polytope);
          if (order.has_value())
            return *order;
        }
        return fallback;
      }

      const TrialFunction& m_u;
      const TestFunction& m_v;
      const OldVelocity& m_uOld;
      const ProjectedTau& m_tau;

      const Geometry::Polytope* m_polytope;
      ScalarType m_rho;

      TabulatedBasis m_trial;
      TabulatedBasis m_test;
      TabulatedBasis::Values m_trialDerivative;
      TabulatedBasis::Values m_testDerivative;
      Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic> m_block;
      Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_mat;
  };

  /**
   * @brief Cell integrator for the grad-div (continuity) stabilization.
   *
   * Assembles the symmetric positive-semidefinite term
   *
   * @f[
   *   C_K(u_h, v_h)
   *   =
   *   \int_K \tau_C\,(\nabla\cdot u_h)(\nabla\cdot v_h)\, dx ,
   * @f]
   *
   * with a projected, element-local parameter @f$\tau_C@f$ (units of dynamic
   * viscosity, e.g. @f$\tau_C = \gamma\,\rho\,|u_h^n|\,h_K@f$).
   *
   * This is the consistent VMS continuity / "div-u" stabilization for an
   * inf-sup STABLE velocity-pressure pair (Taylor-Hood @f$P_2/P_1@f$): it
   * vanishes identically for divergence-free solutions, so it only improves
   * mass conservation and damps the spurious pressure component, without
   * changing the consistent solution.  For @f$\tau_C \ge 0@f$,
   * @f$C_K(u_h,u_h) = \int_K \tau_C (\nabla\cdot u_h)^2 \ge 0@f$.
   *
   * IMPORTANT: this is NOT a pressure-gradient (PSPG / "grad-p") term.  It is
   * NOT an inf-sup remedy and must not be used to stabilize equal-order
   * (e.g. @f$P_1/P_1@f$) pairs.  For Taylor-Hood it is exactly the right
   * additional stabilization; for equal-order one would instead need a PSPG
   * term @f$\int \tau_M \nabla q\cdot R_M@f$, which is unnecessary here.
   *
   * The local entry for vector basis functions @f$\Phi_a, \Psi_b@f$ is
   *
   * @f[
   *   C_{ba}
   *   =
   *   \int_K \tau_C\,(\nabla\cdot\Phi_a)(\nabla\cdot\Psi_b)\, dx ,
   * @f]
   *
   * with @f$\nabla\cdot\Phi = \sum_c (\hat\nabla\Phi\,J^{-1})_{cc}@f$.
   *
   * @tparam TrialFunction Trial velocity field type.
   * @tparam TestFunction Test velocity field type.
   * @tparam ProjectedTauC Projected grad-div parameter field type.
   */
  template <class TrialFunction, class TestFunction, class ProjectedTauC>
  class VMSGradDivBilinearIntegrator final
    : public Variational::LocalBilinearFormIntegratorBase<
        typename TrialFunction::ScalarType>
  {
    public:
      using ScalarType = typename TrialFunction::ScalarType;
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructor.
       *
       * @param[in] u Trial velocity @f$u_h@f$.
       * @param[in] v Test velocity @f$v_h@f$.
       * @param[in] tauC Projected grad-div parameter @f$\tau_C@f$.
       */
      VMSGradDivBilinearIntegrator(
        const TrialFunction& u, const TestFunction& v, const ProjectedTauC& tauC)
        : Parent(u.getLeaf(), v.getLeaf()),
          m_u(u),
          m_v(v),
          m_tauC(tauC),
          m_polytope(nullptr)
      {}

      VMSGradDivBilinearIntegrator(const VMSGradDivBilinearIntegrator&) = default;

      VMSGradDivBilinearIntegrator(VMSGradDivBilinearIntegrator&&) = default;

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      VMSGradDivBilinearIntegrator& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const auto geometry = polytope.getGeometry();
        const auto idx = polytope.getIndex();

        const auto& trialFES = m_u.getFiniteElementSpace();
        const auto& testFES = m_v.getFiniteElementSpace();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);

        const size_t ntr = m_u.getDOFs(polytope);
        const size_t nte = m_v.getDOFs(polytope);
        const size_t vdim = trialFES.getVectorDimension();

        if (vdim == 0 || vdim != testFES.getVectorDimension())
        {
          throw std::runtime_error(
            "VMSGradDivBilinearIntegrator expects matching vector-valued spaces.");
        }

        if (vdim != d)
        {
          throw std::runtime_error("VMSGradDivBilinearIntegrator expects vector "
                                   "dimension to match the cell dimension.");
        }

        if (ntr != trialFE.getCount() || nte != testFE.getCount())
        {
          throw std::runtime_error("VMSGradDivBilinearIntegrator expects element-local "
                                   "DOFs to match finite-element basis count.");
        }

        const size_t tauOrder = getFunctionOrder(m_tauC, polytope, size_t(0));
        const size_t qOrder = tauOrder + derivativeOrder(trialFE.getOrder()) +
          derivativeOrder(testFE.getOrder());

        const auto& qf = QF::QuadratureFormula::get(qOrder, geometry);

        const auto& q = polytope.getQuadrature(qf);

        m_trial.setFormula(trialFE, qf);
        m_test.setFormula(testFE, qf);
        m_trialDivergence.resize(static_cast<Eigen::Index>(ntr));
        m_testDivergence.resize(static_cast<Eigen::Index>(nte));
        m_mat.setZero(static_cast<Eigen::Index>(nte), static_cast<Eigen::Index>(ntr));

        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const Variational::IntegrationPoint ip(p, &qf, qp);

          const ScalarType wdet =
            static_cast<ScalarType>(qf.getWeight(qp) * p.getDistortion());

          const auto Jinv = p.getJacobianInverse();
          const ScalarType tauC = m_tauC.getValue(ip);

          m_trial.setPoint(qp, Jinv);
          m_test.setPoint(qp, Jinv);
          for (size_t a = 0; a < ntr; ++a)
            m_trialDivergence(a) = m_trial.getGradients()(a / vdim, a % vdim);
          for (size_t b = 0; b < nte; ++b)
            m_testDivergence(b) = m_test.getGradients()(b / vdim, b % vdim);
          m_mat.noalias() +=
            (wdet * tauC) * m_testDivergence * m_trialDivergence.transpose();
        }

        return *this;
      }

      ScalarType integrate(size_t trial, size_t test) final override
      {
        return m_mat(static_cast<Eigen::Index>(test), static_cast<Eigen::Index>(trial));
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      VMSGradDivBilinearIntegrator* copy() const noexcept final override
      {
        return new VMSGradDivBilinearIntegrator(*this);
      }

    private:
      static size_t derivativeOrder(size_t order) noexcept
      {
        return order == 0 ? 0 : order - 1;
      }

      template <class Function>
      static size_t getFunctionOrder(
        const Function& f, const Geometry::Polytope& polytope, size_t fallback)
      {
        if constexpr (requires { f.getOrder(polytope); })
        {
          const auto order = f.getOrder(polytope);
          if (order.has_value())
            return *order;
        }
        return fallback;
      }

      const TrialFunction& m_u;
      const TestFunction& m_v;
      const ProjectedTauC& m_tauC;

      const Geometry::Polytope* m_polytope;

      TabulatedBasis m_trial;
      TabulatedBasis m_test;
      TabulatedBasis::Values m_trialDivergence;
      TabulatedBasis::Values m_testDivergence;
      Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> m_mat;
  };

  /**
   * @brief Linear (projection-subtraction) part of the orthogonal grad-div /
   *        pressure-subscale stabilization.
   *
   * Pairs with VMSGradDivBilinearIntegrator to realize the ORTHOGONAL
   * (Codina OSS) div-u stabilization
   *
   * @f[
   *   \int_K \tau_C\,\bigl(P_h^\perp(\nabla\cdot u_h)\bigr)(\nabla\cdot v_h)
   *   =
   *   \underbrace{\int_K \tau_C(\nabla\cdot u_h)(\nabla\cdot v_h)}_{\text{bilinear}}
   *   -
   *   \underbrace{\int_K \tau_C\,\xi\,(\nabla\cdot v_h)}_{\text{this term}},
   * @f]
   *
   * where @f$\xi = \Pi_h(\nabla\cdot u_h)@f$ is the (lagged) finite-element
   * projection of the velocity divergence onto the pressure space, supplied as
   * @c ProjectedDiv.  Here @f$\tau_C = \rho\,\tau_2@f$ with the continuity
   * parameter @f$\tau_2 = (h/k^2)^2/(c_1\tau_1)@f$.  The pressure subscale is
   * @f$\tilde p = -\tau_C\,P_h^\perp(\nabla\cdot u_h)@f$.
   *
   * In the global residual this term appears with a MINUS sign:
   * @code - VMSGradDivLinearIntegrator(...) @endcode
   *
   * @tparam TestFunction Test velocity field type.
   * @tparam ProjectedDiv Projected divergence field type (scalar).
   * @tparam ProjectedTauC Projected grad-div parameter field type (scalar).
   */
  template <class TestFunction, class ProjectedDiv, class ProjectedTauC>
  class VMSGradDivLinearIntegrator final
    : public Variational::LinearFormIntegratorBase<typename TestFunction::ScalarType>
  {
    public:
      using ScalarType = typename TestFunction::ScalarType;
      using Parent = Variational::LinearFormIntegratorBase<ScalarType>;

      VMSGradDivLinearIntegrator(
        const TestFunction& v, const ProjectedDiv& xi, const ProjectedTauC& tauC)
        : Parent(v.getLeaf()),
          m_v(v),
          m_xi(xi),
          m_tauC(tauC),
          m_polytope(nullptr)
      {}

      VMSGradDivLinearIntegrator(const VMSGradDivLinearIntegrator&) = default;
      VMSGradDivLinearIntegrator(VMSGradDivLinearIntegrator&&) = default;

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      VMSGradDivLinearIntegrator& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const auto geometry = polytope.getGeometry();
        const auto idx = polytope.getIndex();

        const auto& fes = m_v.getFiniteElementSpace();
        const auto& fe = fes.getFiniteElement(d, idx);

        const size_t nte = m_v.getDOFs(polytope);
        const size_t vdim = fes.getVectorDimension();

        if (vdim == 0)
        {
          throw std::runtime_error(
            "VMSGradDivLinearIntegrator expects a vector-valued test space.");
        }
        if (vdim != d)
        {
          throw std::runtime_error("VMSGradDivLinearIntegrator expects vector dimension "
                                   "to match the cell dimension.");
        }
        if (nte != fe.getCount())
        {
          throw std::runtime_error("VMSGradDivLinearIntegrator expects element-local "
                                   "DOFs to match finite-element basis count.");
        }

        const size_t tauOrder = getFunctionOrder(m_tauC, polytope, size_t(0));
        const size_t xiOrder = getFunctionOrder(m_xi, polytope, size_t(0));
        const size_t qOrder = tauOrder + xiOrder + derivativeOrder(fe.getOrder());

        const auto& qf = QF::QuadratureFormula::get(qOrder, geometry);

        const auto& q = polytope.getQuadrature(qf);

        m_test.setFormula(fe, qf);
        m_vec.setZero(static_cast<Eigen::Index>(nte));

        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const Variational::IntegrationPoint ip(p, &qf, qp);

          const ScalarType wdet =
            static_cast<ScalarType>(qf.getWeight(qp) * p.getDistortion());

          const auto Jinv = p.getJacobianInverse();
          const ScalarType tauC = m_tauC.getValue(ip);
          const ScalarType xi = m_xi.getValue(ip);
          const ScalarType c = tauC * xi;

          m_test.setPoint(qp, Jinv);
          for (size_t b = 0; b < nte; ++b)
          {
            m_vec(static_cast<Eigen::Index>(b)) +=
              wdet * c * m_test.getGradients()(b / vdim, b % vdim);
          }
        }

        return *this;
      }

      ScalarType integrate(size_t local) final override
      {
        return m_vec(static_cast<Eigen::Index>(local));
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      VMSGradDivLinearIntegrator* copy() const noexcept final override
      {
        return new VMSGradDivLinearIntegrator(*this);
      }

    private:
      static size_t derivativeOrder(size_t order) noexcept
      {
        return order == 0 ? 0 : order - 1;
      }

      template <class Function>
      static size_t getFunctionOrder(
        const Function& f, const Geometry::Polytope& polytope, size_t fallback)
      {
        if constexpr (requires { f.getOrder(polytope); })
        {
          const auto order = f.getOrder(polytope);
          if (order.has_value())
            return *order;
        }
        return fallback;
      }

      const TestFunction& m_v;
      const ProjectedDiv& m_xi;
      const ProjectedTauC& m_tauC;

      const Geometry::Polytope* m_polytope;

      TabulatedBasis m_test;
      Math::Vector<ScalarType> m_vec;
  };

  /**
   * @brief Cell integrator for the linear projected-VMS convective term.
   *
   * This class provides the explicit/source part paired with
   * VMSConvectionBilinearIntegrator. It represents the finite-element
   * projection and dynamic subscale correction that is subtracted from the
   * bilinear convective stabilization in the global residual.
   *
   * This assembles the right-hand-side-like term:
   *
   * @f[
   *   L_K(v_h)
   *   =
   *   \int_K
   *     \tau_K \rho^2
   *     \left(
   *       u_h^{proj}
   *       +
   *       \frac{1}{\Delta t} u_h^{\prime,n}
   *     \right)
   *     \cdot
   *     \bigl((\nabla v_h)u_h^n\bigr)
   *   \, dx .
   * @f]
   *
   * In the global variational expression this term is intended to appear with
   * a minus sign:
   *
   * @code
   * - VMSConvectionLinearIntegrator(...)
   * @endcode
   *
   * Therefore the total VMS contribution is:
   *
   * @f[
   *   A_K(u_h,v_h) - L_K(v_h).
   * @f]
   *
   * With the documented subscale update, this makes the stabilization act on
   * the projected fine-scale part of the convective acceleration. If
   * @f$u_h = u_h^n@f$ and the dynamic history is zero, the projected component
   * cancels the matching part of the bilinear term, leaving only the
   * orthogonal convective correction.
   *
   * @tparam TestFunction Test velocity field type.
   * @tparam OldSubScale Dynamic subscale field type.
   * @tparam OldVelocity Frozen convective velocity field type.
   * @tparam ProjectedVelocity Projected convective acceleration type.
   * @tparam ProjectedTau Projected stabilization parameter field type.
   */
  template <class TestFunction, class OldSubScale, class OldVelocity,
    class ProjectedVelocity, class ProjectedTau>
  class VMSConvectionLinearIntegrator final
    : public Variational::LinearFormIntegratorBase<typename TestFunction::ScalarType>
  {
    public:
      using ScalarType = typename TestFunction::ScalarType;
      using Parent = Variational::LinearFormIntegratorBase<ScalarType>;

      /**
       * @brief Constructor.
       *
       * @param[in] v Test velocity @f$v_h@f$.
       * @param[in] subOld Dynamic subscale @f$u_h^{\prime,n}@f$ of the previous step.
       * @param[in] uOld Frozen convective velocity @f$u_h^n@f$.
       * @param[in] uProj Projected convective acceleration
       *                  @f$\Pi_h[(\nabla u_h^n)u_h^n]@f$.
       * @param[in] rho Fluid density @f$\rho@f$.
       * @param[in] tau Projected stabilization parameter @f$\tau_K@f$.
       */
      VMSConvectionLinearIntegrator(const TestFunction& v, const OldSubScale& subOld,
        const OldVelocity& uOld, const ProjectedVelocity& uProj, const ProjectedTau& tau,
        ScalarType rho, ScalarType dt)
        : Parent(v.getLeaf()),
          m_v(v),
          m_sub(subOld),
          m_uOld(uOld),
          m_uProj(uProj),
          m_tau(tau),
          m_polytope(nullptr),
          m_rho(rho),
          m_dt(dt)
      {}

      VMSConvectionLinearIntegrator(const VMSConvectionLinearIntegrator&) = default;

      VMSConvectionLinearIntegrator(VMSConvectionLinearIntegrator&&) = default;

      const Geometry::Polytope& getPolytope() const final override
      {
        assert(m_polytope);
        return *m_polytope;
      }

      /**
       * @brief Builds the local vector on one cell.
       */
      VMSConvectionLinearIntegrator& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = &polytope;

        const size_t d = polytope.getDimension();
        const auto geometry = polytope.getGeometry();
        const auto idx = polytope.getIndex();

        const auto& fes = m_v.getFiniteElementSpace();
        const auto& fe = fes.getFiniteElement(d, idx);

        const size_t nte = m_v.getDOFs(polytope);
        const size_t vdim = fes.getVectorDimension();

        if (vdim == 0)
        {
          throw std::runtime_error(
            "VMSConvectionLinearIntegrator expects a vector-valued test space.");
        }

        if (nte != fe.getCount())
        {
          throw std::runtime_error("VMSConvectionLinearIntegrator expects element-local "
                                   "DOFs to match finite-element basis count.");
        }

        /*
         * Conservative quadrature choice for
         *
         *   tau rho^2 (uProj + subScale / dt) . ((grad Psi) uOld).
         *
         * The projected fields can be polynomial, while tau is usually a
         * projected representation of a non-polynomial expression.
         */
        const size_t uOldOrder = getFunctionOrder(m_uOld, polytope, fe.getOrder());
        const size_t tauOrder = getFunctionOrder(m_tau, polytope, size_t(0));
        const size_t projOrder = getFunctionOrder(m_uProj, polytope, uOldOrder);
        const size_t subOrder = getFunctionOrder(m_sub, polytope, projOrder);
        const size_t coefficientOrder = std::max(tauOrder + projOrder, subOrder);
        const size_t qOrder =
          coefficientOrder + derivativeOrder(fe.getOrder()) + uOldOrder;

        const auto& qf = QF::QuadratureFormula::get(qOrder, geometry);

        const auto& q = polytope.getQuadrature(qf);

        m_test.setFormula(fe, qf);
        m_vec.setZero(static_cast<Eigen::Index>(nte));

        Math::SpatialVector<ScalarType> coefficient(static_cast<std::uint8_t>(vdim));

        for (size_t qp = 0; qp < q.getSize(); ++qp)
        {
          const auto& p = q.getPoint(qp);
          const Variational::IntegrationPoint ip(p, &qf, qp);

          const ScalarType wdet =
            static_cast<ScalarType>(qf.getWeight(qp) * p.getDistortion());

          const auto Jinv = p.getJacobianInverse();
          const auto uOld = m_uOld.getValue(ip);
          const auto uProj = m_uProj.getValue(ip);
          const auto subScale = m_sub.getValue(ip);
          const auto tau = m_tau.getValue(ip);

          if (uOld.size() != d)
          {
            throw std::runtime_error("VMSConvectionLinearIntegrator expects the frozen "
                                     "velocity dimension to match the cell dimension.");
          }

          /*
           * Derivative of the scalar test basis along the frozen velocity.
           */
          m_test.setPoint(qp, Jinv);
          m_testDerivative.setZero(m_test.getCount());
          for (size_t j = 0; j < d; ++j)
          {
            m_testDerivative +=
              uOld(static_cast<std::uint8_t>(j)) * m_test.getGradients().col(j);
          }

          for (size_t c = 0; c < vdim; ++c)
          {
            coefficient(static_cast<std::uint8_t>(c)) = tau * m_rho *
              (uProj(static_cast<std::uint8_t>(c)) +
                1. / m_dt * subScale(static_cast<std::uint8_t>(c)));
          }

          for (size_t b = 0; b < nte; ++b)
          {
            /*
             * Local vector-basis entry:
             *
             *   int_K tau rho^2
             *     (uProj + sub / dt)
             *     ·
             *     ((grad Psi_b) uOld).
             *
             * The global expression should subtract this integrator.
             */
            m_vec(static_cast<Eigen::Index>(b)) += wdet * m_rho *
              coefficient(static_cast<std::uint8_t>(b % vdim)) *
              m_testDerivative(b / vdim);
          }
        }

        return *this;
      }

      ScalarType integrate(size_t local) final override
      {
        return m_vec(static_cast<Eigen::Index>(local));
      }

      Geometry::Region getRegion() const final override
      {
        return Geometry::Region::Cells;
      }

      VMSConvectionLinearIntegrator* copy() const noexcept final override
      {
        return new VMSConvectionLinearIntegrator(*this);
      }

    private:
      static size_t derivativeOrder(size_t order) noexcept
      {
        return order == 0 ? 0 : order - 1;
      }

      template <class Function>
      static size_t getFunctionOrder(
        const Function& f, const Geometry::Polytope& polytope, size_t fallback)
      {
        if constexpr (requires { f.getOrder(polytope); })
        {
          const auto order = f.getOrder(polytope);
          if (order.has_value())
            return *order;
        }
        return fallback;
      }

      const TestFunction& m_v;
      const OldSubScale& m_sub;
      const OldVelocity& m_uOld;
      const ProjectedVelocity& m_uProj;
      const ProjectedTau& m_tau;

      const Geometry::Polytope* m_polytope;
      ScalarType m_rho;
      ScalarType m_dt;

      TabulatedBasis m_test;
      TabulatedBasis::Values m_testDerivative;
      Math::Vector<ScalarType> m_vec;
  };
}

#endif

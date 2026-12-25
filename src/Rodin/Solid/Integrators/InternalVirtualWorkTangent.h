/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2025.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file InternalVirtualWorkTangent.h
 * @brief Tangent integrators for the internal virtual work in hyperelastic
 * formulations (pure displacement and mixed displacement-pressure), written
 * in terms of the first Piola-Kirchhoff stress.
 *
 * The pure-displacement formulation has the following tangent block.
 * @f[
 *   D(\delta W^{\text{int}})[\Delta\mathbf{u}, \mathbf{v}]
 *     = \int_{\Omega_0} D\mathbf{P}[\nabla_0 \Delta\mathbf{u}]
 *       : \nabla_0 \mathbf{v} \, dX
 * @f]
 *
 * Mixed u-p formulation with @f$ \mathbf{P} = \mathbf{P}_{\text{iso}} +
 * p\,J\,\mathbf{F}^{-T} @f$. Each block of the Newton matrix
 * @f[
 *   \begin{pmatrix} K_{uu} & K_{up} \\ K_{pu} & 0 \end{pmatrix}
 * @f]
 * is a separate integrator bound to its own (trial, test) pair, so that the
 * blockwise Problem assembly routes it to the correct rows and columns:
 * - @f$ K_{uu} @f$: InternalVirtualWorkTangent(law, u, v, displacement, pressure)
 * - @f$ K_{up} @f$: InternalVirtualWorkTangentUP(p, v, displacement)
 * - @f$ K_{pu} @f$: InternalVirtualWorkTangentPU(u, q, displacement)
 */
#ifndef RODIN_SOLID_INTEGRATORS_INTERNALVIRTUALWORKTANGENT_H
#define RODIN_SOLID_INTEGRATORS_INTERNALVIRTUALWORKTANGENT_H

#include <algorithm>
#include <cassert>
#include <functional>
#include <type_traits>
#include <vector>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Alert/Raise.h"
#include "Rodin/Geometry/Point.h"
#include "Rodin/Math/Matrix.h"
#include "Rodin/Math/SpatialMatrix.h"
#include "Rodin/Math/SpatialVector.h"
#include "Rodin/Math/Vector.h"
#include "Rodin/QF/QuadratureFormula.h"
#include "Rodin/Types.h"
#include "Rodin/Variational/BilinearFormIntegrator.h"
#include "Rodin/Variational/GridFunction.h"
#include "Rodin/Variational/IntegrationPoint.h"
#include "Rodin/Variational/Jacobian.h"
#include "Rodin/Variational/TestFunction.h"
#include "Rodin/Variational/TrialFunction.h"

#include "Rodin/Solid/Constitutive/HyperElasticLaw.h"
#include "Rodin/Solid/Kinematics/KinematicState.h"
#include "Rodin/Solid/Local/ConstitutivePoint.h"
#include "Rodin/Solid/Local/Input.h"

namespace Rodin::Solid
{

  /**
   * @brief Internal virtual work tangent integrator family.
   *
   * | Specialization | Description |
   * |----------------|-------------|
   * | @ref InternalVirtualWorkTangent "InternalVirtualWorkTangent<LawDerived, TrialFunctionType, TestFunctionType, DisplacementType>" | Displacement tangent for pure-displacement hyperelastic formulations. |
   * | @ref InternalVirtualWorkTangent "InternalVirtualWorkTangent<LawDerived, TrialFunctionType, TestFunctionType, DisplacementType, PressureType>" | Displacement-displacement tangent for mixed displacement-pressure formulations. |
   *
   * @tparam Args Constitutive law, trial/test functions, displacement state,
   *         and optional pressure state types selected by the specialization.
   */
  template <class... Args>
  class InternalVirtualWorkTangent;

  /**
   * @brief Displacement tangent (pure displacement formulation).
   *
   * @f[
   *   K^e_{ij} = \int_{K} D\mathbf{P}[\nabla_0 \phi_j] : \nabla_0 \phi_i \, dX
   * @f]
   *
   * # Architecture
   *
   * Cell binding selects a two- or three-dimensional instantiation of the same
   * quadrature algorithm. Two-dimensional contractions have fixed bounds;
   * three-dimensional contractions retain the generic loop. The finite element
   * supplies all local basis functions and their numbering.
   */
  template <class LawDerived, class TrialFunctionType, class TestFunctionType,
    class DisplacementType>
  class InternalVirtualWorkTangent<LawDerived, TrialFunctionType, TestFunctionType,
    DisplacementType>
    final : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /// @brief Constitutive law type.
      using LawType = LawDerived;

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
        "Solid::InternalVirtualWorkTangent expects a Rodin trial function.");
      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::InternalVirtualWorkTangent expects a Rodin test function.");

      /**
       * @brief Constructs the pure-displacement tangent integrator.
       * @param law The constitutive law
       * @param u The trial displacement function
       * @param v The test displacement function
       * @param displacement The current displacement state
       */
      InternalVirtualWorkTangent(const LawDerived& law, const TrialType& u,
        const TestType& v, const StateType& displacement)
        : Parent(u, v),
          m_law(law),
          m_trial(u),
          m_test(v),
          m_displacement(displacement),
          m_trialfes(u.getFiniteElementSpace()),
          m_testfes(v.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace()),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      InternalVirtualWorkTangent(const InternalVirtualWorkTangent& other)
        : Parent(other),
          m_law(other.m_law),
          m_trial(other.m_trial),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_trialfes(other.m_trialfes),
          m_testfes(other.m_testfes),
          m_statefes(other.m_statefes),
          m_quadOrder(other.m_quadOrder),
          m_input(other.m_input)
      {}

      /**
       * @brief Rebinds the displacement linearization point.
       * @param gf The new displacement state
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        m_statefes = std::cref(gf.getFiniteElementSpace());
        return *this;
      }

      /**
       * @brief Sets the quadrature order.
       * @param order The quadrature order, or zero for automatic selection
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Sets an auxiliary constitutive input callback.
       * @param input The callback invoked on each constitutive point
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setInput(InputFunction input)
      {
        m_input = std::move(input);
        return *this;
      }

      /**
       * @brief Sets the current polytope and assembles the element tangent.
       * @throws Alert::Exception If the cell dimension is not two or three.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      InternalVirtualWorkTangent& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;
        switch (polytope.getDimension())
        {
          case 2:
            compute<2>(polytope);
            break;
          case 3:
            compute<3>(polytope);
            break;
          default:
            Alert::MemberFunctionException(*this, __func__)
              << "Hyperelastic tangent integration requires dimension two or three."
              << Alert::Raise;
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
       * @brief Returns the current polytope.
       * @returns The current polytope.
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
        return Geometry::Region::Cells;
      }

      /**
       * @brief Polymorphically copies this tangent integrator.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      InternalVirtualWorkTangent* copy() const noexcept final override
      {
        return new InternalVirtualWorkTangent(*this);
      }

      /**
       * @brief Returns the stored constitutive law.
       * @returns The stored constitutive law.
       */
      const LawType& getLaw() const
      {
        return m_law;
      }

    private:
      /**
       * @brief Computes the cell tangent with fixed two-dimensional contraction bounds.
       *
       * The generic three-dimensional loop is retained because fully unrolling
       * its nine components can reduce throughput. Both instantiations use the
       * same constitutive actions and component accumulation order.
       *
       * @tparam Dimension Spatial dimension, two or three.
       * @param polytope Cell supplying quadrature and finite elements.
       */
      template <size_t Dimension>
      void compute(const Geometry::Polytope& polytope)
      {
        const size_t d = Dimension == 2 ? Dimension : polytope.getDimension();
        const Index idx = polytope.getIndex();
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const size_t vdim = Dimension == 2 ? Dimension : testFES.getVectorDimension();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);
        const size_t trialDofs = trialFE.getCount();
        const size_t testDofs = testFE.getCount();

        size_t effectiveOrder = m_quadOrder;
        if (effectiveOrder == 0)
        {
          const auto trialOrder = m_trial.get().getOrder(polytope);
          const auto testOrder = m_test.get().getOrder(polytope);
          const auto stateOrder = m_displacement.get().getOrder(polytope);
          if (!trialOrder || !testOrder || !stateOrder)
          {
            Alert::MemberFunctionException(*this, __func__)
              << "No automatic constitutive quadrature order is established. "
              << "Specify it with setQuadratureOrder()." << Alert::Raise;
          }
          effectiveOrder = 2 * std::max({*trialOrder, *testOrder, *stateOrder});
        }
        const auto& qf =
          QF::QuadratureFormula::get(effectiveOrder, polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const size_t nqp = quadrature.getSize();

        m_matrix.resize(testDofs, trialDofs);
        m_matrix.setZero();

        auto stateGradient = Variational::Jacobian(m_displacement.get());
        auto trialGradient = Variational::Jacobian(m_trial.get());
        trialGradient.setPolytope(polytope);
        auto testGradient = Variational::Jacobian(m_test.get());
        testGradient.setPolytope(polytope);

        for (size_t q = 0; q < nqp; ++q)
        {
          const auto& pt = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const ScalarType wq = qf.getWeight(q);

          const ScalarType distortion = pt.getDistortion();

          trialGradient.setIntegrationPoint(ip);
          testGradient.setIntegrationPoint(ip);
          const auto H = stateGradient.getValue(ip);

          KinematicState state(d);
          state.setDisplacementGradient(H);

          ConstitutivePoint cp(pt, state);
          cp.set<Tags::CellIndex>(idx);
          cp.set<Tags::QuadraturePointIndex>(q);

          if (m_input)
            m_input(cp);

          m_law.setConstitutivePoint(cp);

          m_testGradients.clear();
          for (size_t te = 0; te < testDofs; ++te)
            m_testGradients.push_back(testGradient.getBasis(te));

          for (size_t tr = 0; tr < trialDofs; ++tr)
          {
            const auto dF = trialGradient.getBasis(tr);

            Math::SpatialMatrix<ScalarType> dP;
            m_law.getMaterialTangent(dP, dF);

            // K_{te,tr} += w (A : grad du_tr) : grad v_te
            for (size_t te = 0; te < testDofs; ++te)
            {
              const auto& gradTest = m_testGradients[te];
              ScalarType val = 0;
              for (size_t c = 0; c < vdim; ++c)
              {
                for (size_t k = 0; k < d; ++k)
                  val += dP(c, k) * gradTest(c, k);
              }
              m_matrix(te, tr) += wq * distortion * val;
            }
          }
        }
      }

      /**
       * @brief Checks compatibility of the displacement and form spaces.
       * @param displacement Displacement field defining the kinematic state.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const auto& stateFES = displacement.getFiniteElementSpace();

        assert(&trialFES.getMesh() == &testFES.getMesh());
        assert(&stateFES.getMesh() == &testFES.getMesh());
        assert(trialFES.getVectorDimension() == testFES.getVectorDimension());
        assert(stateFES.getVectorDimension() == testFES.getVectorDimension());
        (void)trialFES;
        (void)testFES;
        (void)stateFES;
      }

      LawType m_law;
      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const TrialFESType> m_trialfes;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;
      size_t m_quadOrder;
      InputFunction m_input;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Matrix<ScalarType> m_matrix;

      // Gradients of the test functions at the current quadrature point.
      std::vector<Math::SpatialMatrix<ScalarType>> m_testGradients;
  };

  /**
   * @brief Displacement-displacement block @f$ K_{uu} @f$ of the mixed u-p
   * formulation. Bound to the (u, v) pair.
   *
   * @f[
   *   K^e_{ij} = \int_K \Big( D\mathbf{P}_{\text{iso}}[\nabla_0\phi_j]
   *     + p\,J\big[(\mathbf{F}^{-T} : \nabla_0\phi_j)\,\mathbf{F}^{-T}
   *     - \mathbf{F}^{-T} (\nabla_0\phi_j)^T \mathbf{F}^{-T}\big]\Big)
   *     : \nabla_0\phi_i \, dX
   * @f]
   *
   * The constitutive law must supply only the isochoric part of the stress;
   * the volumetric response is carried by the pressure field.
   */
  template <class LawDerived, class TrialFunctionType, class TestFunctionType,
    class DisplacementType, class PressureType>
  class InternalVirtualWorkTangent<LawDerived, TrialFunctionType, TestFunctionType,
    DisplacementType, PressureType>
    final : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /// @brief Constitutive law type.
      using LawType = LawDerived;

      /// @brief Trial function type.
      using TrialType = TrialFunctionType;

      /// @brief Test function type.
      using TestType = TestFunctionType;

      /// @brief Current displacement state type.
      using StateType = DisplacementType;

      /// @brief Current pressure state type.
      using PressureStateType = PressureType;

      /// @brief Trial finite element space type.
      using TrialFESType = typename FormLanguage::Traits<TrialType>::FESType;

      /// @brief Test finite element space type.
      using TestFESType = typename FormLanguage::Traits<TestType>::FESType;

      /// @brief Displacement state finite element space type.
      using StateFESType = typename FormLanguage::Traits<StateType>::FESType;

      /// @brief Pressure state finite element space type.
      using PressureFESType = typename FormLanguage::Traits<PressureStateType>::FESType;

      static_assert(Variational::IsTrialFunction<TrialType>::Value,
        "Solid::InternalVirtualWorkTangent expects a Rodin trial function.");
      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::InternalVirtualWorkTangent expects a Rodin test function.");

      /**
       * @brief Constructs the mixed @f$ K_{uu} @f$ tangent integrator.
       * @param law The isochoric constitutive law
       * @param u The trial displacement function
       * @param v The test displacement function
       * @param displacement The current displacement state
       * @param pressure The current pressure state
       */
      InternalVirtualWorkTangent(const LawDerived& law, const TrialType& u,
        const TestType& v, const StateType& displacement,
        const PressureStateType& pressure)
        : Parent(u, v),
          m_law(law),
          m_trial(u),
          m_test(v),
          m_displacement(displacement),
          m_pressure(pressure),
          m_trialfes(u.getFiniteElementSpace()),
          m_testfes(v.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace()),
          m_pressfes(pressure.getFiniteElementSpace()),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      InternalVirtualWorkTangent(const InternalVirtualWorkTangent& other)
        : Parent(other),
          m_law(other.m_law),
          m_trial(other.m_trial),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_pressure(other.m_pressure),
          m_trialfes(other.m_trialfes),
          m_testfes(other.m_testfes),
          m_statefes(other.m_statefes),
          m_pressfes(other.m_pressfes),
          m_quadOrder(other.m_quadOrder),
          m_input(other.m_input)
      {}

      /**
       * @brief Rebinds the displacement linearization point.
       * @param gf The new displacement state
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        m_statefes = std::cref(gf.getFiniteElementSpace());
        return *this;
      }

      /**
       * @brief Rebinds the pressure linearization point.
       * @param gf The new pressure state
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setPressure(const PressureStateType& gf)
      {
        m_pressure = std::cref(gf);
        m_pressfes = std::cref(gf.getFiniteElementSpace());
        return *this;
      }

      /**
       * @brief Sets the quadrature order.
       * @param order The quadrature order, or zero for automatic selection
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Sets an auxiliary constitutive input callback.
       * @param input The callback invoked on each constitutive point
       * @returns Reference to this object
       */
      InternalVirtualWorkTangent& setInput(InputFunction input)
      {
        m_input = std::move(input);
        return *this;
      }

      /**
       * @brief Sets the current polytope and assembles the element tangent.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      InternalVirtualWorkTangent& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const size_t vdim = testFES.getVectorDimension();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);
        const size_t trialDofs = trialFE.getCount();
        const size_t testDofs = testFE.getCount();

        size_t effectiveOrder = m_quadOrder;
        if (effectiveOrder == 0)
        {
          const auto trialOrder = m_trial.get().getOrder(polytope);
          const auto testOrder = m_test.get().getOrder(polytope);
          const auto stateOrder = m_displacement.get().getOrder(polytope);
          const auto pressureOrder = m_pressure.get().getOrder(polytope);
          if (!trialOrder || !testOrder || !stateOrder || !pressureOrder)
          {
            Alert::MemberFunctionException(*this, __func__)
              << "No automatic constitutive quadrature order is established. "
              << "Specify it with setQuadratureOrder()." << Alert::Raise;
          }
          effectiveOrder =
            2 * std::max({*trialOrder, *testOrder, *stateOrder, *pressureOrder});
        }
        const auto& qf =
          QF::QuadratureFormula::get(effectiveOrder, polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const size_t nqp = quadrature.getSize();

        m_matrix.resize(testDofs, trialDofs);
        m_matrix.setZero();

        auto stateGradient = Variational::Jacobian(m_displacement.get());
        auto trialGradient = Variational::Jacobian(m_trial.get());
        trialGradient.setPolytope(polytope);
        auto testGradient = Variational::Jacobian(m_test.get());
        testGradient.setPolytope(polytope);

        for (size_t q = 0; q < nqp; ++q)
        {
          const auto& pt = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const ScalarType wq = qf.getWeight(q);

          const ScalarType distortion = pt.getDistortion();

          trialGradient.setIntegrationPoint(ip);
          testGradient.setIntegrationPoint(ip);
          const auto H = stateGradient.getValue(ip);

          KinematicState state(d);
          state.setDisplacementGradient(H);

          ConstitutivePoint cp(pt, state);
          cp.set<Tags::CellIndex>(idx);
          cp.set<Tags::QuadraturePointIndex>(q);

          if (m_input)
            m_input(cp);

          m_law.setConstitutivePoint(cp);

          const ScalarType p = m_pressure.get().getValue(ip);
          const ScalarType J = state.getJacobian();
          const auto& FinvT = state.getDeformationGradientInverseTranspose();

          m_testGradients.clear();
          for (size_t te = 0; te < testDofs; ++te)
            m_testGradients.push_back(testGradient.getBasis(te));

          for (size_t tr = 0; tr < trialDofs; ++tr)
          {
            const auto dF = trialGradient.getBasis(tr);

            Math::SpatialMatrix<ScalarType> dP;
            m_law.getMaterialTangent(dP, dF);

            // DJ[du] = J (F^{-T} : grad du)
            ScalarType FinvTdF = 0;
            for (size_t c = 0; c < vdim; ++c)
            {
              for (size_t k = 0; k < d; ++k)
                FinvTdF += FinvT(c, k) * dF(c, k);
            }

            // D(F^{-T})[du] = -F^{-T} (grad du)^T F^{-T}
            const Math::SpatialMatrix<ScalarType> M = FinvT * dF.transpose() * FinvT;

            // K_{te,tr} += w [ (A : grad du) : grad v
            //   + p J ( (F^{-T} : grad du)(F^{-T} : grad v)
            //           - (F^{-T} (grad du)^T F^{-T}) : grad v ) ]
            for (size_t te = 0; te < testDofs; ++te)
            {
              const auto& gradTest = m_testGradients[te];
              ScalarType val = 0;
              ScalarType FinvTG = 0;
              ScalarType MG = 0;
              for (size_t c = 0; c < vdim; ++c)
              {
                for (size_t k = 0; k < d; ++k)
                {
                  val += dP(c, k) * gradTest(c, k);
                  FinvTG += FinvT(c, k) * gradTest(c, k);
                  MG += M(c, k) * gradTest(c, k);
                }
              }
              val += p * J * (FinvTdF * FinvTG - MG);
              m_matrix(te, tr) += wq * distortion * val;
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
       * @brief Returns the current polytope.
       * @returns The current polytope.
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
        return Geometry::Region::Cells;
      }

      /**
       * @brief Polymorphically copies this tangent integrator.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      InternalVirtualWorkTangent* copy() const noexcept final override
      {
        return new InternalVirtualWorkTangent(*this);
      }

      /**
       * @brief Returns the stored constitutive law.
       * @returns The stored constitutive law.
       */
      const LawType& getLaw() const
      {
        return m_law;
      }

    private:
      /**
       * @brief Checks compatibility of the displacement and form spaces.
       * @param displacement Displacement field defining the kinematic state.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const auto& stateFES = displacement.getFiniteElementSpace();
        const auto& pressFES = m_pressfes.get();

        assert(&trialFES.getMesh() == &testFES.getMesh());
        assert(&stateFES.getMesh() == &testFES.getMesh());
        assert(&pressFES.getMesh() == &testFES.getMesh());
        assert(trialFES.getVectorDimension() == testFES.getVectorDimension());
        assert(stateFES.getVectorDimension() == testFES.getVectorDimension());
        (void)trialFES;
        (void)testFES;
        (void)stateFES;
        (void)pressFES;
      }

      LawType m_law;
      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const PressureStateType> m_pressure;
      std::reference_wrapper<const TrialFESType> m_trialfes;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;
      std::reference_wrapper<const PressureFESType> m_pressfes;
      size_t m_quadOrder;
      InputFunction m_input;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Matrix<ScalarType> m_matrix;

      // Gradients of the test functions at the current quadrature point.
      std::vector<Math::SpatialMatrix<ScalarType>> m_testGradients;
  };

  /**
   * @brief Displacement-pressure coupling block @f$ K_{up} @f$. Bound to the
   * (p, v) pair, where columns are pressure DOFs, rows are displacement test DOFs.
   *
   * @f[
   *   K^e_{ij} = \int_K \psi_j \, J\,\mathbf{F}^{-T} : \nabla_0\phi_i \, dX
   * @f]
   */
  template <class TrialPressFunctionType, class TestFunctionType, class DisplacementType>
  class InternalVirtualWorkTangentUP final
    : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /// @brief Pressure trial function type.
      using TrialType = TrialPressFunctionType;

      /// @brief Displacement test function type.
      using TestType = TestFunctionType;

      /// @brief Current displacement state type.
      using StateType = DisplacementType;

      /// @brief Pressure trial finite element space type.
      using TrialFESType = typename FormLanguage::Traits<TrialType>::FESType;

      /// @brief Displacement test finite element space type.
      using TestFESType = typename FormLanguage::Traits<TestType>::FESType;

      /// @brief Displacement state finite element space type.
      using StateFESType = typename FormLanguage::Traits<StateType>::FESType;

      static_assert(Variational::IsTrialFunction<TrialType>::Value,
        "Solid::InternalVirtualWorkTangentUP expects a Rodin trial function.");
      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::InternalVirtualWorkTangentUP expects a Rodin test function.");

      /**
       * @brief Constructs the mixed @f$ K_{up} @f$ tangent integrator.
       * @param p The trial pressure function
       * @param v The test displacement function
       * @param displacement The current displacement state
       */
      InternalVirtualWorkTangentUP(
        const TrialType& p, const TestType& v, const StateType& displacement)
        : Parent(p, v),
          m_trial(p),
          m_test(v),
          m_displacement(displacement),
          m_trialfes(p.getFiniteElementSpace()),
          m_testfes(v.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace()),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      InternalVirtualWorkTangentUP(const InternalVirtualWorkTangentUP& other)
        : Parent(other),
          m_trial(other.m_trial),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_trialfes(other.m_trialfes),
          m_testfes(other.m_testfes),
          m_statefes(other.m_statefes),
          m_quadOrder(other.m_quadOrder)
      {}

      /**
       * @brief Rebinds the displacement linearization point.
       * @param gf The new displacement state
       * @returns Reference to this object
       */
      InternalVirtualWorkTangentUP& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        m_statefes = std::cref(gf.getFiniteElementSpace());
        return *this;
      }

      /**
       * @brief Sets the quadrature order.
       * @param order The quadrature order, or zero for automatic selection
       * @returns Reference to this object
       */
      InternalVirtualWorkTangentUP& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Sets the current polytope and assembles the element tangent.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      InternalVirtualWorkTangentUP& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const size_t vdim = testFES.getVectorDimension();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);
        const size_t trialDofs = trialFE.getCount();
        const size_t testDofs = testFE.getCount();

        size_t effectiveOrder = m_quadOrder;
        if (effectiveOrder == 0)
        {
          const auto trialOrder = m_trial.get().getOrder(polytope);
          const auto testOrder = m_test.get().getOrder(polytope);
          const auto stateOrder = m_displacement.get().getOrder(polytope);
          if (!trialOrder || !testOrder || !stateOrder)
          {
            Alert::MemberFunctionException(*this, __func__)
              << "No automatic constitutive quadrature order is established. "
              << "Specify it with setQuadratureOrder()." << Alert::Raise;
          }
          effectiveOrder = 2 * std::max({*trialOrder, *testOrder, *stateOrder});
        }
        const auto& qf =
          QF::QuadratureFormula::get(effectiveOrder, polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const size_t nqp = quadrature.getSize();

        m_matrix.resize(testDofs, trialDofs);
        m_matrix.setZero();

        auto stateGradient = Variational::Jacobian(m_displacement.get());
        auto testGradient = Variational::Jacobian(m_test.get());
        testGradient.setPolytope(polytope);

        for (size_t q = 0; q < nqp; ++q)
        {
          const auto& pt = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const ScalarType wq = qf.getWeight(q);

          const ScalarType distortion = pt.getDistortion();

          testGradient.setIntegrationPoint(ip);
          const auto H = stateGradient.getValue(ip);

          KinematicState state(d);
          state.setDisplacementGradient(H);

          const ScalarType J = state.getJacobian();
          const auto& FinvT = state.getDeformationGradientInverseTranspose();
          const auto& rc = pt.getReferenceCoordinates();

          // K_{te,tr} += w dp_tr J (F^{-T} : grad v_te)
          for (size_t te = 0; te < testDofs; ++te)
          {
            const auto gradTest = testGradient.getBasis(te);
            ScalarType FinvTG = 0;
            for (size_t c = 0; c < vdim; ++c)
            {
              for (size_t k = 0; k < d; ++k)
                FinvTG += FinvT(c, k) * gradTest(c, k);
            }
            for (size_t tr = 0; tr < trialDofs; ++tr)
            {
              const ScalarType dp = trialFE.getBasis(tr)(rc);
              m_matrix(te, tr) += wq * distortion * dp * J * FinvTG;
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
       * @brief Returns the current polytope.
       * @returns The current polytope.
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
        return Geometry::Region::Cells;
      }

      /**
       * @brief Polymorphically copies this tangent integrator.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      InternalVirtualWorkTangentUP* copy() const noexcept final override
      {
        return new InternalVirtualWorkTangentUP(*this);
      }

    private:
      /**
       * @brief Checks compatibility of the displacement and form spaces.
       * @param displacement Displacement field defining the kinematic state.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const auto& stateFES = displacement.getFiniteElementSpace();

        assert(&trialFES.getMesh() == &testFES.getMesh());
        assert(&stateFES.getMesh() == &testFES.getMesh());
        assert(stateFES.getVectorDimension() == testFES.getVectorDimension());
        (void)trialFES;
        (void)testFES;
        (void)stateFES;
      }

      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const TrialFESType> m_trialfes;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;
      size_t m_quadOrder;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * @brief Pressure-displacement coupling block @f$ K_{pu} @f$ (linearized
   * incompressibility constraint). Bound to the (u, q) pair, where columns are
   * displacement DOFs, rows are pressure test DOFs.
   *
   * @f[
   *   K^e_{ij} = \int_K \psi_i \, J\,\mathbf{F}^{-T} : \nabla_0\phi_j \, dX
   * @f]
   */
  template <class TrialFunctionType, class TestPressFunctionType, class DisplacementType>
  class InternalVirtualWorkTangentPU final
    : public Variational::LocalBilinearFormIntegratorBase<Real>
  {
    public:
      /// @brief Scalar value type.
      using ScalarType = Real;

      /// @brief Parent class type.
      using Parent = Variational::LocalBilinearFormIntegratorBase<ScalarType>;

      /// @brief Displacement trial function type.
      using TrialType = TrialFunctionType;

      /// @brief Pressure test function type.
      using TestType = TestPressFunctionType;

      /// @brief Current displacement state type.
      using StateType = DisplacementType;

      /// @brief Displacement trial finite element space type.
      using TrialFESType = typename FormLanguage::Traits<TrialType>::FESType;

      /// @brief Pressure test finite element space type.
      using TestFESType = typename FormLanguage::Traits<TestType>::FESType;

      /// @brief Displacement state finite element space type.
      using StateFESType = typename FormLanguage::Traits<StateType>::FESType;

      static_assert(Variational::IsTrialFunction<TrialType>::Value,
        "Solid::InternalVirtualWorkTangentPU expects a Rodin trial function.");
      static_assert(Variational::IsTestFunction<TestType>::Value,
        "Solid::InternalVirtualWorkTangentPU expects a Rodin test function.");

      /**
       * @brief Constructs the mixed @f$ K_{pu} @f$ tangent integrator.
       * @param u The trial displacement function
       * @param q The test pressure function
       * @param displacement The current displacement state
       */
      InternalVirtualWorkTangentPU(
        const TrialType& u, const TestType& q, const StateType& displacement)
        : Parent(u, q),
          m_trial(u),
          m_test(q),
          m_displacement(displacement),
          m_trialfes(u.getFiniteElementSpace()),
          m_testfes(q.getFiniteElementSpace()),
          m_statefes(displacement.getFiniteElementSpace()),
          m_quadOrder(0)
      {
        checkCompatibility(displacement);
      }

      /**
       * @brief Copy constructor.
       * @param other Object to copy from.
       */
      InternalVirtualWorkTangentPU(const InternalVirtualWorkTangentPU& other)
        : Parent(other),
          m_trial(other.m_trial),
          m_test(other.m_test),
          m_displacement(other.m_displacement),
          m_trialfes(other.m_trialfes),
          m_testfes(other.m_testfes),
          m_statefes(other.m_statefes),
          m_quadOrder(other.m_quadOrder)
      {}

      /**
       * @brief Rebinds the displacement linearization point.
       * @param gf The new displacement state
       * @returns Reference to this object
       */
      InternalVirtualWorkTangentPU& setDisplacement(const StateType& gf)
      {
        checkCompatibility(gf);
        m_displacement = std::cref(gf);
        m_statefes = std::cref(gf.getFiniteElementSpace());
        return *this;
      }

      /**
       * @brief Sets the quadrature order.
       * @param order The quadrature order, or zero for automatic selection
       * @returns Reference to this object
       */
      InternalVirtualWorkTangentPU& setQuadratureOrder(size_t order)
      {
        m_quadOrder = order;
        return *this;
      }

      /**
       * @brief Sets the current polytope and assembles the element tangent.
       * @param polytope Mesh entity used by this operation.
       * @returns Reference to this object after the operation.
       */
      InternalVirtualWorkTangentPU& setPolytope(
        const Geometry::Polytope& polytope) final override
      {
        m_polytope = polytope;

        const size_t d = polytope.getDimension();
        const Index idx = polytope.getIndex();
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const size_t vdim = trialFES.getVectorDimension();

        const auto& trialFE = trialFES.getFiniteElement(d, idx);
        const auto& testFE = testFES.getFiniteElement(d, idx);
        const size_t trialDofs = trialFE.getCount();
        const size_t testDofs = testFE.getCount();

        size_t effectiveOrder = m_quadOrder;
        if (effectiveOrder == 0)
        {
          const auto trialOrder = m_trial.get().getOrder(polytope);
          const auto testOrder = m_test.get().getOrder(polytope);
          const auto stateOrder = m_displacement.get().getOrder(polytope);
          if (!trialOrder || !testOrder || !stateOrder)
          {
            Alert::MemberFunctionException(*this, __func__)
              << "No automatic constitutive quadrature order is established. "
              << "Specify it with setQuadratureOrder()." << Alert::Raise;
          }
          effectiveOrder = 2 * std::max({*trialOrder, *testOrder, *stateOrder});
        }
        const auto& qf =
          QF::QuadratureFormula::get(effectiveOrder, polytope.getGeometry());
        const auto& quadrature = polytope.getQuadrature(qf);
        const size_t nqp = quadrature.getSize();

        m_matrix.resize(testDofs, trialDofs);
        m_matrix.setZero();

        auto stateGradient = Variational::Jacobian(m_displacement.get());
        auto trialGradient = Variational::Jacobian(m_trial.get());
        trialGradient.setPolytope(polytope);

        for (size_t q = 0; q < nqp; ++q)
        {
          const auto& pt = quadrature.getPoint(q);
          const Variational::IntegrationPoint ip(quadrature, q);
          const ScalarType wq = qf.getWeight(q);

          const ScalarType distortion = pt.getDistortion();

          trialGradient.setIntegrationPoint(ip);
          const auto H = stateGradient.getValue(ip);

          KinematicState state(d);
          state.setDisplacementGradient(H);

          const ScalarType J = state.getJacobian();
          const auto& FinvT = state.getDeformationGradientInverseTranspose();
          const auto& rc = pt.getReferenceCoordinates();

          // K_{te,tr} += w q_te DJ[du_tr],  DJ[du] = J (F^{-T} : grad du)
          for (size_t tr = 0; tr < trialDofs; ++tr)
          {
            const auto dF = trialGradient.getBasis(tr);
            ScalarType FinvTdF = 0;
            for (size_t c = 0; c < vdim; ++c)
            {
              for (size_t k = 0; k < d; ++k)
                FinvTdF += FinvT(c, k) * dF(c, k);
            }
            const ScalarType dJ = J * FinvTdF;
            for (size_t te = 0; te < testDofs; ++te)
            {
              const ScalarType qv = testFE.getBasis(te)(rc);
              m_matrix(te, tr) += wq * distortion * qv * dJ;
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
       * @brief Returns the current polytope.
       * @returns The current polytope.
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
        return Geometry::Region::Cells;
      }

      /**
       * @brief Polymorphically copies this tangent integrator.
       * @returns Pointer to a newly allocated copy; the caller owns the returned object.
       */
      InternalVirtualWorkTangentPU* copy() const noexcept final override
      {
        return new InternalVirtualWorkTangentPU(*this);
      }

    private:
      /**
       * @brief Checks compatibility of the displacement and form spaces.
       * @param displacement Displacement field defining the kinematic state.
       */
      void checkCompatibility(const StateType& displacement) const
      {
        const auto& trialFES = m_trialfes.get();
        const auto& testFES = m_testfes.get();
        const auto& stateFES = displacement.getFiniteElementSpace();

        assert(&trialFES.getMesh() == &testFES.getMesh());
        assert(&stateFES.getMesh() == &testFES.getMesh());
        assert(stateFES.getVectorDimension() == trialFES.getVectorDimension());
        (void)trialFES;
        (void)testFES;
        (void)stateFES;
      }

      std::reference_wrapper<const TrialType> m_trial;
      std::reference_wrapper<const TestType> m_test;
      std::reference_wrapper<const StateType> m_displacement;
      std::reference_wrapper<const TrialFESType> m_trialfes;
      std::reference_wrapper<const TestFESType> m_testfes;
      std::reference_wrapper<const StateFESType> m_statefes;
      size_t m_quadOrder;

      Optional<std::reference_wrapper<const Geometry::Polytope>> m_polytope;
      Math::Matrix<ScalarType> m_matrix;
  };

  /**
   * CTAD deduction guide for the displacement-only tangent
   * @param law The constitutive law
   * @param u The trial displacement function
   * @param v The test displacement function
   * @param displacement The current displacement state
   */
  template <class LawDerived, class TrialFunctionType, class TestFunctionType,
    class DisplacementType>
  InternalVirtualWorkTangent(const LawDerived& law, const TrialFunctionType& u,
    const TestFunctionType& v, const DisplacementType& displacement)
    -> InternalVirtualWorkTangent<LawDerived, std::decay_t<TrialFunctionType>,
      std::decay_t<TestFunctionType>, std::decay_t<DisplacementType>>;

  /**
   * CTAD deduction guide for the mixed u-p displacement block
   * @param law The isochoric constitutive law
   * @param u The trial displacement function
   * @param v The test displacement function
   * @param displacement The current displacement state
   * @param pressure The current pressure state
   */
  template <class LawDerived, class TrialFunctionType, class TestFunctionType,
    class DisplacementType, class PressureType>
  InternalVirtualWorkTangent(const LawDerived& law, const TrialFunctionType& u,
    const TestFunctionType& v, const DisplacementType& displacement,
    const PressureType& pressure)
    -> InternalVirtualWorkTangent<LawDerived, std::decay_t<TrialFunctionType>,
      std::decay_t<TestFunctionType>, std::decay_t<DisplacementType>,
      std::decay_t<PressureType>>;

  /**
   * CTAD deduction guide for the K_up block
   * @param p The trial pressure function
   * @param v The test displacement function
   * @param displacement The current displacement state
   */
  template <class TrialPressFunctionType, class TestFunctionType, class DisplacementType>
  InternalVirtualWorkTangentUP(const TrialPressFunctionType& p, const TestFunctionType& v,
    const DisplacementType& displacement)
    -> InternalVirtualWorkTangentUP<std::decay_t<TrialPressFunctionType>,
      std::decay_t<TestFunctionType>, std::decay_t<DisplacementType>>;

  /**
   * CTAD deduction guide for the K_pu block
   * @param u The trial displacement function
   * @param q The test pressure function
   * @param displacement The current displacement state
   */
  template <class TrialFunctionType, class TestPressFunctionType, class DisplacementType>
  InternalVirtualWorkTangentPU(const TrialFunctionType& u, const TestPressFunctionType& q,
    const DisplacementType& displacement)
    -> InternalVirtualWorkTangentPU<std::decay_t<TrialFunctionType>,
      std::decay_t<TestPressFunctionType>, std::decay_t<DisplacementType>>;
} // namespace Rodin::Solid

#endif

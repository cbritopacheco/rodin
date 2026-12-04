/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_WALL_H
#define RODIN_ATRIUMSHELL_WALL_H

#include <array>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include <Rodin/Solid/Constitutive/ActiveFiberLaw.h>

#include "Parameters.h"
#include "Solid/ProblemData.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  using Atrium::CellScalarField;
  using Atrium::MeshType;
  using Atrium::ScalarField;
  using Atrium::VectorField;

  using Vector3 = Eigen::Matrix<Real, 3, 1>;
  using Matrix3 = Eigen::Matrix<Real, 3, 3>;

  /**
   * @brief Basis @f$ \{\mathbf E_k\}_{k=0}^{5} @f$ of the symmetric tensors.
   *
   * @f$ \mathbf E_k = \mathbf e_k\otimes\mathbf e_k @f$ for @f$ k < 3 @f$ and
   * @f$ \mathbf e_i\otimes\mathbf e_j + \mathbf e_j\otimes\mathbf e_i @f$ with
   * @f$ (i, j) = (0, 1), (0, 2), (1, 2) @f$ for @f$ k = 3, 4, 5 @f$, so that
   * @f$ \mathbf S = \sum_k S_k\mathbf E_k @f$ with the entries of
   * @f$ \mathbf S @f$ as coefficients.
   * @returns The six basis tensors.
   */
  const std::array<Matrix3, 6>& voigtBasis();

  /**
   * @brief Pointwise mechanics of the atrial wall, in terms of the second
   * Piola-Kirchhoff stress.
   *
   * The stress of the momentum equation is split as
   * @f[
   *   \mathbf S_m = \theta\,\mathbf S_p(\mathbf u)
   *     + (1 - \theta)\,\mathbf S + \mathbf S_a + \pi J\mathbf C^{-1},
   * @f]
   * with the passive stress @f$ \mathbf S_p = \mathbf S_{\mathrm{iso}}
   * + \nu\dot{\mathbf E} @f$ (isochoric Demiray-Holzapfel-Gasser-Ogden law and
   * Kelvin-Voigt viscosity), the mixed stress unknown @f$ \mathbf S @f$ of the
   * u-p-S formulation, the active fiber stress @f$ \mathbf S_a = \sigma_{1D}
   * \mathbf f_0\otimes\mathbf f_0 @f$ of Rodin::Solid::ActiveFiberLaw and the
   * effective pressure @f$ \pi = p + \tau_2 r_2 @f$. The weight
   * @f$ \theta = \tau_3/(2\mu) @f$ is the stress subscale: it only blends the
   * two representations of the passive stress, so the active stress is never
   * stabilized. In the u-p formulation there is no stress unknown and
   * @f$ \theta = 1 @f$.
   *
   * The evaluation at a quadrature point is kept until invalidate(), so the
   * coefficients of all the forms of a residual and of its Newton matrix
   * share one constitutive evaluation per point. The cache is rank-local and
   * is not synchronized: assembly on a rank is sequential.
   */
  class Wall
  {
    public:
      /// @brief Equations solved by the wall.
      enum class Phase
      {
        /**
         * Static equilibrium at rest: no inertia, viscosity or dashpot, and
         * the active branch in its static relation with no cross-bridges.
         */
        Static,
        Dynamic ///< Newmark dynamics with the time-discrete active law.
      };

      /// @brief Fields read by the wall; they must outlive it.
      struct Fields
      {
        const VectorField& displacement;
        const VectorField& previousDisplacement;
        const VectorField& predictedDisplacement;
        const VectorField& predictedVelocity;
        const ScalarField& pressure;

        /// Diagonal and off-diagonal components of the mixed stress; null in u-p.
        const VectorField* normalStress;
        const VectorField* shearStress;
        const CellScalarField& extension;
        const CellScalarField& gamma;
        const CellScalarField& beta;
        const CellScalarField& previousExtension;
        const CellScalarField& previousGamma;
        const CellScalarField& previousBeta;
      };

      /// @brief Mechanical state at a quadrature point.
      struct State
      {
        Matrix3 F; ///< Deformation gradient.
        Matrix3 FinvT; ///< @f$ \mathbf F^{-T} @f$.
        Real J; ///< @f$ \det\mathbf F @f$.
        Matrix3 passive; ///< @f$ \mathbf S_p(\mathbf u) @f$.
        Matrix3 mixed; ///< @f$ \mathbf S @f$; zero in u-p.
        Matrix3
          stress; ///< @f$ \theta\mathbf S_p + (1-\theta)\mathbf S + \mathbf S_a @f$.

        /// @f$ \mathbb C_{\mathrm{iso}}:\mathbf E_m @f$, the isochoric tangent on the basis.
        std::array<Matrix3, 6> tangent;
        Matrix3 velocityGradient; ///< Newmark velocity gradient; zero when static.

        Real pressure; ///< @f$ p @f$.
        Vector3 pressureGradient; ///< @f$ \nabla_0 p @f$.
        Real volumetric; ///< @f$ g(J) @f$: @f$ J - 1 @f$ or @f$ G'(J) @f$.
        Real gamma; ///< @f$ \gamma = J g'(J) @f$.
        Real gammaRate; ///< @f$ J\gamma'(J) @f$.
        Real effectivePressure; ///< @f$ \pi = p + \tau_2(g - p/\kappa) @f$.

        Matrix3 fiber; ///< @f$ \mathbf F\mathbf f_0\otimes\mathbf f_0 @f$.
        Real activeStress; ///< @f$ \sigma_{1D} @f$.
        Real
          activeStrainTangent; ///< @f$ \partial\sigma_{1D}/\partial e_f @f$ of the current strain.
        Real
          activeExtensionTangent; ///< @f$ \partial\sigma_{1D}/\partial e_c @f$ of the current extension.

        /// Residuals of the extension, gamma and beta equations and derivatives.
        std::array<Real, 3> activeResidual;
        std::array<std::array<Real, 3>, 3> activeDerivative;
        Real
          extensionStrainDerivative; ///< Of the extension residual by the current strain.

        Real tau1, tau2, theta; ///< Stabilization parameters of the cell.
      };

      /**
       * @brief Builds the wall model and the stabilization parameters of the cells.
       * @param parameters Configuration.
       * @param data Fibers and activation wave of the wall.
       * @param fields Fields of the current, previous and predicted states.
       */
      Wall(const Parameters& parameters, const Atrium::ProblemData& data,
        const Fields& fields);

      /**
       * @brief Evaluates, or returns the kept evaluation of, a quadrature point.
       * @param point Point of a wall cell.
       * @returns State valid until the next call to at() or invalidate().
       */
      const State& at(const Geometry::Point& point) const;

      /// @brief Declares that a field, the phase or the time has changed.
      void invalidate() noexcept
      {
        ++m_epoch;
      }

      /// @brief Selects the static equilibrium equations.
      void setStatic() noexcept;

      /**
       * @brief Selects the dynamic equations of the step ending at a time.
       * @param time End time of the step (s).
       */
      void setDynamic(Real time) noexcept;

      /// @returns The current phase.
      Phase getPhase() const noexcept
      {
        return m_phase;
      }

      /// @returns @f$ \rho_0/(\beta\,\Delta t^2) @f$ when dynamic, zero when static.
      Real getMassCoefficient() const noexcept
      {
        return m_phase == Phase::Dynamic ? m_massCoefficient : Real(0);
      }

      /// @returns Newmark velocity coefficient @f$ \gamma/(\beta\,\Delta t) @f$.
      Real getVelocityCoefficient() const noexcept
      {
        return m_velocityCoefficient;
      }

      /// @returns Kelvin-Voigt viscosity when dynamic, zero when static.
      Real getViscosity() const noexcept
      {
        return m_phase == Phase::Dynamic ? m_viscosity : Real(0);
      }

      /// @returns @f$ 1/\kappa @f$, zero for the incompressible wall.
      Real getInverseBulk() const noexcept
      {
        return m_inverseBulk;
      }

      /// @returns Scaling @f$ s = 1/(2\mu) @f$ of the stress equation.
      Real getStressScale() const noexcept
      {
        return 1 / (2 * m_matrixScale);
      }

      /// @returns Smallest admissible @f$ \gamma @f$ of the active law.
      Real getMinimumGamma() const noexcept
      {
        return m_active.getMinimumGamma();
      }

      /// @returns Fiber strain @f$ e_f = (|\mathbf F\mathbf f_0|^2 - 1)/2 @f$ at a point.
      Real fiberStrain(const Geometry::Point& point) const;

      /**
       * @brief Explicit estimate of the cross-bridge state at the end of the step.
       *
       * Rodin::Solid::ActiveFiberLaw::update from the previous state with the
       * current extension; an initial guess of gamma and beta for Newton.
       * @param point Point of a wall cell.
       * @returns The estimated gamma and beta.
       */
      Rodin::Solid::ActiveFiberLaw::State predictActive(
        const Geometry::Point& point) const;

      /// @returns Range of @f$ \tau_1 @f$, @f$ \tau_2 @f$ and @f$ \theta @f$ over the owned cells.
      std::array<std::pair<Real, Real>, 3> getStabilizationRanges() const;

      static constexpr Real NewmarkBeta = 0.25;
      static constexpr Real NewmarkGamma = 0.5;

    private:
      /// @brief Kept evaluation, valid for one epoch.
      struct Entry
      {
        size_t epoch;
        State state;
      };

      /// @brief Cell and reference coordinates of a quadrature point.
      using Key = std::pair<Index, std::array<Real, 3>>;

      /// @brief Evaluates the state at a point from the current fields.
      void evaluate(State& state, const Geometry::Point& point) const;

      /// @returns Isochoric stress @f$ \mathbf S_{\mathrm{iso}} @f$ and its tangent on the basis.
      void evaluateIsochoric(
        State& state, const Matrix3& Cinv, Real trC, const Vector3& fiber) const;

      const Atrium::ProblemData& m_data;
      const Fields m_fields;
      const bool m_incompressible;
      const Real m_matrixScale, m_matrixExponent, m_fiberScale, m_fiberExponent;
      const Real m_inverseBulk, m_viscosity, m_timeStep, m_period, m_onset;
      const Real m_massCoefficient, m_velocityCoefficient;
      const Rodin::Solid::ActiveFiberLaw m_active;

      /// Stabilization parameters by rank-local cell index.
      std::vector<Real> m_tau1, m_tau2, m_theta;
      Phase m_phase;
      Real m_waveTime;
      size_t m_epoch;
      mutable UnorderedMap<Key, Entry> m_cache;
  };
}

#endif

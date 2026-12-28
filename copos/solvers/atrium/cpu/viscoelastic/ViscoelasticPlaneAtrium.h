/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ViscoelasticPlaneAtrium.h
 * @brief The plane atrium with viscoelastic blood: what does not depend on the
 *        unknown of the stress equation.
 *
 * The extra stress is 2 eta_s eps(u) + sigma, with sigma an Oldroyd-B stress or one
 * of its variants. The formulation is that of Castillo, Moreno, Baiges and Codina,
 * "Stabilised variational multi-scale finite element formulations for viscoelastic
 * fluids". All the unknowns are of degree one and one linear system holds them. The
 * time scheme is BDF1, and the velocity u^n of the last step advects. A solver can ask
 * for BDF2 or BDF3, with a velocity extrapolated to the new time.
 *
 * The split orthogonal subscales (Eqs. 51-54) add for each term b of the equations
 *
 *   (sqrt(alpha) b - Pi_h[sqrt(alpha^n) b^n], sqrt(alpha) b),
 *
 *   S1, momentum      b = (u^n.grad) u, grad p and div sigma,
 *   S2, continuity    b = div u,
 *   S3, constitutive  b = eps(u) and the terms of the stress equation,
 *
 * where Pi_h is the projection onto the continuous functions. Pi_h does not increase
 * a norm. So the energy dt/2 |sqrt(alpha^n) b^n|^2 that a step stores bounds what the
 * next one receives, if the projection keeps the parameters and the advecting
 * velocity of its own step. The convection has besides a subscale with memory
 * (ConvectiveSubscale.h).
 *
 * A symmetric tensor is stored as the vector (xx, xy, yy), and it enters the forms as
 * the whole tensor. The product of two of those vectors would count the shear
 * component once and not twice.
 *
 * Options, besides those of PlaneAtrium.h, all with the prefix -la2d_:
 *
 *   eta_s, eta_p, lambda                       viscosities (Pa s), relaxation time (s)
 *   pressure_scale, stress_div_scale, stress_scale  factors of the subscales of
 *                                              grad p, div sigma and S3
 */
#ifndef COPOS_ATRIUM_VISCOELASTICPLANEATRIUM_H
#define COPOS_ATRIUM_VISCOELASTICPLANEATRIUM_H

#include <string>

#include "../PlaneAtrium.h"
#include "Copos/Flow/ExtrapolatedProjection.h"
#include "Copos/Flow/OrthogonalProjection.h"
#include "Copos/Flow/SubscaleFunction.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/BackwardDifferences.h"
#include "Copos/Run/FieldHistory.h"

namespace Rodin::Examples::Heart
{
  /**
   * @brief Plane atrium with a viscoelastic fluid.
   *
   * A solver derives from this class and gives the stress equation. Its unknown is
   * m_tau: the stress sigma or another tensor that defines it.
   */
  class ViscoelasticPlaneAtrium : public PlaneAtrium
  {
    protected:
      using CellFESType = Rodin::Variational::P0<Real, MeshType>;
      using CellGridFunctionType = Rodin::PETSc::Variational::GridFunction<CellFESType>;

      /// @brief Blood of Elhanafy, Guaily and Elsaid, Adv. Mech. Eng. 11 (2019),
      ///        Table 1: eta_s + eta_p = 3.59e-3 Pa s, eta_s 0.889 of it.
      struct Fluid
      {
        Real etaS = 3.19e-3; ///< Viscosity of the solvent (Pa s).
        Real etaP = 4.0e-4;  ///< Viscosity of the polymer (Pa s).
        Real lambda = 0.06;  ///< Relaxation time (s).
      };

      /// @brief Backward differences of a solver. The blood was at rest before the run,
      ///        so the first step has the order too.
      struct TimeScheme
      {
          std::size_t order = 1; ///< From 1 to 3.

          /// @brief Projections that an order above one extrapolates, a sum of
          ///        Copos::Flow::SplitTerm.
          unsigned extrapolated = Copos::Flow::SplitStrain;
      };

      /**
       * @brief Reads the options of the fluid and prepares the subscales.
       * @param[in] context Processes of the run.
       * @param[in] name Name of the solver and of its output files.
       * @param[in] unknown Name of the unknown of the stress equation.
       * @param[in] time Scheme in time.
       */
      ViscoelasticPlaneAtrium(const Rodin::Context::MPI& context, const std::string& name,
        const std::string& unknown, const TimeScheme& time);

      /// @brief Momentum and continuity, then the terms of the stress, then the
      ///        boundary.
      void setupFlow() final;

      /// @brief Adds to m_flow the terms that contain m_tau or m_chi, and gives the
      ///        stress to m_wallShear.
      virtual void addStress() = 0;

      /**
       * @brief Factor f of the relaxation term f sigma in the last step.
       * @param[in] p Point of a cell.
       * @return 1 for Oldroyd-B.
       */
      virtual Real getRelaxationFactor(const Rodin::Geometry::Point& p) const
      {
        (void)p;
        return 1.0;
      }

      /// @return The velocity that convects a step: the last ones, extrapolated. With
      ///         BDF1 it is m_uOld.
      const VectorGridFunctionType& getTransport() const
      {
        return m_uHistory.getExtrapolation();
      }

      /// @brief Order in time of a projection of the subscales.
      /// @param[in] term Term that it projects.
      /// @return That of the scheme if the projection is extrapolated, or 1.
      std::size_t getOrder(Copos::Flow::SplitTerm term) const
      {
        return (m_time.extrapolated & term) ? m_time.order : 1;
      }

      /// @brief Computes the parameters of a step, at its advecting velocity.
      void updateParameters();

      /**
       * @brief Hands the subscales of the step just solved to the next one.
       *
       * It reads m_u and m_p, and it goes before @ref advanceHistory.
       */
      void advanceSubscales();

      /// @brief Moves the last values to the solutions of m_u and m_tau.
      void advanceHistory();

      /// @brief Projects the split terms that contain the stress.
      virtual void projectStressTerms() = 0;

      Fluid m_fluid;
      TimeScheme m_time;
      Copos::Run::BackwardDifferences m_scheme;
      Real m_stressDivScale = 1.0; ///< Factor of the subscale of div sigma.
      Real m_stressScale = 1.0; ///< Factor of the subscales of S3.

      VectorFESType m_tauh; ///< Symmetric tensors, as (xx, xy, yy).
      CellFESType m_ch;

      VectorTrialFunctionType m_tau; ///< Unknown of the stress equation.
      VectorTestFunctionType m_chi;
      Copos::Run::FieldHistory<VectorGridFunctionType> m_uHistory;
      Copos::Run::FieldHistory<VectorGridFunctionType> m_tauHistory;

      Rodin::Variational::Problem<LinearSystemType, VectorTrialFunctionType,
        ScalarTrialFunctionType, VectorTrialFunctionType, VectorTestFunctionType,
        ScalarTestFunctionType, VectorTestFunctionType>
        m_flow;
      Rodin::Solver::KSP m_flowKSP;

      CellGridFunctionType m_tauK; ///< alpha of the convection.
      CellGridFunctionType m_alphaP; ///< alpha of grad p.
      CellGridFunctionType m_alpha1; ///< alpha of div sigma.
      CellGridFunctionType m_alpha2; ///< alpha of div u.
      CellGridFunctionType m_alpha3; ///< alpha of S3.

      Copos::Flow::ConvectiveSubscale m_subscale;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piConv;
      Copos::Flow::ExtrapolatedProjection<ScalarFESType> m_piDiv;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piGradP;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piDivSigma;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piEps;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LogarithmicPlaneAtrium.h
 * @brief The viscoelastic plane atrium whose unknown is the logarithm psi of the
 *        conformation tensor:
 *
 *   sigma = (eta_p/lambda0) (exp(psi) - I),   lambda0 = max(k lambda, lambda0_min).
 *
 * With k = 1 exp(psi) is the conformation itself. It is always positive definite, and
 * an exponential growth of the stress is a linear one of psi.
 *
 * The relaxation has the factor of Phan-Thien and Tanner, in its simplified linear
 * form,
 *
 *   f = 1 + epsilon (lambda/lambda0) (tr exp(psi) - 2),
 *
 * and epsilon = 0 is Oldroyd-B. That fluid has no bounded steady stress where the
 * velocity gradient has a real eigenvalue above 1/(2 lambda), 8 1/s here, and the
 * corners between the veins and the wall reach 40 to 80 1/s. With f the conformation
 * stays under about 2 lambda |grad u|/epsilon.
 *
 * A step is solved by iterations about (u^k, psi^k), which start from the last step.
 * The momentum equation takes exp(psi) ~ exp(psi^k) + Dexp[psi - psi^k], with the exact
 * derivative of the exponential. The coefficients are computed at the points of
 * quadrature from the field psi (PlanarLogConformation.h).
 *
 * Options, besides those of ViscoelasticPlaneAtrium.h, all with the prefix -la2d_:
 *
 *   lambda0_factor, lambda0_min           k and the lower bound of lambda0 (s)
 *   ptt_epsilon                           epsilon; usual values are 0.02 to 0.25
 *   conformation_its, conformation_tol    largest number of iterations, and the
 *                                         increment of psi that ends them, relative to
 *                                         max(1, |psi|)
 */
#ifndef COPOS_ATRIUM_LOGARITHMICPLANEATRIUM_H
#define COPOS_ATRIUM_LOGARITHMICPLANEATRIUM_H

#include <limits>
#include <string>
#include <vector>

#include "ViscoelasticPlaneAtrium.h"
#include "Copos/Flow/PlanarLogConformation.h"

namespace Rodin::Examples::Heart
{
  /**
   * @brief Plane atrium in the log-conformation.
   *
   * A solver derives from this class and gives the equation of psi, which is m_tau of
   * the parent class.
   */
  class LogarithmicPlaneAtrium : public ViscoelasticPlaneAtrium
  {
    protected:
      /**
       * @brief Reads the options of the logarithm and of the iterations.
       * @param[in] context Processes of the run.
       * @param[in] name Name of the solver and of its output files.
       * @param[in] iterations Default value of -la2d_conformation_its.
       * @param[in] tolerance Default value of -la2d_conformation_tol.
       * @param[in] time Scheme in time.
       */
      LogarithmicPlaneAtrium(const Rodin::Context::MPI& context, const std::string& name,
        int iterations, Real tolerance, const TimeScheme& time);

      /// @brief Adds to m_flow the terms of the equation of psi.
      virtual void addConstitutiveEquation() = 0;

      void addStress() final;
      bool solveFlow() final;
      void projectStressTerms() override;
      std::vector<Diagnostic> getDiagnostics() const final;
      Real getRelaxationFactor(const Rodin::Geometry::Point& p) const final;

      Copos::Flow::LogModel m_model;
      Real m_modulus; ///< eta_p/lambda0 (Pa).

      /// @brief Largest change of psi in one iteration; a larger one is scaled down.
      Real m_maxStep = std::numeric_limits<Real>::infinity();

      VectorGridFunctionType m_psi; ///< psi^k.
      VectorGridFunctionType m_uIt; ///< u^k.
      Copos::Flow::Planar::LogRevision m_revision;

      /// @brief Coefficients of the equation at (psi^k, u^k).
      Copos::Flow::Planar::LogConformation<VectorGridFunctionType, VectorGridFunctionType>
        m_law;

    private:
      int m_maxIterations;
      Real m_tolerance;
      VectorGridFunctionType m_sigma; ///< Nodal stress, for the wall and the output.

      int m_iterations = 0; ///< Of the last step.
      Real m_increment = 0.0; ///< Relative change of psi in the last iteration.
      Real m_maxSigma = 0.0; ///< Largest component of the stress (Pa).
  };
}

#endif

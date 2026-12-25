/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous.cpp
 * @brief The plane atrium with Oldroyd-B blood and the stress as the unknown.
 *
 * It is the standard formulation of Castillo et al., Eqs. (16)-(18). With L = grad u,
 *
 *   sigma/(2 eta_p) - eps(u) + lambda/(2 eta_p) (d sigma/dt + (u.grad) sigma
 *                                                - L sigma - sigma L^T) = 0.
 *
 * The velocity u^n of the last step advects and stretches the stress, so a step is
 * one linear system.
 *
 * Range of use. This formulation does not keep the conformation tensor
 * I + (lambda/eta_p) sigma positive definite, and a solution that loses it is not one
 * of an Oldroyd-B fluid. In a channel of half width H it happens for lambda max|u|/H
 * above 0.4 with 8 cells across and above 0.2 with 16, whatever the time step; with 16
 * cells a faster flow then blows up. The run writes the smallest eigenvalue in its
 * table and warns once. The logarithmic solvers keep the tensor positive.
 *
 * The equation has no condition for the stress of the blood that enters: its value
 * there is left free, which is an approximation.
 *
 * Run (from the build directory, with the mesh of LeftAtrium2D):
 *   mpirun -n 4 ./copos/bin/LeftAtrium2D_viscous -la2d_dt 1e-3
 *
 * Options: those of ViscoelasticPlaneAtrium.h.
 */
#include <algorithm>
#include <cmath>
#include <vector>

#include <Rodin/Alert.h>

#include "ViscoelasticPlaneAtrium.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Run/DistributedProgram.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow::Planar;

  /// @brief Plane atrium with Oldroyd-B blood, in the stress.
  class LeftAtrium2DViscous final : public ViscoelasticPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscous(const Context::MPI& context)
        : ViscoelasticPlaneAtrium(context, "LeftAtrium2D_viscous", "elasticStress"),
          m_conformation(m_sh),
          m_piAdvection(m_tauh, "la2d_proj_"),
          m_piStretch(m_tauh, "la2d_proj_")
      {}

    private:
      void addStress() override
      {
        const Real dt = m_cfg.dt;
        const Real etaP = m_fluid.etaP;
        const Real k = m_fluid.lambda / (2.0 * etaP);
        const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
        const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
        const auto S = tensor(m_tau);
        const auto X = tensor(m_chi);
        const auto advectionX = advection(m_chi, m_uOld);
        const auto stretchX = adjointStretch(X, m_uOld);

        m_flow += Integral(S, symV);

        m_flow += (1.0 / (2.0 * etaP) + k / dt) * Integral(S, X);
        m_flow -= (k / dt) * Integral(tensor(m_tauOld), X);
        m_flow -= Integral(symU, X);
        m_flow += k * Integral(advection(m_tau, m_uOld), X);
        m_flow -= k * Integral(stretch(S, m_uOld), X);

        // S1, the stress (Eq. 52)
        m_flow +=
          m_stressDivScale * Integral(m_alpha1 * divergence(m_tau), divergence(m_chi));
        m_flow -= m_stressDivScale *
          Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi));

        // S3, the stress (Eq. 54)
        m_flow += k * k * Integral(m_alpha3 * advection(m_tau, m_uOld), advectionX);
        m_flow -=
          k * k * Integral(Sqrt(m_alpha3) * tensor(m_piAdvection.get()), advectionX);
        m_flow -= k * k * Integral(m_alpha3 * stretch(S, m_uOld), stretchX);
        m_flow += k * k * Integral(Sqrt(m_alpha3) * tensor(m_piStretch.get()), stretchX);

        m_xdmf.add("elasticStress", m_tau.getSolution());
        m_wallShear.setStress(m_fluid.etaS, m_tau.getSolution());
      }

      bool solveFlow() override
      {
        updateParameters();
        if (!solveOnce(m_flow, m_flowKSP))
          return false;
        advanceSubscales();
        m_uOld.setData(m_u.getSolution().getData());
        m_tauOld.setData(m_tau.getSolution().getData());
        m_maxSigma = std::max(std::abs(m_tauOld.max()), std::abs(m_tauOld.min()));

        // The smallest eigenvalue of I + (lambda/eta_p) sigma at each node.
        m_conformation.project(RealFunction([this](const Point& p) {
          const auto sigma = m_tauOld.getValue(p);
          const Real mean = 0.5 * (sigma(0) + sigma(2));
          const Real radius = std::hypot(0.5 * (sigma(0) - sigma(2)), sigma(1));
          return 1.0 + m_fluid.lambda / m_fluid.etaP * (mean - radius);
        }));
        m_minConformation = m_conformation.min();
        if (isRoot() && !m_hasWarned && m_minConformation <= 0.0)
          Alert::Warning()
            << "[flow] the conformation tensor is not positive definite at "
               "t = "
            << m_t << " s: the stress is not that of an Oldroyd-B fluid. "
            << "Use LeftAtrium2D_viscous_logarithmic_implicit." << Alert::Raise;
        m_hasWarned = m_hasWarned || m_minConformation <= 0.0;
        return true;
      }

      void projectStressTerms() override
      {
        const auto& sigma = m_tau.getSolution();
        // The rule of the load; voigt declares no degree.
        constexpr size_t LoadOrder = 2;
        m_piDivSigma.project(Sqrt(m_alpha1) * divergence(sigma));
        m_piAdvection.project(
          Sqrt(m_alpha3) * voigt(advection(sigma, m_uOld)), LoadOrder);
        m_piStretch.project(
          Sqrt(m_alpha3) * voigt(stretch(tensor(sigma), m_uOld)), LoadOrder);
      }

      std::vector<Diagnostic> getDiagnostics() const override
      {
        return {{"maxSigma", m_maxSigma}, {"minConformation", m_minConformation}};
      }

      ScalarGridFunctionType m_conformation;
      OrthogonalProjection<VectorFESType> m_piAdvection;
      OrthogonalProjection<VectorFESType> m_piStretch;
      Real m_maxSigma = 0.0;        ///< Largest component of the stress (Pa).
      Real m_minConformation = 1.0; ///< Smallest eigenvalue of the conformation.
      bool m_hasWarned = false; ///< Whether the loss of positivity was reported.
  };
}

int main(int argc, char** argv)
{
  return Copos::Run::runSolver<Rodin::Examples::Heart::LeftAtrium2DViscous>(argc, argv);
}

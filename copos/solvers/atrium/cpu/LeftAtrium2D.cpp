/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D.cpp
 * @brief The plane atrium of PlaneAtrium.h with generalized Newtonian blood.
 *
 * The viscosity follows Carreau-Yasuda. Velocity and pressure are of degree one, and
 * the split orthogonal subscales of the convection, the divergence and the pressure
 * gradient stabilize the flow (SplitSubscales.h).
 *
 * Run (from the build directory):
 *   python3 ../copos/solvers/atrium/cpu/LeftAtrium2D/make_la2d_mesh.py \
 *           ../resources/examples/Heart/LeftAtrium2D/RectLAA.mesh \
 *           ../resources/examples/Heart/LeftAtrium2D/RectLAA2D.mesh
 *   mpirun -n 4 ./copos/bin/LeftAtrium2D -la2d_dt 1e-3
 *
 * Options: those of PlaneAtrium.h, and -la2d_pspg_scale, the factor of the subscale
 *          of the pressure gradient.
 */
#include <cmath>

#include "PlaneAtrium.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/DistributedProgram.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Variational;

  /// @brief Plane atrium with Carreau-Yasuda blood.
  class LeftAtrium2D final : public PlaneAtrium
  {
    public:
      explicit LeftAtrium2D(const Rodin::Context::MPI& context)
        : PlaneAtrium(context, "LeftAtrium2D"),
          m_meshVelocity(m_vh),
          m_subscales(readSubscales(), m_sh, m_vh),
          m_flow(m_u, m_p, m_v, m_q),
          m_flowKSP(m_flow)
      {}

    private:
      /// @brief Carreau-Yasuda viscosity (Pa s), with the relaxation time in s.
      struct CarreauYasuda
      {
        Real mu0 = 0.0720;
        Real muInf = 0.0049;
        Real lambda = 6.1529;
        Real n = 0.2081;
        Real yasuda = 1.4173;
        Real gammaRegularization = 1.0e-3; ///< Smallest shear rate (1/s).
      };

      SplitSubscalesParameters readSubscales()
      {
        Copos::Run::readOption("-la2d_pspg_scale", m_cfg.pressureScale, 0);
        SplitSubscalesParameters parameters;
        parameters.density = m_cfg.rho;
        parameters.timeStep = m_cfg.dt;
        parameters.convectionScale = m_cfg.useVMS ? m_cfg.vmsScale : 0;
        parameters.divergenceScale = m_cfg.useVMS ? m_cfg.gradDivScale : 0;
        parameters.pressureScale = m_cfg.pressureScale;
        parameters.viscosity = [cy = m_viscosity](Real squaredShear) {
          const Real shear =
            std::sqrt(cy.gammaRegularization * cy.gammaRegularization + squaredShear);
          return cy.muInf +
            (cy.mu0 - cy.muInf) *
            std::pow(
              1.0 + std::pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda);
        };
        return parameters;
      }

      void setupFlow() override
      {
        const OseenStep step(m_uOld, m_meshVelocity, m_subscales);
        m_flow = FlowBilinearIntegrator(step, m_u, m_v) -
          FlowLinearIntegrator(step, m_v) - Integral(m_p, Div(m_v)) +
          Integral(Div(m_u), m_q) + m_cfg.pressurePenalty * Integral(m_p, m_q);
        addBoundaryConditions(m_flow);
        addPressureStabilization(m_flow, m_subscales, m_p, m_q);

        const auto& u = m_u.getSolution();
        const auto& cy = m_viscosity;
        const auto symmetric = 0.5 * (Jacobian(u) + Transpose(Jacobian(u)));
        const auto shear = Sqrt(cy.gammaRegularization * cy.gammaRegularization +
          2.0 * Dot(symmetric, symmetric));
        m_wallShear.setStress(cy.muInf +
          (cy.mu0 - cy.muInf) *
            Pow(1.0 + Pow(cy.lambda * shear, cy.yasuda), (cy.n - 1.0) / cy.yasuda));
      }

      bool solveFlow() override
      {
        const auto start = CoronaryClock::now();
        m_subscales.setTransport(m_uOld, m_meshVelocity);
        m_timing.vms = secondsSince(start);

        const bool converged = solveOnce(m_flow, m_flowKSP);

        // The projections and the subscale of the step take its own transport and
        // parameters, so they are computed before the velocity is replaced.
        const auto advanceStart = CoronaryClock::now();
        m_subscales.advance(m_uOld, m_u.getSolution(), m_p.getSolution(), m_meshVelocity);
        m_timing.vms += secondsSince(advanceStart);
        m_uOld.setData(m_u.getSolution().getData());
        return converged;
      }

      CarreauYasuda m_viscosity;

      /// @brief Velocity of the mesh, which does not move.
      VectorGridFunctionType m_meshVelocity;
      SplitSubscales<VectorGridFunctionType, ScalarGridFunctionType,
        VectorGridFunctionType>
        m_subscales;
      Problem<LinearSystemType, VectorTrialFunctionType, ScalarTrialFunctionType,
        VectorTestFunctionType, ScalarTestFunctionType>
        m_flow;
      Rodin::Solver::KSP m_flowKSP;
  };
}

int main(int argc, char** argv)
{
  return Copos::Run::runSolver<Rodin::Examples::Heart::LeftAtrium2D>(argc, argv);
}

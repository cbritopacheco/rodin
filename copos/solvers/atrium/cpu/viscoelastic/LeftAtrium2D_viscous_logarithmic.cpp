/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LeftAtrium2D_viscous_logarithmic.cpp
 * @brief The plane atrium in the log-conformation, with the equation of exp(psi).
 *
 * It is the reformulation of Castillo et al., Eqs. (19)-(21), with the sPTT factor f
 * of LogarithmicPlaneAtrium.h. With L = grad u and E = exp(psi),
 *
 *   f (E - I)/(2 lambda0) - eps(u) + lambda/(2 lambda0) (dE/dt + (u.grad) E
 *       - L E - E L^T + 2 eps(u)) = 0.
 *
 * An iteration takes E ~ E^k + Dexp[psi - psi^k], the advection u^k.grad E with psi
 * unknown, the stretch L E^k + E^k L^T with u unknown, so that the elastic answer to
 * the velocity is implicit, and f at psi^k. The advecting velocity of the momentum
 * equation and all the stabilization keep the values of the last step.
 *
 * With one iteration, the default, a step has an error O(dt^2), as BDF1. It needs a
 * Courant number max|u| dt/h below 4; benchmarks/README.md has the measurements.
 *
 * The equation has no condition for psi in the blood that enters: its value there is
 * left free, which is an approximation.
 *
 * Run (from the build directory, with the mesh of LeftAtrium2D):
 *   mpirun -n 4 ./copos/bin/LeftAtrium2D_viscous_logarithmic -la2d_dt 1e-3
 *
 * Options: those of LogarithmicPlaneAtrium.h.
 */
#include "LogarithmicPlaneAtrium.h"
#include "Copos/Run/DistributedProgram.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  /// @brief Plane atrium with sPTT blood, in the exponential of psi.
  class LeftAtrium2DViscousLog final : public LogarithmicPlaneAtrium
  {
    public:
      explicit LeftAtrium2DViscousLog(const Context::MPI& context)
        : LogarithmicPlaneAtrium(
            context, "LeftAtrium2D_viscous_logarithmic", 1, 1.0e-4, {}),
          m_piAdvection(m_tauh, "la2d_proj_"),
          m_piStretch(m_tauh, "la2d_proj_")
      {}

    private:
      void addConstitutiveEquation() override
      {
        const Real dt = m_cfg.dt;
        const Real c = m_fluid.lambda / (2.0 * m_model.lambda0);
        const Real k = m_fluid.lambda / (2.0 * m_fluid.etaP);
        const Real s = m_modulus;
        const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
        const auto X = tensor(m_chi);
        const auto advectionX = advection(m_chi, m_uOld);
        const auto stretchX = adjointStretch(X, m_uOld);

        // E ~ T + C. C is subtracted at the points of quadrature: from nodal values it
        // would miss psi_j Dexp[B_j] between the nodes, and the time derivative would
        // move psi in a fluid at rest.
        const auto T = m_law.dexp(m_tau);
        const auto C = m_law.exp() - m_law.dexp(m_psi);
        const auto oldE = PointwiseTensor(
          [this](const Point& p) {
            return planarExp(unpack(m_tauHistory.getLast().getValue(p)));
          },
          LawOrder);
        const auto relaxation = m_law.scalarAt(
          LogDexp,
          [model = m_model](const PlanarLogPoint& q) {
            return logPTTFactor(model, q.exp.trace() + 1.0) / (2.0 * model.lambda0);
          },
          0);
        const auto rate = relaxation + c / dt;
        const auto I =
          MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

        // One integral for each unknown and one for the known part: the time of the
        // assembly goes with their number.
        m_flow += Integral(rate * T + c * m_law.dexp(Mult(Jacobian(m_tau), m_uIt)), X);
        m_flow += Integral((2.0 * c - 1.0) * symU - c * stretch(m_law.exp(), m_u), X);
        m_flow += Integral(rate * C - (c / dt) * oldE - relaxation * I, X);

        // S1, the stress (Eq. 52)
        m_flow += m_stressDivScale * s *
          Integral(m_alpha1 * m_law.divExp(m_tau), divergence(m_chi));
        m_flow -= m_stressDivScale *
          Integral(Sqrt(m_alpha1) * m_piDivSigma.get(), divergence(m_chi));

        // S3, the stress (Eq. 54), with sigma = s (E - I)
        const auto twoEps = Jacobian(m_uOld) + Transpose(Jacobian(m_uOld));
        m_flow += k * k * s *
          Integral(m_alpha3 * m_law.dexp(Mult(Jacobian(m_tau), m_uOld)), advectionX);
        m_flow -=
          k * k * Integral(Sqrt(m_alpha3) * tensor(m_piAdvection.get()), advectionX);
        m_flow -= k * k * s * Integral(m_alpha3 * stretch(T, m_uOld), stretchX);
        m_flow -=
          k * k * s * Integral(m_alpha3 * (stretch(C, m_uOld) - twoEps), stretchX);
        m_flow += k * k * Integral(Sqrt(m_alpha3) * tensor(m_piStretch.get()), stretchX);
      }

      void projectStressTerms() override
      {
        LogarithmicPlaneAtrium::projectStressTerms();
        const auto twoEps = Jacobian(m_uOld) + Transpose(Jacobian(m_uOld));
        // The rule of the load; voigt declares no degree.
        constexpr size_t LoadOrder = 2;
        m_piAdvection.project(
          Sqrt(m_alpha3) * voigt(m_modulus * m_law.dexp(Mult(Jacobian(m_psi), m_uOld))),
          LoadOrder);
        m_piStretch.project(
          Sqrt(m_alpha3) * voigt(m_modulus * (stretch(m_law.exp(), m_uOld) - twoEps)),
          LoadOrder);
      }

      OrthogonalProjection<VectorFESType> m_piAdvection;
      OrthogonalProjection<VectorFESType> m_piStretch;
  };
}

int main(int argc, char** argv)
{
  return Copos::Run::runSolver<Rodin::Examples::Heart::LeftAtrium2DViscousLog>(
    argc, argv);
}

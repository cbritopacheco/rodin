/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>

#include <petscvec.h>

#include <Rodin/Alert.h>

#include "LogarithmicPlaneAtrium.h"
#include "Copos/Run/GhostedVector.h"

namespace Rodin::Examples::Heart
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  LogarithmicPlaneAtrium::LogarithmicPlaneAtrium(
    const Context::MPI& context, const std::string& name, int iterations, Real tolerance)
    : ViscoelasticPlaneAtrium(context, name, "logConformation"),
      m_model([this] {
        Real factor = 1.0;
        Real minimum = 0.0;
        Real epsilon = 0.1;
        Copos::Run::readOption("-la2d_lambda0_factor", factor);
        Copos::Run::readOption("-la2d_lambda0_min", minimum);
        Copos::Run::readOption("-la2d_ptt_epsilon", epsilon, 0);
        const Real lambda0 = std::max(factor * m_fluid.lambda, minimum);
        if (!(lambda0 > 0.0))
          throw std::invalid_argument(
            "lambda0 = max(k lambda, lambda0_min) must be positive.");
        return LogModel{
          m_fluid.lambda, lambda0, epsilon, 2.0 * (1.0 - lambda0 / m_fluid.lambda)};
      }()),
      m_modulus(m_fluid.etaP / m_model.lambda0),
      m_psi(m_tauh),
      m_uIt(m_vh),
      m_law(m_psi, m_uIt, m_model, m_revision),
      m_maxIterations(iterations),
      m_tolerance(tolerance),
      m_sigma(m_tauh)
  {
    Copos::Run::readOption("-la2d_conformation_its", m_maxIterations, 1);
    Copos::Run::readOption("-la2d_conformation_tol", m_tolerance, 0);
  }

  Real LogarithmicPlaneAtrium::getRelaxationFactor(const Point& p) const
  {
    // A step begins with psi^k = psi^n. The third eigenvalue of exp(psi) is one.
    return logPTTFactor(m_model, m_law.at(p, LogDexp).exp.trace() + 1.0);
  }

  void LogarithmicPlaneAtrium::addStress()
  {
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto I = MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));
    m_flow += m_modulus * Integral(m_law.dexp(m_tau), symV);
    m_flow += m_modulus * Integral(m_law.exp() - m_law.dexp(m_psi) - I, symV);
    addConstitutiveEquation();

    m_xdmf.add("logConformation", m_tau.getSolution());
    m_xdmf.add("elasticStress", m_sigma);
    m_wallShear.setStress(m_fluid.etaS, m_sigma);
  }

  bool LogarithmicPlaneAtrium::solveFlow()
  {
    using Copos::Run::axpy;
    updateParameters();

    const auto normOf = [](const ::Vec& x) {
      Real norm = 0.0;
      const PetscErrorCode ierr = VecNorm(x, NORM_INFINITY, &norm);
      assert(ierr == PETSC_SUCCESS);
      (void)ierr;
      return norm;
    };
    bool converged = false;
    for (m_iterations = 0; !converged && m_iterations < m_maxIterations; ++m_iterations)
    {
      if (!solveOnce(m_flow, m_flowKSP))
        return false;
      // The solution becomes its increment, and the iterate takes it, or a part of it.
      ::Vec& dPsi = m_tau.getSolution().getData();
      ::Vec& dU = m_u.getSolution().getData();
      axpy(-1.0, m_psi.getData(), dPsi);
      axpy(-1.0, m_uIt.getData(), dU);
      const Real step = normOf(dPsi);
      if (!std::isfinite(step))
        return false;
      const Real part = std::min<Real>(1.0, m_maxStep / step);
      m_increment = step / std::max<Real>(1.0, normOf(m_psi.getData()));
      axpy(part, dPsi, m_psi.getData());
      axpy(part, dU, m_uIt.getData());
      ++m_revision;
      converged = part == 1.0 && m_increment < m_tolerance;

      if (isRoot() && m_step < 3)
        Alert::Info() << "[flow] iteration " << (m_iterations + 1)
                      << ": max|dpsi| = " << step << (part < 1.0 ? " (damped)" : "")
                      << Alert::Raise;
    }
    // One iteration is a scheme of its own. Several should reach the tolerance, and
    // only a clear failure is reported.
    constexpr Real Stall = 100.0;
    if (isRoot() && m_maxIterations > 1 && m_increment >= Stall * m_tolerance)
      Alert::Warning() << "[flow] " << m_iterations
                       << " iterations end with max|dpsi| = " << m_increment
                       << Alert::Raise;

    // u and psi are the same iterate, so they stay consistent when it is damped.
    m_u.getSolution().setData(m_uIt.getData());
    m_tau.getSolution().setData(m_psi.getData());
    advanceSubscales();
    m_uOld.setData(m_uIt.getData());
    m_tauOld.setData(m_psi.getData());

    m_sigma.project(
      VectorFunction(size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
        return pack(m_modulus *
          (planarExp(unpack(m_psi.getValue(p))) - Eigen::Matrix2d::Identity()));
      }));
    m_maxSigma = std::max(std::abs(m_sigma.max()), std::abs(m_sigma.min()));
    return true;
  }

  void LogarithmicPlaneAtrium::projectStressTerms()
  {
    m_piDivSigma.project(Sqrt(m_alpha1) * (m_modulus * m_law.divExp(m_psi)));
  }

  std::vector<PlaneAtrium::Diagnostic> LogarithmicPlaneAtrium::getDiagnostics() const
  {
    return {{"maxSigma", m_maxSigma}, {"iterations", static_cast<Real>(m_iterations)},
      {"dpsi", m_increment}};
  }
}

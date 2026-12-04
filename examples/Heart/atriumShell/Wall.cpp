/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Wall.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include <boost/mpi/collectives.hpp>

using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace Rodin::Examples::Heart::AtriumShell
{
  const std::array<Matrix3, 6>& voigtBasis()
  {
    static const std::array<Matrix3, 6> basis = [] {
      std::array<Matrix3, 6> b;
      for (auto& m : b)
        m.setZero();
      b[0](0, 0) = 1;
      b[1](1, 1) = 1;
      b[2](2, 2) = 1;
      b[3](0, 1) = b[3](1, 0) = 1;
      b[4](0, 2) = b[4](2, 0) = 1;
      b[5](1, 2) = b[5](2, 1) = 1;
      return b;
    }();
    return basis;
  }

  Wall::Wall(
    const Parameters& parameters, const Atrium::ProblemData& data, const Fields& fields)
    : m_data(data),
      m_fields(fields),
      m_incompressible(parameters.incompressible),
      m_matrixScale(parameters.wall.passive.matrixScale),
      m_matrixExponent(parameters.wall.passive.matrixExponent),
      m_fiberScale(parameters.wall.passive.fiberScale),
      m_fiberExponent(parameters.wall.passive.fiberExponent),
      m_inverseBulk(parameters.incompressible
          ? Real(0)
          : 1 / (2 * parameters.wall.passive.volumePenalty)),
      m_viscosity(parameters.wall.viscosity),
      m_timeStep(parameters.timeStep),
      m_period(parameters.period),
      m_onset(parameters.activationOnset),
      // 1 kPa s^2/mm^2 = 1e9 kg/m^3.
      m_massCoefficient(1e-9 * parameters.wall.density /
        (NewmarkBeta * parameters.timeStep * parameters.timeStep)),
      m_velocityCoefficient(NewmarkGamma / (NewmarkBeta * parameters.timeStep)),
      m_active([&] {
        Rodin::Solid::ActiveFiberLaw::Parameters active;
        active.stiffness = parameters.wall.activeStiffness;
        active.damping = parameters.wall.activeDamping;
        active.destructionRate = parameters.wall.destructionRate;
        active.crossBridgeStiffness = parameters.wall.crossBridgeStiffness;
        active.contractility = parameters.wall.contractility;
        return Rodin::Solid::ActiveFiberLaw(active);
      }()),
      m_phase(Phase::Static),
      m_waveTime(0),
      m_epoch(1)
  {
    // Edges of a wedge: inner triangle, outer triangle and the three through
    // the thickness.
    static constexpr std::array<std::array<size_t, 2>, 9> Edges{
      {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}}};
    const auto& mesh = m_data.mesh;
    const auto& stabilization = parameters.stabilization;
    const size_t cells = mesh.getShard().getPolytopeCount(3);
    m_tau1.resize(cells);
    m_tau2.resize(cells);
    m_theta.resize(cells);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const auto& vertices = cell->getVertices();
      Real longest = 0, shortest = std::numeric_limits<Real>::infinity();
      for (const auto& edge : Edges)
      {
        const Real length = (mesh.getVertexCoordinates(vertices(edge[0])) -
          mesh.getVertexCoordinates(vertices(edge[1])))
                              .norm();
        longest = std::max(longest, length);
        shortest = std::min(shortest, length);
      }
      const Real h = stabilization.elementSize == Parameters::ElementSize::MinimumEdge
        ? shortest
        : longest;
      const Real slenderness = (shortest / longest) * (shortest / longest);
      const Index i = cell->getIndex();
      m_tau1[i] = stabilization.c1 * h * h / m_matrixScale;
      m_tau2[i] = stabilization.c2 * m_matrixScale;
      // theta = tau_3 s, with tau_3 = c3 mu [(h_min/h_max)^2] and s = 1/(2 mu).
      m_theta[i] = Real(0.5) * stabilization.c3 *
        (stabilization.stress == Parameters::StressStabilization::Slenderness
            ? slenderness
            : Real(1));
      if (!m_fields.normalStress)
        m_theta[i] = 1;
      else if (m_theta[i] > 1)
      {
        Alert::Exception() << "The stress subscale weight tau_3/(2 mu) = " << m_theta[i]
                           << " exceeds one; reduce -shell_c3" << Alert::Raise;
      }
    }
  }

  void Wall::setStatic() noexcept
  {
    m_phase = Phase::Static;
    invalidate();
  }

  void Wall::setDynamic(Real time) noexcept
  {
    m_phase = Phase::Dynamic;
    // Time since the nearest passage of the activation crest through the
    // base, so that the pulse of every cycle is the same smooth function.
    const Real elapsed = time - m_onset;
    m_waveTime = elapsed - m_period * std::round(elapsed / m_period);
    invalidate();
  }

  std::array<std::pair<Real, Real>, 3> Wall::getStabilizationRanges() const
  {
    const auto& mesh = m_data.mesh;
    const auto& comm = mesh.getContext().getCommunicator();
    std::array<std::pair<Real, Real>, 3> ranges;
    const std::array<const std::vector<Real>*, 3> values{&m_tau1, &m_tau2, &m_theta};
    for (size_t k = 0; k < 3; ++k)
    {
      Real lower = std::numeric_limits<Real>::infinity(), upper = -lower;
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        if (!mesh.getShard().isOwned(3, cell->getIndex()))
          continue;
        lower = std::min(lower, (*values[k])[cell->getIndex()]);
        upper = std::max(upper, (*values[k])[cell->getIndex()]);
      }
      ranges[k] = {boost::mpi::all_reduce(comm, lower, boost::mpi::minimum<Real>()),
        boost::mpi::all_reduce(comm, upper, boost::mpi::maximum<Real>())};
    }
    return ranges;
  }

  Real Wall::fiberStrain(const Point& point) const
  {
    const Matrix3 F =
      Matrix3::Identity() + Jacobian(m_fields.displacement).getValue(point).getData();
    const Vector3 f = m_data.fiberAt(point).getData();
    return Real(0.5) * ((F * f).squaredNorm() - 1);
  }

  Rodin::Solid::ActiveFiberLaw::State Wall::predictActive(const Point& point) const
  {
    Rodin::Solid::ActiveFiberLaw::State previous;
    previous.gamma = m_fields.previousGamma(point);
    previous.beta = m_fields.previousBeta(point);
    return m_active.update(m_timeStep, previous, m_fields.previousExtension(point),
      m_fields.extension(point), m_data.electricalAt(point, m_waveTime));
  }

  const Wall::State& Wall::at(const Point& point) const
  {
    const auto& x = point.getReferenceCoordinates();
    auto& entry =
      m_cache.try_emplace(Key{point.getPolytope().getIndex(), {x(0), x(1), x(2)}})
        .first->second;
    if (entry.epoch != m_epoch)
    {
      evaluate(entry.state, point);
      entry.epoch = m_epoch;
    }
    return entry.state;
  }

  void Wall::evaluateIsochoric(
    State& state, const Matrix3& Cinv, Real trC, const Vector3& fiber) const
  {
    // Psi = a/(2b) (exp(b (I1b - 3)) - 1) + af/(2bf) (exp(bf (I4b - 1)^2) - 1),
    // I1b = J^-2/3 tr C, I4b = J^-2/3 f.C f. With psi_i = dPsi/dIib and
    // N_i = dIib/dC:  S_iso = 2 (psi_1 N_1 + psi_4 N_4).
    const Real scale = std::pow(state.J, -Real(2) / 3);
    const Real I4 = (state.F * fiber).squaredNorm();
    const Real stretch = scale * I4 - 1;
    const Real matrix = std::exp(m_matrixExponent * (scale * trC - 3));
    const Real fibers = std::exp(m_fiberExponent * stretch * stretch);
    const Real psi1 = Real(0.5) * m_matrixScale * matrix;
    const Real psi11 = m_matrixExponent * psi1;
    const Real psi4 = m_fiberScale * stretch * fibers;
    const Real psi44 =
      m_fiberScale * fibers * (1 + 2 * m_fiberExponent * stretch * stretch);
    const Matrix3 dyad = fiber * fiber.transpose();
    const Matrix3 N1 = scale * (Matrix3::Identity() - (trC / 3) * Cinv);
    const Matrix3 N4 = scale * (dyad - (I4 / 3) * Cinv);
    state.passive = 2 * (psi1 * N1 + psi4 * N4);
    // D S_iso for D C = Y:
    //   2 sum_i [psi_ii (N_i : Y) N_i + psi_i D N_i],
    //   D N_i = -(C^-1 : Y)/3 N_i + J^-2/3 [-(D I_i)/3 C^-1 + I_i/3 C^-1 Y C^-1],
    // evaluated for Y = 2 E_m, the change of C of the basis tensor E_m.
    const auto& basis = voigtBasis();
    for (size_t m = 0; m < 6; ++m)
    {
      const Matrix3 Y = 2 * basis[m];
      const Real CinvY = Cinv.cwiseProduct(Y).sum();
      const Matrix3 CinvYCinv = Cinv * Y * Cinv;
      const Matrix3 dN1 =
        (-CinvY / 3) * N1 + scale * ((-Y.trace() / 3) * Cinv + (trC / 3) * CinvYCinv);
      const Matrix3 dN4 = (-CinvY / 3) * N4 +
        scale * ((-dyad.cwiseProduct(Y).sum() / 3) * Cinv + (I4 / 3) * CinvYCinv);
      state.tangent[m] = 2 *
        (psi11 * N1.cwiseProduct(Y).sum() * N1 + psi1 * dN1 +
          psi44 * N4.cwiseProduct(Y).sum() * N4 + psi4 * dN4);
    }
  }

  void Wall::evaluate(State& state, const Point& point) const
  {
    const Index cell = point.getPolytope().getIndex();
    const bool dynamic = m_phase == Phase::Dynamic;
    const Matrix3 H = Jacobian(m_fields.displacement).getValue(point).getData();
    state.F = Matrix3::Identity() + H;
    state.J = state.F.determinant();
    const Matrix3 Finv = state.F.inverse();
    state.FinvT = Finv.transpose();
    const Matrix3 Cinv = Finv * state.FinvT;
    const Vector3 fiber = m_data.fiberAt(point).getData();

    // Passive stress: isochoric law and Kelvin-Voigt viscosity nu sym(F^T G),
    // with the Newmark velocity gradient G = grad v* + c_v (grad u - grad u*).
    evaluateIsochoric(state, Cinv, (state.F.transpose() * state.F).trace(), fiber);
    state.velocityGradient.setZero();
    if (dynamic && m_viscosity > 0)
    {
      state.velocityGradient =
        Jacobian(m_fields.predictedVelocity).getValue(point).getData() +
        m_velocityCoefficient *
          (H - Jacobian(m_fields.predictedDisplacement).getValue(point).getData());
      const Matrix3 FtG = state.F.transpose() * state.velocityGradient;
      state.passive += Real(0.5) * m_viscosity * (FtG + FtG.transpose());
    }

    // Volumetric functions: the constraint J - 1 = 0, or G'(J) = ln J / J
    // of the energy mu_v (ln J)^2 with kappa = 2 mu_v.
    state.pressure = m_fields.pressure(point);
    state.pressureGradient = Grad(m_fields.pressure).getValue(point).getData();
    if (m_incompressible)
    {
      state.volumetric = state.J - 1;
      state.gamma = state.J;
      state.gammaRate = state.J;
    }
    else
    {
      const Real logJ = std::log(state.J);
      state.volumetric = logJ / state.J;
      state.gamma = (1 - logJ) / state.J;
      state.gammaRate = (logJ - 2) / state.J;
    }
    state.tau1 = m_tau1[cell];
    state.tau2 = m_tau2[cell];
    state.theta = m_theta[cell];
    state.effectivePressure =
      state.pressure + state.tau2 * (state.volumetric - m_inverseBulk * state.pressure);

    // Active fiber stress and the residuals of the three active fields.
    const Vector3 Ff = state.F * fiber;
    state.fiber = Ff * fiber.transpose();
    const Real strain = Real(0.5) * (Ff.squaredNorm() - 1);
    const Real extension = m_fields.extension(point);
    if (dynamic)
    {
      // Rodin::Solid::ActiveContraction: stress and extension equation at the
      // mean of the current and previous strains and extensions; backward
      // Euler for the cross-bridge stiffness and stress.
      static constexpr Real Midpoint = 0.5;
      const Matrix3 previousF = Matrix3::Identity() +
        Jacobian(m_fields.previousDisplacement).getValue(point).getData();
      const Real previousStrain = Real(0.5) * ((previousF * fiber).squaredNorm() - 1);
      const Real midStrain = Midpoint * (strain + previousStrain);
      const Real previousExtension = m_fields.previousExtension(point);
      Rodin::Solid::ActiveFiberLaw::State previous, current;
      previous.gamma = m_fields.previousGamma(point);
      previous.beta = m_fields.previousBeta(point);
      current.gamma = m_fields.gamma(point);
      current.beta = m_fields.beta(point);
      Rodin::Solid::ActiveFiberLaw::Residual residual;
      m_active.getResidual(residual, m_timeStep, previous, current, midStrain,
        previousExtension, extension, m_data.electricalAt(point, m_waveTime), Midpoint);
      const auto response =
        m_active.getResponse(residual, midStrain, previousExtension, extension, Midpoint);
      state.activeStress = response.stress;
      state.activeStrainTangent = Midpoint * response.dStressDe;
      state.activeExtensionTangent = Midpoint * response.dStressDc;
      for (size_t row = 0; row < 3; ++row)
      {
        state.activeResidual[row] = residual.value[row];
        for (size_t column = 0; column < 3; ++column)
          state.activeDerivative[row][column] = residual.derivative(row, column);
      }
      state.extensionStrainDerivative = residual.strainDerivative[0];
    }
    else
    {
      // Rest: no cross-bridges, so the serial element is unloaded in the mean
      // of each cell; gamma and beta keep their previous values.
      const auto response = m_active.evaluateStatic(strain, extension);
      state.activeStress = response.stress;
      state.activeStrainTangent = response.dStressDe;
      state.activeExtensionTangent = response.dStressDc;
      state.activeResidual = {response.residual,
        m_fields.gamma(point) - m_fields.previousGamma(point),
        m_fields.beta(point) - m_fields.previousBeta(point)};
      state.activeDerivative = {{{response.kcc, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
      state.extensionStrainDerivative = response.kce;
    }

    state.mixed.setZero();
    if (m_fields.normalStress)
    {
      const auto& basis = voigtBasis();
      const Vector3 normal = (*m_fields.normalStress)(point).getData();
      const Vector3 shear = (*m_fields.shearStress)(point).getData();
      for (size_t k = 0; k < 3; ++k)
        state.mixed += normal(k) * basis[k] + shear(k) * basis[3 + k];
    }
    state.stress = state.theta * state.passive + (1 - state.theta) * state.mixed +
      state.activeStress * fiber * fiber.transpose();
  }
}

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodBalance.h
 * @brief Flows, energy and powers of the blood, computed from its fields at the
 *        vertices without the solver that found them.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOODBALANCE_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOODBALANCE_H

#include <algorithm>
#include <functional>

#include "BloodMesh.h"

namespace Copos::Aneurysm
{
  /// @brief Integrals over the faces of an opening.
  struct OpeningFlow
  {
    double area = 0; ///< Present area (m^2).
    double relative = 0; ///< Flow out relative to the mesh, of (u - w).n (m^3/s).
    double absolute = 0; ///< Flow out of u.n (m^3/s).
    double resisted = 0; ///< Integral of ((u - w).n)(u.n) (m^4/s^2).
    double kinetic = 0; ///< Kinetic energy that leaves with the blood (W).
    double tangential = 0; ///< Integral of the tangential (u - w).u (m^4/s^2).
    double pressure = 0; ///< Mean pressure of the blood on it (Pa).
  };

  /**
   * @brief Integrals over the faces of a label that the balances of an opening need.
   * @param[in] mesh Mesh with the present positions.
   * @param[in] label Label of the opening.
   * @param[in] velocity Velocity of the blood.
   * @param[in] oldVelocity Velocity at the start of the step, which convects.
   * @param[in] meshVelocity Velocity of the mesh.
   * @param[in] pressure Pressure of the blood.
   * @param[in] density Density of the blood (kg/m^3).
   * @return The integrals.
   */
  inline OpeningFlow getOpeningFlow(const BloodMesh& mesh, int label,
    const BloodMesh::Field& velocity, const BloodMesh::Field& oldVelocity,
    const BloodMesh::Field& meshVelocity, const BloodMesh::Field& pressure,
    double density)
  {
    OpeningFlow flow;
    for (std::size_t f = 0; f < mesh.faces.size(); ++f)
    {
      if (mesh.labels[f] != label)
        continue;
      const int face = static_cast<int>(f);
      const BloodMesh::Vector3 areaVector = mesh.getAreaVector(face);
      const double area = areaVector.norm();
      const BloodMesh::Vector3 n = areaVector / area;
      flow.area += area;
      for (const int v : mesh.faces[f])
        flow.pressure += area * pressure(v) / BloodMesh::FaceVertices;
      const auto get = [&](const BloodMesh::Field& field, const auto& l) {
        return mesh.getValue(face, l, field);
      };
      flow.absolute +=
        mesh.integrate(face, [&](const auto& l) { return get(velocity, l).dot(n); });
      flow.relative += mesh.integrate(face,
        [&](const auto& l) { return (get(velocity, l) - get(meshVelocity, l)).dot(n); });
      flow.resisted += mesh.integrate(face, [&](const auto& l) {
        const BloodMesh::Vector3 u = get(velocity, l);
        return (u - get(meshVelocity, l)).dot(n) * u.dot(n);
      });
      flow.kinetic += mesh.integrate(face, [&](const auto& l) {
        const BloodMesh::Vector3 u = get(velocity, l);
        const double leaving = (get(oldVelocity, l) - get(meshVelocity, l)).dot(n);
        return 0.5 * density * std::max(leaving, 0.0) * u.squaredNorm();
      });
      flow.tangential += mesh.integrate(face, [&](const auto& l) {
        const BloodMesh::Vector3 u = get(velocity, l);
        const BloodMesh::Vector3 slip = u - get(meshVelocity, l);
        return (slip - slip.dot(n) * n).dot(u);
      });
    }
    if (flow.area > 0)
      flow.pressure /= flow.area;
    return flow;
  }

  /**
   * @brief Kinetic energy of the blood.
   * @param[in] mesh Mesh with the present positions.
   * @param[in] velocity Velocity.
   * @param[in] density Density (kg/m^3).
   * @return @f$ \frac{\rho}{2} \int |u|^2 @f$ (J).
   */
  inline double getKineticEnergy(
    const BloodMesh& mesh, const BloodMesh::Field& velocity, double density)
  {
    double energy = 0;
    for (int c = 0; c < mesh.getCellCount(); ++c)
      energy += mesh.getProduct(c, mesh.getGeometry(c).volume, velocity, velocity);
    return 0.5 * density * energy;
  }

  /**
   * @brief Power that backward Euler dissipates in the blood on the moving mesh.
   *
   * It is @f$ \frac{\rho}{2 \Delta t} \int_{\Omega^n} |u^{n+1} - u^n|^2 @f$: the
   * integrand rides with the vertices, and the volume is that of the start of the
   * step, which is what the geometric conservation law of the step leaves.
   *
   * @param[in] mesh Mesh.
   * @param[in] oldPoints Positions at the start of the step.
   * @param[in] velocity New velocity.
   * @param[in] oldVelocity Velocity at the start of the step.
   * @param[in] density Density (kg/m^3).
   * @param[in] dt Time step (s).
   * @return Power (W).
   */
  inline double getTimeDissipation(const BloodMesh& mesh,
    const std::vector<BloodMesh::Vector3>& oldPoints, const BloodMesh::Field& velocity,
    const BloodMesh::Field& oldVelocity, double density, double dt)
  {
    const BloodMesh::Field change = velocity - oldVelocity;
    double sum = 0;
    for (int c = 0; c < mesh.getCellCount(); ++c)
      sum += mesh.getProduct(c, mesh.getGeometry(c, oldPoints).volume, change, change);
    return 0.5 * density * sum / dt;
  }

  /**
   * @brief Power that the viscosity of the momentum equation dissipates.
   *
   * The viscosity of a cell is that of the shear rate of the velocity of the start of
   * the step, as in the step of the solver, plus the one given by cell.
   *
   * @param[in] mesh Mesh with the present positions.
   * @param[in] velocity New velocity.
   * @param[in] oldVelocity Velocity at the start of the step.
   * @param[in] viscosity Viscosity by the squared shear rate (Pa s).
   * @param[in] added Viscosity added in each cell, or empty (Pa s).
   * @return @f$ \int 2 \mu |\varepsilon(u)|^2 @f$ (W).
   */
  inline double getViscousPower(const BloodMesh& mesh, const BloodMesh::Field& velocity,
    const BloodMesh::Field& oldVelocity, const std::function<double(double)>& viscosity,
    const std::vector<double>& added)
  {
    double power = 0;
    for (int c = 0; c < mesh.getCellCount(); ++c)
    {
      const auto geometry = mesh.getGeometry(c);
      // The old velocity rides with the vertices: its gradient is taken on the new
      // mesh, as the solver does.
      const BloodMesh::Matrix3 old = mesh.getGradient(c, geometry, oldVelocity);
      const BloodMesh::Matrix3 oldRate = old + old.transpose();
      const BloodMesh::Matrix3 gradient = mesh.getGradient(c, geometry, velocity);
      const BloodMesh::Matrix3 rate = gradient + gradient.transpose();
      const double mu =
        viscosity(0.5 * oldRate.squaredNorm()) + (added.empty() ? 0.0 : added[c]);
      power += geometry.volume * 0.5 * mu * rate.squaredNorm();
    }
    return power;
  }

  /**
   * @brief Power of a stress given by cell on the gradient of the velocity.
   * @param[in] mesh Mesh with the present positions.
   * @param[in] velocity Velocity.
   * @param[in] stress Stress of each cell (Pa).
   * @return @f$ \int S : \nabla u @f$ (W).
   */
  inline double getStressPower(const BloodMesh& mesh, const BloodMesh::Field& velocity,
    const std::vector<BloodMesh::Matrix3>& stress)
  {
    double power = 0;
    for (int c = 0; c < mesh.getCellCount(); ++c)
    {
      const auto geometry = mesh.getGeometry(c);
      power += geometry.volume *
        stress[c].cwiseProduct(mesh.getGradient(c, geometry, velocity)).sum();
    }
    return power;
  }

  /**
   * @brief Power that the blood gives through the Robin condition of the wall.
   * @param[in] mesh Mesh with the present positions.
   * @param[in] walls Labels of the wall.
   * @param[in] velocity Velocity of the blood.
   * @param[in] meshVelocity Velocity of the mesh, which is that of the wall there.
   * @param[in] traction Traction @f$ \lambda @f$ of the last solve of the blood, at
   *            the vertices of the mesh (Pa).
   * @param[in] alpha Robin coefficient (Pa s/m).
   * @return @f$ \int (\alpha (u - w) + \lambda) \cdot u @f$ over the wall (W).
   */
  inline double getWallPower(const BloodMesh& mesh, const std::array<int, 2>& walls,
    const BloodMesh::Field& velocity, const BloodMesh::Field& meshVelocity,
    const BloodMesh::Field& traction, double alpha)
  {
    double power = 0;
    for (std::size_t f = 0; f < mesh.faces.size(); ++f)
    {
      if (mesh.labels[f] != walls[0] && mesh.labels[f] != walls[1])
        continue;
      const int face = static_cast<int>(f);
      power += mesh.integrate(face, [&](const auto& l) {
        const BloodMesh::Vector3 u = mesh.getValue(face, l, velocity);
        const BloodMesh::Vector3 w = mesh.getValue(face, l, meshVelocity);
        return (alpha * (u - w) + mesh.getValue(face, l, traction)).dot(u);
      });
    }
    return power;
  }
}

#endif

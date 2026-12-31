/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodShear.cpp
 * @brief Shear stress on the wall and rheology of the blood of a step.
 */
#include "BloodShear.h"

#include <stdexcept>

namespace Copos::Aneurysm
{
  BloodShear::BloodShear(Law law, const BloodMesh& mesh, const LumenSurface& surface)
    : m_law(std::move(law)),
      m_mesh(mesh),
      m_wall(surface)
  {
    if (!m_law.viscosity)
    {
      throw std::invalid_argument(
        "The shear of the blood needs the viscosity of its law.");
    }
    if (mesh.wall.size() != surface.points.size())
      throw std::invalid_argument("The wall is not that of the mesh of the blood.");
    std::vector<std::array<int, 3>> faces;
    for (const auto& triangle : surface.triangles)
    {
      faces.push_back(
        {mesh.wall[triangle[0]], mesh.wall[triangle[1]], mesh.wall[triangle[2]]});
    }
    m_cells = findCellsOfFaces(
      mesh.getCellCount(), [&](int cell, int corner) { return mesh.cells[cell][corner]; },
      faces);
    const std::size_t cells = mesh.cells.size();
    m_volume.assign(cells, 0.0);
    m_shearRate.assign(cells, 0.0);
    m_viscosity.assign(cells, 0.0);
    m_input.gradients.assign(faces.size(), Matrix3::Zero());
    m_input.viscosity.assign(faces.size(), 0.0);
    m_input.lawViscosity.assign(faces.size(), 0.0);
    m_points.assign(surface.points.size(), Vector3::Zero());
  }

  void BloodShear::update(
    Real time, const Field& velocity, const BloodElasticity* elasticity)
  {
    static constexpr Real Quarter = 0.25;
    const BloodMesh& mesh = m_mesh;
    const int vertices = mesh.getVertexCount();
    if (velocity.size() != 3 * vertices)
      throw std::invalid_argument("The velocity of the shear has a wrong size.");
    const auto& viscous = m_law.stressViscosity ? m_law.stressViscosity : m_law.viscosity;
    m_bulk = BulkRheology();
    m_stress.clear();
    if (elasticity)
    {
      m_stress.resize(vertices);
      for (int v = 0; v < vertices; ++v)
      {
        m_stress[v] = elasticity->getStress(v);
        m_bulk.addElasticStress(m_stress[v]);
      }
    }
    for (int c = 0; c < mesh.getCellCount(); ++c)
    {
      const auto geometry = mesh.getGeometry(c);
      const Matrix3 gradient = mesh.getGradient(c, geometry, velocity);
      const Real shearRate = Aneurysm::getShearRate(gradient);
      m_volume[c] = geometry.volume;
      m_shearRate[c] = shearRate;
      m_viscosity[c] = m_law.viscosity(shearRate);
      Matrix3 elastic = Matrix3::Zero();
      Real relaxation = 0;
      if (elasticity)
      {
        for (const int v : mesh.cells[c])
          elastic += Quarter * m_stress[v];
        if (m_law.relaxation)
          relaxation = m_law.relaxation(shearRate);
      }
      m_bulk.add(geometry.volume, gradient, viscous(shearRate), m_viscosity[c], elastic,
        relaxation);
    }

    // The wall: the gradient and the viscosities of the cell of each of its triangles.
    for (std::size_t t = 0; t < m_cells.size(); ++t)
    {
      const int c = m_cells[t];
      m_input.gradients[t] = mesh.getGradient(c, mesh.getGeometry(c), velocity);
      m_input.viscosity[t] = viscous(m_shearRate[c]);
      m_input.lawViscosity[t] = m_viscosity[c];
    }
    m_input.elastic.clear();
    for (std::size_t k = 0; k < mesh.wall.size(); ++k)
    {
      m_points[k] = mesh.points[mesh.wall[k]];
      if (elasticity)
        m_input.elastic.push_back(m_stress[mesh.wall[k]]);
    }
    m_wall.update(m_points, m_input);
    m_record = makeRheologyRecord(time, m_wall, m_bulk, m_law.lowShear);
  }

  BloodShear::Field BloodShear::average(const std::vector<Real>& values) const
  {
    const int vertices = m_mesh.getVertexCount();
    Field sum = Field::Zero(vertices);
    Field weight = Field::Zero(vertices);
    for (int c = 0; c < m_mesh.getCellCount(); ++c)
    {
      for (const int v : m_mesh.cells[c])
      {
        sum(v) += m_volume[c] * values[c];
        weight(v) += m_volume[c];
      }
    }
    for (int v = 0; v < vertices; ++v)
    {
      if (weight(v) > 0)
        sum(v) /= weight(v);
    }
    return sum;
  }

  BloodShear::Field BloodShear::getShearRate() const
  {
    return average(m_shearRate);
  }

  BloodShear::Field BloodShear::getViscosity() const
  {
    return average(m_viscosity);
  }

  BloodShear::Field BloodShear::getElasticStress() const
  {
    Field norm = Field::Zero(m_mesh.getVertexCount());
    for (std::size_t v = 0; v < m_stress.size(); ++v)
      norm(v) = m_stress[v].norm();
    return norm;
  }

  BloodShear::Field BloodShear::getElasticEnergy() const
  {
    static constexpr Real Half = 0.5;
    Field energy = Field::Zero(m_mesh.getVertexCount());
    for (std::size_t v = 0; v < m_stress.size(); ++v)
      energy(v) = Half * m_stress[v].trace();
    return energy;
  }

  BloodShear::Field BloodShear::getWeissenberg() const
  {
    Field number = Field::Zero(m_mesh.getVertexCount());
    if (m_stress.empty() || !m_law.relaxation)
      return number;
    const Field shearRate = getShearRate();
    for (int v = 0; v < number.size(); ++v)
      number(v) = m_law.relaxation(shearRate(v)) * shearRate(v);
    return number;
  }
}

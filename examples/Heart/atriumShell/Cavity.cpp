/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Cavity.h"

#include <array>
#include <cassert>
#include <map>

#include <boost/mpi/collectives.hpp>

using namespace Rodin::Geometry;

namespace Rodin::Examples::Heart::AtriumShell
{
  using Atrium::Vec;

  namespace
  {
    /// Number of vertices of an endocardial facet.
    constexpr size_t FacetVertices = 3;

    Vec reference(const Atrium::MeshType& mesh, Index vertex)
    {
      const auto x = mesh.getVertexCoordinates(vertex);
      return Vec(x(0), x(1), x(2));
    }
  }

  Cavity::Cavity(const Atrium::MeshType& mesh, const Vec& apex)
    : m_mesh(mesh),
      m_apex(apex),
      m_referenceFacetSum(0),
      m_referenceVolume(0)
  {
    const auto& comm = mesh.getContext().getCommunicator();
    const auto& shard = mesh.getShard();
    const auto& connectivity = mesh.getConnectivity();
    m_referenceFacetSum =
      boost::mpi::all_reduce(comm, getFacetSum(nullptr), std::plus<Real>());

    // Inner edge of every owned rim face, oriented as in the inner triangle of
    // its wedge, by opening label.
    std::map<Attribute, std::vector<std::array<Vec, 2>>> rims;
    for (auto face = mesh.getFace(); face; ++face)
    {
      const Index index = face->getIndex();
      const auto label = face->getAttribute();
      if (!shard.isBoundary(index) || !shard.isOwned(2, index) || !label)
        continue;
      const auto& incidence = connectivity.getIncidence({2, 3}, index);
      const auto wedge = mesh.getPolytope(3, *incidence.begin());
      const auto& inner = wedge->getVertices();
      std::array<size_t, 2> position{};
      size_t found = 0;
      for (size_t k = 0; k < FacetVertices; ++k)
      {
        for (const Index vertex : face->getVertices())
        {
          if (vertex == inner(k) && found < 2)
            position[found++] = k;
        }
      }
      // Rim faces hold exactly one edge of the inner triangle; the inner and
      // outer wall facets hold three vertices or none.
      if (found != 2 || face->getVertices().size() == FacetVertices)
        continue;
      if ((position[0] + 1) % FacetVertices != position[1])
        std::swap(position[0], position[1]);
      rims[*label].push_back(
        {reference(mesh, inner(position[0])), reference(mesh, inner(position[1]))});
    }

    // Cone cap of every pulmonary vein, from the centre of its rim. The cone
    // of the mitral rim from the apex has no flux through the origin at the apex.
    Real caps = 0;
    for (const Attribute label : {Attribute(1), Attribute(2), Attribute(3), Attribute(5)})
    {
      Vec sum = Vec::Zero();
      Real count = 0;
      const auto rim = rims.find(label);
      if (rim != rims.end())
      {
        for (const auto& edge : rim->second)
        {
          sum += edge[0] + edge[1];
          count += 2;
        }
      }
      for (size_t k = 0; k < 3; ++k)
        sum(k) = boost::mpi::all_reduce(comm, Real(sum(k)), std::plus<Real>());
      count = boost::mpi::all_reduce(comm, count, std::plus<Real>());
      if (count == 0)
        Alert::Exception() << "Opening " << label << " has no rim faces" << Alert::Raise;
      const Vec centre = sum / count - m_apex;
      Real cap = 0;
      if (rim != rims.end())
      {
        for (const auto& edge : rim->second)
          cap += (edge[1] - m_apex).dot((edge[0] - m_apex).cross(centre)) / 6;
      }
      caps += boost::mpi::all_reduce(comm, cap, std::plus<Real>());
    }
    m_referenceVolume = m_referenceFacetSum + caps;
  }

  Real Cavity::getFacetSum(const Atrium::VectorField* displacement) const
  {
    const auto& shard = m_mesh.getShard();
    Real sum = 0;
    for (auto cell = m_mesh.getCell(); cell; ++cell)
    {
      if (!shard.isOwned(3, cell->getIndex()))
        continue;
      const auto& vertices = cell->getVertices();
      std::array<Vec, FacetVertices> y;
      for (size_t k = 0; k < FacetVertices; ++k)
      {
        y[k] = reference(m_mesh, vertices(k)) - m_apex;
        if (displacement)
        {
          const auto& dofs =
            displacement->getFiniteElementSpace().getDOFs(0, vertices(k));
          for (size_t component = 0; component < 3; ++component)
            y[k](component) += (*displacement)[dofs(component)];
        }
      }
      sum += y[0].dot(y[1].cross(y[2])) / 6;
    }
    return sum;
  }

  Real Cavity::getVolume(const Atrium::VectorField& displacement) const
  {
    const auto& comm = m_mesh.getContext().getCommunicator();
    const Real sum =
      boost::mpi::all_reduce(comm, getFacetSum(&displacement), std::plus<Real>());
    return m_referenceVolume + sum - m_referenceFacetSum;
  }

  void Cavity::linearize(const Atrium::VectorField& displacement, PetscInt offset,
    ::Vec gradient, ::Vec load) const
  {
    PetscErrorCode ierr = VecZeroEntries(gradient);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecZeroEntries(load);
    assert(ierr == PETSC_SUCCESS);
    const auto& shard = m_mesh.getShard();
    const auto& space = displacement.getFiniteElementSpace();
    for (auto cell = m_mesh.getCell(); cell; ++cell)
    {
      if (!shard.isOwned(3, cell->getIndex()))
        continue;
      const auto& vertices = cell->getVertices();
      std::array<Vec, FacetVertices> y;
      std::array<std::array<PetscInt, 3>, FacetVertices> rows;
      for (size_t k = 0; k < FacetVertices; ++k)
      {
        const auto& dofs = space.getDOFs(0, vertices(k));
        y[k] = reference(m_mesh, vertices(k)) - m_apex;
        for (size_t component = 0; component < 3; ++component)
        {
          y[k](component) += displacement[dofs(component)];
          rows[k][component] = offset + static_cast<PetscInt>(dofs(component));
        }
      }
      // d omega / d x_k = (x_{k+1} - c) x (x_{k+2} - c) / 6, and a third of the
      // area vector of the facet for the unit pressure load at each vertex.
      const Vec area = (y[1] - y[0]).cross(y[2] - y[0]) / 6;
      for (size_t k = 0; k < FacetVertices; ++k)
      {
        const Vec derivative =
          y[(k + 1) % FacetVertices].cross(y[(k + 2) % FacetVertices]) / 6;
        ierr = VecSetValues(gradient, 3, rows[k].data(), derivative.data(), ADD_VALUES);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecSetValues(load, 3, rows[k].data(), area.data(), ADD_VALUES);
        assert(ierr == PETSC_SUCCESS);
      }
    }
    for (::Vec vector : {gradient, load})
    {
      ierr = VecAssemblyBegin(vector);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecAssemblyEnd(vector);
      assert(ierr == PETSC_SUCCESS);
    }
    (void)ierr;
  }
}

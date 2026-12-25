/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file InterfaceTest.cpp
 * @brief Checks the pairs of faces and vertices between the fluid and the wall.
 *
 * Two cubes share the face x = 2. The second one is the first one turned about the
 * centre of that face, so the faces and the vertices of the two meshes coincide with
 * other numbers. The control moves the second cube a little.
 *
 * Then the vertices of one interface slide along it, as those of the fluid do when the
 * wall moves. A point must keep its particle. The control searches the nearest point
 * in space instead.
 */
#include <cmath>

#include <gtest/gtest.h>

#include <Rodin/Geometry.h>

#include "Copos/Coronary/Interface.h"
#include "Copos/Coronary/Mesh.h"

#include "../Maximum.h"

using namespace Copos::Coronary;
using Copos::Benchmarks::Maximum;
using namespace Rodin;
using namespace Rodin::Geometry;

namespace
{
  constexpr Attribute Wall = 2;
  constexpr Attribute Inlet = 4;
  constexpr Attribute Ring = 99;

  /**
   * @brief Builds a cube of side 2 with labels on the faces x = 2 and z = 0.
   * @param[in] turned Whether the cube is turned about the point (2, 1, 1).
   * @param[in] shift Displacement along the interface.
   * @return Mesh of tetrahedra with 8 faces on the wall.
   */
  LocalMesh makeCube(bool turned, Real shift = 0)
  {
    LocalMesh mesh = LocalMesh::UniformGrid(Polytope::Type::Tetrahedron, {3, 3, 3});
    Copos::Run::computeConnectivity(mesh);
    auto vertices = getVertices(mesh);
    if (turned)
    {
      for (auto& x : vertices)
        x = Math::SpatialPoint{{4 - x(0), 2 - x(1) + shift, 2 - x(2)}};
      setVertices(mesh, vertices);
    }
    for (auto it = mesh.getBoundary(); it; ++it)
    {
      const auto isOn = [&](Index component, Real value) {
        for (const Index vertex : it->getVertices())
        {
          if (std::abs(vertices[vertex](component) - value) > 1e-12)
            return false;
        }
        return true;
      };
      if (isOn(0, 2))
        mesh.setAttribute({2, it->getIndex()}, Wall);
      else if (isOn(2, 0))
        mesh.setAttribute({2, it->getIndex()}, Inlet);
    }
    return mesh;
  }

  TEST(Interface, PairsTheFacesAndKeepsThePoints)
  {
    const LocalMesh fluid = makeCube(false), solid = makeCube(true);
    const FaceTwins twins = matchFaces(fluid, Wall, solid, Wall);
    ASSERT_EQ(twins.fluidToSolid.size(), 8);
    int renumbered = 0;
    for (const auto& [wet, dry] : twins.fluidToSolid)
    {
      EXPECT_EQ(twins.solidToFluid.at(dry.face).face, wet);
      renumbered += (wet != dry.face);
      const auto face = fluid.getFace(wet);
      const Point p(*face, Math::SpatialPoint{{0.2, 0.3}});
      const Point q = movePointToTwin(p, solid, twins.fluidToSolid);
      Math::SpatialPoint x;
      q.getPolytope().getTransformation().transform(x, q.getReferenceCoordinates());
      EXPECT_LT((x - p.getPhysicalCoordinates()).norm(), 1e-12);
    }
    EXPECT_GT(renumbered, 0);
  }

  TEST(Interface, KeepsTheParticleWhenAMeshMoves)
  {
    const LocalMesh solid = makeCube(true), fluidAtRest = makeCube(false);
    LocalMesh fluid = makeCube(false);
    const FaceTwins twins = matchFaces(fluid, Wall, solid, Wall);
    auto vertices = getVertices(fluid);
    for (auto& x : vertices)
      x(1) += 0.2 * std::sin(x(1)) * x(2);
    setVertices(fluid, vertices);

    Real error = 0, control = 0;
    for (const auto& [dry, wet] : twins.solidToFluid)
    {
      const Point p(*solid.getFace(dry), Math::SpatialPoint{{0.2, 0.3}});
      const auto shiftOf = [&](const Math::SpatialPoint& reference) {
        const Point q(*fluidAtRest.getFace(wet.face), reference);
        return (q.getPhysicalCoordinates() - p.getPhysicalCoordinates()).norm();
      };
      error = Maximum{}(error,
        shiftOf(movePointToTwin(p, fluid, twins.solidToFluid).getReferenceCoordinates()));
      Math::SpatialPoint nearest;
      fluid.getFace(wet.face)->getTransformation().inverse(
        nearest, p.getPhysicalCoordinates());
      control = Maximum{}(control, shiftOf(nearest));
    }
    EXPECT_LT(error, 1e-12);
    EXPECT_GT(control, 0.1);
  }

  TEST(Interface, PairsTheVertices)
  {
    const LocalMesh fluid = makeCube(false), solid = makeCube(true);
    const auto pairs = matchVertices(fluid, {Wall, Ring}, solid, {Wall, Ring});
    EXPECT_EQ(pairs.size(), 9);
    for (const auto& [wet, dry] : pairs)
    {
      const auto x = fluid.getVertexCoordinates(wet);
      EXPECT_LT((x - solid.getVertexCoordinates(dry)).norm(), 1e-12);
    }
  }

  TEST(Interface, TagsTheFacesOfTheWallNextToTheInlet)
  {
    LocalMesh mesh = makeCube(false);
    EXPECT_EQ(tagRing(mesh, Wall, Ring, Inlet), 4);
    EXPECT_EQ(getSurfaceVertices(mesh, Ring, Ring).size(), 6);
  }

  TEST(Interface, ControlRejectsMeshesThatDoNotCoincide)
  {
    const LocalMesh fluid = makeCube(false), solid = makeCube(true, 1e-3);
    EXPECT_THROW(matchFaces(fluid, Wall, solid, Wall), std::runtime_error);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

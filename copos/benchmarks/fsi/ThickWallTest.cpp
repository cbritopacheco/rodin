/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ThickWallTest.cpp
 * @brief Wall extruded from a surface, and the stress of the image that it carries.
 *
 * - Over a flat face the wall is a box: its volume and the areas of its faces are exact.
 *   Over a groove narrower than the wall the cells keep their side.
 * - The prestressed law is the derivative of its energy, and its tangent that of the
 *   stress.
 * - With the stress of linear elasticity the load of the image does not move the wall.
 *   The control is the same load without that stress.
 */

#include <algorithm>
#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Variational.h>

#include "../Box.h"
#include "Copos/Coronary/Mesh.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/ExtrudedWall.h"
#include "Copos/Solid/Prestressed.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using Copos::Benchmarks::getFace;

namespace
{
  using Matrix = Math::SpatialMatrix<Real>;

  constexpr Attribute Outer = 101;
  constexpr Attribute Rim = 102;
  const Attribute Top = getFace(2, true);

  /**
   * @brief Builds the wall over the top of a unit box.
   * @param[in] thickness Thickness of the wall.
   * @param[in] groove Depth of a groove along the middle of the top.
   * @return Mesh of the wall.
   */
  LocalMesh makeWall(Real thickness, Real groove = 0.0)
  {
    auto box = Copos::Benchmarks::makeBox<3>({6, 3, 2}, 1.0 / 6);
    auto vertices = Copos::Coronary::getVertices(box);
    for (auto& x : vertices)
      x(2) *= 1 - groove * std::max(1 - 6 * std::abs(x(0) - 0.5), 0.0);
    Copos::Coronary::setVertices(box, vertices);
    return Copos::Solid::extrudeWall(
      box, {Top}, {.outer = Outer, .rim = Rim}, thickness, 2);
  }

  /// @brief Area of the faces with a label.
  Real getArea(const LocalMesh& mesh, Attribute label)
  {
    Real area = 0.0;
    for (auto it = mesh.getBoundary(); it; ++it)
      area += it->getAttribute() == label ? it->getMeasure() : 0.0;
    return area;
  }

  /// @brief Six times the signed volume of each cell, the least of the mesh.
  Real getSmallestCell(const LocalMesh& mesh)
  {
    Real smallest = std::numeric_limits<Real>::infinity();
    for (auto it = mesh.getCell(); it; ++it)
    {
      const auto& v = it->getVertices();
      Eigen::Matrix3d edges;
      for (int j = 0; j < 3; ++j)
      {
        for (int i = 0; i < 3; ++i)
        {
          edges(i, j) =
            mesh.getVertexCoordinates(v[j + 1])(i) - mesh.getVertexCoordinates(v[0])(i);
        }
      }
      smallest = std::min(smallest, edges.determinant());
    }
    return smallest;
  }

  TEST(Copos_ThickWall, IsABoxOverAFlatFace)
  {
    constexpr Real Thickness = 0.2;
    constexpr Real Length = 1.0, Width = 0.5;
    const auto wall = makeWall(Thickness);
    EXPECT_NEAR(wall.getVolume(), Length * Width * Thickness, 1e-12);
    EXPECT_NEAR(getArea(wall, Top), Length * Width, 1e-12);
    EXPECT_NEAR(getArea(wall, Outer), Length * Width, 1e-12);
    EXPECT_NEAR(getArea(wall, Rim), 2 * (Length + Width) * Thickness, 1e-12);
    EXPECT_GT(getSmallestCell(wall), 0.0);
  }

  TEST(Copos_ThickWall, KeepsItsCellsOverANarrowGroove)
  {
    constexpr Real Thickness = 0.4;
    constexpr Real Groove = 0.9;
    const auto wall = makeWall(Thickness, Groove);
    EXPECT_GT(getSmallestCell(wall), 0.0);
    // The groove is thinner, and the rest of the wall is not.
    EXPECT_LT(wall.getVolume(), getArea(wall, Top) * Thickness);
    Real highest = 0.0;
    for (auto it = wall.getVertex(); it; ++it)
      highest = std::max(highest, wall.getVertexCoordinates(it->getIndex())(2));
    EXPECT_NEAR(highest, 1.0 / 3 + Thickness, 1e-12);
  }

  TEST(Copos_ThickWall, PrestressedLawDerivesFromItsEnergy)
  {
    const auto mesh = Copos::Benchmarks::makeBox<3>({1, 1, 1}, 1.0);
    const Point position(*mesh.getCell(0), Math::SpatialPoint{{0.2, 0.3, 0.1}});
    Copos::Solid::Prestressed law(Rodin::Solid::NeoHookean(5.0, 2.0), [](const Point& x) {
      Matrix stress(3, 3);
      for (std::uint8_t i = 0; i < 3; ++i)
      {
        for (std::uint8_t j = 0; j < 3; ++j)
          stress(i, j) = 1 + x(0) * (i + j) - 0.5 * i * j;
      }
      return stress;
    });
    Rodin::Solid::KinematicState state(3);
    const auto bind = [&](const Matrix& gradient) -> auto& {
      state.setDisplacementGradient(gradient);
      return law.setConstitutivePoint(Rodin::Solid::ConstitutivePoint(position, state));
    };
    Matrix gradient(3, 3), change(3, 3);
    for (std::uint8_t i = 0; i < 3; ++i)
    {
      for (std::uint8_t j = 0; j < 3; ++j)
      {
        gradient(i, j) = 0.05 * (1 + i) - 0.03 * j;
        change(i, j) = 0.4 - 0.1 * i + 0.2 * j * i;
      }
    }
    constexpr Real Step = 1e-5;
    const Matrix after = gradient + Step * change, before = gradient - Step * change;
    Matrix stress, tangent, stressAfter, stressBefore;
    bind(gradient).getFirstPiolaKirchhoffStress(stress);
    law.getMaterialTangent(tangent, change);
    const Real energyAfter = bind(after).getStrainEnergyDensity();
    law.getFirstPiolaKirchhoffStress(stressAfter);
    const Real energyBefore = bind(before).getStrainEnergyDensity();
    law.getFirstPiolaKirchhoffStress(stressBefore);
    EXPECT_NEAR((energyAfter - energyBefore) / (2 * Step), stress.dot(change), 1e-7);
    for (std::uint8_t i = 0; i < 3; ++i)
    {
      for (std::uint8_t j = 0; j < 3; ++j)
      {
        EXPECT_NEAR(
          (stressAfter(i, j) - stressBefore(i, j)) / (2 * Step), tangent(i, j), 1e-7);
      }
    }
  }

  TEST(Copos_ThickWall, LoadOfTheImageDoesNotMoveIt)
  {
    constexpr Real Pressure = 1200.0;
    constexpr Real Lambda = 5.4e4, Mu = 6.0e3;
    const auto wall = makeWall(0.1, 0.2);
    using FES = H1<1, Math::SpatialVector<Real>, LocalMesh>;
    const FES vh(std::integral_constant<size_t, 1>{}, wall, 3);
    PETSc::Variational::TrialFunction u(vh);
    PETSc::Variational::TestFunction v(vh);
    const auto normal = BoundaryNormal(wall);
    const VectorFunction zero(0.0, 0.0, 0.0);
    Problem image(u, v);
    image = LinearElasticityIntegral(u, v)(Lambda, Mu) +
      Pressure * BoundaryIntegral(normal, v).over(Top) + DirichletBC(u, zero).on(Rim);
    image.assemble();
    Copos::Run::solve(image, "image_");

    const Rodin::Solid::NeoHookean plain(Lambda, Mu);
    const Copos::Solid::Prestressed law(
      plain, Copos::Solid::getLinearStress(u.getSolution(), Lambda, Mu));
    PETSc::Variational::GridFunction still(vh);
    still = zero;
    // The first correction of Newton, over the displacement of linear elasticity.
    const auto getCorrection = [&](const auto& material) {
      PETSc::Variational::TrialFunction d(vh);
      Problem step(d, v);
      step = Rodin::Solid::InternalVirtualWorkTangent(material, d, v, still) +
        Rodin::Solid::InternalVirtualWorkResidual(material, v, still) +
        Pressure * BoundaryIntegral(normal, v).over(Top) + DirichletBC(d, zero).on(Rim);
      step.assemble();
      Copos::Run::solve(step, "step_");
      return d.getSolution().norm() / u.getSolution().norm();
    };
    EXPECT_LT(getCorrection(law), 1e-9);
    EXPECT_NEAR(getCorrection(plain), 1.0, 1e-9); // control
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    Copos::Run::setDirectSolver("image_");
    Copos::Run::setDirectSolver("step_");
    return RUN_ALL_TESTS();
  });
}

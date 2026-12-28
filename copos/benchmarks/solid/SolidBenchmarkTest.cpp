/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file SolidBenchmarkTest.cpp
 * @brief Published problems of nearly incompressible solids: the membrane of Cook and two
 *        of the problems of Land et al. for the mechanics of the heart.
 *
 * - Cook's membrane, plane strain, with large displacements: a compressible solid
 *   (E = 1.0985, nu = 0.3, a load of 1 N) and a nearly incompressible one (E = 240.565,
 *   nu = 0.4999, a load of 100). No published table of the second was at hand, so its
 *   value is the one that P2/P1 and P3/P2 agree on. DISABLED_Membranes also gives its
 *   linear limit.
 * - Land et al., problem 1: a beam of 10 x 1 x 1 mm, of the law of Guccione, clamped at
 *   x = 0 and bent by a follower pressure of 4 Pa under it. The number is the height of
 *   the middle of the upper edge of its end, at (10, 0.5, 1) at the start.
 * - Land et al., problem 2: an ellipsoid with the base clamped and 10 kPa inside. The
 *   numbers are the heights of the apex, inside and outside.
 *
 * Taylor-Hood is compared with the stabilised P1/P1 and with P1 and a penalty of the
 * volume, which is the control: it locks. In the ellipsoid Taylor-Hood also has a small
 * penalty, which changes nothing in a solution that keeps its volume. Without it some
 * cells fold on finer meshes, and Newton stops, see DISABLED_LandEllipsoids.
 *
 * Lengths are in mm and stresses in kPa in the problems of Land.
 *
 * References. The values are those of the sources read, not of the figures.
 * - R. D. Cook, Improved two-dimensional finite element, J. Struct. Div. ASCE 100 (1974)
 *   1851-1863: the geometry.
 * - J.-P. Pelteret and A. McBride, The deal.II code gallery: Quasi-static finite-strain
 *   compressible elasticity (2016), doi 10.5281/zenodo.1228964, table of the README: the
 *   compressible membrane, 14.74 mm at the middle of the loaded end.
 * - S. Land et al., Verification of cardiac mechanics software: benchmark problems and
 *   solutions for testing active and passive material behaviour, Proc. R. Soc. A 471
 *   (2015) 20150641: the problems. The numbers are those that the program pulse of
 *   H. Finsberg prints for them in its documentation, with P2/P1.
 */
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Variational.h>

#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Solid/Guccione.h"
#include "Copos/Solid/Penalized.h"
#include "SolidBenchmarks.h"
#include "StaticSolid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Benchmarks;
using Copos::Solid::Guccione;
using Copos::Solid::IncompressibleParameters;
using Copos::Solid::Penalized;

namespace
{
  using Vector = Math::SpatialVector<Real>;

  /// @brief Result of a mesh.
  struct Result
  {
    std::array<Real, 2> values{};
    size_t cells = 0, unknowns = 0, iterations = 0;
    Real seconds = 0; ///< Of the solves, with the assembly.
  };

  /// @brief Prints a result.
  Result print(const std::string& name, const Result& result)
  {
    std::cout << std::left << std::setw(26) << name << std::right << std::setw(8)
              << result.cells << " cells " << std::setw(8) << result.unknowns
              << " unknowns " << std::setw(3) << result.iterations << " iterations "
              << std::fixed << std::setprecision(2) << std::setw(8) << result.seconds
              << " s  " << std::setprecision(4) << result.values[0];
    if (result.values[1] != 0)
      std::cout << ' ' << result.values[1];
    std::cout << std::defaultfloat << std::setprecision(6) << std::endl;
    return result;
  }

  /**
   * @brief Prints a result of the studies by hand, or that there is none.
   * @param[in] name Name in the output.
   * @param[in] run Callable that gives the result.
   */
  template <class Run>
  void study(const std::string& name, const Run& run)
  {
    try
    {
      print(name, run());
    }
    catch (const std::runtime_error& error)
    {
      std::cout << name << ": " << error.what() << std::endl;
    }
  }

  /**
   * @brief Solves with a load that grows in equal steps, or shorter ones when Newton does
   *        not converge.
   * @param[in,out] solid Solid.
   * @param[in,out] load Load that the forms read.
   * @param[in] steps Steps up to the present value of the load.
   * @return Result without its values.
   */
  template <class Solid>
  Result solveSteps(Solid& solid, Real& load, size_t steps)
  {
    constexpr Real Shortest = 1e-3; // step, over the whole load
    constexpr Real Rounding = 1e-12;
    Result result;
    result.unknowns = solid.getSize();
    const auto start = std::chrono::steady_clock::now();
    const Real target = load;
    auto& u = solid.getDisplacement();
    auto& p = solid.getPressure();
    auto lastDisplacement = u;
    auto lastPressure = p;
    Real part = 0, step = Real(1) / steps;
    while (part < 1 - Rounding)
    {
      load = target * std::min(part + step, Real(1));
      try
      {
        result.iterations += solid.getSolver().solve();
      }
      catch (const std::runtime_error&)
      {
        step /= 2;
        if (step < Shortest)
          throw;
        u = lastDisplacement;
        p = lastPressure;
        continue;
      }
      part += step;
      lastDisplacement = u;
      lastPressure = p;
    }
    result.seconds =
      std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
    return result;
  }

  /**
   * @brief Displacement across the axis of the loaded end of the membrane of Cook.
   * @tparam K Degree of the displacement.
   * @tparam L Degree of the pressure, zero for none.
   * @param[in] n Cells along each side.
   * @param[in] law Law.
   * @param[in] parameters Equation of the pressure.
   * @param[in] force Load per unit of depth.
   * @param[in] height Ordinate at the start of the vertex of the loaded end.
   * @param[in] steps Load steps.
   */
  template <size_t K, size_t L, class Law>
  Result solveCook(size_t n, const Law& law, const IncompressibleParameters& parameters,
    Real force, Real height, size_t steps)
  {
    constexpr Real End = 16, Length = 48;
    const auto mesh = makeCookMembrane(n);
    StaticSolid<K, L> solid(mesh, law, parameters);
    Real traction = force / End;
    const VectorFunction shear(
      2, [&traction](const Point&) { return Vector{{0, traction}}; });
    auto load = BoundaryIntegral(shear, solid.getTest());
    load.over(getFace(0, true)).setOrder(K);
    const VectorFunction zero(2, [](const Point&) { return Vector{{0, 0}}; });
    solid.getProblem() -= load;
    solid.getProblem() += DirichletBC(solid.getCorrection(), zero).on(getFace(0, false));
    Result result = solveSteps(solid, traction, steps);
    result.cells = mesh.getCellCount();
    result.values[0] =
      getVertexValue(solid.getDisplacement(), Math::SpatialPoint{Length, height})(1);
    return result;
  }

  constexpr Real CookShear = 80.1938; // E = 240.565 and nu = 0.4999
  constexpr Real CookLambda = 400889.0;
  constexpr Real CookLoad = 100;
  constexpr Real Corner = 60, Middle = 52; // vertices of the loaded end
  constexpr Real Stabilization = 0.1; // tau over h^2 / mu

  /// @brief Parameters of P1/P1 on a membrane, whose cells are near 48 / n long.
  IncompressibleParameters getStabilized(size_t n, Real shear, Real compressibility)
  {
    const Real h = Real(48) / n;
    return {Stabilization * h * h / shear, compressibility, 0};
  }

  TEST(Copos_SolidBenchmark, CompressibleMembraneMatchesThePublishedTable)
  {
    constexpr Real CompressibleTip = 14.74; // mm, of the finest meshes of the table
    const IsochoricNeoHookean law(0.4225, 0.9154); // MPa
    const Result linear = print("P1", solveCook<1, 0>(32, law, {}, 1, Middle, 2));
    const Result coarse = print("P2", solveCook<2, 0>(8, law, {}, 1, Middle, 2));
    const Result fine = print("P2", solveCook<2, 0>(24, law, {}, 1, Middle, 2));
    EXPECT_NEAR(linear.values[0], CompressibleTip, 0.02 * CompressibleTip);
    EXPECT_NEAR(coarse.values[0], CompressibleTip, 0.01 * CompressibleTip);
    EXPECT_NEAR(fine.values[0], CompressibleTip, 0.001 * CompressibleTip);
  }

  TEST(Copos_SolidBenchmark, NearlyIncompressibleMembraneDoesNotLock)
  {
    const Rodin::Solid::NeoHookean law(0.0, CookShear);
    const IncompressibleParameters nearly{0, 1 / CookLambda, 0};
    const Penalized penalized(law, CookLambda);
    constexpr size_t Steps = 4;

    const Real reference =
      print("P3/P2", solveCook<3, 2>(16, law, nearly, CookLoad, Corner, Steps)).values[0];
    const Real high =
      print("P2/P1", solveCook<2, 1>(16, law, nearly, CookLoad, Corner, Steps)).values[0];
    const Real full =
      print("P2/P1, nu = 1/2", solveCook<2, 1>(16, law, {}, CookLoad, Corner, Steps))
        .values[0];
    const Real low = print("P1/P1",
      solveCook<1, 1>(
        16, law, getStabilized(16, CookShear, 1 / CookLambda), CookLoad, Corner, Steps))
                       .values[0];
    const Real locked =
      print("P1, penalty", solveCook<1, 0>(16, penalized, {}, CookLoad, Corner, Steps))
        .values[0];
    EXPECT_NEAR(high, reference, 0.005 * reference);
    EXPECT_NEAR(full, reference, 0.005 * reference);
    EXPECT_NEAR(low, reference, 0.05 * reference);
    // Control: without a pressure P1 gives a part of the displacement.
    EXPECT_LT(locked, 0.6 * reference);
  }

  TEST(Copos_SolidBenchmark, DISABLED_Membranes)
  {
    const Rodin::Solid::NeoHookean law(0.0, CookShear);
    const IncompressibleParameters nearly{0, 1 / CookLambda, 0};
    const Penalized penalized(law, CookLambda);
    constexpr Real Small = 1e-4;
    constexpr size_t Steps = 4;
    const IsochoricNeoHookean compressible(0.4225, 0.9154);
    const auto getLinear = [](Result result) {
      result.values[0] /= Small;
      return result;
    };
    for (size_t n : {4, 8, 16, 32, 64, 128})
    {
      std::cout << "n = " << n << '\n';
      const auto stabilized = getStabilized(n, CookShear, 1 / CookLambda);
      study("linear P1/P1", [&] {
        return getLinear(
          solveCook<1, 1>(n, law, stabilized, Small * CookLoad, Corner, 1));
      });
      study("large P1/P1",
        [&] { return solveCook<1, 1>(n, law, stabilized, CookLoad, Corner, Steps); });
      study("large P1 penalty",
        [&] { return solveCook<1, 0>(n, penalized, {}, CookLoad, Corner, Steps); });
      study("compressible P1",
        [&] { return solveCook<1, 0>(n, compressible, {}, 1, Middle, 2); });
      if (n > 64)
        continue;
      study("linear P2/P1", [&] {
        return getLinear(solveCook<2, 1>(n, law, nearly, Small * CookLoad, Corner, 1));
      });
      study("large P2/P1",
        [&] { return solveCook<2, 1>(n, law, nearly, CookLoad, Corner, Steps); });
      study("large P2/P1 nu = 1/2",
        [&] { return solveCook<2, 1>(n, law, {}, CookLoad, Corner, Steps); });
      study("compressible P2",
        [&] { return solveCook<2, 0>(n, compressible, {}, 1, Middle, 2); });
      if (n > 32)
        continue;
      study("linear P3/P2", [&] {
        return getLinear(solveCook<3, 2>(n, law, nearly, Small * CookLoad, Corner, 1));
      });
      study("large P3/P2",
        [&] { return solveCook<3, 2>(n, law, nearly, CookLoad, Corner, Steps); });
    }
  }

  constexpr Guccione::Parameters Beam{2, 8, 2, 4};
  constexpr Guccione::Parameters Ventricle{10, 1, 1, 1};

  /**
   * @brief Loads a solid of the problems of Land with a follower pressure.
   * @tparam K Degree of the displacement.
   * @tparam L Degree of the pressure, zero for none.
   * @param[in] mesh Mesh (mm).
   * @param[in] law Law (kPa).
   * @param[in] parameters Equation of the pressure.
   * @param[in] load Pressure (kPa) on the faces @p loaded.
   * @param[in] loaded Faces with the pressure.
   * @param[in] clamped Faces that do not move.
   * @param[in] symmetry Faces that only slide, if any.
   * @param[in] points Vertices where the height is measured.
   * @param[in] steps Load steps.
   */
  template <size_t K, size_t L, class Law>
  Result solveLand(const MeshType& mesh, const Law& law,
    const IncompressibleParameters& parameters, Real load, Attribute loaded,
    Attribute clamped, Optional<Attribute> symmetry,
    const std::vector<Math::SpatialPoint>& points, size_t steps)
  {
    StaticSolid<K, L> solid(mesh, law, parameters);
    auto& u = solid.getDisplacement();
    auto& du = solid.getCorrection();
    auto& w = solid.getTest();
    Rodin::Solid::FollowerPressureForce force(load, w, u);
    Rodin::Solid::FollowerPressureTangent stiffness(load, du, w, u);
    force.over(loaded);
    stiffness.over(loaded);
    solid.getProblem() += force;
    solid.getProblem() += stiffness;
    if (symmetry)
    {
      // Reaction near 10 kPa, so the plane moves near 1e-5 mm.
      constexpr Real Penalty = 1e6; // kPa/mm
      const BoundaryNormal normal(mesh);
      solid.getProblem() +=
        Penalty * BoundaryIntegral(Dot(du, normal), Dot(w, normal)).over(*symmetry);
      solid.getProblem() +=
        Penalty * BoundaryIntegral(Dot(u, normal), Dot(w, normal)).over(*symmetry);
    }
    const VectorFunction zero(3, [](const Point&) { return Vector{{0, 0, 0}}; });
    solid.getProblem() += DirichletBC(du, zero).on(clamped);
    Result result = solveSteps(solid, load, steps);
    result.cells = mesh.getCellCount();
    for (size_t i = 0; i < points.size(); ++i)
      result.values[i] = points[i](2) + getVertexValue(u, points[i])(2);
    return result;
  }

  /// @brief Problem 1 with n cells across the beam.
  template <size_t K, size_t L, class Law>
  Result solveBeam(size_t n, const Law& law, const IncompressibleParameters& parameters)
  {
    constexpr Real Pressure = 0.004;
    const auto mesh = makeBox<3>({10 * n, n, n}, Real(1) / n);
    return solveLand<K, L>(mesh, law, parameters, Pressure, getFace(2, false),
      getFace(0, false), {}, {Math::SpatialPoint{10, 0.5, 1}}, 5);
  }

  /// @brief Problem 2 with a number of rings and of layers.
  template <size_t K, size_t L, class Law>
  Result solveEllipsoid(size_t rings, size_t layers, const Law& law,
    const IncompressibleParameters& parameters)
  {
    constexpr Real Pressure = 10;
    const auto mesh = makeEllipsoid(rings, layers);
    return solveLand<K, L>(mesh, law, parameters, Pressure, Ellipsoid::Endocardium,
      Ellipsoid::BaseRing, Attribute(Ellipsoid::Symmetry),
      {Math::SpatialPoint{0, 0, -Ellipsoid::InnerLength},
        Math::SpatialPoint{0, 0, -Ellipsoid::InnerLength - Ellipsoid::Thickness}},
      10);
  }

  constexpr Real BeamHeight = 4.1552; // mm, of pulse with 30 x 3 x 3 cells
  constexpr std::array ApexHeights{-26.5405, -28.1947}; // mm, of pulse
  constexpr Real BeamBulk = 1e3, VentricleBulk = 1e3; // kPa, for the control
  constexpr Real VentricleAid = 50; // kPa, with a pressure: ten times the shear modulus
  constexpr Real BeamShear = 2; // kPa, C b / 2 of the softest direction
  constexpr Real VentricleShear = 5; // kPa

  TEST(Copos_SolidBenchmark, LandBeamHasThePublishedHeight)
  {
    const Guccione law(Beam);
    const Result high = print("beam P2/P1", solveBeam<2, 1>(2, law, {}));
    EXPECT_NEAR(high.values[0], BeamHeight, 0.01 * BeamHeight);
    // Control: the beam of P1 without a pressure is much too stiff.
    const Result locked =
      print("beam P1 penalty", solveBeam<1, 0>(2, Penalized(law, BeamBulk), {}));
    EXPECT_LT(locked.values[0], 0.6 * BeamHeight);
  }

  TEST(Copos_SolidBenchmark, LandEllipsoidHasThePublishedApex)
  {
    const Penalized law(Guccione(Ventricle), VentricleAid);
    const Result high = print("ellipsoid P2/P1", solveEllipsoid<2, 1>(8, 1, law, {}));
    for (size_t i = 0; i < 2; ++i)
      EXPECT_NEAR(high.values[i], ApexHeights[i], 0.01 * std::abs(ApexHeights[i]));
  }

  TEST(Copos_SolidBenchmark, DISABLED_LandBeams)
  {
    const Guccione beam(Beam);
    for (size_t n : {1, 2, 4, 6})
    {
      const std::string name = "beam n = " + std::to_string(n);
      if (n < 5)
      {
        study(name + " P2/P1", [&] { return solveBeam<2, 1>(n, beam, {}); });
        study(name + " P2/P1, bulk 50",
          [&] { return solveBeam<2, 1>(n, Penalized(beam, 50), {}); });
      }
      const size_t m = 2 * n; // P1 on the nodes of P2
      const Real side = Real(1) / m;
      study("beam n = " + std::to_string(m) + " P1/P1", [&] {
        return solveBeam<1, 1>(m, beam, {Stabilization * side * side / BeamShear, 0, 0});
      });
      study(name + " P1 penalty",
        [&] { return solveBeam<1, 0>(n, Penalized(beam, BeamBulk), {}); });
    }
  }

  TEST(Copos_SolidBenchmark, DISABLED_LandEllipsoids)
  {
    const Guccione ventricle(Ventricle);
    for (const auto& [rings, layers] :
      std::vector<std::array<size_t, 2>>{{8, 1}, {12, 2}, {16, 2}, {24, 4}})
    {
      const Real h = Ellipsoid::Thickness / layers;
      const std::string name =
        "ellipsoid " + std::to_string(rings) + " x " + std::to_string(layers);
      if (rings < 24)
      {
        study(name + " P2/P1",
          [&] { return solveEllipsoid<2, 1>(rings, layers, ventricle, {}); });
        for (const Real bulk : {VentricleAid, 4 * VentricleAid})
        {
          study(name + " P2/P1, bulk " + std::to_string(std::lround(bulk)), [&] {
            return solveEllipsoid<2, 1>(rings, layers, Penalized(ventricle, bulk), {});
          });
        }
      }
      study(name + " P1/P1", [&] {
        return solveEllipsoid<1, 1>(
          rings, layers, ventricle, {Stabilization * h * h / VentricleShear, 0, 0});
      });
      study(name + " P1 penalty", [&] {
        return solveEllipsoid<1, 0>(
          rings, layers, Penalized(ventricle, VentricleBulk), {});
      });
    }
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    Copos::Run::setDirectSolver();
    return RUN_ALL_TESTS();
  });
}

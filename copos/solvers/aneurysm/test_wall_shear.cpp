/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_wall_shear.cpp
 * @brief Checks of the shear stress of the wall, of its indices over a window of time
 *        and of the sums of the rheology of the blood (Copos/Aneurysm/WallShear.h).
 *
 * Indices. A vector that does not change has OSI 0 and TAWSS its modulus; one that
 * reverses as a sine has OSI 1/2 and TAWSS @f$ 2 / \pi @f$ of its amplitude; one that
 * points back for a quarter of the window has OSI 1/4. The bounds
 * @f$ \mathrm{TAWSS} \ge |\bar\tau| @f$ and @f$ 0 \le \mathrm{OSI} \le 1/2 @f$ hold for
 * random series.
 *
 * Shear. On a flat wall every face has the same normal, so the vertices must have
 * @f$ (I - n n^T) (2 \mu D + S) n @f$ to rounding for any gradient and any elastic
 * stress. On a tube with the gradient of a parabolic profile the shear is
 * @f$ \mu \, \partial u_z / \partial r @f$ along the axis, with an error that falls
 * with the size of the faces, and its force is the fall of the pressure of Poiseuille
 * times the section.
 *
 * Unequal faces. The checks above have equal faces and one state, which the plain mean
 * of the faces of a vertex and the fields of the other region pass too. Three faces
 * of areas 1, 5 and 10 with their own gradients, viscosities and elastic stresses fix
 * the weights of a vertex and of a region, and a run whose shear, volume, viscosity and
 * elastic energy change from step to step, in steps of unequal length, fixes the peak,
 * the means in time and the largest value of a window.
 *
 * Every check has a control that must fail: the normal of the other side, the traction
 * without its projection on the wall, another viscosity, the elastic part left out, the
 * plain mean of the faces, the other region, the mean without the weights.
 */
#include <algorithm>
#include <numbers>
#include <random>

#include "../atrium/gpu/Check.h"
#include "Copos/Aneurysm/WallShear.h"
#include "TestShapes.h"

using namespace Copos::Aneurysm;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  /// Bound of a value that is exact but for rounding, relative.
  constexpr Real Rounding = 1e-12;

  /// @brief A matrix of random entries. @return Entries between -size and size.
  Matrix3 makeMatrix(std::mt19937& engine, Real size)
  {
    std::uniform_real_distribution<Real> random(-size, size);
    Matrix3 m;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        m(i, j) = random(engine);
    }
    return m;
  }

  /// @brief Checks of the indices of a window of time.
  void checkIndices()
  {
    std::printf(" indices of a window of time\n");
    static constexpr int Steps = 850;
    static constexpr Real Period = 0.85;
    static constexpr Real Amplitude = 3.0;
    const Real dt = Period / Steps;
    const Vector3 direction = Vector3(1.0, -2.0, 0.5).normalized();

    // I1: a vector that does not change.
    ShearIndices constant(1);
    for (int k = 0; k < Steps; ++k)
      constant.add(dt, {Amplitude * direction});
    const ShearIndex still = constant.getIndex(0);
    check(std::abs(still.tawss / Amplitude - 1) < Rounding && still.osi < Rounding,
      "I1 constant vector: TAWSS over its modulus", still.tawss / Amplitude, 1.0);
    check(std::abs(still.rrt * Amplitude - 1) < Rounding && still.ecap < Rounding,
      "I1 constant vector: RRT times its modulus", still.rrt * Amplitude, 1.0);
    check((constant.getMeanStress(0) - Amplitude * direction).norm() < Rounding &&
        std::abs(constant.getPeak(0) / Amplitude - 1) < Rounding,
      "I1 constant vector: mean vector and peak", constant.getPeak(0), Amplitude);

    // I2: a vector that reverses as a sine. The sum of the steps is the rule of the
    // rectangles, whose error for |sin| over a period is pi^2 / (3 N^2).
    static constexpr Real SineTolerance = 1e-5;
    ShearIndices sine(1);
    ShearIndices rectified(1);
    for (int k = 0; k < Steps; ++k)
    {
      const Real value = Amplitude * std::sin(2 * std::numbers::pi * (k + 1) / Steps);
      sine.add(dt, {value * direction});
      rectified.add(dt, {std::abs(value) * direction});
    }
    const ShearIndex reversing = sine.getIndex(0);
    const Real mean = 2 * Amplitude / std::numbers::pi;
    check(std::abs(reversing.osi - 0.5) < Rounding, "I2 sine: OSI", reversing.osi, 0.5);
    check(std::abs(reversing.tawss / mean - 1) < SineTolerance,
      "I2 sine: TAWSS over 2/pi of the amplitude", reversing.tawss / mean, 1.0);
    check(std::abs(reversing.ecap * mean / 0.5 - 1) < SineTolerance,
      "I2 sine: ECAP over OSI/TAWSS", reversing.ecap * mean / 0.5, 1.0);
    check(std::abs(reversing.rrt * ShearStressFloor - 1) < Rounding,
      "I2 sine: RRT is one over the floor where the shear only reverses", reversing.rrt,
      1 / ShearStressFloor);
    // Control: the modulus of that sine does not reverse, and its OSI is not 1/2.
    const ShearIndex same = rectified.getIndex(0);
    check(!(std::abs(same.osi - 0.5) < Rounding) &&
        std::abs(same.tawss / mean - 1) < SineTolerance,
      "I2 control: the rectified sine has the same TAWSS and no OSI", same.osi);

    // I3: three quarters of the window one way and one quarter the other.
    static constexpr int Quarter = Steps / 4;
    static constexpr int Whole = 4 * Quarter;
    ShearIndices mixed(1);
    for (int k = 0; k < Whole; ++k)
      mixed.add(dt, {(k < Quarter ? -Amplitude : Amplitude) * direction});
    const ShearIndex part = mixed.getIndex(0);
    check(std::abs(part.osi - 0.25) < Rounding, "I3 a quarter backwards: OSI", part.osi,
      0.25);
    check(std::abs(part.rrt * Amplitude / 2 - 1) < Rounding &&
        std::abs(part.ecap * Amplitude / 0.25 - 1) < Rounding,
      "I3 a quarter backwards: RRT over 2 / TAWSS", part.rrt * Amplitude / 2, 1.0);
    // Control: half the window backwards is not a quarter.
    ShearIndices half(1);
    for (int k = 0; k < Whole; ++k)
      half.add(dt, {(k < 2 * Quarter ? -Amplitude : Amplitude) * direction});
    check(!(std::abs(half.getIndex(0).osi - 0.25) < Rounding),
      "I3 control: half the window backwards fails", half.getIndex(0).osi);

    // I4: bounds for random series, with the part of the elastic stress.
    static constexpr int Vertices = 200;
    static constexpr int RandomSteps = 60;
    std::mt19937 engine(7);
    std::uniform_real_distribution<Real> random(-1.0, 1.0);
    std::uniform_real_distribution<Real> length(1e-4, 2e-3);
    ShearIndices series(Vertices);
    std::vector<Vector3> stress(Vertices);
    std::vector<Vector3> elastic(Vertices);
    std::vector<Real> viscosity(Vertices, 3.5e-3);
    for (int k = 0; k < RandomSteps; ++k)
    {
      for (int v = 0; v < Vertices; ++v)
      {
        // Some vertices keep their direction and some see no stress at all.
        const Real scale = v % 10 == 0 ? 0.0 : std::pow(10.0, 3 * random(engine));
        stress[v] = scale * Vector3(random(engine), random(engine), random(engine));
        if (v % 7 == 0)
          stress[v] = scale * Vector3(1.0, 0.5, 0.0);
        elastic[v] = 0.4 * stress[v];
      }
      series.add(length(engine), stress, elastic, viscosity);
    }
    Real lowestOsi = 1, highestOsi = 0, lowestTawss = 1, excess = 0, share = 0;
    bool isFinite = true;
    for (int v = 0; v < Vertices; ++v)
    {
      const ShearIndex index = series.getIndex(v);
      lowestOsi = std::min(lowestOsi, index.osi);
      highestOsi = std::max(highestOsi, index.osi);
      lowestTawss = std::min(lowestTawss, index.tawss);
      excess = std::max(excess, series.getMeanStress(v).norm() - index.tawss);
      isFinite = isFinite && std::isfinite(index.rrt) && std::isfinite(index.ecap) &&
        index.rrt > 0 && index.ecap >= 0;
      if (index.tawss > 0)
        share = larger(share, std::abs(series.getMeanElastic(v) / index.tawss - 0.4));
    }
    check(lowestOsi >= 0 && highestOsi <= 0.5, "I4 random series: largest OSI",
      highestOsi, 0.5);
    check(lowestOsi == 0 && highestOsi > 0.3,
      "I4 random series: the OSI covers its range", highestOsi - lowestOsi);
    check(lowestTawss >= 0 && excess < Rounding,
      "I4 random series: modulus of the mean vector above TAWSS", excess, 0.0);
    check(isFinite, "I4 random series: RRT and ECAP are finite");
    check(share < Rounding, "I4 random series: share of the elastic part", share, 0.0);
    check(std::abs(series.getMeanViscosity(3) / 3.5e-3 - 1) < Rounding,
      "I4 random series: mean viscosity", series.getMeanViscosity(3), 3.5e-3);
    series.reset();
    check(
      series.getTime() == 0 && series.getIndex(5).tawss == 0 && series.getPeak(5) == 0,
      "I5 an emptied window has no time and no stress");
  }

  /// @brief A flat square of two regions in the plane z = 0, turned towards +z.
  LumenSurface makeSquare(bool isTurned)
  {
    static constexpr int Side = 4;
    static constexpr Real Size = 1e-3;
    LumenSurface s;
    for (int j = 0; j <= Side; ++j)
    {
      for (int i = 0; i <= Side; ++i)
        s.points.emplace_back(Size * i, Size * j * (1 + 0.1 * i), 0.0);
    }
    for (int j = 0; j < Side; ++j)
    {
      for (int i = 0; i < Side; ++i)
      {
        const int a = j * (Side + 1) + i;
        const int b = a + 1;
        const int c = a + Side + 1;
        const int d = c + 1;
        s.triangles.push_back({a, b, d});
        s.triangles.push_back({a, d, c});
        const Region region = i < Side / 2 ? Region::Artery : Region::Sac;
        s.region.push_back(region);
        s.region.push_back(region);
      }
    }
    if (isTurned)
    {
      for (auto& triangle : s.triangles)
        std::swap(triangle[1], triangle[2]);
    }
    s.opening.assign(s.points.size(), -1);
    return s;
  }

  /// @brief Checks of the shear on a flat wall, exact for any stress.
  void checkFlatWall()
  {
    std::printf(" flat wall\n");
    static constexpr Real Viscosity = 3.5e-3;
    static constexpr Real Rate = 200.0;
    static constexpr Real Stress = 2.0;
    // Part of the area of the sac of the square that its vertices on the border with
    // the artery weigh: a third of the triangles of the sac that have them.
    static constexpr Real BorderShare = 37.0 / 156.0;
    std::mt19937 engine(11);
    const Matrix3 gradient = makeMatrix(engine, Rate);
    Matrix3 elastic = makeMatrix(engine, Stress);
    elastic = (elastic + elastic.transpose()).eval();
    const Vector3 normal(0, 0, 1);
    const Matrix3 viscous = Viscosity * (gradient + gradient.transpose());
    const Matrix3 projector = Matrix3::Identity() - normal * normal.transpose();
    const Vector3 exact = projector * (viscous + elastic) * normal;
    const Vector3 exactElastic = projector * elastic * normal;
    const Real scale = exact.norm();

    const LumenSurface surface = makeSquare(false);
    const auto getError = [&](const LumenSurface& wall, Real viscosity, bool hasElastic,
                            const Vector3& reference) {
      WallShear shear(wall);
      WallShear::Input input;
      input.gradients.assign(wall.triangles.size(), gradient);
      input.viscosity.assign(wall.triangles.size(), viscosity);
      if (hasElastic)
        input.elastic.assign(wall.points.size(), elastic);
      shear.update(wall.points, input);
      Real error = 0;
      for (const Vector3& stress : shear.getStress())
        error = larger(error, (stress - reference).norm() / scale);
      return error;
    };
    const Real error = getError(surface, Viscosity, true, exact);
    check(error < Rounding, "S1 shear of the vertices of a flat wall", error, 0.0);
    // Controls.
    const Real turned = getError(makeSquare(true), Viscosity, true, exact);
    check(!(turned < 1.0), "S2 control: the normal of the other side fails", turned);
    const Real whole = getError(surface, Viscosity, true, (viscous + elastic) * normal);
    check(
      !(whole < 0.01), "S3 control: the traction without its projection fails", whole);
    const Real thicker = getError(surface, 2 * Viscosity, true, exact);
    check(!(thicker < 0.01), "S4 control: twice the viscosity fails", thicker);
    const Real plain = getError(surface, Viscosity, false, exact);
    check(!(plain < 0.01), "S5 control: the elastic part left out fails", plain);

    // The part of the elastic stress, the viscosity of the law and the means.
    WallShear shear(surface);
    WallShear::Input input;
    input.gradients.assign(surface.triangles.size(), gradient);
    input.viscosity.assign(surface.triangles.size(), Viscosity);
    input.lawViscosity.assign(surface.triangles.size(), 3 * Viscosity);
    input.elastic.assign(surface.points.size(), elastic);
    shear.update(surface.points, input);
    Real elasticError = 0;
    for (const Vector3& stress : shear.getElasticStress())
      elasticError = larger(elasticError, (stress - exactElastic).norm() / scale);
    check(elasticError < Rounding, "S6 part of the elastic stress", elasticError, 0.0);
    const Real share = exactElastic.dot(exact) / exact.squaredNorm();
    check(std::abs(shear.getElasticShare(Region::Sac) - share) < Rounding,
      "S6 share of the elastic stress along the shear",
      shear.getElasticShare(Region::Sac), share);
    check(std::abs(shear.getViscosity()[7] / (3 * Viscosity) - 1) < Rounding,
      "S7 the viscosity that is written is that of the law", shear.getViscosity()[7],
      3 * Viscosity);

    // Areas: the square is 4 mm along x and from 4 to 5.6 mm across, with half of its
    // length in each region. A field of degree one has its exact mean.
    const Real artery = shear.getArea(Region::Artery);
    const Real sac = shear.getArea(Region::Sac);
    check(
      std::abs(artery / 8.8e-6 - 1) < Rounding && std::abs(sac / 10.4e-6 - 1) < Rounding,
      "S8 areas of the two regions (m^2)", sac, 10.4e-6);
    std::vector<Real> field(surface.points.size());
    std::vector<Real> ones(surface.points.size(), 1.0);
    for (std::size_t v = 0; v < field.size(); ++v)
      field[v] = surface.points[v](0);
    // Mean of x over a strip between x0 and x1 whose width grows as 1 + 100 x.
    const auto getMean = [](Real from, Real to) {
      const auto moment = [](Real x, int power) {
        return power == 0 ? x + 50 * x * x : x * x / 2 + 100 * x * x * x / 3;
      };
      return (moment(to, 1) - moment(from, 1)) / (moment(to, 0) - moment(from, 0));
    };
    check(
      std::abs(shear.getMean(Region::Sac, field) / getMean(2e-3, 4e-3) - 1) < Rounding,
      "S9 mean of a field of degree one over the sac", shear.getMean(Region::Sac, field),
      getMean(2e-3, 4e-3));
    check(std::abs(shear.getMean(Region::Artery, ones) - 1) < Rounding,
      "S9 mean of one over the artery", shear.getMean(Region::Artery, ones), 1.0);
    check(
      !(std::abs(shear.getMean(Region::Artery, field) / getMean(2e-3, 4e-3) - 1) < 0.1),
      "S9 control: the mean over the other region fails",
      shear.getMean(Region::Artery, field));
    check(shear.getLargest(Region::Artery, field) == 2e-3 &&
        shear.getSmallest(Region::Sac, field) == 2e-3 &&
        shear.getLargest(Region::Sac, field) == 4e-3,
      "S10 largest and smallest values of a region", shear.getLargest(Region::Sac, field),
      4e-3);
    // Vertices below 2.5 mm on the sac: those of its border with the artery, which
    // weigh a third of the triangles of the sac that have them.
    const Real below = shear.getFractionBelow(Region::Sac, field, 2.5e-3);
    check(std::abs(below / BorderShare - 1) < Rounding,
      "S11 part of the area of the sac below a value", below, BorderShare);
    check(shear.getFractionBelow(Region::Sac, field, 5e-3) > 1 - Rounding &&
        shear.getFractionBelow(Region::Sac, field, 1e-3) == 0,
      "S11 all of it and none of it", shear.getFractionBelow(Region::Sac, field, 5e-3),
      1.0);
    // The three columns of vertices of the sac, at 2, 3 and 4 mm, weigh 37/156, 1/2 and
    // 41/156 of its area: the value below which a part of the area lies steps there.
    static constexpr Real AfterMiddle = BorderShare + 0.5;
    static constexpr Real Margin = 0.01;
    check(shear.getQuantile(Region::Sac, field, 0.5) == 3e-3 &&
        shear.getQuantile(Region::Sac, field, HighQuantile) == 4e-3 &&
        shear.getQuantile(Region::Sac, field, BorderShare - Margin) == 2e-3,
      "S16 median of a field over the area of the sac",
      shear.getQuantile(Region::Sac, field, 0.5), 3e-3);
    check(shear.getQuantile(Region::Sac, field, BorderShare + Margin) == 3e-3 &&
        shear.getQuantile(Region::Sac, field, AfterMiddle - Margin) == 3e-3 &&
        shear.getQuantile(Region::Sac, field, AfterMiddle + Margin) == 4e-3 &&
        shear.getQuantile(Region::Sac, field, 1.0) == 4e-3,
      "S16 its steps are at the areas of the vertices",
      shear.getQuantile(Region::Sac, field, AfterMiddle + Margin), 4e-3);
    // Controls: the median of the other region, and a count of the vertices, of which
    // each column has a third, in the place of their areas.
    check(!(shear.getQuantile(Region::Artery, field, 0.5) == 3e-3),
      "S17 control: the median over the other region fails",
      shear.getQuantile(Region::Artery, field, 0.5));
    static constexpr Real ThirdOfVertices = 1.0 / 3.0;
    check(BorderShare + Margin < ThirdOfVertices &&
        !(shear.getQuantile(Region::Sac, field, ThirdOfVertices - Margin) == 2e-3),
      "S17 control: the same part of the vertices is another value",
      shear.getQuantile(Region::Sac, field, ThirdOfVertices - Margin));
  }

  /**
   * @brief Checks of the means of a vertex and of a region where the faces differ.
   *
   * Three triangles around a vertex, of areas 1, 5 and 10 and two normals: the small
   * one is of the artery and the others of the sac. Each has its own gradient and
   * viscosities behind it, and each vertex its own elastic stress, so the mean of a
   * vertex is exact only with the areas of its faces, and the sums of a region only
   * with its own faces.
   */
  void checkUnequalFaces()
  {
    std::printf(" faces of unequal areas\n");
    static constexpr Real Size = 1e-3;
    static constexpr int Faces = 3;
    static constexpr int Vertices = 5;
    static constexpr Real Third = 1.0 / 3.0;
    LumenSurface surface;
    surface.points = {
      {0, 0, 0}, {Size, 0, 0}, {0, Size, 0}, {-3 * Size, 0, 4 * Size}, {0, -2 * Size, 0}};
    surface.triangles = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}};
    surface.region = {Region::Artery, Region::Sac, Region::Sac};
    surface.opening.assign(surface.points.size(), -1);
    // Their areas and normals, by hand: the last two are in the plane 4 x + 3 z = 0.
    const std::array<Real, Faces> area{
      0.5 * Size * Size, 2.5 * Size * Size, 5 * Size * Size};
    const std::array<Vector3, Faces> normal{
      Vector3(0, 0, 1), Vector3(0.8, 0, 0.6), Vector3(0.8, 0, 0.6)};
    // The artery is sheared less than the sac and the largest face the most, so that
    // the two regions differ in their means and in their largest values.
    static constexpr std::array<Real, Faces> Rate{60.0, 250.0, 400.0};
    static constexpr std::array<Real, Faces> Viscosity{3.5e-3, 5.0e-3, 4.2e-3};
    static constexpr std::array<Real, Faces> LawViscosity{6.0e-3, 9.0e-3, 4.5e-3};
    static constexpr Real Stress = 0.4;
    std::mt19937 engine(23);
    WallShear::Input input;
    for (int f = 0; f < Faces; ++f)
    {
      input.gradients.push_back(makeMatrix(engine, Rate[f]));
      input.viscosity.push_back(Viscosity[f]);
      input.lawViscosity.push_back(LawViscosity[f]);
    }
    for (int v = 0; v < Vertices; ++v)
    {
      const Matrix3 elastic = makeMatrix(engine, Stress);
      input.elastic.push_back(elastic + elastic.transpose());
    }
    WallShear shear(surface);
    shear.update(surface.points, input);

    // Shear of each face and its elastic part, then those of the vertices: the vertex 0
    // has the three faces, 2 the first two, 3 the last two, and 1 and 4 one each.
    const auto getTraction = [](const Matrix3& stress, const Vector3& n) {
      return Vector3((Matrix3::Identity() - n * n.transpose()) * stress * n);
    };
    std::array<Vector3, Faces> faceStress, faceElastic;
    for (int f = 0; f < Faces; ++f)
    {
      const auto& [a, b, c] = surface.triangles[f];
      const Matrix3 mean =
        Third * (input.elastic[a] + input.elastic[b] + input.elastic[c]);
      const Matrix3& gradient = input.gradients[f];
      faceElastic[f] = getTraction(mean, normal[f]);
      faceStress[f] = faceElastic[f] +
        getTraction(Viscosity[f] * (gradient + gradient.transpose()), normal[f]);
    }
    const auto getVertices = [&](const auto& face, const auto& weight) {
      using Value = std::decay_t<decltype(face[0])>;
      return std::array<Value, Vertices>{
        Value((weight[0] * face[0] + weight[1] * face[1] + weight[2] * face[2]) /
          (weight[0] + weight[1] + weight[2])),
        face[0],
        Value((weight[0] * face[0] + weight[1] * face[1]) / (weight[0] + weight[1])),
        Value((weight[1] * face[1] + weight[2] * face[2]) / (weight[1] + weight[2])),
        face[2]};
    };
    const std::array<Real, Faces> one{1.0, 1.0, 1.0};
    const auto stress = getVertices(faceStress, area);
    const auto elastic = getVertices(faceElastic, area);
    const auto viscosity = getVertices(LawViscosity, area);
    const auto plain = getVertices(faceStress, one);
    Real scale = 0;
    Real error = 0;
    Real elasticError = 0;
    Real viscosityError = 0;
    Real plainError = 0;
    for (int v = 0; v < Vertices; ++v)
    {
      scale = larger(scale, stress[v].norm());
      error = larger(error, (shear.getStress()[v] - stress[v]).norm());
      elasticError =
        larger(elasticError, (shear.getElasticStress()[v] - elastic[v]).norm());
      viscosityError =
        larger(viscosityError, std::abs(shear.getViscosity()[v] / viscosity[v] - 1));
      plainError = larger(plainError, (shear.getStress()[v] - plain[v]).norm());
    }
    check(error < Rounding * scale,
      "S18 shear of a vertex: the mean of its faces by their areas", error / scale, 0.0);
    check(elasticError < Rounding * scale && viscosityError < Rounding,
      "S18 its elastic part and its viscosity, the same mean", elasticError / scale, 0.0);
    check(!(plainError < 0.01 * scale),
      "S19 control: the plain mean of the faces of a vertex fails", plainError / scale);

    // Weights of the vertices in each region: a third of their faces there.
    const std::array<Real, Vertices> arteryWeight{
      Third * area[0], Third * area[0], Third * area[0], 0.0, 0.0};
    const std::array<Real, Vertices> sacWeight{Third * (area[1] + area[2]), 0.0,
      Third * area[1], Third * (area[1] + area[2]), Third * area[2]};
    Real weightError = 0;
    for (int v = 0; v < Vertices; ++v)
    {
      weightError = larger(weightError,
        std::abs(shear.getVertexArea(Region::Artery)[v] - arteryWeight[v]) / area[0]);
      weightError = larger(weightError,
        std::abs(shear.getVertexArea(Region::Sac)[v] - sacWeight[v]) / area[0]);
    }
    check(weightError < Rounding &&
        std::abs(shear.getArea(Region::Artery) / area[0] - 1) < Rounding &&
        std::abs(shear.getArea(Region::Sac) / (area[1] + area[2]) - 1) < Rounding,
      "S20 area of each region that a vertex weighs", weightError, 0.0);

    // The record of a step: means, largest values, low shear and elastic share of
    // each region, from the vectors of the vertices above.
    struct Sums
    {
      Real mean = 0; ///< Mean of the modulus (Pa).
      Real largest = 0; ///< Largest modulus of a vertex of the region (Pa).
      Real low = 0; ///< Part of the area below the threshold.
      Real share = 0; ///< Share of the elastic stress, with the areas.
      Real plainShare = 0; ///< The same with every vertex weighing the same.
    };
    // The threshold is between the moduli of the vertices 2 and 3 of the sac.
    const Real threshold = 0.5 * (stress[2].norm() + stress[3].norm());
    const auto getSums = [&](const std::array<Real, Vertices>& weight) {
      Sums sums;
      Real whole = 0;
      Real carried = 0;
      Real plainWhole = 0;
      Real plainCarried = 0;
      Real total = 0;
      for (int v = 0; v < Vertices; ++v)
      {
        if (!(weight[v] > 0))
          continue;
        const Real modulus = stress[v].norm();
        total += weight[v];
        whole += weight[v] * modulus;
        carried += weight[v] * elastic[v].dot(stress[v]) / modulus;
        plainWhole += modulus;
        plainCarried += elastic[v].dot(stress[v]) / modulus;
        sums.largest = std::max(sums.largest, modulus);
        sums.low += modulus < threshold ? weight[v] : 0.0;
      }
      sums.mean = whole / total;
      sums.low /= total;
      sums.share = carried / whole;
      sums.plainShare = plainCarried / plainWhole;
      return sums;
    };
    const Sums artery = getSums(arteryWeight);
    const Sums sac = getSums(sacWeight);
    const RheologyRecord record =
      makeRheologyRecord(0.0, shear, BulkRheology(), threshold);
    const auto isNear = [](Real value, Real exact) {
      return std::abs(value / exact - 1) < Rounding;
    };
    static constexpr Real Apart = 0.05; // Least distance of two values that differ.
    const auto isApart = [](Real value, Real other) {
      return !(std::abs(value / other - 1) < Apart);
    };
    check(isNear(record.sacShear, sac.mean) && isNear(record.arteryShear, artery.mean),
      "S21 mean shear of the sac and of the artery in the record of a step (Pa)",
      record.sacShear, sac.mean);
    check(isNear(record.sacLargestShear, sac.largest) &&
        isNear(record.arteryLargestShear, artery.largest),
      "S21 largest shear of each one (Pa)", record.sacLargestShear, sac.largest);
    check(isNear(record.lowShearArea, sac.low) && sac.low > 0 && sac.low < 1,
      "S22 part of the area of the sac of low shear", record.lowShearArea, sac.low);
    check(isNear(record.elasticShare, sac.share) &&
        isNear(shear.getElasticShare(Region::Artery), artery.share),
      "S23 elastic share of the shear of the sac", record.elasticShare, sac.share);
    // Controls: none of them is the value of the other region, and the share is not
    // that of vertices that weigh the same.
    check(isApart(record.sacShear, artery.mean) &&
        isApart(record.arteryShear, sac.mean) &&
        isApart(record.sacLargestShear, artery.largest) &&
        isApart(record.lowShearArea, artery.low) &&
        isApart(record.elasticShare, artery.share),
      "S24 control: the values of the other region fail", record.sacShear / artery.mean);
    check(isApart(record.elasticShare, sac.plainShare),
      "S25 control: the share without the areas of the vertices fails",
      record.elasticShare / sac.plainShare);
  }

  /**
   * @brief Largest error of the shear on a tube with the gradient of a parabola.
   * @param[in] around Vertices around the tube.
   * @param[out] force Axial force of the shear over that of Poiseuille.
   * @return Largest distance to the exact shear, over it.
   */
  Real getTubeError(int around, Real& force)
  {
    static constexpr Real Radius = 2e-3;
    static constexpr Real Length = 10e-3;
    static constexpr Real Viscosity = 3.5e-3;
    static constexpr Real Speed = 0.4;
    const int along = static_cast<int>(std::lround(Length * around / (5.4 * Radius)));
    const LumenSurface surface = Test::makeTube(Radius, Length, around, along, 0.5);
    WallShear shear(surface);
    WallShear::Input input;
    // u = U (1 - r^2 / R^2) e_z, with the gradient of the centre of each face.
    for (const auto& [a, b, c] : surface.triangles)
    {
      const Vector3 centre =
        (surface.points[a] + surface.points[b] + surface.points[c]) / 3;
      Matrix3 gradient = Matrix3::Zero();
      gradient(2, 0) = -2 * Speed * centre(0) / (Radius * Radius);
      gradient(2, 1) = -2 * Speed * centre(1) / (Radius * Radius);
      input.gradients.push_back(gradient);
    }
    input.viscosity.assign(surface.triangles.size(), Viscosity);
    shear.update(surface.points, input);
    // The wall pulls the blood back.
    const Vector3 exact(0.0, 0.0, -2 * Viscosity * Speed / Radius);
    Real error = 0;
    Vector3 sum = Vector3::Zero();
    for (int v = 0; v < shear.getVertexCount(); ++v)
    {
      error = larger(error, (shear.getStress()[v] - exact).norm() / exact.norm());
      sum +=
        (shear.getVertexArea(Region::Artery)[v] + shear.getVertexArea(Region::Sac)[v]) *
        shear.getStress()[v];
    }
    // Fall of the pressure of Poiseuille times the section of the circle.
    const Real fall = 4 * Viscosity * Speed * Length / (Radius * Radius);
    force = -sum(2) / (fall * std::numbers::pi * Radius * Radius);
    return error;
  }

  /// @brief Checks of the shear on a tube.
  void checkTube()
  {
    std::printf(" tube with the gradient of a parabolic profile\n");
    static constexpr int Around = 16;
    static constexpr Real Tolerance = 0.03;
    static constexpr Real ForceTolerance = 0.05;
    Real force = 0;
    Real fineForce = 0;
    const Real coarse = getTubeError(Around, force);
    const Real fine = getTubeError(2 * Around, fineForce);
    check(coarse < Tolerance, "S12 shear of a tube, sixteen faces around", coarse, 0.0);
    // The faces lean along the axis by their sagitta over their height, which is of
    // first order; the mean of a vertex takes faces that lean both ways.
    check(coarse / fine > 2.0 && coarse / fine < 4.5,
      "S13 its error falls with the size of the faces, twice as small", coarse / fine,
      2.0);
    check(std::abs(force - 1) < ForceTolerance,
      "S14 force of the shear over the fall of the pressure times the section", force,
      1.0);
    check(std::abs(fineForce - 1) < std::abs(force - 1) / 3,
      "S14 the same with twice the faces", fineForce, 1.0);
    // Control: the force of a blood of twice the viscosity is not that one.
    check(!(std::abs(force / 2 - 1) < ForceTolerance),
      "S15 control: against twice the viscosity it fails", force / 2);
  }

  /// @brief Checks of the gradient of a cell, of the cells of the faces and of the sums.
  void checkCells()
  {
    std::printf(" cells\n");
    std::mt19937 engine(3);
    const Matrix3 gradient = makeMatrix(engine, 100.0);
    const Vector3 offset(0.3, -0.2, 0.1);
    // A cube of side 1 mm cut in six tetrahedra around its diagonal.
    static constexpr Real Side = 1e-3;
    std::vector<Vector3> points;
    for (int k = 0; k < 8; ++k)
      points.emplace_back(Side * (k & 1), Side * ((k >> 1) & 1), Side * ((k >> 2) & 1));
    const std::vector<std::array<int, 4>> cells{
      {0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7}, {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}};
    Real error = 0;
    Real volume = 0;
    for (const auto& cell : cells)
    {
      std::array<Vector3, 4> x, u;
      for (int a = 0; a < 4; ++a)
      {
        x[a] = points[cell[a]];
        u[a] = gradient * x[a] + offset;
      }
      Real cellVolume = 0;
      error = larger(error, (getGradient(x, u, &cellVolume) - gradient).norm());
      volume += cellVolume;
    }
    check(error < Rounding * gradient.norm() / Side,
      "C1 gradient of a field of degree one in a cell", error, 0.0);
    check(std::abs(volume / (Side * Side * Side) - 1) < Rounding,
      "C1 volume of the six cells of a cube (m^3)", volume, Side * Side * Side);
    {
      std::array<Vector3, 4> x, u;
      for (int a = 0; a < 4; ++a)
      {
        x[a] = points[cells[0][a]];
        u[a] = gradient * x[a];
      }
      check(!((getGradient(x, u) - gradient.transpose()).norm() < 1.0),
        "C2 control: against the transposed gradient it fails",
        (getGradient(x, u) - gradient.transpose()).norm());
    }

    // Faces of the cube and the cell of each one.
    const auto getVertex = [&](int c, int a) { return cells[c][a]; };
    const std::vector<std::array<int, 3>> faces{
      {3, 1, 7}, {7, 0, 3}, {4, 6, 0}, {5, 7, 4}};
    bool isFound = false;
    try
    {
      // The second face is inside the cube, between the first two cells.
      const std::vector<int> found =
        findCellsOfFaces(static_cast<int>(cells.size()), getVertex, faces);
      isFound = found[0] == 0 && (found[1] == 0 || found[1] == 1) && found[2] == 3 &&
        found[3] == 4;
    }
    catch (const std::exception&)
    {}
    check(isFound, "C3 cell of each face of a list");
    bool isRefused = false;
    try
    {
      findCellsOfFaces(static_cast<int>(cells.size()), getVertex, {{1, 2, 4}});
    }
    catch (const std::exception&)
    {
      isRefused = true;
    }
    check(isRefused, "C4 control: a face that is on no cell is refused");

    // Sums of a simple shear of Oldroyd-B at rest in time: the stress is that of the
    // sum of the viscosities, and the elastic energy eta_p lambda gamma^2.
    static constexpr Real Solvent = 1.2e-3;
    static constexpr Real Polymer = 2.3e-3;
    static constexpr Real Relaxation = 0.01;
    static constexpr Real Rate = 150.0;
    Matrix3 shear = Matrix3::Zero();
    shear(0, 1) = Rate;
    const Real weissenberg = Relaxation * Rate;
    Matrix3 conformation = Matrix3::Identity();
    conformation(0, 0) += 2 * weissenberg * weissenberg;
    conformation(0, 1) = conformation(1, 0) = weissenberg;
    const Matrix3 elastic = Polymer / Relaxation * (conformation - Matrix3::Identity());
    BulkRheology bulk;
    BulkRheology solvent;
    for (int c = 0; c < 6; ++c)
    {
      bulk.add(volume / 6, shear, Solvent, Solvent + Polymer, elastic, Relaxation);
      solvent.add(volume / 6, shear, Solvent, Solvent + Polymer);
    }
    bulk.addElasticStress(elastic);
    check(std::abs(getShearRate(shear) / Rate - 1) < Rounding &&
        std::abs(bulk.getMeanShearRate() / Rate - 1) < Rounding &&
        std::abs(bulk.largestShearRate / Rate - 1) < Rounding,
      "C5 shear rate of a simple shear (1/s)", bulk.getMeanShearRate(), Rate);
    check(std::abs(bulk.getApparentViscosity() / (Solvent + Polymer) - 1) < Rounding,
      "C6 apparent viscosity of Oldroyd-B in steady shear (Pa s)",
      bulk.getApparentViscosity(), Solvent + Polymer);
    check(!(std::abs(solvent.getApparentViscosity() / (Solvent + Polymer) - 1) < 0.1),
      "C7 control: without the elastic stress it is that of the solvent",
      solvent.getApparentViscosity());
    const Real energy = Polymer * Relaxation * Rate * Rate * volume;
    check(std::abs(bulk.elasticEnergy / energy - 1) < Rounding,
      "C8 elastic energy, eta_p lambda gamma^2 times the volume (J)", bulk.elasticEnergy,
      energy);
    check(std::abs(bulk.largestWeissenberg / weissenberg - 1) < Rounding &&
        std::abs(bulk.largestElasticStress / elastic.norm() - 1) < Rounding,
      "C9 Weissenberg number", bulk.largestWeissenberg, weissenberg);
    check(std::abs(bulk.getMeanViscosity() / (Solvent + Polymer) - 1) < Rounding &&
        bulk.getSmallestViscosity() == Solvent + Polymer,
      "C10 mean viscosity of the law (Pa s)", bulk.getMeanViscosity(), Solvent + Polymer);
    check(BulkRheology().getApparentViscosity() == 0 &&
        BulkRheology().getSmallestViscosity() == 0,
      "C11 the sums of no cell are zero");
  }

  /// @brief Records of the last step and of the window of a run on the flat square.
  struct Records
  {
    RheologyRecord step; ///< Last step.
    BeatRecord beat; ///< Window of all the steps.
  };

  /// Where the shear of the square reverses from (m): nowhere, as it is 4 mm long.
  constexpr Real Nowhere = 1.0;

  constexpr Real WholeSac = 2e-3; ///< The same for all the sac, which starts there (m).
  constexpr Real FarSac = 3e-3; ///< The same for the far half of the sac (m).

  /**
   * @brief Runs a shear of constant modulus on the flat square.
   * @param[in] reversesFrom The shear of the faces beyond this x reverses every other
   *            step (m).
   * @param[in] lowShear Threshold of the low shear (Pa).
   * @return Records of the run.
   */
  Records runSquare(Real reversesFrom, Real lowShear)
  {
    static constexpr Real Viscosity = 3.5e-3;
    static constexpr Real Rate = 300.0;
    static constexpr Real TimeStep = 1e-3;
    static constexpr int Steps = 20;
    static constexpr Real Volume = 2e-9;
    const LumenSurface surface = makeSquare(false);
    WallShear shear(surface);
    ShearIndices indices(shear.getVertexCount());
    BeatSums sums;
    BulkRheology bulk;
    Matrix3 gradient = Matrix3::Zero();
    gradient(0, 2) = Rate;
    bulk.add(Volume, gradient, Viscosity, Viscosity);
    Records records;
    for (int k = 0; k < Steps; ++k)
    {
      WallShear::Input input;
      for (const auto& [a, b, c] : surface.triangles)
      {
        const Real centre =
          (surface.points[a](0) + surface.points[b](0) + surface.points[c](0)) / 3;
        const bool isBack = centre > reversesFrom && k % 2 == 1;
        input.gradients.push_back(isBack ? Matrix3(-gradient) : gradient);
      }
      input.viscosity.assign(surface.triangles.size(), Viscosity);
      shear.update(surface.points, input);
      indices.add(TimeStep, shear);
      sums.add(TimeStep, bulk);
      records.step = makeRheologyRecord((k + 1) * TimeStep, shear, bulk, lowShear);
    }
    records.beat = makeBeatRecord(3, true, indices, sums, shear, lowShear);
    return records;
  }

  /// @brief What a run on the flat square whose state changes leaves, and its data.
  struct Varying
  {
    static constexpr int Steps = 3; ///< Steps of the run.
    static constexpr Real Viscosity = 3.5e-3; ///< Viscosity of the stress (Pa s).
    static constexpr Real Rate = 300.0; ///< Shear rate of the unit of the scale (1/s).
    static constexpr Real Volume = 2e-9; ///< Volume of the unit of the scale (m^3).
    static constexpr Real Energy = 4e-9; ///< Elastic energy of the unit (J).
    static constexpr Real Elastic = 0.3; ///< Elastic shear stress of the unit (Pa).

    /// Length of each step (s): the last one counts twice in a mean in time.
    static constexpr std::array<Real, Steps> TimeStep{1e-3, 1e-3, 2e-3};

    /// Shear of the wall and of the blood in each step, in units of Rate.
    static constexpr std::array<Real, Steps> Shear{1.0, 3.0, 1.5};

    /// Volume of the blood in each step, in units of Volume.
    static constexpr std::array<Real, Steps> Size{1.0, 2.0, 1.0};

    /// Viscosity of the law in each step, in units of Viscosity.
    static constexpr std::array<Real, Steps> Law{1.0, 2.0, 4.0};

    /// Elastic energy of the blood in each step, in units of Energy.
    static constexpr std::array<Real, Steps> Stored{1.0, 3.0, 2.5};

    /// Elastic shear stress of the far half of the sac in each step, in units of Elastic.
    static constexpr std::array<Real, Steps> Pull{1.0, 1.0, 0.5};

    /// Where the elastic stress starts (m): the sac is from 2 to 4 mm.
    static constexpr Real ElasticFrom = 2.5e-3;

    RheologyRecord step; ///< Record of the last step.
    BeatRecord beat; ///< Record of the window of the three steps.
    std::vector<Real> peak; ///< Largest modulus of each vertex in the window (Pa).
    std::vector<Real> tawss; ///< TAWSS of each vertex (Pa).
    std::vector<Vector3> mean; ///< Mean vector of each vertex (Pa).
    std::vector<Real> pull; ///< Elastic shear of each vertex in the first step (Pa).
    std::vector<Real> sacWeight; ///< Area of the sac that each vertex weighs (m^2).
    std::vector<Real> arteryWeight; ///< Area of the artery that each one weighs (m^2).
    LumenSurface surface; ///< The square.

    /**
     * @brief Mean in time of a quantity of the steps.
     * @param[in] values Value in each step.
     * @return Mean weighted by the lengths of the steps.
     */
    static constexpr Real getTimeMean(const std::array<Real, Steps>& values)
    {
      Real sum = 0;
      Real time = 0;
      for (int k = 0; k < Steps; ++k)
      {
        sum += TimeStep[k] * values[k];
        time += TimeStep[k];
      }
      return sum / time;
    }
  };

  /**
   * @brief Runs three steps of unequal length on the flat square with a shear, a volume,
   *        a viscosity and an elastic energy that change, and an elastic stress in the
   *        far half of the sac only.
   * @param[in] lowShear Threshold of the low shear (Pa).
   * @return Records of the run and the fields of its vertices.
   */
  Varying runVarying(Real lowShear)
  {
    Varying run;
    run.surface = makeSquare(false);
    const LumenSurface& surface = run.surface;
    WallShear shear(surface);
    ShearIndices indices(shear.getVertexCount());
    BeatSums sums;
    for (int k = 0; k < Varying::Steps; ++k)
    {
      Matrix3 gradient = Matrix3::Zero();
      gradient(0, 2) = Varying::Shear[k] * Varying::Rate;
      // The energy of the sums is half the trace of the stress times the volume.
      const Real volume = Varying::Size[k] * Varying::Volume;
      const Matrix3 stored =
        2 * Varying::Stored[k] * Varying::Energy / (3 * volume) * Matrix3::Identity();
      BulkRheology bulk;
      bulk.add(volume, gradient, Varying::Viscosity, Varying::Law[k] * Varying::Viscosity,
        stored);
      WallShear::Input input;
      input.gradients.assign(surface.triangles.size(), gradient);
      input.viscosity.assign(surface.triangles.size(), Varying::Viscosity);
      for (const Vector3& point : surface.points)
      {
        Matrix3 elastic = Matrix3::Zero();
        if (point(0) > Varying::ElasticFrom)
          elastic(0, 2) = elastic(2, 0) = Varying::Pull[k] * Varying::Elastic;
        input.elastic.push_back(elastic);
      }
      shear.update(surface.points, input);
      if (k == 0)
      {
        for (const Vector3& elastic : shear.getElasticStress())
          run.pull.push_back(elastic(0));
      }
      indices.add(Varying::TimeStep[k], shear);
      sums.add(Varying::TimeStep[k], bulk);
      run.step = makeRheologyRecord(0.0, shear, bulk, lowShear);
    }
    run.beat = makeBeatRecord(1, true, indices, sums, shear, lowShear);
    for (int v = 0; v < shear.getVertexCount(); ++v)
    {
      run.peak.push_back(indices.getPeak(v));
      run.tawss.push_back(indices.getIndex(v).tawss);
      run.mean.push_back(indices.getMeanStress(v));
    }
    run.sacWeight = shear.getVertexArea(Region::Sac);
    run.arteryWeight = shear.getVertexArea(Region::Artery);
    return run;
  }

  /// @brief Checks of the records of a run whose state changes from step to step.
  void checkVaryingRecords()
  {
    std::printf(" records of a state that changes\n");
    using V = Varying;
    static constexpr Real Stress = V::Viscosity * V::Rate;
    static constexpr int Last = V::Steps - 1;
    static constexpr int Corner = 0; // A vertex of the artery far from the sac.
    static constexpr Real Largest = *std::max_element(V::Shear.begin(), V::Shear.end());
    static constexpr Real MeanShear = V::getTimeMean(V::Shear);
    static constexpr Real MeanPull = V::getTimeMean(V::Pull);
    const auto isNear = [](Real value, Real exact) {
      return std::abs(value / exact - 1) < Rounding;
    };
    // The threshold is between the TAWSS of the border of the sac with the artery and
    // that of the rest of the sac, which has most of the elastic stress.
    const Varying run = runVarying(Stress * MeanShear + 0.5 * V::Elastic * MeanPull);
    const BeatRecord& beat = run.beat;

    // A vertex without elastic stress: the peak is that of the second step and the
    // means weigh the last step twice.
    check(isNear(run.peak[Corner], Largest * Stress),
      "R12 peak of the shear of a vertex in the window (Pa)", run.peak[Corner],
      Largest * Stress);
    check(isNear(run.tawss[Corner], MeanShear * Stress) &&
        (run.mean[Corner] - Vector3(MeanShear * Stress, 0, 0)).norm() < Rounding,
      "R12 its TAWSS, a mean over the time and not over the steps (Pa)",
      run.tawss[Corner], MeanShear * Stress);
    check(!isNear(run.peak[Corner], V::Shear[Last] * Stress) &&
        !isNear(
          run.tawss[Corner], (V::Shear[0] + V::Shear[1] + V::Shear[2]) / 3 * Stress),
      "R13 control: the shear of the last step is not the peak, nor the plain mean "
      "the TAWSS",
      V::Shear[Last] * Stress);

    // Sums of the blood: the means weigh each step by its length and its volume.
    Real volume = 0;
    Real viscosity = 0;
    Real shearRate = 0;
    for (int k = 0; k < V::Steps; ++k)
    {
      volume += V::TimeStep[k] * V::Size[k];
      viscosity += V::TimeStep[k] * V::Size[k] * V::Law[k] * V::Viscosity;
      shearRate += V::TimeStep[k] * V::Size[k] * V::Shear[k] * V::Rate;
    }
    check(isNear(beat.viscosity, viscosity / volume) &&
        isNear(beat.shearRate, shearRate / volume),
      "R14 viscosity of the window, a mean over the volume and the time (Pa s)",
      beat.viscosity, viscosity / volume);
    check(!isNear(beat.viscosity, V::getTimeMean(V::Law) * V::Viscosity) &&
        !isNear(beat.shearRate, MeanShear * V::Rate),
      "R15 control: the mean over the time alone fails",
      V::getTimeMean(V::Law) * V::Viscosity);
    static constexpr Real MostStored =
      *std::max_element(V::Stored.begin(), V::Stored.end());
    check(isNear(beat.elasticEnergy, V::getTimeMean(V::Stored) * V::Energy) &&
        isNear(beat.largestElasticEnergy, MostStored * V::Energy) &&
        isNear(run.step.elasticEnergy, V::Stored[Last] * V::Energy),
      "R16 elastic energy of the window: mean in time, and the largest of a step (J)",
      beat.elasticEnergy, V::getTimeMean(V::Stored) * V::Energy);
    check(!isNear(V::Stored[Last], V::getTimeMean(V::Stored)) &&
        !isNear(V::Stored[Last], MostStored),
      "R17 control: the energy of the last step is neither of them",
      V::Stored[Last] * V::Energy);

    // The wall. The shear is along x at every step, so a vertex has the TAWSS of the
    // viscous part plus the mean in time of its elastic part: the whole elastic stress
    // on the far column of the sac, most of it on the middle one, a part on the border
    // with the artery, whose faces of the sac have vertices of the middle column, and
    // nothing in the rest of the artery.
    Real carried = 0;
    Real whole = 0;
    Real plainCarried = 0;
    Real plainWhole = 0;
    Real arteryWhole = 0;
    Real border = std::numeric_limits<Real>::max();
    for (std::size_t v = 0; v < run.pull.size(); ++v)
    {
      const Real tawss = MeanShear * Stress + MeanPull * run.pull[v];
      arteryWhole += run.arteryWeight[v] * tawss;
      const Real weight = run.sacWeight[v];
      if (!(weight > 0))
        continue;
      carried += weight * MeanPull * run.pull[v];
      whole += weight * tawss;
      plainCarried += MeanPull * run.pull[v];
      plainWhole += tawss;
      border = std::min(border, tawss);
    }
    static constexpr Real Far = MeanShear * Stress + MeanPull * V::Elastic;
    static constexpr Real SacArea = 10.4e-6; // As in S8 (m^2).
    static constexpr Real ArteryArea = 8.8e-6;
    static constexpr int Sac = static_cast<int>(Region::Sac);
    static constexpr int Artery = static_cast<int>(Region::Artery);
    check(isNear(beat.tawss[Sac], whole / SacArea) && isNear(beat.largestTawss, Far) &&
        isNear(beat.smallestTawss, border),
      "R18 TAWSS of the sac: mean, largest and smallest (Pa)", beat.tawss[Sac],
      whole / SacArea);
    check(isNear(beat.tawss[Artery], arteryWhole / ArteryArea),
      "R18 TAWSS of the artery (Pa)", beat.tawss[Artery], arteryWhole / ArteryArea);
    // Below the threshold, the border of the sac alone, which weighs 37/156 of its
    // area as in S11. All the artery is below it.
    static constexpr Real BorderShare = 37.0 / 156.0;
    check(isNear(beat.lowShearArea, BorderShare), "R19 part of the sac with a low TAWSS",
      beat.lowShearArea, BorderShare);
    check(isNear(beat.elasticShare, carried / whole),
      "R20 elastic share of the TAWSS of the sac", beat.elasticShare, carried / whole);
    // Controls: the share with vertices that weigh the same, and the values of the
    // artery, whose smallest TAWSS is that of the viscous part alone.
    static constexpr Real Apart = 0.02; // Least distance of two values that differ.
    static constexpr Real Above = 1.001; // Of the border over the viscous part, at least.
    check(!(std::abs(beat.elasticShare / (plainCarried / plainWhole) - 1) < Apart) &&
        !(std::abs(beat.tawss[Sac] / beat.tawss[Artery] - 1) < Apart) &&
        border > Above * MeanShear * Stress,
      "R21 control: the share without the areas and the TAWSS of the artery fail",
      beat.elasticShare / (plainCarried / plainWhole));
  }

  /// @brief Checks of the records of a step and of a window.
  void checkRecords()
  {
    std::printf(" records\n");
    static constexpr Real Viscosity = 3.5e-3;
    static constexpr Real Rate = 300.0;
    static constexpr Real Seconds = 0.02;
    const Real stress = Viscosity * Rate;
    const int artery = static_cast<int>(Region::Artery);
    const int sac = static_cast<int>(Region::Sac);
    const auto isNear = [](Real value, Real exact) {
      return std::abs(value / exact - 1) < Rounding;
    };

    // The same shear everywhere and at every step.
    const Records steady = runSquare(Nowhere, 2 * stress);
    const RheologyRecord& step = steady.step;
    check(isNear(step.arteryShear, stress) && isNear(step.arteryLargestShear, stress) &&
        isNear(step.sacShear, stress) && isNear(step.sacLargestShear, stress),
      "R1 mean shear of the two regions in a step (Pa)", step.sacShear, stress);
    check(isNear(step.lowShearArea, 1.0) && isNear(step.viscosity, Viscosity) &&
        isNear(step.shearRate, Rate) && isNear(step.apparentViscosity, Viscosity) &&
        isNear(step.smallestViscosity, Viscosity) && step.elasticEnergy == 0 &&
        step.elasticShare == 0 && isNear(step.time, Seconds),
      "R2 sums of the step in its record", step.shearRate, Rate);
    const BeatRecord& beat = steady.beat;
    check(beat.beat == 3 && beat.isComplete && isNear(beat.seconds, Seconds),
      "R3 length of the window (s)", beat.seconds, Seconds);
    check(isNear(beat.tawss[artery], stress) && isNear(beat.tawss[sac], stress) &&
        beat.osi[artery] < Rounding && beat.osi[sac] < Rounding,
      "R4 TAWSS of a shear that does not change (Pa)", beat.tawss[sac], stress);
    check(isNear(beat.rrt[sac] * stress, 1.0) && beat.ecap[sac] < Rounding &&
        isNear(beat.smallestTawss, stress) && isNear(beat.largestTawss, stress),
      "R5 RRT of the sac times its TAWSS", beat.rrt[sac] * stress, 1.0);
    check(isNear(beat.rrtMedian * stress, 1.0) && isNear(beat.rrtHigh * stress, 1.0) &&
        beat.ecapMedian < Rounding && beat.ecapHigh < Rounding,
      "R5 median of the RRT of the sac times its TAWSS", beat.rrtMedian * stress, 1.0);
    check(isNear(beat.lowShearArea, 1.0) && isNear(beat.viscosity, Viscosity) &&
        isNear(beat.shearRate, Rate),
      "R6 means over the volume and the time", beat.viscosity, Viscosity);
    // Control: with the threshold below the shear no part of the sac is of low shear.
    const Records high = runSquare(Nowhere, 0.5 * stress);
    check(high.step.lowShearArea == 0 && high.beat.lowShearArea == 0,
      "R7 control: nothing is below half the shear", high.beat.lowShearArea);

    // The shear of the sac reverses every other step. The vertices of its border with
    // the artery have faces of both, so they see a part of it.
    const Records reversing = runSquare(WholeSac, 0.9 * stress);
    const BeatRecord& other = reversing.beat;
    check(other.osi[sac] > 0.35 && other.osi[sac] < 0.5,
      "R8 OSI of the sac, which reverses away from its border", other.osi[sac], 0.5);
    check(other.osi[artery] < 0.1 && other.tawss[artery] > 0.85 * stress &&
        other.tawss[artery] < stress,
      "R9 OSI of the artery, which reverses only at that border", other.osi[artery]);
    check(isNear(other.largestTawss, stress) && other.smallestTawss < 0.9 * stress &&
        other.lowShearArea > 0 && other.lowShearArea < 0.4,
      "R10 part of the sac with a low TAWSS: its border", other.lowShearArea);
    check(!(other.osi[sac] < Rounding) && other.ecap[sac] > 0.3 / stress,
      "R11 control: the sac that reverses does not have the OSI of the steady one",
      other.osi[sac]);
    // Away from its border, three quarters of the sac only reverse: OSI 1/2 there, so
    // the median of the ECAP is 1/2 over the TAWSS and that of the RRT one over the
    // floor. Their means have the border in them, which reverses in part.
    check(isNear(other.ecapMedian * stress, 0.5) &&
        isNear(other.ecapHigh * stress, 0.5) &&
        isNear(other.rrtMedian * ShearStressFloor, 1.0) &&
        isNear(other.rrtHigh * ShearStressFloor, 1.0),
      "R22 medians of the ECAP and of the RRT of a sac that reverses",
      other.ecapMedian * stress, 0.5);
    check(!isNear(other.ecap[sac] * stress, 0.5) &&
        !isNear(other.rrt[sac] * ShearStressFloor, 1.0),
      "R23 control: their means are not their medians", other.ecap[sac] * stress);
    // Only the far half of the sac reverses. Its last column of vertices, 41/156 of
    // the area of the sac, has OSI 1/2: it is above the median and has the 90th
    // percentile. The middle column, half of the area, reverses in part and has the
    // median, and the border with the artery does not reverse.
    const BeatRecord& far = runSquare(FarSac, 0.9 * stress).beat;
    check(
      isNear(far.ecapHigh * stress, 0.5) && isNear(far.rrtHigh * ShearStressFloor, 1.0),
      "R24 90th percentile of the ECAP of a sac that reverses in its far half",
      far.ecapHigh * stress, 0.5);
    // An inner vertex of the middle column has 1.9 of its 3.9 mm^2 of faces on the side
    // that does not reverse: every other step its shear is -0.1 / 3.9 of the whole one,
    // so its OSI is 1/40 and its TAWSS 20/39 of the shear.
    static constexpr Real MiddleOsi = 1.0 / 40.0;
    static constexpr Real MiddleTawss = 20.0 / 39.0;
    static constexpr Real MiddleEcap = MiddleOsi / MiddleTawss;
    static constexpr Real MiddleRrt = 1 / ((1 - 2 * MiddleOsi) * MiddleTawss);
    check(isNear(far.ecapMedian * stress, MiddleEcap) &&
        isNear(far.rrtMedian * stress, MiddleRrt),
      "R25 its median, that of the column that reverses in part", far.ecapMedian * stress,
      MiddleEcap);
    check(!isNear(far.ecapMedian, far.ecapHigh) &&
        !isNear(far.ecapMedian, far.ecap[sac]) && !isNear(far.rrtMedian, far.rrtHigh),
      "R26 control: the median is neither the 90th percentile nor the mean",
      far.ecapMedian / far.ecap[sac]);
  }
}

int main()
{
  std::printf("Shear stress of the wall and rheology of the blood\n");
  checkIndices();
  checkFlatWall();
  checkUnequalFaces();
  checkTube();
  checkCells();
  checkRecords();
  checkVaryingRecords();
  return Copos::Check::finish();
}

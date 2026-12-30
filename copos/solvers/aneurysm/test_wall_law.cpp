/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_wall_law.cpp
 * @brief Checks of the law of the wall and of the wedge: derivatives against finite
 *        differences, the shear modulus at rest and exact stretches.
 *
 * Every check of a derivative has a control: the same comparison with one term of the
 * derivative left out, which has to fail.
 */
#include <random>
#include <vector>

#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "../atrium/gpu/Check.h"
#include "Copos/Aneurysm/WedgeElement.h"

using namespace Copos::Aneurysm;
using Copos::Check::check;
using Copos::Check::larger;

namespace
{
  /// Step of the central differences of the gradient.
  constexpr Real Step = 1e-6;

  /// @brief A gradient with a strain of appreciable size. @return Gradient.
  Matrix3 makeGradient(std::mt19937& engine, Real size)
  {
    std::uniform_real_distribution<Real> random(-size, size);
    Matrix3 f = Matrix3::Identity();
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
        f(i, j) += random(engine);
    }
    return f;
  }

  /// @brief Largest relative error of the stress against the energy. @return Error.
  Real getStressError(const WallMaterial& material, const Matrix3& f)
  {
    const Matrix3 stress = WallPoint(material, f).getStress();
    Real error = 0;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        Matrix3 up = f;
        Matrix3 down = f;
        up(i, j) += Step;
        down(i, j) -= Step;
        const Real slope =
          (WallPoint(material, up).getEnergy() - WallPoint(material, down).getEnergy()) /
          (2 * Step);
        error = larger(error, std::abs(slope - stress(i, j)));
      }
    }
    return error / stress.norm();
  }

  /**
   * @brief Largest relative error of the tangent against the stress.
   * @param[in] dropped Factor of the term of @f$ C_{11} @f$ in the comparison: the
   *            control compares against a law with another coefficient.
   * @return Error.
   */
  Real getTangentError(const WallMaterial& material, const Matrix3& f, Real dropped)
  {
    WallMaterial other = material;
    other.c11 *= dropped;
    const WallPoint point(other, f);
    Real error = 0;
    Real scale = 0;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        Matrix3 direction = Matrix3::Zero();
        direction(i, j) = 1;
        const Matrix3 slope = (WallPoint(material, f + Step * direction).getStress() -
                                WallPoint(material, f - Step * direction).getStress()) /
          (2 * Step);
        const Matrix3 change = point.getStressChange(direction);
        error = larger(error, (slope - change).norm());
        scale = larger(scale, slope.norm());
      }
    }
    return error / scale;
  }

  /// @brief Positions of a wedge that is not regular. @return Positions.
  WedgeElement::NodeMatrix makeWedge()
  {
    WedgeElement::NodeMatrix x;
    x << 0.0, 0.0, 0.0, 1.1e-3, 0.1e-3, 0.0, 0.2e-3, 0.9e-3, 0.1e-3, 0.05e-3, 0.0, 0.5e-3,
      1.0e-3, 0.15e-3, 0.45e-3, 0.25e-3, 0.8e-3, 0.6e-3;
    return x;
  }

  /// @brief Error of the tangent of a wedge against its residual. @return Error.
  Real getWedgeError(
    const WallMaterial& material, const Matrix3& stabilization, bool isControl)
  {
    const WedgeElement wedge(makeWedge());
    std::mt19937 engine(7);
    std::uniform_real_distribution<Real> random(-1.0, 1.0);
    WedgeElement::NodeMatrix d;
    WedgeElement::NodeVector p;
    WedgeElement::ModeVector theta;
    for (int a = 0; a < WedgeElement::Nodes; ++a)
    {
      for (int c = 0; c < 3; ++c)
        d(a, c) = 1.0e-4 * random(engine); // a tenth of the edge
      p(a) = 0.2 * material.getShearModulus() * random(engine);
    }
    for (int a = 0; a < WedgeElement::Modes; ++a)
      theta(a) = 1.0e-4 * random(engine);
    WedgeElement::Residual residual;
    WedgeElement::Tangent tangent;
    wedge.compute(material, stabilization, d, p, theta, residual, &tangent);
    if (isControl)
      tangent.block<3, 3>(0, 4).setZero(); // one block of nine left out

    // The displacement and the pressure differ by ten orders: each column is compared
    // with a step of its own size, and the error with the size of its column.
    Real error = 0;
    for (int k = 0; k < WedgeElement::Size; ++k)
    {
      static constexpr int OfNodes = WedgeElement::Nodes * WedgeElement::Unknowns;
      const bool isThickness = k >= OfNodes;
      const bool isPressure = !isThickness && k % WedgeElement::Unknowns == 3;
      const Real step = isPressure ? 1e-6 * material.getShearModulus() : 1e-9;
      WedgeElement::Residual up;
      WedgeElement::Residual down;
      auto dUp = d;
      auto dDown = d;
      auto pUp = p;
      auto pDown = p;
      auto thetaUp = theta;
      auto thetaDown = theta;
      if (isThickness)
      {
        thetaUp(k - OfNodes) += step;
        thetaDown(k - OfNodes) -= step;
      }
      else if (isPressure)
      {
        pUp(k / 4) += step;
        pDown(k / 4) -= step;
      }
      else
      {
        dUp(k / 4, k % 4) += step;
        dDown(k / 4, k % 4) -= step;
      }
      wedge.compute(material, stabilization, dUp, pUp, thetaUp, up, nullptr);
      wedge.compute(material, stabilization, dDown, pDown, thetaDown, down, nullptr);
      const WedgeElement::Residual slope = (up - down) / (2 * step);
      error = larger(error, (slope - tangent.col(k)).norm() / slope.norm());
    }
    return error;
  }

  /**
   * @brief Deflection of the end of a clamped strip of wedges under a small force
   *        across it, over that of the plate.
   *
   * The strip does not strain along its width, so it bends as a plate in a cylinder:
   * with @f$ E' = 4 \mu @f$ for an incompressible wall the end moves
   * @f$ F L^3 / (3 D) + 6 F L / (5 \mu t) @f$ per unit of width, with
   * @f$ D = E' t^3 / 12 @f$; the second term is the shear.
   *
   * @param[in] material Wall, made almost incompressible by the caller.
   * @param[in] thickness Thickness @f$ t @f$ (m).
   * @param[in] size Edge of the triangles (m).
   * @param[in] across Factor @f$ c_n @f$ of the stabilisation across the thickness.
   * @return Deflection over the exact one.
   */
  Real getBendingRatio(
    const WallMaterial& material, Real thickness, Real size, Real across)
  {
    static constexpr Real Length = 6.0e-3;
    static constexpr int Rows = 2;
    static constexpr Real Force = 1.0e-6;
    static constexpr int Unknowns = WedgeElement::Unknowns;
    const int columns = std::max(2, static_cast<int>(std::lround(Length / size)));
    const Real dx = Length / columns;
    const int layer = (Rows + 1) * (columns + 1);
    const int offset = Unknowns * 2 * layer; // of the changes of thickness
    const auto getVertex = [&](int i, int j) { return j * (columns + 1) + i; };
    std::vector<Vector3> rest(2 * layer);
    for (int j = 0; j <= Rows; ++j)
    {
      for (int i = 0; i <= columns; ++i)
      {
        rest[getVertex(i, j)] = Vector3(i * dx, j * size, 0.0);
        rest[getVertex(i, j) + layer] = Vector3(i * dx, j * size, thickness);
      }
    }
    std::vector<Eigen::Triplet<Real>> entries;
    for (int j = 0; j < Rows; ++j)
    {
      for (int i = 0; i < columns; ++i)
      {
        // Two triangles per square, with the diagonal turned from square to square.
        const int a = getVertex(i, j);
        const int b = getVertex(i + 1, j);
        const int c = getVertex(i + 1, j + 1);
        const int d = getVertex(i, j + 1);
        const bool isTurned = (i + j) % 2 == 1;
        const std::array<std::array<int, 3>, 2> triangles = isTurned
          ? std::array<std::array<int, 3>, 2>{{{a, b, d}, {b, c, d}}}
          : std::array<std::array<int, 3>, 2>{{{a, b, c}, {a, c, d}}};
        for (const auto& triangle : triangles)
        {
          WedgeElement::NodeMatrix x;
          std::array<int, WedgeElement::Size> rows;
          for (int k = 0; k < 3; ++k)
          {
            x.row(k) = rest[triangle[k]].transpose();
            x.row(k + 3) = rest[triangle[k] + layer].transpose();
            for (int u = 0; u < Unknowns; ++u)
            {
              rows[Unknowns * k + u] = Unknowns * triangle[k] + u;
              rows[Unknowns * (k + 3) + u] = Unknowns * (triangle[k] + layer) + u;
            }
            rows[WedgeElement::Nodes * Unknowns + k] = offset + triangle[k];
          }
          const WedgeElement wedge(x);
          const Matrix3 tau =
            WedgeElement::getSizes(x, 0.1, across) / material.getShearModulus();
          WedgeElement::Residual residual;
          WedgeElement::Tangent tangent;
          wedge.compute(material, tau, WedgeElement::NodeMatrix::Zero(),
            WedgeElement::NodeVector::Zero(), WedgeElement::ModeVector::Zero(), residual,
            &tangent);
          for (int r = 0; r < WedgeElement::Size; ++r)
          {
            for (int q = 0; q < WedgeElement::Size; ++q)
              entries.emplace_back(rows[r], rows[q], tangent(r, q));
          }
        }
      }
    }
    const int size_ = offset + layer;
    // Clamped at x = 0, and no displacement along the width anywhere.
    std::vector<char> isFixed(size_, 0);
    for (int n = 0; n < 2 * layer; ++n)
    {
      isFixed[Unknowns * n + 1] = 1;
      if (rest[n](0) == 0)
        isFixed[Unknowns * n] = isFixed[Unknowns * n + 2] = 1;
    }
    Eigen::VectorXd load = Eigen::VectorXd::Zero(size_);
    for (int j = 0; j <= Rows; ++j)
    {
      const Real share = (j == 0 || j == Rows ? 0.5 : 1.0) * Force / (2 * Rows);
      load(Unknowns * getVertex(columns, j) + 2) = share;
      load(Unknowns * (getVertex(columns, j) + layer) + 2) = share;
    }
    std::vector<Eigen::Triplet<Real>> kept;
    for (const auto& entry : entries)
    {
      if (!isFixed[entry.row()] && !isFixed[entry.col()])
        kept.push_back(entry);
    }
    for (int k = 0; k < size_; ++k)
    {
      if (isFixed[k])
        kept.emplace_back(k, k, 1.0);
    }
    Eigen::SparseMatrix<Real> matrix(size_, size_);
    matrix.setFromTriplets(kept.begin(), kept.end());
    const Eigen::SparseLU<Eigen::SparseMatrix<Real>> factors(matrix);
    const Eigen::VectorXd solution = factors.solve(load);
    Real deflection = 0;
    for (int j = 0; j <= Rows; ++j)
    {
      deflection += 0.5 *
        (solution(Unknowns * getVertex(columns, j) + 2) +
          solution(Unknowns * (getVertex(columns, j) + layer) + 2)) /
        (Rows + 1);
    }
    const Real shear = material.getShearModulus();
    const Real width = Rows * size;
    const Real stiffness = shear * thickness * thickness * thickness / 3;
    static constexpr Real ShearFactor = 1.2;
    const Real exact = Force * Length * Length * Length / (3 * stiffness * width) +
      ShearFactor * Force * Length / (shear * thickness * width);
    return deflection / exact;
  }

  /// @brief Nominal stress of an incompressible bar pulled to a stretch. @return Pa.
  Real getUniaxialStress(const WallMaterial& m, Real stretch)
  {
    // With I1 = s^2 + 2/s and I2 = 2 s + 1/s^2 the stress is dW/ds.
    const Real i1 = stretch * stretch + 2 / stretch;
    const Real i2 = 2 * stretch + 1 / (stretch * stretch);
    const Real d1 = 2 * stretch - 2 / (stretch * stretch);
    const Real d2 = 2 - 2 / (stretch * stretch * stretch);
    return (m.c10 + m.c11 * (i2 - 3)) * d1 + (m.c01 + m.c11 * (i1 - 3)) * d2;
  }
}

int main()
{
  std::printf("Law of the wall\n");
  const WallMaterial flexible = makeFlexibleSac();
  const WallMaterial stiff = makeStiffSac();
  const WallMaterial artery = makeParentArtery();

  // W1: the coefficients of the table, and the convention of the shear modulus.
  check(std::abs(flexible.getShearModulus() - 0.100e6) < 1.0,
    "W1 shear modulus of S (Pa)", flexible.getShearModulus(), 0.100e6);
  check(std::abs(stiff.getShearModulus() - 0.780e6) < 1.0, "W1 shear modulus of H (Pa)",
    stiff.getShearModulus(), 0.780e6);
  check(std::abs(artery.getShearModulus() - 3.0e6 / 2.98) < 1.0,
    "W1 shear modulus of the artery (Pa)", artery.getShearModulus(), 3.0e6 / 2.98);
  check(std::abs(artery.bulk - 50.0e6) < 1.0, "W1 bulk modulus of the artery (Pa)",
    artery.bulk, 50.0e6);

  std::mt19937 engine(3);
  for (const auto& [name, material] :
    {std::pair{"S", flexible}, std::pair{"H", stiff}, std::pair{"artery", artery}})
  {
    std::printf(" %s\n", name);
    // W2: no stress at rest, and the tangent of a simple shear there is mu0.
    const Matrix3 rest = WallPoint(material, Matrix3::Identity()).getStress();
    check(rest.norm() < 1e-9 * material.getShearModulus(), "W2 stress at rest (Pa)",
      rest.norm());
    Matrix3 shear = Matrix3::Zero();
    shear(0, 1) = 1;
    const Real modulus =
      WallPoint(material, Matrix3::Identity()).getStressChange(shear)(0, 1);
    check(std::abs(modulus / material.getShearModulus() - 1) < 1e-12,
      "W2 shear tangent at rest over 2 (C10 + C01)", modulus / material.getShearModulus(),
      1);

    // W3 and W4: stress against the energy and tangent against the stress, at strains
    // of thirty per cent with a change of volume.
    Real stressError = 0;
    Real tangentError = 0;
    Real controlError = std::numeric_limits<Real>::infinity();
    for (int sample = 0; sample < 20; ++sample)
    {
      const Matrix3 f = makeGradient(engine, 0.3);
      if (f.determinant() < 0.2)
        continue;
      stressError = larger(stressError, getStressError(material, f));
      tangentError = larger(tangentError, getTangentError(material, f, 1.0));
      if (material.c11 > 0)
        controlError = std::min(controlError, getTangentError(material, f, 0.9));
    }
    check(stressError < 1e-7, "W3 stress against the energy", stressError);
    check(tangentError < 1e-7, "W4 tangent against the stress", tangentError);
    if (material.c11 > 0)
      check(controlError > 1e-3, "W4 control: C11 scaled by 0.9 is seen", controlError);

    // W5: an incompressible bar. With F = diag(s, s^-1/2, s^-1/2) the lateral stress
    // gives the pressure and the axial one is that of the closed form.
    Real barError = 0;
    for (const Real stretch : {0.8, 1.1, 1.3, 1.6})
    {
      const Real side = 1 / std::sqrt(stretch);
      Matrix3 f = Matrix3::Zero();
      f.diagonal() << stretch, side, side;
      const WallPoint point(material, f);
      const Matrix3 stress = point.getStress();
      const Matrix3 cofactor = point.getVolumeRatio() * point.getInverseTranspose();
      const Real pressure = -stress(1, 1) / cofactor(1, 1);
      const Real axial = stress(0, 0) + pressure * cofactor(0, 0);
      const Real exact = getUniaxialStress(material, stretch);
      barError = larger(barError, std::abs(axial - exact) / std::abs(exact));
    }
    check(barError < 1e-12, "W5 bar against the closed form", barError);

    // W6: the wedge. Tangent against the residual, with and without stabilisation.
    const Matrix3 tau =
      WedgeElement::getSizes(makeWedge(), 0.1, 0.3) / material.getShearModulus();
    const Real wedgeError = getWedgeError(material, tau, false);
    check(wedgeError < 1e-6, "W6 tangent of the wedge against its residual", wedgeError);
    const Real wedgeControl = getWedgeError(material, tau, true);
    check(wedgeControl > 1e-3, "W6 control: one block left out is seen", wedgeControl);
    const WedgeElement wedge(makeWedge());
    WedgeElement::Residual residual;
    WedgeElement::Tangent tangent;
    WedgeElement::NodeMatrix d = WedgeElement::NodeMatrix::Zero();
    d.col(0).setConstant(1e-4);
    wedge.compute(material, tau, d, WedgeElement::NodeVector::Zero(),
      WedgeElement::ModeVector::Zero(), residual, &tangent);
    check(
      residual.norm() < 1e-12, "W6 a translation makes no force (N)", residual.norm());
    check((tangent - tangent.transpose()).norm() < 1e-9 * tangent.norm(),
      "W6 the tangent is symmetric",
      (tangent - tangent.transpose()).norm() / tangent.norm());
  }

  // W9: bending. A strip of the wall of the sac, clamped at one end, against the plate.
  // Linear wedges are too stiff while their edge is longer than the thickness, and
  // come to the plate as the edge shortens.
  {
    WallMaterial sac = makeFlexibleSac();
    sac.bulk *= 1000.0;
    static constexpr Real Thickness = 0.38e-3;
    std::printf(" bending of a strip, deflection over that of the plate:");
    Real last = 0;
    bool isMonotone = true;
    for (const Real ratio : {2.0, 1.0, 0.5, 0.25})
    {
      const Real bending = getBendingRatio(sac, Thickness, ratio * Thickness, 0.0);
      std::printf(" %.3f (h/t = %.2f)", bending, ratio);
      isMonotone = isMonotone && bending > last;
      last = bending;
    }
    std::printf("\n");
    check(isMonotone, "W9 the strip softens towards the plate as the edge shortens");
    check(
      std::abs(last - 1) < 0.05, "W9 deflection over the plate with h = t / 4", last, 1);
    const Real coarse = getBendingRatio(sac, Thickness, Thickness, 0.0);
    check(
      coarse > 0.7 && coarse < 1.0, "W9 deflection over the plate with h = t", coarse);
    // Control: the stabilisation across the thickness lets the volume change there and
    // the strip is far too soft, more so on a fine mesh.
    const Real soft = getBendingRatio(sac, Thickness, 0.25 * Thickness, 1.0);
    check(soft > 2.0, "W9 control: stabilised across, the strip is too soft", soft);
  }

  // W7: the hardening separates the two sacs. At a stretch of 1.15 the stiff sac is
  // stiffer than the ratio of the moduli at rest.
  const Real ratio = getUniaxialStress(stiff, 1.15) / getUniaxialStress(flexible, 1.15);
  check(ratio > 0.78 / 0.10, "W7 H over S at a stretch of 1.15", ratio, 7.8);

  // W8: the pressure that follows a face. Its tangent against finite differences, and
  // a closed surface under a uniform pressure has no resultant.
  std::printf(" faces\n");
  FaceMatrix x;
  x << 0.0, 0.0, 0.0, 1.0, 0.1, 0.0, 0.2, 0.9, 0.3;
  FaceVector force = FaceVector::Zero();
  FaceTangent slope = FaceTangent::Zero();
  addFollowerPressure(x, 2.5, force, &slope);
  Real faceError = 0;
  for (int k = 0; k < 9; ++k)
  {
    FaceMatrix up = x;
    FaceMatrix down = x;
    up(k / 3, k % 3) += Step;
    down(k / 3, k % 3) -= Step;
    FaceVector fUp = FaceVector::Zero();
    FaceVector fDown = FaceVector::Zero();
    addFollowerPressure(up, 2.5, fUp, nullptr);
    addFollowerPressure(down, 2.5, fDown, nullptr);
    faceError = larger(faceError, ((fUp - fDown) / (2 * Step) - slope.col(k)).norm());
  }
  check(faceError < 1e-8, "W8 tangent of the pressure of a face", faceError);
  check(std::abs(force.segment<3>(0).norm() - 2.5 * getAreaVector(x).norm() / 6) < 1e-14,
    "W8 a third of the pressure times the area per vertex", force.segment<3>(0).norm());
  return Copos::Check::finish();
}

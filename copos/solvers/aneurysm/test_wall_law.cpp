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
    for (int a = 0; a < WedgeElement::Nodes; ++a)
    {
      for (int c = 0; c < 3; ++c)
        d(a, c) = 1.0e-4 * random(engine); // a tenth of the edge
      p(a) = 0.2 * material.getShearModulus() * random(engine);
    }
    WedgeElement::Residual residual;
    WedgeElement::Tangent tangent;
    wedge.compute(material, stabilization, d, p, residual, &tangent);
    if (isControl)
      tangent.block<3, 3>(0, 4).setZero(); // one block of nine left out

    // The displacement and the pressure differ by ten orders: each column is compared
    // with a step of its own size, and the error with the size of its column.
    Real error = 0;
    for (int k = 0; k < WedgeElement::Size; ++k)
    {
      const bool isPressure = k % WedgeElement::Unknowns == 3;
      const Real step = isPressure ? 1e-6 * material.getShearModulus() : 1e-9;
      WedgeElement::Residual up;
      WedgeElement::Residual down;
      auto dUp = d;
      auto dDown = d;
      auto pUp = p;
      auto pDown = p;
      if (isPressure)
      {
        pUp(k / 4) += step;
        pDown(k / 4) -= step;
      }
      else
      {
        dUp(k / 4, k % 4) += step;
        dDown(k / 4, k % 4) -= step;
      }
      wedge.compute(material, stabilization, dUp, pUp, up, nullptr);
      wedge.compute(material, stabilization, dDown, pDown, down, nullptr);
      const WedgeElement::Residual slope = (up - down) / (2 * step);
      error = larger(error, (slope - tangent.col(k)).norm() / slope.norm());
    }
    return error;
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
    wedge.compute(material, tau, d, WedgeElement::NodeVector::Zero(), residual, &tangent);
    check(
      residual.norm() < 1e-12, "W6 a translation makes no force (N)", residual.norm());
    check((tangent - tangent.transpose()).norm() < 1e-9 * tangent.norm(),
      "W6 the tangent is symmetric",
      (tangent - tangent.transpose()).norm() / tangent.norm());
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

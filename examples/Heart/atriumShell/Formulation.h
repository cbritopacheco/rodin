/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_FORMULATION_H
#define RODIN_ATRIUMSHELL_FORMULATION_H

#include <tuple>

#include <Rodin/PETSc.h>
#include <Rodin/Variational.h>

#include "Solid/ProblemData.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /// @brief Unknowns of the mixed formulation of the wall.
  enum class Formulation
  {
    UP, ///< Displacement and pressure.
    UPS ///< Displacement, pressure and passive stress.
  };

  using Atrium::CellScalarSpace;
  using Atrium::ScalarSpace;
  using Atrium::VectorSpace;

  using Trial = PETSc::Variational::TrialFunction<Atrium::VectorField, VectorSpace>;
  using Test = PETSc::Variational::TestFunction<VectorSpace>;
  using PressureTrial =
    PETSc::Variational::TrialFunction<Atrium::ScalarField, ScalarSpace>;
  using PressureTest = PETSc::Variational::TestFunction<ScalarSpace>;
  using ActiveTrial =
    PETSc::Variational::TrialFunction<Atrium::CellScalarField, CellScalarSpace>;
  using ActiveTest = PETSc::Variational::TestFunction<CellScalarSpace>;

  /**
   * @brief Trial and test functions common to both formulations: continuous
   * linear displacement and pressure, and the three cellwise constant active
   * fields of Rodin::Solid::ActiveFiberLaw.
   */
  struct WallUnknowns
  {
    WallUnknowns(const VectorSpace& vectorSpace, const ScalarSpace& scalarSpace,
      const CellScalarSpace& cellSpace)
      : displacement(vectorSpace),
        pressure(scalarSpace),
        extension(cellSpace),
        gamma(cellSpace),
        beta(cellSpace),
        displacementTest(vectorSpace),
        pressureTest(scalarSpace),
        extensionTest(cellSpace),
        gammaTest(cellSpace),
        betaTest(cellSpace)
    {}

    Trial displacement;
    PressureTrial pressure;
    ActiveTrial extension, gamma, beta;
    Test displacementTest;
    PressureTest pressureTest;
    ActiveTest extensionTest, gammaTest, betaTest;
  };

  /**
   * @brief Unknowns, problem type and field order of a formulation.
   *
   * The fields of the problem are ordered as displacement, pressure, stress
   * (u-p-S only) and the active extension, gamma and beta.
   */
  template <Formulation F>
  struct Unknowns;

  template <>
  struct Unknowns<Formulation::UP> : WallUnknowns
  {
    using Problem = Variational::Problem<PETSc::Math::LinearSystem, Trial,
      PressureTrial, ActiveTrial, ActiveTrial, ActiveTrial, Test, PressureTest,
      ActiveTest, ActiveTest, ActiveTest>;

    static constexpr const char* Name = "u-p";
    static constexpr bool HasStress = false;

    /// Position of the first active field in the problem.
    static constexpr size_t Active = 2;

    using WallUnknowns::WallUnknowns;

    /// @returns Arguments of the constructor of a problem in these unknowns.
    auto getFunctions()
    {
      return std::tie(displacement, pressure, extension, gamma, beta, displacementTest,
        pressureTest, extensionTest, gammaTest, betaTest);
    }
  };

  template <>
  struct Unknowns<Formulation::UPS> : WallUnknowns
  {
    using Problem = Variational::Problem<PETSc::Math::LinearSystem, Trial,
      PressureTrial, Trial, Trial, ActiveTrial, ActiveTrial, ActiveTrial, Test,
      PressureTest, Test, Test, ActiveTest, ActiveTest, ActiveTest>;

    static constexpr const char* Name = "u-p-S";
    static constexpr bool HasStress = true;
    static constexpr size_t Active = 4;

    Unknowns(const VectorSpace& vectorSpace, const ScalarSpace& scalarSpace,
      const CellScalarSpace& cellSpace)
      : WallUnknowns(vectorSpace, scalarSpace, cellSpace),
        normalStress(vectorSpace),
        shearStress(vectorSpace),
        normalStressTest(vectorSpace),
        shearStressTest(vectorSpace)
    {}

    /// @returns Arguments of the constructor of a problem in these unknowns.
    auto getFunctions()
    {
      return std::tie(displacement, pressure, normalStress, shearStress, extension,
        gamma, beta, displacementTest, pressureTest, normalStressTest, shearStressTest,
        extensionTest, gammaTest, betaTest);
    }

    /// Diagonal (xx, yy, zz) and off-diagonal (xy, xz, yz) stress components.
    Trial normalStress, shearStress;
    Test normalStressTest, shearStressTest;
  };

  /// @brief Positions of the displacement and pressure fields in the problem.
  inline constexpr size_t DisplacementField = 0, PressureField = 1, StressField = 2;
}

#endif

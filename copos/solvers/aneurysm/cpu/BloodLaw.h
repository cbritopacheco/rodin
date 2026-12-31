/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodLaw.h
 * @brief Constants of the three laws of the blood of the artery with an aneurysm.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_BLOODLAW_H
#define COPOS_SOLVERS_ANEURYSM_CPU_BLOODLAW_H

#include <stdexcept>
#include <string>

namespace Copos::Aneurysm
{
  /**
   * @brief Law of Carreau and Yasuda, as Copos::Flow::getCarreauYasuda takes it.
   *
   * The constants are those of the blood of the atrium programs of COPOS, on the CPU and
   * on the device (AtriumFSI_Theta_PETSc_MPI.cpp, rheology/owens.inc); a run replaces
   * the plateau of high shear rate by `-aneurysm_viscosity`.
   */
  struct CarreauYasudaLaw
  {
    double mu0 = 0.0720; ///< Viscosity at rest (Pa s).
    double muInf = 0.0049; ///< Viscosity of high shear rate (Pa s).
    double lambda = 6.1529; ///< Time of the law (s).
    double n = 0.2081; ///< Exponent of the power law.
    double yasuda = 1.4173; ///< Exponent of the transition.
    double gammaRegularization = 1.0e-8; ///< Floor of the shear rate (1/s).
  };

  /// @brief Elastic model of the blood.
  enum class ElasticModel
  {
    /**
     * Owens' blood with the aggregates at equilibrium (the fluid `VE` of the device
     * program AtriumRheology): Hookean dumbbells whose relaxation time follows the
     * local shear rate, so that the steady shear viscosity is that of Carreau-Yasuda.
     */
    Owens,
    /// Oldroyd-B: one relaxation time and one polymer viscosity, for the checks.
    OldroydB
  };

  /**
   * @brief Data of the viscoelastic blood.
   *
   * The stress is @f$ 2 \eta_s D + G (c - I) @f$ with the conformation
   * @f$ c = \exp \psi @f$ kept at the vertices. With Owens' model
   * @f$ G = (\eta_\infty - \eta_s) / \lambda_H @f$ and
   * @f$ \lambda(\dot\gamma) = (\eta_{CY}(\dot\gamma) - \eta_s) / G @f$; with Oldroyd-B
   * @f$ G = \eta_p / \lambda @f$.
   */
  struct ElasticLaw
  {
    ElasticModel model = ElasticModel::Owens; ///< Model.
    double solventViscosity = 1.2e-3; ///< Plasma, @f$ \eta_s @f$ (Pa s).
    double cellRelaxation =
      0.005; ///< Owens: time of a single cell @f$ \lambda_H @f$ (s).
    double polymerViscosity = 2.3e-3; ///< Oldroyd-B: @f$ \eta_p @f$ (Pa s).
    double relaxation = 0.01; ///< Oldroyd-B: @f$ \lambda @f$ (s).
    double ptt = 0.0; ///< Linear Phan-Thien-Tanner factor that bounds the stretch.
    double devss = 1.0; ///< Factor @f$ \alpha @f$ of the DEVSS-G viscosity.
    double implicit = 2.0; ///< Factor @f$ \beta @f$ of the implicit elastic response.

    /// @brief Model of a name. @param[in] name `owens` or `oldroyd`. @return Model.
    static ElasticModel getModel(const std::string& name)
    {
      if (name == "owens")
        return ElasticModel::Owens;
      if (name == "oldroyd")
        return ElasticModel::OldroydB;
      throw std::invalid_argument(
        "The elastic model is owens or oldroyd, not " + name + ".");
    }
  };
}

#endif

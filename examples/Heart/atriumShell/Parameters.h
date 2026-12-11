/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_PARAMETERS_H
#define RODIN_ATRIUMSHELL_PARAMETERS_H

#include <string>

#include "Solid/Parameters.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /// @brief Value of 1 mmHg in kPa.
  inline constexpr Real MmHg = 0.133322387415;

  /// @brief Value of 1 mL in mm^3.
  inline constexpr Real Milliliter = 1e3;

  /**
   * @brief Configuration of the atrial electromechanical shell, read from the
   * `-shell_*` options.
   *
   * Lengths are in mm, stresses in kPa and times in s; the pressures of the
   * circulation are given in mmHg and its volumes in mL.
   */
  struct Parameters
  {
    /// @brief Element size of the stabilization parameters.
    enum class ElementSize
    {
      MinimumEdge,
      MaximumEdge
    };

    /// @brief Form of the stress stabilization parameter.
    enum class StressStabilization
    {
      Constant,   ///< tau_3 = c3 mu.
      Slenderness ///< tau_3 = c3 mu (h_min / h_max)^2.
    };

    /// @brief Activation sequence of the wall.
    enum class ActivationModel
    {
      Plane,  ///< Plane wave from the basal plane, as in the Atrium solid.
      Eikonal ///< Anisotropic eikonal from Bachmann's bundle and the septum.
    };

    /**
     * @brief Eikonal activation: conduction velocities, breakthrough sites
     * and width of the electrical pulse.
     *
     * The default sites are endocardial vertices of
     * AtriumShell_Wedges_1mm.mesh: the anterior roof next to the septum,
     * between the right superior vein and the mitral ring, for the insertion
     * of Bachmann's bundle, and the posterior septal wall in front of the
     * right inferior vein, for the posterior interatrial connections. The
     * speeds and the delay are demonstration values in the range of human
     * atrial measurements; they are not calibrated.
     */
    struct Conduction
    {
      ActivationModel model = ActivationModel::Eikonal;
      Real longitudinalSpeed = 1200; ///< Along the fibers (mm/s).
      Real transverseSpeed = 500;     ///< Across the fibers (mm/s).
      Atrium::Vec bachmannSite = Atrium::Vec(7.324, 236.891, -166.819);
      Atrium::Vec septalSite = Atrium::Vec(-14.8, 206.085, -186.147);
      Real septalDelay = 0.02; ///< Breakthrough of the septal site after Bachmann's (s).
      Real siteRadius = 2;     ///< Vertices within this distance of a site start at once (mm).
      Real pulseWidth = 0.05;  ///< Half-width of the electrical pulse (s).
    };

    /// @brief Subscale stabilization of the mixed formulations.
    struct Stabilization
    {
      Real c1 = 0.1; ///< tau_1 = c1 h_K^2 / mu, on the pressure gradient.
      Real c2 = 0;   ///< tau_2 = c2 mu, on the volumetric constraint.
      Real c3 = 1;   ///< Factor of tau_3, on the passive stress (u-p-S only).
      ElementSize elementSize = ElementSize::MinimumEdge;
      StressStabilization stress = StressStabilization::Slenderness;
    };

    /**
     * @brief Pulmonary venous pressure, periodic with the cardiac period.
     *
     * @f$ p(t) = p_b + A_a g(t; t_a, w_a) + A_v g(t; t_v, w_v) @f$ with
     * periodic Gaussians @f$ g @f$: the a wave of the atrial contraction and
     * the v wave of the venous return during ventricular systole.
     */
    struct Veins
    {
      Real base = 8;         ///< Floor pressure (mmHg).
      Real aAmplitude = 2;   ///< a wave (mmHg).
      Real aTime = 0.10;     ///< Centre of the a wave (s).
      Real aWidth = 0.04;    ///< Width of the a wave (s).
      Real vAmplitude = 4;   ///< v wave (mmHg).
      Real vTime = 0.42;     ///< Centre of the v wave (s).
      Real vWidth = 0.07;    ///< Width of the v wave (s).
      Real resistance = 0.015; ///< Venous resistance (mmHg s/mL).
    };

    /// @brief Viscoelastic support of the mitral ring, t = -(k u + c du/dt).
    struct Ring
    {
      Real stiffness = 10; ///< k (kPa/mm).
      Real damping = 0.1;  ///< c (kPa s/mm).
    };

    /// @brief Static inflation to the initial cavity pressure.
    struct Prestress
    {
      bool enabled = true;
      size_t steps = 20;           ///< Inverse of the largest load increment.
      Real minimumIncrement = 1e-4; ///< Smallest load increment before giving up.

      /**
       * Newton iterations allowed per increment. Heuristic: an increment that
       * needs more is cheaper to reach in two halves, since the line search
       * shortens every step of a too large increment of the unloaded wall.
       */
      size_t newtonIterations = 15;
    };

    /// @brief Newton iteration of a load or time step.
    struct Newton
    {
      Real absoluteTolerance = 1e-8;
      Real relativeTolerance = 1e-9;
      size_t maximumIterations = 30;

      /// Krylov iterations above which the kept preconditioner is rebuilt.
      size_t preconditionerIterations = 25;

      /// Newton iterations, counted across steps, between assemblies of the matrix.
      size_t jacobianLag = 3;
    };

    std::string meshPath = "examples/Heart/atriumShell/AtriumShell_Wedges_1mm.mesh";
    std::string outputDirectory = "output/atriumShell";
    Real timeStep = 1e-3;
    Real cycles = 1;       ///< Cardiac cycles, used when steps is zero.
    size_t steps = 0;      ///< Time steps; zero selects cycles * period / dt.
    size_t outputEvery = 10;
    Real period = 0.85;    ///< Cardiac period, that of the ventricular model (s).
    size_t quadratureOrder = 2;

    /**
     * @brief Passive, viscous and active wall coefficients, fibers and wave.
     *
     * The defaults are those of Atrium::Solid, except for the activation
     * wave (wallDefaults).
     */
    Atrium::SolidParameters wall = wallDefaults();

    /// @brief Imposes J = 1 with the pressure as multiplier; otherwise p = kappa G'(J).
    bool incompressible = true;

    /**
     * @brief Time of the cycle at which the activation starts (s): the
     * stimulus of Bachmann's bundle, or the crest of the plane wave at the base.
     */
    Real activationOnset = 0.06;

    /// @brief Initial cavity pressure (mmHg); absent selects that of balanced flows.
    Optional<Real> initialPressure;

    Conduction conduction;
    Stabilization stabilization;
    Veins veins;
    Ring ring;
    Prestress prestress;
    Newton newton;

    /// @brief Runs the Taylor test of the Newton matrix after the prestress and stops.
    bool checkJacobian = false;

    /**
     * @brief Wall defaults of Atrium::Solid with a faster and wider wave.
     *
     * Speed 800 mm/s and width 40 mm make the positive electrical drive last
     * about 0.1 s at a point and cross the wall in about 0.1 s, so that the
     * atrial contraction ends before the ventricular one begins. They are
     * demonstration values, as those of Atrium::Solid.
     * @returns The wall parameters.
     */
    static Atrium::SolidParameters wallDefaults();

    /**
     * @brief Reads the `-shell_*` options and validates the result.
     * @returns The configuration.
     */
    static Parameters fromOptions();

    /// @returns Number of time steps of the run.
    size_t getStepCount() const;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ExplicitCoupling.h
 * @brief Robin-Robin coupling of a fluid and a wall that are solved one after the other.
 *
 * Both sides know the traction @f$ \lambda = -\sigma_f n @f$ of the fluid on the wall
 * and the velocities @f$ u @f$ of the fluid and @f$ w @f$ of the wall. With a
 * coefficient @f$ \alpha > 0 @f$, a step solves
 * @f[
 *   \text{wall:} \quad P n_s + \alpha w^{n+1} = \alpha u^n + \lambda^n, \qquad
 *   \text{fluid:} \quad \sigma_f n + \alpha u^{n+1} = \alpha w^{n+1} - \lambda^* ,
 * @f]
 * and leaves @f$ \lambda^{n+1} = \lambda^* + \alpha (u^{n+1} - w^{n+1}) @f$, which is the
 * traction of the fluid that it has just solved. The schemes only differ in
 * @f$ \lambda^* @f$:
 *
 * - Scheme::Robin takes the last traction of the fluid, @f$ \lambda^* = \lambda^n @f$
 *   (Burman, Durst, Fernandez, Guzman and Ruz, J. Sci. Comput. 104, 2025).
 * - Scheme::Theta takes the new traction of the wall, @f$ \lambda^* = P n_s @f$ (He,
 *   Wick, Yue and Zheng, arXiv:2612.16745, 2026). By the equation of the wall it is
 *   @f$ \lambda^* = \lambda^n + \alpha (u^n - w^{n+1}) @f$: the same update, once more,
 *   with the velocity that the fluid still has.
 *
 * The article solves the fluid first and keeps
 * @f$ \theta = \alpha w - P n_s @f$, the datum of the fluid. Here the wall goes first, so
 * that the mesh of the fluid follows the wall that has just been solved. The sequence of
 * solves is the same: the wall that the article calls @f$ n @f$ is here
 * @f$ n + 1 @f$. On a fixed domain, with implicit Euler on both sides and without loads,
 * the energy of the two sides plus
 * @f$ \Delta t \, \| \alpha u + \lambda \|^2 / (4 \alpha) @f$ on the interface never
 * grows, for any @f$ \alpha @f$ and @f$ \Delta t @f$ (Lemma 4.1 of the article).
 *
 * The wall may also follow the Newmark scheme, with @f$ w @f$ the displacement of the step
 * over @f$ \Delta t @f$. Scheme::Robin is then stable, but Scheme::Theta needs
 * @f$ \gamma = 1 @f$ and @f$ \beta \ge 1/2 @f$, for which
 * @f[
 *   a^{n+1} \cdot w^{n+1} \ge \frac{1}{2 \Delta t} \left[ |v|^2
 *     + (\beta - 1/2) \Delta t^2 |a|^2 \right]_n^{n+1} .
 * @f]
 * With one iteration the interface gives the two sides the power
 * @f[
 *   -\frac{1}{\Delta t} \left[ \Delta t \, \frac{\lambda^2 + \alpha^2 u^2}{2 \alpha}
 *     \right]_n^{n+1} - \frac{\alpha}{2} |w^{n+1} - u^n|^2
 *   \quad \text{and} \quad
 *   -\frac{1}{\Delta t} \left[ \Delta t \, \frac{(\lambda + \alpha u)^2}{4 \alpha}
 *     \right]_n^{n+1}
 * @f]
 * with Scheme::Robin and Scheme::Theta. Only the first one loses energy. A Newmark wall
 * with @f$ \gamma = 1/2 @f$ takes the mean of the tractions at the two ends of the step,
 * and not the last one, which leaves a power of any sign. With Scheme::Theta nothing
 * absorbs it, and a fluid that is much heavier than the wall makes the energy grow
 * without limit. See getSmallestNewmarkGamma().
 *
 * With two iterations Scheme::Theta may also grow, for a fluid with less than about a
 * hundredth of the mass of the wall.
 *
 * In both schemes the difference @f$ u - w @f$ of a step is a change of traction over
 * @f$ \alpha @f$. For a fixed coefficient it vanishes with the time step, or with more
 * iterations in each step, and both reach the same solution.
 */
#ifndef COPOS_COUPLING_EXPLICITCOUPLING_H
#define COPOS_COUPLING_EXPLICITCOUPLING_H

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include <Rodin/Alert.h>
#include <Rodin/Types.h>

namespace Copos::Coupling
{
  /// @brief Traction that the fluid receives. See the description of the file.
  enum class Scheme
  {
    Robin, ///< The last one of the fluid.
    Theta  ///< The new one of the wall.
  };

  /**
   * @brief Finds a scheme by its name.
   * @param[in] name `robin` or `theta`. Another name throws.
   * @return Scheme.
   */
  inline Scheme getScheme(const std::string& name)
  {
    if (name == "robin")
      return Scheme::Robin;
    if (name == "theta")
      return Scheme::Theta;
    throw std::invalid_argument(
      "The coupling is " + name + ", but it must be robin or theta.");
  }

  /**
   * @brief Name of a scheme, as getScheme() takes it.
   * @param[in] scheme Scheme.
   * @return Name.
   */
  inline std::string getName(Scheme scheme)
  {
    return scheme == Scheme::Robin ? "robin" : "theta";
  }

  /**
   * @brief Smallest parameter @f$ \gamma @f$ of a Newmark wall that the coupling admits.
   * @param[in] scheme Scheme of the coupling.
   * @return Value that keeps the energy bounded for any time step, with one iteration.
   */
  constexpr Rodin::Real getSmallestNewmarkGamma(Scheme scheme)
  {
    return scheme == Scheme::Theta ? 1.0 : 0.5;
  }

  /**
   * @brief Traction that a wall needs for a unit velocity in one time step (Pa s/m).
   *
   * An elastic layer of thickness @f$ h @f$, with one wet side and the other one free,
   * answers in a step with
   * @f[
   *   W = \sqrt{\rho M / \beta} \,
   *     \tanh \frac{h}{\sqrt{\beta M / \rho} \, \Delta t} + k \Delta t ,
   * @f]
   * where @f$ M @f$ is its P-wave modulus and @f$ k @f$ the stiffness of a thin wall. It
   * is the inertia @f$ \rho h / (\beta \Delta t) @f$ when the waves cross the wall in less
   * than a step, and an impedance @f$ \sqrt{\rho M / \beta} @f$ when they do not.
   *
   * With @f$ F = m_a / \Delta t @f$, the same quantity of a fluid with the added mass
   * @f$ m_a @f$, an iteration multiplies the error by
   * @f[
   *   r_\theta = \frac{(\alpha - F)(\alpha - W)}{(\alpha + F)(\alpha + W)}
   *   \quad \text{and} \quad r = \frac{1 + r_\theta}{2}
   * @f]
   * with Scheme::Theta and Scheme::Robin. With @f$ \alpha = W @f$ they are zero and one
   * half, for any fluid. It is the coefficient for Scheme::Theta, and for Scheme::Robin
   * with iterations until the end, with the @f$ \beta @f$ of the Newmark scheme.
   *
   * Scheme::Robin with two or three iterations follows the slow bending of a thin wall in
   * a heavy fluid better with less, and @f$ \beta = 1 @f$ is then a better choice. A small
   * coefficient lets more fluid cross the wall.
   *
   * @warning The result grows as @f$ 1 / \Delta t @f$ while the waves cross the wall in a
   * step. A fixed number of iterations of Scheme::Robin does not converge with the time
   * step for such a coefficient: iterate until the end, or keep the coefficient constant
   * when the time step is refined.
   *
   * @param[in] density Density of the wall @f$ \rho @f$ (kg/m^3).
   * @param[in] modulus P-wave modulus @f$ \lambda + 2 \mu @f$ (Pa).
   * @param[in] thickness Thickness of the wall (m), or one half of it if the fluid is on
   *            both sides.
   * @param[in] stiffness Pressure per displacement @f$ k @f$ (Pa/m). For a tube of radius
   *            @f$ R @f$ it is @f$ E h / ((1 - \nu^2) R^2) @f$, and zero for a flat wall.
   * @param[in] dt Time step (s).
   * @param[in] beta Parameter @f$ \beta @f$ of the Newmark scheme.
   * @return Coefficient for Parameters::coefficient.
   */
  inline Rodin::Real getWallResponse(Rodin::Real density, Rodin::Real modulus,
    Rodin::Real thickness, Rodin::Real stiffness, Rodin::Real dt, Rodin::Real beta = 1.0)
  {
    const Rodin::Real impedance = std::sqrt(density * modulus / beta);
    return impedance * std::tanh(density * thickness / (beta * dt * impedance)) +
      stiffness * dt;
  }

  /// @brief Data of the coupling.
  struct Parameters
  {
    Scheme scheme = Scheme::Robin;

    /// Coefficient of the Robin conditions (Pa s/m). If it is zero, it is `scale` times
    /// the impedance of the wall.
    Rodin::Real coefficient = 0.0;
    Rodin::Real scale = 1.0;

    std::size_t iterations = 3; ///< Solves of the wall and of the fluid per step.
    Rodin::Real tolerance = 1.0e-6; ///< Relative change of the wall that ends them.
  };

  /// @brief Robin-Robin coupling of a fluid and a wall, for any discretization.
  class ExplicitCoupling
  {
    public:
      /// @brief What the iterations of a step did.
      struct Report
      {
        std::size_t iterations; ///< Solves of the wall, and of the fluid.
        Rodin::Real change; ///< Relative change of the wall in the last one.
      };

      /**
       * @brief Chooses the coefficient.
       * @param[in] parameters Data of the coupling.
       * @param[in] impedance Impedance of the wall (Pa s/m), such as the root of its
       *            density by its Young modulus.
       */
      ExplicitCoupling(const Parameters& parameters, Rodin::Real impedance)
        : m_parameters(parameters),
          m_coefficient(parameters.coefficient > 0.0 ? parameters.coefficient
                                                     : parameters.scale * impedance)
      {
        // Written so that a value that is not a number fails too.
        if (!(m_coefficient > 0.0) || !std::isfinite(m_coefficient))
          throw std::invalid_argument("The Robin coefficient must be positive.");
      }

      /// @brief Returns the coefficient @f$ \alpha @f$ of both conditions (Pa s/m).
      Rodin::Real getCoefficient() const
      {
        return m_coefficient;
      }

      /// @brief Prints the scheme and the coefficient.
      void print() const
      {
        Rodin::Alert::Info() << "Coupling " << getName(m_parameters.scheme)
                             << " with coefficient " << m_coefficient << " Pa s/m"
                             << Rodin::Alert::Raise;
      }

      /// @brief Returns whether the traction is also updated before the fluid is solved.
      bool updatesBeforeFluid() const
      {
        return m_parameters.scheme == Scheme::Theta;
      }

      /**
       * @brief Solves the two sides in one time step.
       *
       * The mesh and the fluid follow every solve of the wall, the last one too. A step
       * that ended right after a wall that changed less than the tolerance would keep
       * that wall with the mesh of the one before: the two meshes would be apart by that
       * change, and the velocity of the mesh would not be the one of the wall.
       *
       * @param[in] solveWall Solves the wall with the traction and the velocity of the
       *            fluid at hand, and returns the relative change of its displacement.
       * @param[in] moveMesh Takes the mesh of the fluid to the wall, which gives
       *            @f$ w @f$.
       * @param[in] updateTraction Adds @f$ \alpha (u - w) @f$ to the traction, with the
       *            velocities at hand.
       * @param[in] solveFluid Solves the fluid with the traction at hand.
       * @return Number of iterations and last change.
       */
      template <class Wall, class Mesh, class Traction, class Fluid>
      Report advance(const Wall& solveWall, const Mesh& moveMesh,
        const Traction& updateTraction, const Fluid& solveFluid) const
      {
        Report report{0, 0.0};
        bool isConverged = false;
        while (!isConverged && report.iterations < m_parameters.iterations)
        {
          ++report.iterations;
          report.change = solveWall();
          moveMesh();
          if (updatesBeforeFluid())
            updateTraction();
          solveFluid();
          updateTraction();
          isConverged = report.iterations > 1 && report.change < m_parameters.tolerance;
        }
        return report;
      }

    private:
      const Parameters m_parameters;
      const Rodin::Real m_coefficient;
  };
}

#endif

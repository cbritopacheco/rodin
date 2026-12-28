/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file GeneralizedAlpha.h
 * @brief Generalized alpha method for the wall, with Newmark as a special case.
 */
#ifndef COPOS_CORONARY_GENERALIZEDALPHA_H
#define COPOS_CORONARY_GENERALIZEDALPHA_H

#include <Rodin/Types.h>

#include "Copos/Coronary/Newmark.h"

namespace Copos::Coronary
{
  /// @brief Parameters of the generalized alpha method. The default is Newmark.
  struct GeneralizedAlphaParameters
  {
    NewmarkParameters newmark; ///< How the velocity and the displacement advance.
    Rodin::Real alphaM = 0.0; ///< Part of the inertia of the start of the step.
    Rodin::Real alphaF = 0.0; ///< Part of the other forces of the start of the step.
  };

  /**
   * @brief Parameters of second order that damp the fast vibrations and spare the slow
   *        ones.
   *
   * @f[
   *   \alpha_m = \frac{2 \rho - 1}{\rho + 1}, \quad \alpha_f = \frac{\rho}{\rho + 1}, \quad
   *   \gamma = \tfrac12 - \alpha_m + \alpha_f, \quad
   *   \beta = \tfrac14 (1 - \alpha_m + \alpha_f)^2 .
   * @f]
   * Each step multiplies a vibration much faster than the step by @f$ \rho @f$, and in the
   * long run no vibration of a linear wall grows, for any step. One keeps the energy of a
   * linear wall and zero removes the fast vibrations in a few steps.
   *
   * The bound is on the eigenvalues, not on the energy. With @f$ \rho < 1 @f$ a fast
   * vibration that starts from a displacement gains energy in the first steps before it
   * decays: with one half, up to @f$ (\omega \Delta t / 16)^2 @f$ times the initial one.
   * One that starts from a velocity does not, see GeneralizedAlphaTest. In a wall that
   * keeps its volume the constraint acts as an infinite frequency. There the eigenvalue
   * of @f$ \rho = 1 @f$ and of Newmark with the average acceleration is a double -1, so
   * errors add up: use a radius below one.
   *
   * J. Chung and G. M. Hulbert, A time integration algorithm for structural dynamics
   * with improved numerical dissipation: the generalized-alpha method, J. Appl. Mech. 60
   * (1993) 371-375.
   *
   * @param[in] radius Factor @f$ \rho @f$, from zero to one.
   * @return Parameters.
   */
  constexpr GeneralizedAlphaParameters getGeneralizedAlphaParameters(Rodin::Real radius)
  {
    const Rodin::Real alphaM = (2 * radius - 1) / (radius + 1);
    const Rodin::Real alphaF = radius / (radius + 1);
    return {getNewmarkParameters(0.5 - alphaM + alphaF), alphaM, alphaF};
  }

  /**
   * @brief Displacement, velocity and acceleration of the wall.
   *
   * The forces are in balance inside the step, at the stage
   * @f$ t_\alpha = (1 - \alpha_f) t^{n+1} + \alpha_f t^n @f$,
   * @f[
   *   \rho a_\alpha + K(d_\alpha) + C v_\alpha = f(t_\alpha), \qquad
   *   d_\alpha = (1 - \alpha_f) d^{n+1} + \alpha_f d^n, \qquad
   *   a_\alpha = (1 - \alpha_m) a^{n+1} + \alpha_m a^n ,
   * @f]
   * and Newton solves for @f$ d_\alpha @f$, so the forces of a nonlinear wall are those of
   * the displacement of the solver, and a condition such as det F = 1 holds at the stage.
   * With the relations of Newmark the inertia and the velocity are linear in it,
   * @f[
   *   \rho a_\alpha = m (d_\alpha - \hat d), \qquad
   *   c \, v_\alpha = \tilde c \, (d_\alpha - \tilde d_\alpha) + c \, \tilde v_\alpha .
   * @f]
   * With @f$ \alpha_m = \alpha_f = 0 @f$ the stage is the end of the step and this is
   * Newmark. The wall starts at rest.
   *
   * @tparam Field Vector grid function, of Eigen or of PETSc.
   */
  template <class Field>
  class GeneralizedAlpha
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Prepares a wall at rest.
       * @param[in] displacement Displacement at the start (m).
       * @param[in] dt Time step (s).
       * @param[in] parameters Parameters of the method.
       */
      GeneralizedAlpha(
        const Field& displacement, Real dt, const GeneralizedAlphaParameters& parameters)
        : m_dt(dt),
          m_beta(parameters.newmark.beta),
          m_gamma(parameters.newmark.gamma),
          m_alphaM(parameters.alphaM),
          m_alphaF(parameters.alphaF),
          m_displacement(displacement),
          m_velocity(displacement.getFiniteElementSpace()),
          m_acceleration(m_velocity),
          m_stepDisplacement(m_velocity),
          m_stepVelocity(m_velocity),
          m_displacementPredictor(m_velocity),
          m_inertiaPredictor(m_velocity),
          m_velocityPredictor(m_velocity),
          m_work(m_velocity)
      {}

      /// @brief Computes the predictors of a step from the end of the last one.
      void predict()
      {
        m_stepDisplacement = m_displacement;
        add(m_stepDisplacement, m_dt, m_velocity);
        add(m_stepDisplacement, m_dt * m_dt * (0.5 - m_beta), m_acceleration);
        m_stepVelocity = m_velocity;
        add(m_stepVelocity, m_dt * (1.0 - m_gamma), m_acceleration);

        setStage(m_displacementPredictor, m_stepDisplacement, m_displacement);
        setStage(m_velocityPredictor, m_stepVelocity, m_velocity);
        m_inertiaPredictor = m_displacementPredictor;
        add(m_inertiaPredictor, -m_alphaM / getMass(1.0), m_acceleration);
      }

      /**
       * @brief Computes the end of the step.
       * @param[in] stage Displacement @f$ d_\alpha @f$ that balances the forces (m).
       */
      void advance(const Field& stage)
      {
        m_displacement *= -m_alphaF;
        m_displacement += stage;
        m_displacement *= 1.0 / (1.0 - m_alphaF);
        m_acceleration = m_displacement;
        m_acceleration -= m_stepDisplacement;
        m_acceleration *= 1.0 / (m_beta * m_dt * m_dt);
        m_velocity = m_stepVelocity;
        add(m_velocity, m_gamma * m_dt, m_acceleration);
      }

      /**
       * @brief Value at the stage of a datum such as a load.
       * @param[in] last Value at the start of the step.
       * @param[in] next Value at its end.
       */
      Real getStage(Real last, Real next) const
      {
        return (1.0 - m_alphaF) * next + m_alphaF * last;
      }

      /**
       * @brief Factor @f$ m @f$ of the inertia.
       * @param[in] density Density (kg/m^3).
       */
      Real getMass(Real density) const
      {
        return density * (1.0 - m_alphaM) / ((1.0 - m_alphaF) * m_beta * m_dt * m_dt);
      }

      /**
       * @brief Factor @f$ \tilde c @f$ of the forces that follow the velocity.
       * @param[in] damping Force per unit of velocity @f$ c @f$.
       */
      Real getDamping(Real damping) const
      {
        return damping * m_gamma / (m_beta * m_dt);
      }

      /// @brief Returns @f$ \hat d @f$, where the inertia of the stage is zero (m).
      const Field& getInertiaPredictor() const
      {
        return m_inertiaPredictor;
      }

      /// @brief Returns @f$ \tilde d_\alpha @f$, where the velocity is its predictor (m).
      const Field& getDisplacementPredictor() const
      {
        return m_displacementPredictor;
      }

      /// @brief Returns @f$ \tilde v_\alpha @f$ (m/s).
      const Field& getVelocityPredictor() const
      {
        return m_velocityPredictor;
      }

      /// @brief Returns the displacement at the end of the last step (m).
      Field& getDisplacement()
      {
        return m_displacement;
      }

      /// @brief Returns the velocity at the end of the last step (m/s).
      Field& getVelocity()
      {
        return m_velocity;
      }

      /// @brief Returns the acceleration at the end of the last step (m/s^2).
      Field& getAcceleration()
      {
        return m_acceleration;
      }

    private:
      /**
       * @brief Adds a multiple of a field.
       *
       * The product is rounded before the sum, which axpy of some libraries does not do:
       * Newmark then gives the same bits as this wall before the method had a class.
       */
      void add(Field& sum, Real factor, const Field& field)
      {
        m_work = field;
        m_work *= factor;
        sum += m_work;
      }

      /// @brief Combines the values at the end and at the start of the step.
      void setStage(Field& stage, const Field& next, const Field& last)
      {
        stage = next;
        stage *= 1.0 - m_alphaF;
        add(stage, m_alphaF, last);
      }

      const Real m_dt, m_beta, m_gamma, m_alphaM, m_alphaF;
      Field m_displacement, m_velocity, m_acceleration;
      Field m_stepDisplacement, m_stepVelocity; ///< Predictors of the end of the step.
      Field m_displacementPredictor, m_inertiaPredictor, m_velocityPredictor;
      Field m_work;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Newmark.h
 * @brief Newmark scheme of the wall, with the displacement as the unknown.
 */
#ifndef COPOS_CORONARY_NEWMARK_H
#define COPOS_CORONARY_NEWMARK_H

#include <Rodin/Types.h>

namespace Copos::Coronary
{
  /// @brief Parameters of the Newmark scheme.
  struct NewmarkParameters
  {
    Rodin::Real beta = 0.25;
    Rodin::Real gamma = 0.5; ///< One half keeps the energy, and more damps vibrations.
  };

  /**
   * @brief Chooses the parameters that damp the fast vibrations the most.
   * @param[in] gamma Parameter @f$ \gamma @f$, at least one half.
   * @return Parameters of a scheme that is stable for any time step.
   */
  constexpr NewmarkParameters getNewmarkParameters(Rodin::Real gamma)
  {
    return {0.25 * (gamma + 0.5) * (gamma + 0.5), gamma};
  }

  /**
   * @brief Velocity and acceleration of the wall.
   *
   * The scheme writes the end of a step with the acceleration @f$ a^{n+1} @f$,
   * @f[
   *   d^{n+1} = \tilde d + \beta \Delta t^2 a^{n+1}, \qquad
   *   v^{n+1} = \tilde v + \gamma \Delta t \, a^{n+1},
   * @f]
   * and the predictors with the end of the step before,
   * @f[
   *   \tilde d = d^n + \Delta t \, v^n + (1/2 - \beta) \Delta t^2 a^n, \qquad
   *   \tilde v = v^n + (1 - \gamma) \Delta t \, a^n .
   * @f]
   * The wall starts at rest.
   *
   * @tparam Field Vector grid function of PETSc.
   */
  template <class Field>
  class Newmark
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Prepares a wall at rest.
       * @param[in] displacement Field in the space of the displacement.
       * @param[in] dt Time step (s).
       * @param[in] parameters Parameters of the scheme.
       */
      Newmark(const Field& displacement, Real dt, const NewmarkParameters& parameters)
        : m_dt(dt),
          m_beta(parameters.beta),
          m_gamma(parameters.gamma),
          m_velocity(displacement.getFiniteElementSpace()),
          m_acceleration(m_velocity),
          m_displacementPredictor(m_velocity),
          m_velocityPredictor(m_velocity)
      {}

      /**
       * @brief Computes the predictors of a step.
       * @param[in] displacement Displacement at the start of the step.
       */
      void predict(const Field& displacement)
      {
        m_displacementPredictor = displacement;
        m_displacementPredictor.axpy(m_dt, m_velocity);
        m_displacementPredictor.axpy(m_dt * m_dt * (0.5 - m_beta), m_acceleration);
        m_velocityPredictor = m_velocity;
        m_velocityPredictor.axpy(m_dt * (1.0 - m_gamma), m_acceleration);
      }

      /**
       * @brief Computes the velocity and the acceleration at the end of a step.
       *
       * Newton calls it for each new displacement of the step.
       *
       * @param[in] displacement Displacement at the end of the step.
       */
      void update(const Field& displacement)
      {
        m_acceleration = displacement;
        m_acceleration -= m_displacementPredictor;
        m_acceleration *= 1.0 / (m_beta * m_dt * m_dt);
        m_velocity = m_velocityPredictor;
        m_velocity.axpy(m_gamma * m_dt, m_acceleration);
      }

      /// @brief Returns the predictor @f$ \tilde d @f$ (m).
      const Field& getDisplacementPredictor() const
      {
        return m_displacementPredictor;
      }

      /// @brief Returns the acceleration at the end of the last update (m/s^2).
      const Field& getAcceleration() const
      {
        return m_acceleration;
      }

      /// @brief Returns the velocity at the end of the last update (m/s).
      Field& getVelocity()
      {
        return m_velocity;
      }

    private:
      const Real m_dt, m_beta, m_gamma;
      Field m_velocity;
      Field m_acceleration;
      Field m_displacementPredictor;
      Field m_velocityPredictor;
  };
}

#endif

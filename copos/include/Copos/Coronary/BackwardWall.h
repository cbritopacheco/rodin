/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BackwardWall.h
 * @brief Backward differences of a wall, with the displacement as the unknown.
 */
#ifndef COPOS_CORONARY_BACKWARDWALL_H
#define COPOS_CORONARY_BACKWARDWALL_H

#include <cstddef>
#include <span>
#include <vector>

#include <Rodin/Types.h>

#include "Copos/Run/BackwardDifferences.h"

namespace Copos::Coronary
{
  /**
   * @brief Velocity and acceleration of the wall with the scheme of the fluid.
   *
   * Both come from the same formula, with the coefficients of BackwardDifferences,
   * @f[
   *   v^{n+1} = \frac{1}{\Delta t_m} \Bigl(d^{n+1} - \sum_k h_k d^{n-k}\Bigr), \qquad
   *   a^{n+1} = \frac{1}{\Delta t_m} \Bigl(v^{n+1} - \sum_k h_k v^{n-k}\Bigr) .
   * @f]
   * The velocity is therefore the one that moves the mesh of the fluid in FlowHistory, and
   * the power on the interface is the same on both sides. A linear wall tested with
   * @f$ v^{n+1} @f$ gives, with BDF2 and a constant step, the growth of the G-norm of the
   * kinetic and of the elastic energy: without loads their sum never grows. Newmark with
   * @f$ \gamma = 1/2 @f$ is also of second order, but the velocity of its interface is
   * another one and it does not damp the vibrations that the mesh does not resolve.
   *
   * @tparam Field Vector grid function of PETSc.
   */
  template <class Field>
  class BackwardWall
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Prepares a wall at rest.
       * @param[in] order Order of the scheme, from one to three.
       * @param[in] displacement Displacement at the start (m).
       */
      BackwardWall(size_t order, const Field& displacement)
        : m_scheme(order),
          m_displacements(order, displacement),
          m_velocity(displacement),
          m_acceleration(displacement),
          m_predictor(displacement),
          m_pastDisplacement(displacement),
          m_pastVelocity(displacement)
      {
        m_velocity *= 0;
        m_acceleration *= 0;
        m_velocities.assign(order, m_velocity);
      }

      /**
       * @brief Sets the velocity at the start, before the first step.
       * @param[in] velocity Velocity (m/s).
       */
      void start(const Field& velocity)
      {
        m_velocities[0] = m_velocity = velocity;
      }

      /**
       * @brief Starts from a wall that has not moved for as long as the scheme remembers.
       *
       * The first step has then the order of the scheme and the coefficients of the others.
       *
       * @param[in] displacement Displacement at the start (m).
       * @param[in] dt Length of the steps before the start (s).
       */
      void rest(const Field& displacement, Real dt)
      {
        for (auto& past : m_displacements)
        {
          past = displacement;
          m_scheme.setStep(dt);
          m_scheme.advance();
        }
      }

      /**
       * @brief Prepares a step.
       * @param[in] dt Length of the step (s).
       */
      void beginStep(Real dt)
      {
        m_scheme.setStep(dt);
        combine(m_predictor, m_scheme.getExtrapolation(), m_displacements);
        if (m_scheme.getOrder() == 1)
          m_predictor.axpy(dt, m_velocities[0]);
        combine(m_pastDisplacement, m_scheme.getHistory(), m_displacements);
        combine(m_pastVelocity, m_scheme.getHistory(), m_velocities);
      }

      /**
       * @brief Computes the velocity and the acceleration at the end of a step.
       *
       * Newton calls it for each new displacement of the step.
       *
       * @param[in] displacement Displacement at the end of the step (m).
       */
      void update(const Field& displacement)
      {
        differentiate(m_velocity, displacement, m_pastDisplacement);
        differentiate(m_acceleration, m_velocity, m_pastVelocity);
      }

      /**
       * @brief Ends a step.
       * @param[in] displacement Displacement of the last @ref update (m).
       */
      void advance(const Field& displacement)
      {
        for (size_t k = m_displacements.size() - 1; k > 0; --k)
        {
          m_displacements[k] = m_displacements[k - 1];
          m_velocities[k] = m_velocities[k - 1];
        }
        m_displacements[0] = displacement;
        m_velocities[0] = m_velocity;
        m_scheme.advance();
      }

      /// @brief Returns @f$ \Delta t_m @f$, the derivative of d with respect to v (s).
      Real getMassStep() const
      {
        return m_scheme.getMassStep();
      }

      /// @brief Returns a displacement at the end of the step to start Newton (m).
      const Field& getDisplacementPredictor() const
      {
        return m_predictor;
      }

      /// @brief Returns the velocity at the end of the last update (m/s).
      const Field& getVelocity() const
      {
        return m_velocity;
      }

      /// @brief Returns the acceleration at the end of the last update (m/s^2).
      const Field& getAcceleration() const
      {
        return m_acceleration;
      }

      /// @brief Returns the displacement at the start of the step (m).
      const Field& getOldDisplacement() const
      {
        return m_displacements[0];
      }

      /// @brief Returns the velocity at the start of the step (m/s).
      const Field& getOldVelocity() const
      {
        return m_velocities[0];
      }

    private:
      /// @brief Sets a field to a combination of the newest fields of a list.
      static void combine(
        Field& result, std::span<const Real> weights, const std::vector<Field>& fields)
      {
        result = fields[0];
        result *= weights[0];
        for (size_t k = 1; k < weights.size(); ++k)
          result.axpy(weights[k], fields[k]);
      }

      /// @brief Sets a field to the derivative of another one at the end of the step.
      void differentiate(Field& result, const Field& value, const Field& past) const
      {
        result = value;
        result -= past;
        result *= 1 / m_scheme.getMassStep();
      }

      Run::BackwardDifferences m_scheme;
      std::vector<Field>
        m_displacements; ///< At the ends of the last steps, newest first.
      std::vector<Field> m_velocities;
      Field m_velocity;
      Field m_acceleration;
      Field m_predictor;
      Field m_pastDisplacement;
      Field m_pastVelocity;
  };
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file CouplingSweeps.h
 * @brief Coupling iterations of a time step, the same for the programs of the CPU and of
 *        the device.
 */
#ifndef COPOS_ANEURYSM_COUPLINGSWEEPS_H
#define COPOS_ANEURYSM_COUPLINGSWEEPS_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "Copos/Aneurysm/WallCoupling.h"
#include "Copos/Coupling/ExplicitCoupling.h"
#include "Copos/Coupling/InterfaceQuasiNewton.h"

namespace Copos::Aneurysm
{
  /**
   * @brief Sweeps of the wall and of the blood until the wall stops changing.
   *
   * A sweep takes the data @f$ x = (\lambda, \alpha u) @f$ of the interface to a new
   * @f$ H(x) @f$, and a quasi-Newton step on these data gives those of the next sweep.
   * The step is taken only after the blood: Coupling::Scheme::Theta also updates the
   * traction before it, and that value belongs to the middle of a sweep.
   *
   * The last sweep of a time step keeps the traction of the Robin condition itself,
   * which belongs to the wall and the blood just solved. A quasi-Newton step after it
   * would hand the next time step a traction that nothing has solved.
   *
   * The change of the wall is measured over the largest motion of the wall in a time
   * step so far. The motion of the present step passes through zero each time that the
   * wall turns back, and no sweep would reach a tolerance over it.
   */
  class CouplingSweeps
  {
    public:
      /**
       * @brief Prepares the iterations.
       * @param[in,out] coupling Wall side of the coupling.
       * @param[in] parameters Scheme, most sweeps in a time step, and tolerance.
       * @param[in] acceleration Data of the quasi-Newton step.
       * @param[in] impedance Impedance of the wall (Pa s/m).
       * @param[in] diameter Diameter of the artery (m).
       * @param[in] largestChange Change of the last sweep above which a run stops.
       */
      CouplingSweeps(WallCoupling& coupling, const Coupling::Parameters& parameters,
        const Coupling::QuasiNewtonParameters& acceleration, Real impedance,
        Real diameter, Real largestChange)
        : m_coupling(coupling),
          m_parameters(parameters),
          m_scheme(parameters, impedance),
          m_isAccelerated(acceleration.isOn),
          m_acceleration(acceleration),
          m_negligible(NegligibleMotion * diameter),
          m_largestChange(largestChange)
      {}

      /**
       * @brief Does the sweeps of a time step that WallCoupling::beginStep has started.
       *
       * Throws when the last sweep still moves the wall by more than the largest change
       * allowed: the iterations do not contract.
       *
       * @param[in] solveWall Calls WallCoupling::solveWall() and returns its result.
       * @param[in] moveMesh Takes the mesh of the blood to the wall.
       * @param[in] solveBlood Solves the blood and writes its velocity on the wall.
       * @param[in] dt Time step (s).
       * @return Sweeps done and the last change of the wall.
       */
      template <class Wall, class Mesh, class Blood>
      Coupling::ExplicitCoupling::Report advance(
        const Wall& solveWall, const Mesh& moveMesh, const Blood& solveBlood, Real dt)
      {
        ++m_steps;
        m_acceleration.start();
        m_received = getData();
        std::size_t sweep = 0;
        Real change = 0;
        bool hasNewBlood = false;
        const auto report = m_scheme.advance(
          [&] {
            ++sweep;
            const Real relative = solveWall();
            const Real motion = getMotion(dt);
            change =
              relative * motion / std::max({m_largestMotion, motion, m_negligible});
            return change;
          },
          moveMesh,
          [&] {
            m_coupling.updateTraction();
            const bool isAfterBlood = hasNewBlood;
            hasNewBlood = false;
            const bool isLast = sweep >= m_parameters.iterations ||
              (sweep > 1 && change < m_parameters.tolerance);
            if (isAfterBlood && m_isAccelerated)
              accelerate(isLast);
          },
          [&] {
            solveBlood();
            hasNewBlood = true;
          });
        m_largestMotion = std::max(m_largestMotion, getMotion(dt));
        if (!std::isfinite(report.change) ||
          (report.iterations > 1 && report.change > m_largestChange))
        {
          throw std::runtime_error("The coupling iterations of step " +
            std::to_string(m_steps) +
            " do not contract: the last one changed the wall by " +
            std::to_string(report.change) +
            " of its largest motion in a step so far. Reduce -aneurysm_dt. The bound is "
            "-aneurysm_coupling_largest_change.");
        }
        if (!(report.change < m_parameters.tolerance))
          ++m_unfinished;
        return report;
      }

      /// @brief Robin coefficient of both sides. @return @f$ \alpha @f$ (Pa s/m).
      Real getCoefficient() const
      {
        return m_scheme.getCoefficient();
      }

      /// @brief Time steps that ended above the tolerance. @return Number of steps.
      std::size_t getUnfinishedSteps() const
      {
        return m_unfinished;
      }

      /// @brief Tells how many time steps ended above the tolerance, if any did.
      void printUnfinishedSteps() const
      {
        if (m_unfinished == 0)
          return;
        Rodin::Alert::Warning()
          << m_unfinished << " of " << m_steps << " time steps ended their "
          << m_parameters.iterations << " coupling iterations above the tolerance "
          << m_parameters.tolerance
          << ". Raise -aneurysm_coupling_iterations: blood crosses the wall otherwise."
          << Rodin::Alert::Raise;
      }

    private:
      /// Motion of the wall in a step, over the diameter, below which it is at rest.
      static constexpr Real NegligibleMotion = 1.0e-9;

      /// @brief Largest motion of a vertex of the wall in the step (m).
      Real getMotion(Real dt) const
      {
        Real motion = 0;
        for (int v = 0; v < m_coupling.getWall().getVertexCount(); ++v)
          motion = std::max(motion, dt * m_coupling.getWallVelocity(v).norm());
        return motion;
      }

      /// @brief Traction, and then the velocity of the blood by the coefficient (Pa).
      Eigen::VectorXd getData() const
      {
        const Eigen::Index size = m_coupling.getTraction().size();
        Eigen::VectorXd data(2 * size);
        data.head(size) = m_coupling.getTraction();
        data.tail(size) = m_scheme.getCoefficient() * m_coupling.getBloodVelocity();
        return data;
      }

      /// @brief Takes the result of a sweep and sets the data of the next one.
      void accelerate(bool isLast)
      {
        const Eigen::VectorXd image = getData();
        m_acceleration.add(m_received, image);
        m_received = isLast ? image : m_acceleration.getNext();
        if (!isLast)
        {
          const Eigen::Index size = m_coupling.getTraction().size();
          m_coupling.setTraction(m_received.head(size));
          m_coupling.getBloodVelocity() =
            m_received.tail(size) / m_scheme.getCoefficient();
        }
      }

      WallCoupling& m_coupling; ///< Wall side of the coupling.
      Coupling::Parameters m_parameters; ///< Data of the iterations.
      Coupling::ExplicitCoupling m_scheme; ///< Order of the solves of a sweep.
      bool m_isAccelerated; ///< Whether the quasi-Newton step is taken.
      Coupling::InterfaceQuasiNewton<Eigen::VectorXd> m_acceleration; ///< That step.
      Eigen::VectorXd m_received; ///< Data of the present sweep (Pa).
      Real m_negligible; ///< Motion of a wall at rest (m).
      Real m_largestChange; ///< Change of the last sweep that stops a run.
      Real m_largestMotion = 0; ///< Largest motion of the wall in a step so far (m).
      std::size_t m_steps = 0; ///< Time steps done.
      std::size_t m_unfinished = 0; ///< Time steps that ended above the tolerance.
  };
}

#endif

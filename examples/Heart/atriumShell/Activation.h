/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_ACTIVATION_H
#define RODIN_ATRIUMSHELL_ACTIVATION_H

#include "Parameters.h"
#include "Solid/ProblemData.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /**
   * @brief Electrical drive of the active law from the activation sequence of
   * the wall.
   *
   * The drive is the transmembrane potential, @f$ u_e = V_m @f$ with
   * @f$ V_m @f$ in mV read as 1/s, as in the 3D-shell model of Ruz et al.
   * Every point repeats the action potential of an isolated
   * Courtemanche-Ramirez-Nattel cell paced at the cardiac period, delayed by
   * the arrival time @f$ T(\mathbf X) @f$ of the activation:
   * @f[
   *   u_e(\mathbf X, t) = V_{\mathrm{AP}}(t - t_0 - T(\mathbf X)) ,
   * @f]
   * with the argument taken modulo the period and the onset @f$ t_0 @f$. The
   * cell is paced at construction until its beat is periodic; the drive is
   * positive only in the upstroke and about -81 at rest.
   *
   * The eikonal sequence solves the anisotropic eikonal equation
   * @f$ \sqrt{\nabla T^T\mathbf M\nabla T} = 1 @f$ on the reference wall, with
   * the squared-velocity tensor
   * @f$ \mathbf M = c_t^2\mathbf I + (c_l^2 - c_t^2)\,\mathbf f_0\otimes\mathbf f_0 @f$
   * of the fibers, from two breakthrough sites: the insertion of Bachmann's
   * bundle at @f$ T = 0 @f$ and the posterior septal connection at
   * @f$ T = \delta @f$. With @f$ T_k @f$ the arrival from site @f$ k @f$
   * alone, @f$ T = \min(T_1, T_2 + \delta) @f$.
   *
   * The arrival time is quadratic: the fast iterative method solves on the
   * wall refined once, whose vertices are the nodes of the quadratic wedges,
   * split into conforming tetrahedra and with the tensor of the parent cell.
   * The quadratic field of the wall interpolates the refined solution at its
   * nodes, and the linear field of the mechanics interpolates the quadratic
   * one on the same cells. The root
   * rank does this once, at construction.
   *
   * The plane sequence is @f$ T = s/v @f$, with the distance @f$ s @f$ from
   * the basal plane of the Atrium solid.
   *
   * There is no feedback of the deformation on the activation.
   */
  class Activation
  {
    public:
      /**
       * @brief Computes the arrival time. Collective.
       * @param parameters Configuration: drive, sequence and mesh path.
       * @param data Fibers and basal plane of the wall.
       */
      Activation(const Parameters& parameters, const Atrium::ProblemData& data);

      /**
       * @brief Evaluates the electrical drive.
       * @param point Point of a wall cell.
       * @param time Time of the run (s).
       * @returns @f$ u_e @f$ (1/s), negative at rest.
       */
      Real electricalAt(const Geometry::Point& point, Real time) const;

      /// @returns Arrival time @f$ T @f$ (s) at the vertices.
      const Atrium::ScalarField& getArrivalTime() const noexcept
      {
        return m_arrival;
      }

      /// @returns Latest arrival over the wall (s).
      Real getTotalTime() const noexcept
      {
        return m_total;
      }

    private:
      /// @returns Arrival time at the vertices of the mesh file, in file order.
      static std::vector<Real> solveEikonal(
        const Parameters& parameters, const Atrium::ProblemData& data);

      /// @returns The paced action potential (mV), sampled every SampleStep.
      static std::vector<Real> paceCell(Real period);

      static constexpr Real SampleStep = 1e-4; ///< Of the action potential (s).

      const Real m_onset, m_period;
      const std::vector<Real> m_potential;
      Atrium::ScalarField m_arrival;
      Real m_total;
  };
}

#endif

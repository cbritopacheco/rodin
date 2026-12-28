/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file IncompressibleSolid.h
 * @brief Weak form of a hyperelastic solid that keeps its volume, for elements of any
 *        degree.
 */
#ifndef COPOS_SOLID_INCOMPRESSIBLESOLID_H
#define COPOS_SOLID_INCOMPRESSIBLESOLID_H

#include <cstddef>

#include <Rodin/Solid/Integrators/InternalVirtualWorkResidual.h>
#include <Rodin/Solid/Integrators/InternalVirtualWorkTangent.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

namespace Copos::Solid
{
  /// @brief Terms of the equation of the pressure, and quadrature of the whole form.
  struct IncompressibleParameters
  {
    /// Parameter @f$ \tau @f$ of the pressure gradient (m^2/Pa). Two spaces of the same
    /// degree need it, of the size of @f$ h^2 / \mu @f$. Taylor-Hood does not.
    Rodin::Real stabilization = 0;

    /// Inverse of the bulk modulus @f$ \kappa @f$ (1/Pa). Zero keeps the volume.
    Rodin::Real compressibility = 0;

    /// Degree that the quadrature integrates exactly. Zero is twice the largest degree
    /// of the unknowns.
    std::size_t quadratureOrder = 0;
  };

  /**
   * @brief Adds the work of the internal forces of an incompressible solid to a Newton
   *        system, with its tangent.
   *
   * With @f$ F = I + \nabla u @f$ and @f$ J = \det F @f$ the equations are
   * @f[
   *   \int P(F) : \nabla w + \int p J F^{-T} : \nabla w = 0, \qquad
   *   \int (J - 1) q - \int \frac{p q}{\kappa} - \int \tau \nabla p \cdot \nabla q = 0 .
   * @f]
   * They are the stationary point of @f$ \int W(F) + p (J - 1) - p^2 / (2 \kappa) @f$ when
   * @f$ \tau = 0 @f$, so the matrix is symmetric and the pressure of a solid that is
   * nearly incompressible is @f$ p = \kappa (J - 1) @f$. The law @f$ P = \partial W /
   * \partial F @f$ has no volumetric part of its own: for a neo-Hookean solid that is
   * @f$ \lambda = 0 @f$. A law that has no force against a point that loses its volume
   * needs the penalty of Penalized.h in large strains.
   *
   * The pair of spaces decides the order. With degrees K and K - 1 (Taylor-Hood) and
   * @f$ \tau = 0 @f$ the displacement has order K + 1 and the pressure K. With the same
   * degree for both the term of Brezzi and Pitkaranta is needed, and it limits the order
   * of the displacement to two. A displacement of degree one with a pressure per cell
   * locks.
   *
   * @tparam NewtonProblem Type of the system, of Eigen or of PETSc.
   * @tparam Law Type of the hyperelastic law.
   * @param[in,out] newton System for the corrections.
   * @param[in] law Law without volumetric part.
   * @param[in] du Correction of the displacement.
   * @param[in] dp Correction of the pressure.
   * @param[in] w Test function of the displacement.
   * @param[in] q Test function of the pressure.
   * @param[in] u Displacement (m), read at each assembly.
   * @param[in] p Pressure, positive in tension (Pa), read at each assembly.
   * @param[in] parameters Terms of the equation of the pressure and quadrature.
   */
  template <class NewtonProblem, class Law, class TrialDisplacement, class TrialPressure,
    class TestDisplacement, class TestPressure, class Displacement, class Pressure>
  void addIncompressibleWork(NewtonProblem& newton, const Law& law,
    const TrialDisplacement& du, const TrialPressure& dp, const TestDisplacement& w,
    const TestPressure& q, const Displacement& u, const Pressure& p,
    const IncompressibleParameters& parameters = {})
  {
    using namespace Rodin;
    using namespace Rodin::Variational;
    const auto [stabilization, compressibility, order] = parameters;

    Rodin::Solid::InternalVirtualWorkTangent tangent(law, du, w, u, p);
    Rodin::Solid::InternalVirtualWorkTangentUP tangentUP(dp, w, u);
    Rodin::Solid::InternalVirtualWorkTangentPU tangentPU(du, q, u);
    Rodin::Solid::InternalVirtualWorkResidual internal(law, w, u, p);
    Rodin::Solid::InternalVirtualWorkResidualP volume(q, u);
    tangent.setQuadratureOrder(order);
    tangentUP.setQuadratureOrder(order);
    tangentPU.setQuadratureOrder(order);
    internal.setQuadratureOrder(order);
    volume.setQuadratureOrder(order);

    newton += tangent;
    newton += tangentUP;
    newton += tangentPU;
    newton += internal;
    newton += volume;
    if (compressibility > 0)
    {
      newton -= compressibility * Integral(dp, q);
      newton -= compressibility * Integral(p, q);
    }
    if (stabilization > 0)
    {
      newton -= stabilization * Integral(Grad(dp), Grad(q));
      newton -= stabilization * Integral(Dot(Grad(p), Grad(q)));
    }
  }

  /**
   * @brief Adds the inertia @f$ \int m (u - \hat u) \cdot w @f$ of a time step.
   *
   * With the methods of Newmark and generalized alpha the acceleration is linear in the
   * unknown of the step, and @f$ m @f$ and @f$ \hat u @f$ come from them. The volume and
   * the pressure of @ref addIncompressibleWork then belong to the time of that unknown.
   *
   * @tparam NewtonProblem Type of the system, of Eigen or of PETSc.
   * @param[in,out] newton System for the corrections.
   * @param[in] mass Density over the square of the time step, with its factors.
   * @param[in] du Correction of the displacement.
   * @param[in] w Test function of the displacement.
   * @param[in] u Displacement (m), read at each assembly.
   * @param[in] predictor Displacement without acceleration (m), read at each assembly.
   */
  template <class NewtonProblem, class TrialDisplacement, class TestDisplacement,
    class Displacement>
  void addInertia(NewtonProblem& newton, Rodin::Real mass, const TrialDisplacement& du,
    const TestDisplacement& w, const Displacement& u, const Displacement& predictor)
  {
    using namespace Rodin::Variational;
    newton += mass * Integral(du, w);
    newton += mass * Integral(u, w);
    newton -= mass * Integral(predictor, w);
  }
}

#endif

/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_TERMS_H
#define RODIN_ATRIUMSHELL_TERMS_H

#include <array>
#include <functional>

#include <Rodin/Solid.h>

#include "Formulation.h"
#include "Wall.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /// @brief Boundary labels of the wall mesh.
  inline constexpr Geometry::Attribute Endocardium = 4, MitralRing = 6;
  inline constexpr std::array<Geometry::Attribute, 4> PulmonaryVeins{{1, 2, 3, 5}};

  /// @brief Data of the residual besides the pointwise wall model.
  struct Loads
  {
    const Wall& wall;
    const Atrium::VectorField& displacement;
    const Atrium::VectorField& predictedDisplacement;
    const Atrium::VectorField& predictedVelocity;

    /// Uniform cavity pressure on the endocardium (kPa), read at assembly.
    const Real& cavityPressure;
    Parameters::Ring ring;
    Parameters::Stabilization stabilization;
    size_t quadratureOrder;
  };

  /**
   * @brief Symmetric tensor @f$ \sum_{k=0}^{2}\mathbf E_{s+k}\,S_k @f$ of a
   * three-component shape function.
   * @param start Index @f$ s @f$ of the first basis tensor: 0 for the
   * diagonal components and 3 for the off-diagonal ones.
   * @param components Trial or test function holding the components.
   * @returns The tensor-valued shape function.
   */
  template <class Components>
  auto symmetricTensor(size_t start, const Components& components)
  {
    using Variational::Component;
    using Variational::MatrixFunction;
    const auto& E = voigtBasis();
    return MatrixFunction(Math::SpatialMatrix<Real>(E[start])) *
      Component(components, 0) +
      MatrixFunction(Math::SpatialMatrix<Real>(E[start + 1])) * Component(components, 1) +
      MatrixFunction(Math::SpatialMatrix<Real>(E[start + 2])) * Component(components, 2);
  }

  /**
   * @brief Residual and Newton matrix of the stabilized mixed formulations of
   * the wall, without the Dirichlet conditions.
   *
   * With @f$ \mathbf F = \mathbf I + \nabla_0\mathbf u @f$, the stress
   * @f$ \mathbf S_m @f$ and effective pressure @f$ \pi @f$ of Wall, and test
   * functions @f$ (\mathbf w, q, \mathbf T, \chi_i) @f$, the equations are
   * @f{align*}{
   *   &(\rho_0\ddot{\mathbf u},\mathbf w)
   *    + (\mathbf F\mathbf S_m + \pi J\mathbf F^{-T},\nabla_0\mathbf w)
   *    - P\!\int_{\Gamma}\mathbf n\cdot\mathbf w\,da
   *    + (k\mathbf u + c\dot{\mathbf u},\mathbf w)_{\Gamma_m} = 0,\\
   *   &(p/\kappa - g(J), q)
   *    + \sum_K\tau_1\,(J\mathbf F^{-T}\nabla_0 p,
   *        \gamma\mathbf F^{-T}\nabla_0 q)_K = 0,\\
   *   &s\,(\mathbf S - \mathbf S_p(\mathbf u),\mathbf T) = 0
   *     \quad\text{(u-p-S)},\\
   *   &(R_i(e_f(\mathbf u), e_c,\gamma_c,\beta_c),\chi_i) = 0,\quad i = 1,2,3 .
   * @f}
   * These are the split variant of the algebraic subgrid scales of the u-p
   * and u-p-S' formulations: @f$ \tau_1 @f$ acts on the pressure gradient of
   * the momentum residual, @f$ \tau_2 @f$ on the volumetric residual (inside
   * @f$ \pi @f$) and @f$ \tau_3 @f$ on the passive stress residual (inside
   * @f$ \mathbf S_m @f$). The adjoint factors are evaluated at the current
   * state and linearized, so the matrix is the exact derivative of the
   * residual. The active stress enters the momentum equation only through
   * the Galerkin term.
   *
   * The integrators read the fields at assembly; the problem is a function
   * of the current fields, the phase and the time of the wall.
   */
  template <Formulation F>
  struct Terms
  {
    /**
     * @brief Adds the residual and its exact linearization to a problem.
     * @param problem Problem of the unknowns of the formulation.
     * @param x Trial and test functions.
     * @param loads Wall model, boundary data and quadrature order.
     */
    static void add(
      typename Unknowns<F>::Problem& problem, Unknowns<F>& x, const Loads& loads)
    {
      using namespace Rodin::Variational;
      using Geometry::Point;
      using State = Wall::State;

      // The integrators outlive this call: their coefficients refer to the
      // wall and the fields, never to the loads record.
      const Wall& wall = loads.wall;
      const auto& displacement = loads.displacement;
      const auto& predictedDisplacement = loads.predictedDisplacement;
      const auto& predictedVelocity = loads.predictedVelocity;
      auto& du = x.displacement;
      auto& w = x.displacementTest;
      auto& dp = x.pressure;
      auto& q = x.pressureTest;
      const auto& E = voigtBasis();

      const auto add = [&](auto integral) {
        integral.setOrder(loads.quadratureOrder);
        problem += integral;
      };
      // Coefficients evaluated from the kept state of the quadrature point.
      const auto matrix = [&wall](auto function) {
        return MatrixFunction(3, 3, [&wall, function](const Point& point) {
          const Matrix3 value = function(wall.at(point));
          return Math::SpatialMatrix<Real>(value);
        });
      };
      const auto vector = [&wall](auto function) {
        return VectorFunction(3, [&wall, function](const Point& point) {
          const Vector3 value = function(wall.at(point));
          Math::SpatialVector<Real> result(3);
          result = value;
          return result;
        });
      };
      const auto scalar = [&wall](auto function) {
        return RealFunction([&wall, function](const Point& point) -> Real {
          return function(wall.at(point));
        });
      };
      const auto FinvT = matrix([](const State& s) { return s.FinvT; });
      const auto cofactor =
        matrix([](const State& s) { return Matrix3(s.J * s.FinvT); });
      const auto gradient = Jacobian(du);

      // ---- momentum: inertia ------------------------------------------------
      add(
        Integral(VectorFunction(3,
                   [&wall, &displacement, &predictedDisplacement](const Point& point) {
                     return (displacement(point) - predictedDisplacement(point)) *
                       wall.getMassCoefficient();
                   }),
          w));
      add(Integral(
        RealFunction([&wall](const Point&) { return wall.getMassCoefficient(); }) * du,
        w));

      // ---- momentum: (F S_m + pi J F^-T, grad w) ------------------------------
      add(Integral(matrix([](const State& s) {
        return Matrix3(s.F * s.stress + s.effectivePressure * s.J * s.FinvT);
      }),
        Jacobian(w)));
      // Geometric stiffness of the stress, (grad du S_m, grad w).
      add(Integral(
        Mult(gradient, matrix([](const State& s) { return s.stress; })), Jacobian(w)));
      // Passive material stiffness, theta F C:(F^T grad du). The tangent acts
      // on the basis: sym X = sum_m w_m (X : E_m) E_m, w_m = 1 or 1/2, and
      // (F^T grad du) : E_m = grad du : (F E_m).
      const auto weight = [&](size_t m) {
        return matrix([m, &E](const State& s) {
          return Matrix3((m < 3 ? Real(1) : Real(0.5)) * s.F * E[m]);
        });
      };
      for (size_t m = 0; m < E.size(); ++m)
      {
        add(Integral(Dot(weight(m), gradient) * matrix([m](const State& s) {
          return Matrix3(s.theta * s.F * s.tangent[m]);
        }),
          Jacobian(w)));
      }
      // Kelvin-Voigt: D(nu sym(F^T G)) = nu [sym(grad du^T G) + c_v sym(F^T grad du)].
      const auto velocityGradient =
        matrix([](const State& s) { return s.velocityGradient; });
      const auto rateOfGradient = Mult(Transpose(gradient), velocityGradient);
      const auto strainOfGradient =
        Mult(Transpose(matrix([](const State& s) { return s.F; })), gradient);
      const Real velocityCoefficient = wall.getVelocityCoefficient();
      const auto viscous = [&](Real factor) {
        return matrix([&wall, factor](const State& s) {
          return Matrix3(Real(0.5) * factor * wall.getViscosity() * s.theta * s.F);
        });
      };
      add(Integral(
        Mult(viscous(1), rateOfGradient + Transpose(rateOfGradient)), Jacobian(w)));
      add(Integral(Mult(viscous(velocityCoefficient),
                     strainOfGradient + Transpose(strainOfGradient)),
        Jacobian(w)));
      // Active stress sigma f0 x f0: strain and extension derivatives.
      const auto fiber = matrix([](const State& s) { return s.fiber; });
      add(Integral(Dot(fiber, gradient) * matrix([](const State& s) {
        return Matrix3(s.activeStrainTangent * s.fiber);
      }),
        Jacobian(w)));
      add(Integral(x.extension * matrix([](const State& s) {
        return Matrix3(s.activeExtensionTangent * s.fiber);
      }),
        Jacobian(w)));
      // Effective pressure pi = p + tau_2 (g - p/kappa): its change of
      // geometry, D(J F^-T)[du] = J (F^-T : grad du) F^-T - J F^-T grad du^T F^-T,
      // and its dependence on p and, through g(J), on u.
      add(Integral(scalar([](const State& s) { return s.effectivePressure * s.J; }) *
          Dot(FinvT, gradient),
        Dot(FinvT, Jacobian(w))));
      add(Integral(Mult(Mult(matrix([](const State& s) {
        return Matrix3(-s.effectivePressure * s.J * s.FinvT);
      }),
                          Transpose(gradient)),
                     FinvT),
        Jacobian(w)));
      add(Integral(dp,
        Dot(matrix([&wall](const State& s) {
          return Matrix3((1 - s.tau2 * wall.getInverseBulk()) * s.J * s.FinvT);
        }),
          Jacobian(w))));
      if (loads.stabilization.c2 > 0)
      {
        add(Integral(scalar([](const State& s) { return s.tau2 * s.gamma; }) *
            Dot(FinvT, gradient),
          Dot(cofactor, Jacobian(w))));
      }

      // ---- momentum: cavity pressure and ring support ------------------------
      Rodin::Solid::FollowerPressureForce pressureLoad(
        loads.cavityPressure, w, loads.displacement);
      pressureLoad.over(Endocardium);
      problem += pressureLoad;
      Rodin::Solid::FollowerPressureTangent pressureStiffness(
        loads.cavityPressure, du, w, loads.displacement);
      pressureStiffness.over(Endocardium);
      problem += pressureStiffness;
      // t = -(k u + c v), v = v* + c_v (u - u*); acts in the dynamic phase.
      const Real stiffness = loads.ring.stiffness;
      const Real damping = loads.ring.damping;
      const auto supported = [&wall] {
        return wall.getPhase() == Wall::Phase::Dynamic ? Real(1) : Real(0);
      };
      // The same quadrature for the residual and the matrix keeps them consistent.
      auto support = BoundaryIntegral(
        VectorFunction(3,
          [&displacement, &predictedDisplacement, &predictedVelocity, supported,
            stiffness, damping, velocityCoefficient](const Point& point) {
            const auto u = displacement(point);
            const auto velocity = predictedVelocity(point) +
              (u - predictedDisplacement(point)) * velocityCoefficient;
            return (u * stiffness + velocity * damping) * supported();
          }),
        w);
      support.over(MitralRing);
      support.setOrder(loads.quadratureOrder);
      problem += support;
      auto supportStiffness =
        BoundaryIntegral(RealFunction([supported, stiffness, damping,
                                        velocityCoefficient](const Point&) {
          return supported() * (stiffness + damping * velocityCoefficient);
        }) * du,
          w);
      supportStiffness.over(MitralRing);
      supportStiffness.setOrder(loads.quadratureOrder);
      problem += supportStiffness;

      // ---- pressure: (p/kappa - g(J), q) --------------------------------------
      add(Integral(scalar([&wall](const State& s) {
        return wall.getInverseBulk() * s.pressure - s.volumetric;
      }),
        q));
      add(Integral(
        scalar([](const State& s) { return -s.gamma; }) * Dot(FinvT, gradient), q));
      if (wall.getInverseBulk() > 0)
        add(Integral(wall.getInverseBulk() * dp, q));

      // ---- pressure: tau_1 (J F^-T grad p, gamma F^-T grad q) ------------------
      if (loads.stabilization.c1 > 0)
      {
        // r_1 = J F^-T grad p, a = F^-T grad p, adjoint L = tau_1 gamma F^-T grad q.
        const auto residual = [](const State& s) {
          return Vector3(s.J * s.FinvT * s.pressureGradient);
        };
        const auto adjoint = Mult(
          matrix([](const State& s) { return Matrix3(s.tau1 * s.gamma * s.FinvT); }),
          Grad(q));
        add(Integral(vector(residual), adjoint));
        add(Integral(Mult(cofactor, Grad(dp)), adjoint));
        // D r_1[du] = (F^-T : grad du) J a - J F^-T grad du^T a.
        add(Integral(Dot(FinvT, gradient) * vector(residual), adjoint));
        add(
          Integral(Mult(matrix([](const State& s) { return Matrix3(-s.J * s.FinvT); }),
                     Mult(Transpose(gradient), vector([](const State& s) {
                       return Vector3(s.FinvT * s.pressureGradient);
                     }))),
            adjoint));
        // D L[du] . r_1 = tau_1 [J gamma' (F^-T : grad du) r_1
        //                        - gamma grad du F^-1 r_1] . F^-T grad q.
        const auto pulled = Mult(FinvT, Grad(q));
        add(Integral(Dot(FinvT, gradient) * vector([residual](const State& s) {
          return Vector3(s.tau1 * s.gammaRate * residual(s));
        }),
          pulled));
        add(Integral(Mult(gradient, vector([residual](const State& s) {
          return Vector3(-s.tau1 * s.gamma * s.FinvT.transpose() * residual(s));
        })),
          pulled));
      }

      // ---- stress: s (S - S_p(u), T) ------------------------------------------
      if constexpr (Unknowns<F>::HasStress)
      {
        const Real scale = wall.getStressScale();
        const auto difference = matrix(
          [scale](const State& s) { return Matrix3(scale * (s.mixed - s.passive)); });
        const auto mixedWeight =
          matrix([](const State& s) { return Matrix3((1 - s.theta) * s.F); });
        const auto addRows = [&](auto& dS, auto& T, size_t start) {
          const auto trial = [&] { return symmetricTensor(start, dS); };
          const auto test = [&] { return symmetricTensor(start, T); };
          add(Integral(difference, test()));
          add(Integral(scale * trial(), test()));
          for (size_t m = 0; m < E.size(); ++m)
          {
            add(Integral(Dot(weight(m), gradient) * matrix([m, scale](const State& s) {
              return Matrix3(-scale * s.tangent[m]);
            }),
              test()));
          }
          const auto rate = [&](Real factor) {
            return scalar([&wall, scale, factor](const State&) {
              return -Real(0.5) * scale * factor * wall.getViscosity();
            });
          };
          add(Integral(rate(1) * (rateOfGradient + Transpose(rateOfGradient)), test()));
          add(Integral(rate(velocityCoefficient) *
              (strainOfGradient + Transpose(strainOfGradient)),
            test()));
          // Mixed stress in the momentum equation, (1 - theta) (F dS, grad w).
          add(Integral(Mult(mixedWeight, trial()), Jacobian(w)));
        };
        addRows(x.normalStress, x.normalStressTest, 0);
        addRows(x.shearStress, x.shearStressTest, 3);
      }

      // ---- active fields: (R_i, chi_i) ----------------------------------------
      const std::array trials{
        std::ref(x.extension), std::ref(x.gamma), std::ref(x.beta)};
      const std::array tests{
        std::ref(x.extensionTest), std::ref(x.gammaTest), std::ref(x.betaTest)};
      for (size_t row = 0; row < trials.size(); ++row)
      {
        add(Integral(scalar([row](const State& s) { return s.activeResidual[row]; }),
          tests[row].get()));
        for (size_t column = 0; column < trials.size(); ++column)
        {
          add(Integral(scalar([row, column](const State& s) {
            return s.activeDerivative[row][column];
          }) * trials[column].get(),
            tests[row].get()));
        }
      }
      add(Integral(Dot(matrix([](const State& s) {
        return Matrix3(s.extensionStrainDerivative * s.fiber);
      }),
                     gradient),
        x.extensionTest));
    }
  };
}

#endif

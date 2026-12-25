/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file WallStress.h
 * @brief Stress of the blood on the wall, at the nodes of a P1 mesh.
 */
#ifndef COPOS_CORONARY_WALLSTRESS_H
#define COPOS_CORONARY_WALLSTRESS_H

#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/NodalAverage.h"
#include "Copos/Flow/MassSolver.h"
#include "Copos/Run/LinearSolve.h"
#include "Copos/Ventricle/PoroelasticLV.h"

namespace Copos::Coronary
{
  /**
   * @brief Traction and shear stress of the blood on the wall, averaged at the nodes.
   *
   * The gradient of a P1 velocity is constant in each cell. Its @f$ L^2 @f$ projection
   * on the P1 fields, @f$ G @f$, gives at each point of the wall
   * @f[
   *   \sigma_v = 2 \mu(\dot\gamma) D n, \qquad
   *   \tau = \sigma_v - (\sigma_v \cdot n) n, \qquad T = p n - \sigma_v,
   * @f]
   * with @f$ D = (G + G^T) / 2 @f$, @f$ \dot\gamma^2 = \epsilon^2 + 2 D : D @f$ and the
   * outward normal @f$ n @f$ of the fluid. These fields are results. The coupling of
   * the fluid and the wall does not use them.
   *
   * @tparam Velocity Vector grid function of degree one in three dimensions.
   * @tparam Pressure Scalar grid function.
   */
  template <class Velocity, class Pressure>
  class WallStress
  {
    public:
      using Real = Rodin::Real;
      using Vector = Rodin::Math::SpatialVector<Real>;
      using Point = Rodin::Geometry::Point;
      using Space = typename Velocity::FESType;
      using Trial = Rodin::PETSc::Variational::TrialFunction<Velocity, Space>;
      using Test = Rodin::PETSc::Variational::TestFunction<Space>;

      /**
       * @brief Prepares the projection. The stress is zero until the first update.
       * @param[in] velocity Velocity of the blood.
       * @param[in] pressure Pressure of the blood.
       * @param[in] viscosity Viscosity of the blood.
       * @param[in] wall Label of the wall.
       * @param[in] prefix Prefix of the options of the projection.
       */
      WallStress(const Velocity& velocity, const Pressure& pressure,
        const Rodin::Examples::Heart::BloodRheology& viscosity,
        Rodin::Geometry::Attribute wall, const std::string& prefix)
        : m_velocity(velocity),
          m_pressure(pressure),
          m_viscosity(viscosity),
          m_wall(wall),
          m_space(velocity.getFiniteElementSpace()),
          m_trial(m_space),
          m_test(m_space),
          m_projection(m_trial, m_test),
          m_solver(m_projection),
          m_gradient{Velocity(m_space), Velocity(m_space), Velocity(m_space)},
          m_traction(m_space),
          m_shear(m_space)
      {
        Flow::configureMassSolver(m_solver, prefix);
        m_solver.setTolerances(Tolerance, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
      }

      /// @brief Computes the stress of the present velocity, pressure and mesh.
      void update()
      {
        using namespace Rodin::Variational;
        const auto gradient = Jacobian(m_velocity.get());
        for (std::uint8_t i = 0; i < Dimension; ++i)
        {
          m_projection = Integral(m_trial, m_test) -
            Integral(VectorFunction(Component(gradient, i, 0), Component(gradient, i, 1),
                       Component(gradient, i, 2)),
              m_test);
          // The three rows share the matrix, which depends on the mesh alone.
          if (i == 0)
            m_projection.assemble();
          else
            m_projection.assemble(AssemblyTarget::RHS);
          Run::solve(m_solver);
          m_gradient[i].setData(m_trial.getSolution().getData());
        }

        const auto normal = BoundaryNormal(m_space.get().getMesh());
        // The two averages share the weight, which depends on the mesh alone.
        LinearForm<Space, ::Vec> weight(m_test);
        weight = BoundaryIntegral(VectorFunction(1.0, 1.0, 1.0), m_test).over(m_wall);
        weight.assemble();
        const auto average = [&](const auto& stress, Velocity& target) {
          LinearForm<Space, ::Vec> load(m_test);
          load = BoundaryIntegral(VectorFunction(Dimension, stress), m_test).over(m_wall);
          load.assemble();
          setNodalAverage(load, weight, target);
        };
        average(
          [&](const Point& x) -> Vector {
            const Vector n = normal.getValue(x);
            return m_pressure.get().getValue(x) * n - getViscousTraction(x, n);
          },
          m_traction);
        average(
          [&](const Point& x) -> Vector {
            const Vector n = normal.getValue(x);
            const Vector viscous = getViscousTraction(x, n);
            return viscous - viscous.dot(n) * n;
          },
          m_shear);
      }

      /// @brief Returns the traction @f$ T @f$ on the wall (Pa).
      Velocity& getTraction()
      {
        return m_traction;
      }

      /// @brief Returns the shear stress @f$ \tau @f$ on the wall (Pa).
      Velocity& getShear()
      {
        return m_shear;
      }

    private:
      static constexpr std::uint8_t Dimension = 3;

      /// Relative residual of the projection. It is far below the error of the mesh.
      static constexpr Real Tolerance = 1.0e-10;

      /**
       * @brief Evaluates the viscous traction at a point of the wall.
       * @param[in] x Point.
       * @param[in] n Outward normal of the fluid.
       * @return Vector @f$ 2 \mu(\dot\gamma) D n @f$ (Pa).
       */
      Vector getViscousTraction(const Point& x, const Vector& n) const
      {
        Rodin::Math::SpatialMatrix<Real> G(Dimension, Dimension);
        for (std::uint8_t i = 0; i < Dimension; ++i)
        {
          const Vector row = m_gradient[i].getValue(x);
          for (std::uint8_t j = 0; j < Dimension; ++j)
            G(i, j) = row(j);
        }
        const Rodin::Math::SpatialMatrix<Real> D = 0.5 * (G + G.transpose());
        const Real regularization = m_viscosity.gammaRegularization;
        const Real shearRate =
          std::sqrt(regularization * regularization + 2.0 * D.squaredNorm());
        return 2.0 * m_viscosity(shearRate) * (D * n);
      }

      std::reference_wrapper<const Velocity> m_velocity;
      std::reference_wrapper<const Pressure> m_pressure;
      Rodin::Examples::Heart::BloodRheology m_viscosity;
      Rodin::Geometry::Attribute m_wall;
      std::reference_wrapper<const Space> m_space;

      Trial m_trial;
      Test m_test;
      Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem, Trial, Test>
        m_projection;
      Rodin::Solver::KSP m_solver;

      std::array<Velocity, Dimension> m_gradient; ///< Rows of the projected gradient.
      Velocity m_traction;
      Velocity m_shear;
  };
}

#endif

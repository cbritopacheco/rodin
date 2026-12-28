/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef COPOS_BENCHMARKS_SOLID_STATICSOLID_H
#define COPOS_BENCHMARKS_SOLID_STATICSOLID_H

/**
 * @file StaticSolid.h
 * @brief Newton solves of a solid with the weak form of the programs, for the
 *        benchmarks.
 */

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Solver.h>
#include <Rodin/Variational.h>

#include "Copos/Run/Options.h"
#include "Copos/Solid/IncompressibleSolid.h"

namespace Copos::Benchmarks
{
  /**
   * @brief Newton solver of a problem whose unknowns are corrections of some fields.
   * @tparam NewtonProblem System for the corrections.
   * @tparam Fields Fields of PETSc, in the order of the corrections.
   */
  template <class NewtonProblem, class... Fields>
  class NewtonSolver
  {
    public:
      /**
       * @brief Prepares the solver. The system needs its forms at the first solve.
       * @param[in,out] newton System for the corrections.
       * @param[in,out] fields Fields that the solves change.
       */
      NewtonSolver(NewtonProblem& newton, Fields&... fields)
        : m_newton(newton),
          m_fields(fields...)
      {}

      /**
       * @brief Solves the equilibrium with the present loads.
       * @return Number of iterations.
       */
      size_t solve()
      {
        static constexpr double Absolute = 1e-12, Relative = 1e-8, Step = 1e-12;
        static constexpr int Iterations = 30, Residuals = 10000;
        if (!m_snes)
        {
          m_newton.assemble();
          m_ksp.emplace(m_newton);
          m_snes.emplace(*m_ksp);
          // Whole steps: the residual of the volume grows with the first ones, and a
          // search along the step then takes a twentieth of each.
          SNESLineSearch search = nullptr;
          Copos::Run::checkPETSc(SNESGetLineSearch(m_snes->getHandle(), &search));
          Copos::Run::checkPETSc(SNESLineSearchSetType(search, SNESLINESEARCHBASIC));
          m_snes->setTolerances(Absolute, Relative, Step, Iterations, Residuals)
            .setStateUpdate([this](const Rodin::PETSc::Math::Vector& x) {
              visitFields([&](auto& field, size_t i) {
                field.setData(x, getOffset(i, field.getData()));
              });
            });
        }
        restart();
        m_snes->solve();
        if (!m_snes->converged())
          throw std::runtime_error("The solid did not converge.");
        return static_cast<size_t>(m_snes->getIterationNumber());
      }

      /// @brief Copies the fields to the state that the solver starts from.
      void restart()
      {
        PetscScalar* to = nullptr;
        Copos::Run::checkPETSc(VecGetArray(getState(), &to));
        visitFields([&](auto& field, size_t i) {
          const PetscScalar* from = nullptr;
          PetscInt size = 0;
          Copos::Run::checkPETSc(VecGetLocalSize(field.getData(), &size));
          Copos::Run::checkPETSc(VecGetArrayRead(field.getData(), &from));
          std::copy(from, from + size, to + getOffset(i, field.getData()));
          Copos::Run::checkPETSc(VecRestoreArrayRead(field.getData(), &from));
        });
        Copos::Run::checkPETSc(VecRestoreArray(getState(), &to));
      }

      /// @brief Vector with all the unknowns.
      ::Vec getState()
      {
        return m_newton.getLinearSystem().getSolution();
      }

      /// @brief Solver of PETSc, after the first solve.
      ::SNES getHandle()
      {
        return m_snes->getHandle();
      }

    private:
      /// @brief First row of a field in the state. A system of one field has no offsets.
      PetscInt getOffset([[maybe_unused]] size_t i, [[maybe_unused]] ::Vec field) const
      {
        if constexpr (sizeof...(Fields) > 1)
          return m_newton.getFieldOffset(i, field);
        else
          return 0;
      }

      /// @brief Visits each field with its number.
      template <class Visitor>
      void visitFields(const Visitor& visit)
      {
        std::apply(
          [&](Fields&... fields) {
            size_t i = 0;
            (visit(fields, i++), ...);
          },
          m_fields);
      }

      NewtonProblem& m_newton;
      std::tuple<Fields&...> m_fields;
      std::optional<Rodin::Solver::KSP> m_ksp;
      std::optional<Rodin::Solver::SNES> m_snes;
  };

  /**
   * @brief Spaces, fields and Newton system of a solid of the degrees K and L.
   *
   * The loads and the boundary conditions are added to @ref getProblem before the first
   * solve. They read their data at each assembly, so a load can grow between solves.
   *
   * @tparam K Degree of the displacement.
   * @tparam L Degree of the pressure. Zero is a solid without pressure, whose law has a
   *         volumetric part.
   */
  template <size_t K, size_t L>
  class StaticSolid
  {
    public:
      using Mesh = Rodin::Geometry::LocalMesh;
      using Real = Rodin::Real;

    private:
      static constexpr size_t PressureDegree = L > 0 ? L : 1;

      /// @brief Makes the system for one or two corrections.
      template <class U, class P, class W, class Q>
      static auto makeProblem(U& du, P& dp, W& w, Q& q)
      {
        if constexpr (L > 0)
          return Rodin::Variational::Problem(du, dp, w, q);
        else
          return Rodin::Variational::Problem(du, w);
      }

      /// @brief Makes the solver of one or two fields.
      template <class Newton, class U, class P>
      static auto makeSolver(Newton& newton, U& u, P& p)
      {
        if constexpr (L > 0)
          return NewtonSolver<Newton, U, P>(newton, u, p);
        else
          return NewtonSolver<Newton, U>(newton, u);
      }

      using DisplacementSpace =
        Rodin::Variational::H1<K, Rodin::Math::SpatialVector<Real>, Mesh>;
      using PressureSpace = Rodin::Variational::H1<PressureDegree, Real, Mesh>;
      using Displacement = Rodin::PETSc::Variational::GridFunction<DisplacementSpace>;
      using Pressure = Rodin::PETSc::Variational::GridFunction<PressureSpace>;
      using DisplacementTrial = decltype(Rodin::PETSc::Variational::TrialFunction(
        std::declval<const DisplacementSpace&>()));
      using PressureTrial = decltype(Rodin::PETSc::Variational::TrialFunction(
        std::declval<const PressureSpace&>()));
      using DisplacementTest = decltype(Rodin::PETSc::Variational::TestFunction(
        std::declval<const DisplacementSpace&>()));
      using PressureTest = decltype(Rodin::PETSc::Variational::TestFunction(
        std::declval<const PressureSpace&>()));
      using NewtonProblem = decltype(makeProblem(std::declval<DisplacementTrial&>(),
        std::declval<PressureTrial&>(), std::declval<DisplacementTest&>(),
        std::declval<PressureTest&>()));
      using Solver = decltype(makeSolver(std::declval<NewtonProblem&>(),
        std::declval<Displacement&>(), std::declval<Pressure&>()));

    public:
      /**
       * @brief Prepares a solid without loads.
       * @param[in] mesh Mesh, with its incidences.
       * @param[in] law Law.
       * @param[in] parameters Terms of the equation of the pressure.
       */
      template <class Law>
      StaticSolid(const Mesh& mesh, const Law& law,
        const Solid::IncompressibleParameters& parameters = {})
        : m_vh(std::integral_constant<size_t, K>{}, mesh, mesh.getSpaceDimension()),
          m_ph(std::integral_constant<size_t, PressureDegree>{}, mesh),
          m_u(m_vh),
          m_p(m_ph),
          m_du(m_vh),
          m_dp(m_ph),
          m_w(m_vh),
          m_q(m_ph),
          m_newton(makeProblem(m_du, m_dp, m_w, m_q)),
          m_solver(makeSolver(m_newton, m_u, m_p))
      {
        if constexpr (L > 0)
        {
          Solid::addIncompressibleWork(
            m_newton, law, m_du, m_dp, m_w, m_q, m_u, m_p, parameters);
        }
        else
        {
          m_newton += Rodin::Solid::InternalVirtualWorkTangent(law, m_du, m_w, m_u);
          m_newton += Rodin::Solid::InternalVirtualWorkResidual(law, m_w, m_u);
        }
      }

      /// @brief System for the corrections, to add loads and boundary conditions.
      auto& getProblem()
      {
        return m_newton;
      }

      /// @brief Newton solver.
      auto& getSolver()
      {
        return m_solver;
      }

      /// @brief Correction of the displacement.
      auto& getCorrection()
      {
        return m_du;
      }

      /// @brief Test function of the displacement.
      auto& getTest()
      {
        return m_w;
      }

      /// @brief Displacement.
      auto& getDisplacement()
      {
        return m_u;
      }

      /// @brief Pressure, positive in tension. Without meaning when L is zero.
      auto& getPressure()
      {
        return m_p;
      }

      /// @brief Number of unknowns.
      size_t getSize() const
      {
        return m_vh.getSize() + (L > 0 ? m_ph.getSize() : 0);
      }

    private:
      DisplacementSpace m_vh;
      PressureSpace m_ph;
      Displacement m_u;
      Pressure m_p;
      DisplacementTrial m_du;
      PressureTrial m_dp;
      DisplacementTest m_w;
      PressureTest m_q;
      NewtonProblem m_newton;
      Solver m_solver;
  };
}

#endif

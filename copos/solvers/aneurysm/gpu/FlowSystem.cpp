/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file FlowSystem.cpp
 * @brief Linear system of a step of the blood: the fused assembly of the atrium for the
 *        volume and one kernel per face of the boundary for the wall and the openings.
 */
#include "AtriumPieces.h"

namespace
{
  COPOS_ANEURYSM_ATRIUM_TYPES
  using namespace ::Copos::Aneurysm::Device;

#include "rheology/base.inc"
#include "rheology/fused.inc"

  /**
   * @brief Terms of the boundary on one face: the Robin condition of the wall, or the
   *        pressure, the resistance, the damping and the outflow of an opening.
   *
   * With @f$ m_{ab} = |f| (1 + \delta_{ab}) / 12 @f$ the mass of the face, a face of
   * the wall adds @f$ \alpha m_{ab} @f$ to the matrix and
   * @f$ m_{ab} (\alpha w_a - \lambda_a) @f$ to the right-hand side. A face of an opening
   * adds @f$ -P n |f| / 3 @f$ to the right-hand side, with @f$ P @f$ the pressure of
   * the inlet or the pressure without flow of the outlet;
   * @f$ Z A \, n_i n_j m_{ab} @f$ to the matrix of an outlet and
   * @f$ Z A \, n_i m_{ab} (w_a \cdot n) @f$ to its right-hand side, so that the
   * resistance acts on the flow relative to the mesh;
   * @f$ c (\delta_{ij} - n_i n_j) m_{ab} @f$ to the matrix of the inlet; and
   * @f$ \tfrac12 \rho \int ((u^* - w) \cdot n)^+ \varphi_a \varphi_b @f$ to the matrix
   * of both, with a rule of six points that is exact where the flow does not turn.
   */
  struct BoundaryTerms
  {
    int nodes; ///< Number of vertices.
    IntView faceVertices; ///< Three vertices per face.
    IntView faceKind; ///< Opening of each face, or WallFace.
    RealView x; ///< Present coordinates.
    RealView advecting; ///< Velocity that convects.
    RealView meshVelocity; ///< Velocity of the mesh.
    RealView wallVelocity; ///< Velocity of the wall.
    RealView traction; ///< Traction of the blood on the wall.
    StepData step; ///< Scalars of the step.
    unsigned terms; ///< Terms to assemble.
    CSRTarget target; ///< Matrix and right-hand side.

    KOKKOS_INLINE_FUNCTION void operator()(const int f) const
    {
      const int N = nodes;
      int d[3];
      Real X[3][3];
      for (int a = 0; a < 3; ++a)
      {
        d[a] = faceVertices(3 * f + a);
        for (int k = 0; k < 3; ++k)
          X[a][k] = x(d[a] + k * N);
      }
      Real e1[3], e2[3];
      for (int k = 0; k < 3; ++k)
      {
        e1[k] = X[1][k] - X[0][k];
        e2[k] = X[2][k] - X[0][k];
      }
      Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0]};
      const Real twice = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      const Real area = twice / 2;
      for (int k = 0; k < 3; ++k)
        n[k] /= twice;
      const int kind = faceKind(f);
      if (kind == WallFace)
      {
        if (!(terms & WallTerm))
          return;
        for (int b = 0; b < 3; ++b)
        {
          for (int i = 0; i < 3; ++i)
          {
            const PetscInt row = d[b] + i * N;
            Real load = 0;
            for (int a = 0; a < 3; ++a)
            {
              const Real m = area * (a == b ? 2 : 1) / 12;
              const int e = d[a] + i * N;
              load +=
                m * (step.robin * wallVelocity(e) - step.tractionSign * traction(e));
              target.add(row, e, step.robin * m);
            }
            ::Kokkos::atomic_add(&target.rhs(row), load);
          }
        }
        return;
      }
      if (!(terms & OpeningTerm))
        return;
      const bool inlet = kind == 0;
      const Real datum = inlet ? step.inletPressure : step.outletBase[kind - 1];
      const Real resistance = inlet ? Real(0) : step.outletResistance[kind - 1];
      const Real damping = inlet ? step.inletDamping : Real(0);
      // Normal velocity of the mesh and of the flow relative to it at the vertices.
      Real meshNormal[3], relative[3];
      for (int a = 0; a < 3; ++a)
      {
        meshNormal[a] = 0;
        relative[a] = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real w = meshVelocity(d[a] + k * N);
          meshNormal[a] += w * n[k];
          relative[a] += (advecting(d[a] + k * N) - w) * n[k];
        }
      }
      // Mass of the flow that leaves, with the rule of getFacePoint().
      Real leaving[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
      for (int orbit = 0; orbit < 2; ++orbit)
      {
        for (int q = 0; q < 3; ++q)
        {
          Real l[3];
          Real flow = 0;
          for (int a = 0; a < 3; ++a)
          {
            l[a] = getFacePoint(orbit, a == q);
            flow += l[a] * relative[a];
          }
          if (!(flow > 0))
            continue;
          for (int b = 0; b < 3; ++b)
          {
            for (int a = 0; a < 3; ++a)
              leaving[b][a] += getFaceWeight(orbit) * flow * l[a] * l[b];
          }
        }
      }
      for (int b = 0; b < 3; ++b)
      {
        for (int i = 0; i < 3; ++i)
        {
          const PetscInt row = d[b] + i * N;
          Real load = -datum * n[i] * area / 3;
          for (int a = 0; a < 3; ++a)
          {
            const Real m = area * (a == b ? 2 : 1) / 12;
            // Both see the velocity relative to the mesh.
            const Real along = meshVelocity(d[a] + i * N) - meshNormal[a] * n[i];
            load += m * (resistance * meshNormal[a] * n[i] + damping * along);
            target.add(row, d[a] + i * N,
              Real(0.5) * step.density * area * leaving[b][a] + damping * m);
            for (int j = 0; j < 3; ++j)
              target.add(row, d[a] + j * N, (resistance - damping) * n[i] * n[j] * m);
          }
          ::Kokkos::atomic_add(&target.rhs(row), load);
        }
      }
    }
  };

  /// @brief Fluid of the atrium for a law of this folder.
  Fluid getFluid(Law law)
  {
    switch (law)
    {
      case Law::Newtonian:
        return Fluid::Newtonian;
      case Law::CarreauYasuda:
        return Fluid::CarreauYasuda;
      default:
        return Fluid::Viscoelastic;
    }
  }

  /// @brief Stops with the message of PETSc when one of its calls fails.
  void checkCall(PetscErrorCode code)
  {
    if (code != PETSC_SUCCESS)
      throw std::runtime_error("A call of PETSc failed in the system of the blood.");
  }
}

namespace Copos::Aneurysm::Device
{
  /// @brief Matrix, vectors and tables of the assembly of the blood.
  struct FlowSystem::Data
  {
    FusedFlow fused; ///< Fused assembly of the atrium.
    ::Mat matrix = nullptr; ///< Matrix of the step.
    ::Vec vector = nullptr; ///< Right-hand side.
    ::Vec solution = nullptr; ///< Solution and guess.
    ::Vec work = nullptr; ///< Work vector of getResidualPower().
  };

  FlowSystem::FlowSystem(const BloodState& state)
    : m_data(std::make_unique<Data>())
  {
    FusedFlow& s = m_data->fused;
    s.nodes = state.nodes;
    s.cells = state.cells;
    s.faces = 0; // The openings of the atrium are not those of this mesh.
    s.cellVertices = state.cellVertices;
    s.coordinates = state.coordinates;
    // Nothing is fixed: the wall has its Robin condition and the caps slide.
    s.fixed = IntView("Fused::fixed", state.nodes);
    s.faceVertices = IntView("Fused::faceVertices", 0);
    s.faceGeometry = RealView("Fused::faceGeometry", 0);
    s.faceMitral = IntView("Fused::faceMitral", 0);
    s.points = state.points;
    s.rule = state.rule;
    s.missing = IntView("Fused::missing", 1);
    // The resistance of an outlet and the damping of the inlet couple the components of
    // the velocity on the faces of the openings.
    const auto faceVertices = toHost(state.faceVertices);
    const auto faceKind = toHost(state.faceKind);
    for (int f = 0; f < state.faces; ++f)
    {
      if (faceKind[f] != WallFace)
      {
        s.coupled.insert(s.coupled.end(), faceVertices.begin() + 3 * f,
          faceVertices.begin() + 3 * f + 3);
      }
    }
    s.moving = true;
    const PetscInt size = 4 * static_cast<PetscInt>(state.nodes);
    checkCall(MatCreate(PETSC_COMM_SELF, &m_data->matrix));
    checkCall(MatSetSizes(m_data->matrix, size, size, size, size));
    checkCall(MatSetType(m_data->matrix, MATSEQAIJKOKKOS));
    setFusedPattern(s, m_data->matrix);
    checkCall(MatCreateVecs(m_data->matrix, &m_data->solution, &m_data->vector));
    checkCall(VecDuplicate(m_data->vector, &m_data->work));
    checkCall(VecSet(m_data->solution, 0));
  }

  FlowSystem::~FlowSystem()
  {
    VecDestroy(&m_data->work);
    VecDestroy(&m_data->solution);
    VecDestroy(&m_data->vector);
    MatDestroy(&m_data->matrix);
  }

  void FlowSystem::assemble(const BloodState& state, const StepData& step, unsigned terms)
  {
    FusedFlow& s = m_data->fused;
    s.meshVelocity = state.meshVelocity;
    s.volumeOld = state.volumeOld;
    s.volumeNew = state.volumeNew;
    const auto addBoundary = [&](const CSRTarget& target) {
      ::Kokkos::parallel_for("Aneurysm::boundary",
        ::Kokkos::RangePolicy<Exec>(0, state.faces),
        BoundaryTerms{state.nodes, state.faceVertices, state.faceKind, state.coordinates,
          state.velocity, state.meshVelocity, state.wallVelocity, state.traction, step,
          terms, target});
    };
    const PetscInt size = 4 * static_cast<PetscInt>(state.nodes);
    if (terms & CellTerm)
    {
      // Backward Euler: the velocity of the start of the step convects and is the history.
      const FusedFields fields{state.velocity, state.velocity, state.velocity,
        state.viscosity, state.increment, state.extra0, state.extra1, state.extra2};
      static constexpr Real InertiaFactor = 4; // (2 / dt)^2 in 1 / tau^2
      const FlowCoefficients k{step.density, step.dt, 0, 0, 0, 0, getFluid(step.law),
        true, InertiaFactor / (step.dt * step.dt)};
      s.wallTerms = [&](const CSRTarget& target, const FusedFields&) {
        if (terms & (OpeningTerm | WallTerm))
          addBoundary(target);
      };
      const bool complete = assembleFused(
        s, m_data->matrix, m_data->vector, m_data->solution, fields, state.pressure, k);
      s.wallTerms = nullptr;
      if (!complete)
      {
        throw std::runtime_error(
          "An entry of the system of the blood is not in the pattern of its matrix.");
      }
    }
    else
    {
      const PetscInt* offsets = nullptr;
      const PetscInt* columns = nullptr;
      PetscMemType type;
      checkCall(
        MatSeqAIJGetCSRAndMemType(m_data->matrix, &offsets, &columns, nullptr, &type));
      ::Kokkos::View<PetscScalar*> values;
      checkCall(MatSeqAIJGetKokkosViewWrite(m_data->matrix, &values));
      PetscScalar* rhs = nullptr;
      checkCall(VecGetArrayWriteAndMemType(m_data->vector, &rhs, &type));
      const CSRTarget target{offsets, columns,
        ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(
          values.data(), values.extent(0)),
        ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged>(rhs, size),
        s.missing};
      ::Kokkos::deep_copy(target.values, 0);
      ::Kokkos::deep_copy(target.rhs, 0);
      ::Kokkos::deep_copy(s.missing, 0);
      addBoundary(target);
      int missing = 0;
      ::Kokkos::deep_copy(missing, ::Kokkos::subview(s.missing, 0));
      checkCall(VecRestoreArrayWriteAndMemType(m_data->vector, &rhs));
      checkCall(MatSeqAIJRestoreKokkosViewWrite(m_data->matrix, &values));
      checkCall(MatAssemblyBegin(m_data->matrix, MAT_FINAL_ASSEMBLY));
      checkCall(MatAssemblyEnd(m_data->matrix, MAT_FINAL_ASSEMBLY));
      if (missing != 0)
      {
        throw std::runtime_error(
          "An entry of the boundary of the blood is not in the pattern of its matrix.");
      }
    }
    // The guess: the velocity and the pressure of the last solve.
    PetscScalar* guess = nullptr;
    PetscMemType type;
    checkCall(VecGetArrayWriteAndMemType(m_data->solution, &guess, &type));
    const ::Kokkos::View<PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> g(guess, size);
    const PetscInt N = state.nodes;
    ::Kokkos::deep_copy(
      ::Kokkos::subview(g, std::make_pair(PetscInt(0), 3 * N)), state.next);
    ::Kokkos::deep_copy(
      ::Kokkos::subview(g, std::make_pair(3 * N, 4 * N)), state.pressureNext);
    checkCall(VecRestoreArrayWriteAndMemType(m_data->solution, &guess));
  }

  ::Mat FlowSystem::getOperator() const
  {
    return m_data->matrix;
  }

  ::Vec FlowSystem::getVector() const
  {
    return m_data->vector;
  }

  ::Vec FlowSystem::getSolution() const
  {
    return m_data->solution;
  }

  void FlowSystem::store(const BloodState& state) const
  {
    const PetscScalar* data = nullptr;
    PetscMemType type;
    checkCall(VecGetArrayReadAndMemType(m_data->solution, &data, &type));
    const PetscInt N = state.nodes;
    const ::Kokkos::View<const PetscScalar*, Memory, ::Kokkos::MemoryUnmanaged> x(
      data, 4 * N);
    ::Kokkos::deep_copy(
      state.next, ::Kokkos::subview(x, std::make_pair(PetscInt(0), 3 * N)));
    ::Kokkos::deep_copy(
      state.pressureNext, ::Kokkos::subview(x, std::make_pair(3 * N, 4 * N)));
    checkCall(VecRestoreArrayReadAndMemType(m_data->solution, &data));
  }

  Real FlowSystem::getResidualPower() const
  {
    checkCall(MatMult(m_data->matrix, m_data->solution, m_data->work));
    checkCall(VecAXPY(m_data->work, -1, m_data->vector));
    PetscScalar power = 0;
    checkCall(VecDot(m_data->solution, m_data->work, &power));
    return power;
  }

  Real FlowSystem::getResidualNorm() const
  {
    checkCall(MatMult(m_data->matrix, m_data->solution, m_data->work));
    checkCall(VecAXPY(m_data->work, -1, m_data->vector));
    PetscReal residual = 0, size = 0;
    checkCall(VecNorm(m_data->work, NORM_2, &residual));
    checkCall(VecNorm(m_data->vector, NORM_2, &size));
    return residual / size;
  }
}

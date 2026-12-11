/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ATRIUMSHELL_DRIVER_H
#define RODIN_ATRIUMSHELL_DRIVER_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <Rodin/Alert.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/Scotch/MeshPartitioner.h>

#include "Cavity.h"
#include "Circulation.h"
#include "Newton.h"
#include "Terms.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  /**
   * @brief Electromechanics of the left atrial wall in a stabilized mixed
   * formulation, coupled to the lumped circulation.
   *
   * A run has two phases. The prestress inflates the unloaded wall statically
   * to the initial cavity pressure, with the pulmonary veins and the mitral
   * ring clamped. The dynamics then release the ring onto its viscoelastic
   * support, pretensioned with the reaction of the clamp so that the
   * prestressed state is an equilibrium, and advance the wall with the
   * Newmark scheme while the circulation sets the cavity pressure.
   *
   * @tparam F Formulation: u-p or u-p-S.
   */
  template <Formulation F>
  class Simulation
  {
    public:
      /**
       * @brief Loads the wall and assembles both problems. Collective.
       * @param context MPI context of the run.
       * @param parameters Validated configuration.
       */
      Simulation(const Context::MPI& context, const Parameters& parameters);

      /// @brief Runs the prestress and the time steps, or the Jacobian test.
      void run();

    private:
      using Problem = typename Unknowns<F>::Problem;

      /// @brief Fields ordered as in the problem, for loops over the unknowns.
      static constexpr size_t FieldCount = Unknowns<F>::Active + 3;

      /// @brief Loads the mesh on one rank, partitions it and distributes it.
      static MeshType makeMesh(const Context::MPI& context, const std::string& path);

      /// @brief Copies the unknowns of an iterate into the fields.
      void synchronize(const Problem& problem, ::Vec x);

      /// @brief Copies a field into its block of a vector of unknowns.
      template <class Field>
      void gather(const Field& field, const Problem& problem, size_t position, ::Vec x);

      /// @returns Whether the wall is not inverted and the active fields are admissible.
      bool isAdmissible() const;

      /// @brief Marks the displacement unknowns of the faces of some labels.
      template <class Labels>
      void mark(const Problem& problem, const Labels& labels, ::Vec marker, Real value);

      void prestress();
      void predictActiveState();
      void advance();
      void checkJacobian();

      /**
       * @brief Writes the fields, when due, and the history row of the state.
       * @param newton Solver of the state, for its iteration counts.
       */
      void write(const Newton& newton);
      Real getRingExcursion() const;

      const Parameters m_parameters;
      const bool m_root;
      MeshType m_mesh;
      Atrium::ProblemData m_data;
      Activation m_activation;
      Cavity m_cavity;
      Circulation m_circulation;
      VectorSpace m_vectorSpace;
      ScalarSpace m_scalarSpace;
      CellScalarSpace m_cellSpace;
      VectorField m_displacement, m_velocity, m_acceleration;
      VectorField m_previousDisplacement, m_predictedDisplacement, m_predictedVelocity;
      ScalarField m_pressure;

      /// Mixed stress components; unused in u-p.
      VectorField m_normalStress, m_shearStress;
      CellScalarField m_extension, m_gamma, m_beta;
      CellScalarField m_previousExtension, m_previousGamma, m_previousBeta;
      Wall m_wall;
      Unknowns<F> m_unknowns;

      /// Static problem of the prestress, released when the dynamics start.
      Optional<Problem> m_statics;
      Problem m_dynamics;
      Optional<Newton> m_staticNewton, m_dynamicNewton;

      /// Displacement unknowns free in the dynamics: one, or zero on the veins.
      ::Vec m_free;
      Real m_cavityPressure; ///< kPa, read by the pressure load.
      Real m_volume; ///< Cavity volume of the last accepted state (mm^3).
      Real m_trialVolume; ///< Cavity volume of the current iterate (mm^3).
      Circulation::Balance m_balance;
      Real m_time;
      size_t m_step;
      Optional<IO::XDMF> m_xdmf;
      std::ofstream m_csv;
  };

  template <Formulation F>
  MeshType Simulation<F>::makeMesh(const Context::MPI& context, const std::string& path)
  {
    const auto& comm = context.getCommunicator();
    constexpr int Root = 0;
    Geometry::LocalMesh local;
    std::string failure;
    const auto connect = [](auto& mesh) {
      for (size_t d = 1; d <= 3; ++d)
      {
        mesh.getConnectivity().compute(d, 0);
        mesh.getConnectivity().compute(d, d);
        mesh.getConnectivity().compute(d, d - 1);
        mesh.getConnectivity().compute(d - 1, d);
      }
    };
    if (comm.rank() == Root)
    {
      try
      {
        local.load(path, IO::FileFormat::MEDIT);
        if (local.getDimension() != 3 || local.getCellCount() == 0)
          Alert::Exception() << "Expected a nonempty 3D wedge mesh" << Alert::Raise;
        connect(local);
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
    }
    boost::mpi::broadcast(comm, failure, Root);
    if (!failure.empty())
      Alert::Exception() << failure << Alert::Raise;
    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == Root)
    {
      Scotch::Partitioner partitioner(local);
      partitioner.partition(static_cast<size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(Root);
    }
    auto mesh = sharder.gather(Root);
    connect(mesh);
    mesh.reconcile(2);
    mesh.reconcile(1);
    return mesh;
  }

  template <Formulation F>
  Simulation<F>::Simulation(const Context::MPI& context, const Parameters& parameters)
    : m_parameters(parameters),
      m_root(context.getCommunicator().rank() == 0),
      m_mesh(makeMesh(context, m_parameters.meshPath)),
      m_data(m_mesh, m_parameters.wall),
      m_activation(m_parameters, m_data),
      m_cavity(m_mesh, m_data.baseOrigin),
      m_circulation(m_parameters),
      m_vectorSpace(m_mesh, 3),
      m_scalarSpace(m_mesh),
      m_cellSpace(m_mesh),
      m_displacement(m_vectorSpace),
      m_velocity(m_vectorSpace),
      m_acceleration(m_vectorSpace),
      m_previousDisplacement(m_vectorSpace),
      m_predictedDisplacement(m_vectorSpace),
      m_predictedVelocity(m_vectorSpace),
      m_pressure(m_scalarSpace),
      m_normalStress(m_vectorSpace),
      m_shearStress(m_vectorSpace),
      m_extension(m_cellSpace),
      m_gamma(m_cellSpace),
      m_beta(m_cellSpace),
      m_previousExtension(m_cellSpace),
      m_previousGamma(m_cellSpace),
      m_previousBeta(m_cellSpace),
      m_wall(m_parameters, m_data, m_activation,
        Wall::Fields{m_displacement, m_previousDisplacement, m_predictedDisplacement,
          m_predictedVelocity, m_pressure,
          Unknowns<F>::HasStress ? &m_normalStress : nullptr,
          Unknowns<F>::HasStress ? &m_shearStress : nullptr, m_extension, m_gamma, m_beta,
          m_previousExtension, m_previousGamma, m_previousBeta}),
      m_unknowns(m_vectorSpace, m_scalarSpace, m_cellSpace),
      m_dynamics(std::make_from_tuple<Problem>(m_unknowns.getFunctions())),
      m_free(PETSC_NULLPTR),
      m_cavityPressure(0),
      m_volume(m_cavity.getReferenceVolume()),
      m_trialVolume(m_volume),
      m_balance(),
      m_time(0),
      m_step(0)
  {
    using namespace Rodin::Variational;
    const VectorFunction zero(3, [](const Geometry::Point&) {
      Math::SpatialVector<Real> value(3);
      value.setZero();
      return value;
    });
    for (VectorField* field :
      {&m_displacement, &m_velocity, &m_acceleration, &m_previousDisplacement,
        &m_predictedDisplacement, &m_predictedVelocity, &m_normalStress, &m_shearStress})
      *field = zero;
    m_pressure = Real(0);
    m_extension = Real(0);
    m_beta = Real(0);
    m_gamma = m_wall.getMinimumGamma();
    m_previousExtension = m_extension;
    m_previousGamma = m_gamma;
    m_previousBeta = m_beta;
    m_displacement.setName("Displacement");
    m_velocity.setName("Velocity");
    m_pressure.setName("WallPressure");
    m_normalStress.setName("NormalStress");
    m_shearStress.setName("ShearStress");
    m_extension.setName("ActiveExtension");
    m_gamma.setName("ActiveGamma");
    m_beta.setName("ActiveBeta");

    // Both problems hold the same equations and differ in the clamped faces:
    // the mitral ring is clamped in the statics and supported in the dynamics.
    const Loads loads{m_wall, m_displacement, m_predictedDisplacement,
      m_predictedVelocity, m_cavityPressure, m_parameters.ring,
      m_parameters.stabilization, m_parameters.quadratureOrder};
    std::apply([this](auto&... functions) { m_statics.emplace(functions...); },
      m_unknowns.getFunctions());
    Terms<F>::add(*m_statics, m_unknowns, loads);
    *m_statics += DirichletBC(m_unknowns.displacement, zero)
                    .on(PulmonaryVeins[0], PulmonaryVeins[1], PulmonaryVeins[2],
                      PulmonaryVeins[3], MitralRing);
    Terms<F>::add(m_dynamics, m_unknowns, loads);
    m_dynamics +=
      DirichletBC(m_unknowns.displacement, zero)
        .on(PulmonaryVeins[0], PulmonaryVeins[1], PulmonaryVeins[2], PulmonaryVeins[3]);

    // The first assembly of a problem sets its layout and takes the unknowns
    // from the trial functions; afterwards its solution vector holds them.
    m_unknowns.displacement.getSolution() = m_displacement;
    m_unknowns.pressure.getSolution() = m_pressure;
    m_unknowns.extension.getSolution() = m_extension;
    m_unknowns.gamma.getSolution() = m_gamma;
    m_unknowns.beta.getSolution() = m_beta;
    if constexpr (Unknowns<F>::HasStress)
    {
      m_unknowns.normalStress.getSolution() = m_normalStress;
      m_unknowns.shearStress.getSolution() = m_shearStress;
    }
    // The nodal fields are factorized together; the active fields, whose
    // equations are local to a cell, are eliminated.
    std::vector<size_t> primary(Unknowns<F>::Active);
    std::iota(primary.begin(), primary.end(), size_t(0));
    m_wall.setStatic();
    m_statics->assemble();
    m_statics->setFieldSplits();
    Parameters::Newton incremental = m_parameters.newton;
    incremental.maximumIterations = m_parameters.prestress.newtonIterations;
    incremental.jacobianLag = 1;
    m_staticNewton.emplace(*m_statics, "shell_prestress_", primary, incremental);
    m_staticNewton
      ->setStateUpdate(
        [this](const PETSc::Math::Vector& x) { synchronize(*m_statics, x); })
      .setStateValidation([this] { return isAdmissible(); });

    m_wall.setDynamic(0);
    m_dynamics.assemble();
    m_dynamics.setFieldSplits();
    m_dynamicNewton.emplace(m_dynamics, "shell_", primary, m_parameters.newton);
    m_free = m_dynamicNewton->createVector();
    PetscErrorCode ierr = VecSet(m_free, 1);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
    mark(m_dynamics, PulmonaryVeins, m_free, 0);
    m_dynamicNewton
      ->setStateUpdate([this](const PETSc::Math::Vector& x) {
        // Cavity pressure of the iterate from the balance of the circulation.
        synchronize(m_dynamics, x);
        m_trialVolume = m_cavity.getVolume(m_displacement);
        m_balance =
          m_circulation.getBalance((m_trialVolume - m_volume) / m_parameters.timeStep);
        m_cavityPressure = m_balance.pressure;
      })
      .setStateValidation([this] { return isAdmissible(); })
      .setCoupling([this](::Vec column, ::Vec row) -> Optional<Real> {
        // dR/dP = -g and dP/dx = (dP/dV') c / dt: J = A - (dP/dV')/dt g c^T.
        m_cavity.linearize(m_displacement,
          static_cast<PetscInt>(m_dynamics.getTrialOffsets()[DisplacementField]), row,
          column);
        PetscErrorCode error = VecPointwiseMult(column, column, m_free);
        assert(error == PETSC_SUCCESS);
        error = VecPointwiseMult(row, row, m_free);
        assert(error == PETSC_SUCCESS);
        (void)error;
        return -m_balance.slope / m_parameters.timeStep;
      });
    m_wall.setStatic();

    const size_t cells = m_mesh.getCellCount();
    const auto ranges = m_wall.getStabilizationRanges();
    if (m_root)
    {
      Alert::Info() << "AtriumShell " << Unknowns<F>::Name << ": " << cells
                    << " wedges, reference cavity "
                    << m_cavity.getReferenceVolume() / Milliliter << " mL, tau_1 in ["
                    << ranges[0].first << ", " << ranges[0].second << "], tau_2 in ["
                    << ranges[1].first << ", " << ranges[1].second
                    << "], tau_3/(2 mu) in [" << ranges[2].first << ", "
                    << ranges[2].second << "]" << Alert::Raise;
      Alert::Info() << "Activation: "
                    << (m_parameters.conduction.model == Parameters::ActivationModel::Eikonal
                           ? "eikonal from Bachmann's bundle and the septum"
                           : "plane wave from the base")
                    << ", total activation time " << 1e3 * m_activation.getTotalTime()
                    << " ms" << Alert::Raise;
    }
  }

  template <Formulation F>
  void Simulation<F>::synchronize(const Problem& problem, ::Vec x)
  {
    const auto& offsets = problem.getTrialOffsets();
    m_displacement.setData(x, offsets[DisplacementField]);
    m_pressure.setData(x, offsets[PressureField]);
    if constexpr (Unknowns<F>::HasStress)
    {
      m_normalStress.setData(x, offsets[StressField]);
      m_shearStress.setData(x, offsets[StressField + 1]);
    }
    m_extension.setData(x, offsets[Unknowns<F>::Active]);
    m_gamma.setData(x, offsets[Unknowns<F>::Active + 1]);
    m_beta.setData(x, offsets[Unknowns<F>::Active + 2]);
    m_wall.invalidate();
  }

  template <Formulation F>
  template <class Field>
  void Simulation<F>::gather(
    const Field& field, const Problem& problem, size_t position, ::Vec x)
  {
    // Block of the field: its owned range shifted by the offset of the field.
    PetscInt begin, end;
    PetscErrorCode ierr = VecGetOwnershipRange(field.getData(), &begin, &end);
    assert(ierr == PETSC_SUCCESS);
    ::IS block;
    ierr = ISCreateStride(m_mesh.getContext().getCommunicator(), end - begin,
      static_cast<PetscInt>(problem.getTrialOffsets()[position]) + begin, 1, &block);
    assert(ierr == PETSC_SUCCESS);
    ::Vec values;
    ierr = VecGetSubVector(x, block, &values);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecCopy(field.getData(), values);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecRestoreSubVector(x, block, &values);
    assert(ierr == PETSC_SUCCESS);
    ierr = ISDestroy(&block);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  template <Formulation F>
  bool Simulation<F>::isAdmissible() const
  {
    Index index;
    const Real minimumGamma = m_gamma.min(index);
    const Real minimumExtension = m_extension.min(index);
    const bool finite = std::isfinite(m_displacement.norm(NORM_INFINITY)) &&
      std::isfinite(m_pressure.norm(NORM_INFINITY)) &&
      std::isfinite(m_extension.norm(NORM_INFINITY)) &&
      std::isfinite(m_gamma.norm(NORM_INFINITY)) &&
      std::isfinite(m_beta.norm(NORM_INFINITY));
    // The active law needs gamma > 0 and 1 + 2 e_c > 0.
    if (!finite || !(minimumGamma > 0) || !(minimumExtension > -Real(0.5)))
      return false;
    const auto minimum = m_data.minimumDeformedJacobian(m_displacement);
    return minimum && *minimum > 0;
  }

  template <Formulation F>
  template <class Labels>
  void Simulation<F>::mark(
    const Problem& problem, const Labels& labels, ::Vec marker, Real value)
  {
    const PetscInt offset =
      static_cast<PetscInt>(problem.getTrialOffsets()[DisplacementField]);
    PetscErrorCode ierr;
    for (auto face = m_mesh.getFace(); face; ++face)
    {
      const auto label = face->getAttribute();
      if (!m_mesh.getShard().isBoundary(face->getIndex()) || !label ||
        std::find(labels.begin(), labels.end(), *label) == labels.end())
        continue;
      for (const Index vertex : face->getVertices())
      {
        const auto& dofs = m_vectorSpace.getDOFs(0, vertex);
        for (size_t component = 0; component < 3; ++component)
        {
          ierr = VecSetValue(marker, offset + static_cast<PetscInt>(dofs(component)),
            value, INSERT_VALUES);
          assert(ierr == PETSC_SUCCESS);
        }
      }
    }
    ierr = VecAssemblyBegin(marker);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecAssemblyEnd(marker);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  template <Formulation F>
  void Simulation<F>::prestress()
  {
    const Real target = m_parameters.initialPressure
      ? MmHg * *m_parameters.initialPressure
      : m_circulation.getRestPressure();
    m_circulation.initialize(target);
    ::Vec x = m_statics->getLinearSystem().getSolution();
    if (m_parameters.prestress.enabled)
    {
      // Load continuation on the cavity pressure. The wall is softest near the
      // unloaded state, so the increments start at a fraction of the largest
      // one and double after every converged one; a failed increment is halved.
      static constexpr Real InitialFraction = 0.25;
      const Real largest = Real(1) / m_parameters.prestress.steps;
      Real level = 0, increment = InitialFraction * largest;
      m_wall.setStatic();
      while (level < 1)
      {
        const Real trial = std::min(Real(1), level + increment);
        m_cavityPressure = trial * target;
        if (m_staticNewton->solve())
        {
          level = trial;
          increment = std::min(largest, 2 * increment);
          if (m_root)
          {
            Alert::Info() << "prestress " << std::setprecision(4) << 100 * level
                          << " %  p=" << m_cavityPressure / MmHg
                          << " mmHg  Newton=" << m_staticNewton->getIterations()
                          << "  Krylov=" << m_staticNewton->getLinearIterations()
                          << "  |R|=" << m_staticNewton->getResidualNorm()
                          << Alert::Raise;
          }
        }
        else
        {
          increment /= 2;
          if (increment < m_parameters.prestress.minimumIncrement)
          {
            Alert::Exception() << "The prestress failed at load level " << level << " ("
                               << SNESConvergedReasons[m_staticNewton->getReason()] << ")"
                               << Alert::Raise;
          }
        }
      }
    }

    // Dynamics start from the prestressed state. The reaction of the clamped
    // ring becomes the pretension of its support: the residual of the dynamic
    // problem at rest, which is not clamped there, on the ring unknowns.
    ::Vec y = m_dynamics.getLinearSystem().getSolution();
    PetscErrorCode ierr = VecCopy(x, y);
    assert(ierr == PETSC_SUCCESS);
    synchronize(m_dynamics, y);
    m_wall.setStatic();
    m_dynamics.assemble(Variational::AssemblyTarget::RHS);
    ::Vec pretension = m_dynamicNewton->createVector();
    mark(m_dynamics, std::array{MitralRing}, pretension, 1);
    ierr =
      VecPointwiseMult(pretension, pretension, m_dynamics.getLinearSystem().getVector());
    assert(ierr == PETSC_SUCCESS);
    ierr = VecScale(pretension, -1);
    assert(ierr == PETSC_SUCCESS);
    m_dynamicNewton->setLoad(pretension);
    ierr = VecDestroy(&pretension);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    m_previousDisplacement = m_displacement;
    m_predictedDisplacement = m_displacement;
    m_previousExtension = m_extension;
    m_previousGamma = m_gamma;
    m_previousBeta = m_beta;
    m_volume = m_trialVolume = m_cavity.getVolume(m_displacement);
    m_balance = m_circulation.getFlows(target);
  }

  template <Formulation F>
  void Simulation<F>::predictActiveState()
  {
    // Cell means of the explicit cross-bridge update with the quadrature of the
    // residual: the stiffness gamma^2 and the transformed stress beta.
    const auto predict = [this](const Geometry::Point& point, bool stiffness) {
      const auto& cell = point.getPolytope();
      const auto& formula =
        QF::QuadratureFormula::get(m_parameters.quadratureOrder, cell.getGeometry());
      const auto& quadrature = cell.getQuadrature(formula);
      Real sum = 0, measure = 0;
      for (size_t q = 0; q < quadrature.getSize(); ++q)
      {
        const auto& sample = quadrature.getPoint(q);
        const Real weight = formula.getWeight(q) * sample.getDistortion();
        const auto state = m_wall.predictActive(sample);
        sum += weight * (stiffness ? state.gamma * state.gamma : state.beta);
        measure += weight;
      }
      return stiffness ? std::sqrt(sum / measure) : sum / measure;
    };
    m_gamma = [&predict](const Geometry::Point& point) { return predict(point, true); };
    m_beta = [&predict](const Geometry::Point& point) { return predict(point, false); };
    ::Vec x = m_dynamics.getLinearSystem().getSolution();
    gather(m_gamma, m_dynamics, Unknowns<F>::Active + 1, x);
    gather(m_beta, m_dynamics, Unknowns<F>::Active + 2, x);
  }

  template <Formulation F>
  void Simulation<F>::advance()
  {
    const Real dt = m_parameters.timeStep;
    m_time = static_cast<Real>(m_step + 1) * dt;
    m_previousDisplacement = m_displacement;
    m_previousExtension = m_extension;
    m_previousGamma = m_gamma;
    m_previousBeta = m_beta;
    m_predictedDisplacement = m_displacement + dt * m_velocity +
      (dt * dt * (Real(0.5) - Wall::NewmarkBeta)) * m_acceleration;
    m_predictedVelocity = m_velocity + (dt * (1 - Wall::NewmarkGamma)) * m_acceleration;
    // The ventricle reads the cavity pressure of the last accepted step.
    m_circulation.advance(dt);
    m_wall.setDynamic(m_time);
    predictActiveState();
    if (!m_dynamicNewton->solve())
    {
      Alert::Exception() << "Newton failed at t=" << m_time << " s ("
                         << SNESConvergedReasons[m_dynamicNewton->getReason()] << ")"
                         << Alert::Raise;
    }
    m_acceleration =
      (1 / (Wall::NewmarkBeta * dt * dt)) * (m_displacement - m_predictedDisplacement);
    m_velocity = m_predictedVelocity + (Wall::NewmarkGamma * dt) * m_acceleration;
    m_volume = m_trialVolume;
    m_circulation.accept(m_cavityPressure);
    ++m_step;
  }

  template <Formulation F>
  Real Simulation<F>::getRingExcursion() const
  {
    // Mean displacement of the ring faces along the normal of the basal plane.
    const auto& shard = m_mesh.getShard();
    Real sum = 0, count = 0;
    for (auto face = m_mesh.getFace(); face; ++face)
    {
      if (!shard.isBoundary(face->getIndex()) || !shard.isOwned(2, face->getIndex()) ||
        face->getAttribute() != MitralRing)
        continue;
      for (const Index vertex : face->getVertices())
      {
        const auto& dofs = m_vectorSpace.getDOFs(0, vertex);
        for (size_t component = 0; component < 3; ++component)
          sum += m_data.waveDirection(component) * m_displacement[dofs(component)];
        count += 1;
      }
    }
    const auto& comm = m_mesh.getContext().getCommunicator();
    sum = boost::mpi::all_reduce(comm, sum, std::plus<Real>());
    count = boost::mpi::all_reduce(comm, count, std::plus<Real>());
    return count > 0 ? sum / count : Real(0);
  }

  template <Formulation F>
  void Simulation<F>::write(const Newton& newton)
  {
    const Real excursion = getRingExcursion();
    const Real maximum = m_displacement.norm(NORM_INFINITY);
    const auto jacobian = m_data.minimumDeformedJacobian(m_displacement);
    const size_t interval = m_parameters.outputEvery;
    if (m_step == 0 || m_step == m_parameters.getStepCount() ||
      (interval > 0 && m_step % interval == 0))
      m_xdmf->write(m_time).flush();
    if (!m_root)
      return;
    m_csv << m_step << ',' << m_time << ',' << m_cavityPressure / MmHg << ','
          << m_volume / Milliliter << ',' << m_circulation.getVenousPressure() / MmHg
          << ',' << m_circulation.getVentricularPressure() / MmHg << ','
          << m_circulation.getAorticPressure() / MmHg << ','
          << m_balance.venousFlow / Milliliter << ',' << m_balance.mitralFlow / Milliliter
          << ',' << m_balance.mitralOpen << ',' << maximum << ',' << excursion << ','
          << (jacobian ? *jacobian : std::nan("")) << ',' << newton.getIterations() << ','
          << newton.getResidualNorm() << ',' << newton.getLinearIterations() << ','
          << newton.getFactorizations() << '\n';
    m_csv.flush();
    Alert::Info() << std::setprecision(5) << "t=" << m_time
                  << " s  P=" << m_cavityPressure / MmHg
                  << " mmHg  V=" << m_volume / Milliliter
                  << " mL  p_lv=" << m_circulation.getVentricularPressure() / MmHg
                  << " mmHg  mitral " << (m_balance.mitralOpen ? "open" : "closed")
                  << "  |u|max=" << maximum << " mm  Newton=" << newton.getIterations()
                  << "  Krylov=" << newton.getLinearIterations() << Alert::Raise;
  }

  template <Formulation F>
  void Simulation<F>::checkJacobian()
  {
    // Sizes of the random perturbations of each field: displacement (mm),
    // pressure and stress (kPa), extension, gamma and beta (kPa^1/2).
    static constexpr Real DisplacementScale = 1e-2, StressScale = 1e-2,
                          ExtensionScale = 1e-3, CrossBridgeScale = 1e-2;
    // Cross-bridge state of the test, away from the floor of gamma, and
    // extension increment, away from the change of sign of its rate.
    static constexpr Real Gamma = 3, Beta = 1, ExtensionIncrement = 2e-3;
    static constexpr size_t Halvings = 10;
    std::array<Real, FieldCount> scales;
    scales.fill(StressScale);
    scales[DisplacementField] = DisplacementScale;
    scales[Unknowns<F>::Active] = ExtensionScale;
    scales[Unknowns<F>::Active + 1] = scales[Unknowns<F>::Active + 2] = CrossBridgeScale;
    std::vector<Real> sizes;
    for (size_t k = 1; k <= Halvings; ++k)
      sizes.push_back(std::ldexp(Real(1), -static_cast<int>(k)));

    PetscRandom random;
    PetscErrorCode ierr =
      PetscRandomCreate(m_mesh.getContext().getCommunicator(), &random);
    assert(ierr == PETSC_SUCCESS);
    ierr = PetscRandomSetInterval(random, -1, 1);
    assert(ierr == PETSC_SUCCESS);

    const auto test = [&](const char* name, Problem& problem, Newton& newton,
                        const auto& clamped) {
      // The state of the test is the current one displaced by a random vector,
      // with the cross-bridges formed and the active extension increasing; the
      // direction is another random vector. Both are scaled field by field
      // and vanish on the clamped unknowns.
      const auto& splits = problem.getLinearSystem().getFieldSplits().getSplits();
      const auto randomize = [&](::Vec vector) {
        ierr = VecSetRandom(vector, random);
        assert(ierr == PETSC_SUCCESS);
        for (size_t k = 0; k < FieldCount; ++k)
        {
          ::Vec block;
          ierr = VecGetSubVector(vector, splits[k].is, &block);
          assert(ierr == PETSC_SUCCESS);
          ierr = VecScale(block, scales[k]);
          assert(ierr == PETSC_SUCCESS);
          ierr = VecRestoreSubVector(vector, splits[k].is, &block);
          assert(ierr == PETSC_SUCCESS);
        }
        ::Vec free = newton.createVector();
        ierr = VecSet(free, 1);
        assert(ierr == PETSC_SUCCESS);
        mark(problem, clamped, free, 0);
        ierr = VecPointwiseMult(vector, vector, free);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecDestroy(&free);
        assert(ierr == PETSC_SUCCESS);
      };
      ::Vec x = problem.getLinearSystem().getSolution();
      ::Vec saved = newton.createVector(), direction = newton.createVector();
      ierr = VecCopy(x, saved);
      assert(ierr == PETSC_SUCCESS);
      randomize(direction);
      ierr = VecAXPY(x, 1, direction);
      assert(ierr == PETSC_SUCCESS);
      {
        const size_t active = Unknowns<F>::Active;
        ::Vec shift = newton.createVector();
        ierr = VecISSet(shift, splits[active].is, ExtensionIncrement);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecISSet(shift, splits[active + 1].is, Gamma - m_wall.getMinimumGamma());
        assert(ierr == PETSC_SUCCESS);
        ierr = VecISSet(shift, splits[active + 2].is, Beta);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecAXPY(x, 1, shift);
        assert(ierr == PETSC_SUCCESS);
        ierr = VecDestroy(&shift);
        assert(ierr == PETSC_SUCCESS);
      }
      randomize(direction);
      const auto rows = newton.testTaylor(direction, sizes);
      ierr = VecCopy(saved, x);
      assert(ierr == PETSC_SUCCESS);
      for (::Vec* vector : {&saved, &direction})
      {
        ierr = VecDestroy(vector);
        assert(ierr == PETSC_SUCCESS);
      }
      if (!m_root)
        return;
      // Observed order of a remainder between consecutive sizes.
      const auto order = [](Real coarse, Real fine) {
        return coarse > 0 && fine > 0 ? std::log2(coarse / fine) : std::nan("");
      };
      std::cout << "\nTaylor test of the Newton matrix, " << Unknowns<F>::Name << ", "
                << name
                << "\n  R0 = |F(x + e d) - F(x)|,  R1 = |F(x + e d) - F(x) - e J d|,"
                << " with the observed order of R1 in parentheses,\n  for all the"
                << " equations and for those of each field: u p"
                << (Unknowns<F>::HasStress ? " Sd So" : "") << " e_c gamma beta\n";
      const auto print = [&](Real coarse, Real fine, bool first) {
        std::cout << std::scientific << std::setprecision(2) << std::setw(10) << fine;
        if (first)
          std::cout << "(  - )";
        else
          std::cout << '(' << std::fixed << std::setw(4) << order(coarse, fine) << ')';
      };
      for (size_t i = 0; i < rows.size(); ++i)
      {
        const auto& coarse = rows[i > 0 ? i - 1 : 0];
        std::cout << "  e=" << std::scientific << std::setprecision(2) << rows[i].size
                  << "  R0=" << rows[i].zeroth << "  R1=";
        print(coarse.first, rows[i].first, i == 0);
        std::cout << " |";
        for (size_t k = 0; k < rows[i].fields.size(); ++k)
          print(coarse.fields[k], rows[i].fields[k], i == 0);
        std::cout << '\n';
      }
      std::cout << std::flush;
    };

    m_wall.setStatic();
    test("static equations (prestress)", *m_statics, *m_staticNewton,
      std::array{PulmonaryVeins[0], PulmonaryVeins[1], PulmonaryVeins[2],
        PulmonaryVeins[3], MitralRing});

    // Dynamic equations in mid-contraction: one time step from the prestressed
    // state, at the passage of the activation crest through the base.
    m_previousGamma = Gamma;
    m_previousBeta = Beta;
    m_time = m_parameters.activationOnset;
    m_wall.setDynamic(m_time);
    test("dynamic equations with the circulation", m_dynamics, *m_dynamicNewton,
      PulmonaryVeins);
    ierr = PetscRandomDestroy(&random);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  template <Formulation F>
  void Simulation<F>::run()
  {
    const auto& comm = m_mesh.getContext().getCommunicator();
    if (m_root)
      std::filesystem::create_directories(m_parameters.outputDirectory);
    comm.barrier();
    prestress();
    if (m_parameters.checkJacobian)
    {
      checkJacobian();
      return;
    }

    m_xdmf.emplace(comm, m_parameters.outputDirectory + "/AtriumShell", 0);
    auto grid = m_xdmf->grid();
    grid.setMesh(m_mesh);
    grid.add(m_displacement);
    grid.add(m_velocity);
    grid.add(m_pressure);
    if constexpr (Unknowns<F>::HasStress)
    {
      grid.add(m_normalStress);
      grid.add(m_shearStress);
    }
    grid.add(m_extension, IO::XDMF::Center::Cell);
    grid.add(m_gamma, IO::XDMF::Center::Cell);
    grid.add(m_beta, IO::XDMF::Center::Cell);
    grid.add(
      m_data.fiberField, IO::XDMF::Center::Cell, IO::XDMF::AttributePolicy::Static);
    grid.add(m_activation.getArrivalTime(), IO::XDMF::Center::Node,
      IO::XDMF::AttributePolicy::Static);
    if (m_root)
    {
      m_csv.open(m_parameters.outputDirectory + "/AtriumShell.csv");
      m_csv << "step,time_s,cavity_pressure_mmHg,cavity_volume_mL,venous_pressure_mmHg,"
               "ventricular_pressure_mmHg,aortic_pressure_mmHg,venous_flow_mL_s,"
               "mitral_flow_mL_s,mitral_open,max_displacement_mm,ring_excursion_mm,"
               "min_jacobian_mm,newton_iterations,residual,krylov_iterations,"
               "factorizations\n"
            << std::setprecision(10);
    }
    write(*m_staticNewton);
    // The static problem, its matrix and its factorization are no longer needed.
    m_staticNewton.reset();
    m_statics.reset();
    const size_t steps = m_parameters.getStepCount();
    while (m_step < steps)
    {
      advance();
      write(*m_dynamicNewton);
    }
    m_xdmf->close();
  }

  /**
   * @brief Entry point of the driver of a formulation.
   * @tparam F Formulation.
   * @param argc Number of command-line arguments.
   * @param argv Command-line arguments, read by PETSc.
   * @returns Zero on success.
   */
  template <Formulation F>
  int run(int argc, char** argv)
  {
    PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
    int status = 0;
    {
      boost::mpi::environment environment(argc, argv);
      boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
      Context::MPI context(environment, world);
      try
      {
        Simulation<F>(context, Parameters::fromOptions()).run();
      }
      catch (const std::exception& error)
      {
        std::cerr << "AtriumShell failed on rank " << world.rank() << ": " << error.what()
                  << '\n';
        status = 1;
      }
    }
    PetscFinalize();
    return status;
  }
}

#endif

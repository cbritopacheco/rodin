/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PlaneAtrium.h
 * @brief A plane section of the left atrium with its appendage: everything that
 *        does not depend on the fluid.
 *
 * Two measured pressures move the blood, and the flow carries the thrombin, the
 * fibrinogen and the fibrin:
 *
 *   veins          : sigma n = -p_pv(t) n
 *   mitral orifice : sigma n = -p_mv(t) n
 *   wall           : no slip, and a flux of thrombin weighted by the shear indices
 *                    of the last cycle.
 *
 * There is no 0D ventricle as in Atrium. The two measured pressures are equal while
 * the valve is closed, so the pair already carries the valve. A diode or a mitral
 * resistance would close it twice.
 *
 * The mesh is plane. RectLAA.mesh is written in three dimensions with z = 0;
 * LeftAtrium2D/make_la2d_mesh.py flattens it once. Its coordinates are in metres.
 *
 * In the plane a flow rate is per unit depth, in m^2/s. The normal points outwards,
 * so the flow rate of the veins is negative while they fill the atrium.
 *
 * Options, all with the prefix -la2d_:
 *
 *   mesh, mesh_scale, pv, mv     mesh, its scale, and the files of the pressures
 *   dt                           time step (s)
 *   flow_cycles, species_cycles  cycles without and with the species
 *   output_every                 steps between two outputs of the fields
 *   inlet_impedance              normal impedance of the veins (Pa s/m)
 *   backflow_scale               damping of the fluid that enters; 0 removes it
 *   vms                          subscales of the convection and of the divergence
 *   vms_scale, graddiv_scale     factor of each of them
 *   kinetics                     whether the species are solved
 *   th_in                        thrombin of the blood of the veins (mol/m^3)
 */
#ifndef COPOS_ATRIUM_PLANEATRIUM_H
#define COPOS_ATRIUM_PLANEATRIUM_H

#include <array>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <petscksp.h>

#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/PlanarWallShear.h"
#include "Copos/Run/CoronaryArteryTiming.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "Copos/Run/TimeSeries.h"
#include "Copos/Species/ThrombosisModel.h"

namespace Rodin::Examples::Heart
{
  /**
   * @brief Flow and coagulation in a plane section of the left atrium.
   *
   * A solver derives from this class and gives the equations of its fluid.
   */
  class PlaneAtrium
  {
    public:
      using Real = Rodin::Real;
      using Attribute = Rodin::Geometry::Attribute;
      using MeshType = Rodin::Geometry::Mesh<Rodin::Context::MPI>;
      using AttributeSet = Rodin::FlatSet<Attribute>;

      using VectorFESType =
        Rodin::Variational::H1<1, Rodin::Math::SpatialVector<Real>, MeshType>;
      using ScalarFESType = Rodin::Variational::H1<1, Real, MeshType>;
      using VectorGridFunctionType =
        Rodin::PETSc::Variational::GridFunction<VectorFESType>;
      using ScalarGridFunctionType =
        Rodin::PETSc::Variational::GridFunction<ScalarFESType>;
      using VectorTrialFunctionType =
        Rodin::PETSc::Variational::TrialFunction<VectorGridFunctionType, VectorFESType>;
      using ScalarTrialFunctionType =
        Rodin::PETSc::Variational::TrialFunction<ScalarGridFunctionType, ScalarFESType>;
      using VectorTestFunctionType =
        Rodin::PETSc::Variational::TestFunction<VectorFESType>;
      using ScalarTestFunctionType =
        Rodin::PETSc::Variational::TestFunction<ScalarFESType>;
      using LinearSystemType = Rodin::PETSc::Math::LinearSystem;

      virtual ~PlaneAtrium() = default;

      PlaneAtrium(const PlaneAtrium&) = delete;
      PlaneAtrium& operator=(const PlaneAtrium&) = delete;

      /// @brief Solves all the cycles. It throws if the flow diverges.
      void run();

    protected:
      /**
       * @brief Labels of the boundary of RectLAA.mesh.
       *
       * The boundary is a closed line of fourteen pieces. Clockwise from the
       * mitral orifice:
       *
       *    14          segment x = +23.5 mm, 25.0 mm long: the mitral orifice
       *     1          arc from the orifice to the base of the appendage
       *     2,3,4      the three straight sides of the appendage
       *     5          arc between the appendage and the first vein
       *     6,8,10,12  arcs of 10.3, 9.0, 9.0 and 10.3 mm: the four veins
       *     7,9,11     wall between the veins
       *    13          the lower arc back to the orifice
       *
       * 6 and 12, and 8 and 10, are mirror images about y = 0, with 7, 9 and 11
       * between them. This tells the veins from the wall.
       */
      struct Labels
      {
        std::array<Attribute, 4> inlets{{6, 8, 10, 12}}; ///< Pulmonary veins.
        Attribute outlet = 14;                           ///< Mitral orifice.

        /// @brief Wall: the body of the atrium, and the appendage (2, 3 and 4).
        std::array<Attribute, 9> wall{{1, 5, 7, 9, 11, 13, 2, 3, 4}};
      };

      struct Config
      {
        std::string meshPath =
          "../resources/examples/Heart/LeftAtrium2D/RectLAA2D.mesh";

        /// @brief Pressure of the pulmonary veins (Pa).
        std::string inletPressurePath =
          "../resources/examples/Heart/LeftAtrium2D/PulmonaryVeinPressureSR.dat";

        /// @brief Pressure of the ventricle (Pa), at the mitral orifice.
        std::string outletPressurePath =
          "../resources/examples/Heart/LeftAtrium2D/MitralValvePressureSR.dat";

        Labels labels;
        Real meshScale = 1.0; ///< From the units of the mesh to metres.
        Real rho = 1060.0; ///< Density (kg/m^3).

        /// @brief Weight of (p, q) in the continuity equation.
        Real pressurePenalty = 1.0e-12;

        /// @brief Normal impedance of the veins (Pa s/m).
        /// @details It stands for the viscous resistance of the veins. The two
        ///          pressures differ by 30 Pa at most and the blood enters at
        ///          about 0.24 m/s, so near 30/0.24 = 125 Pa s/m the impedance
        ///          would fix the flow rate. 20 takes a sixth of the pressure.
        Real inletImpedance = 20.0;

        /// @brief Tangential damping of the veins (Pa s/m).
        /// @details At 0.1 m/s it costs 5 Pa. It keeps the fluid from sliding
        ///          along the section of a vein.
        Real inletTangentialDamping = 50.0;

        /// @brief Weight of the damping of the kinetic energy that enters.
        /// @details With 1 the energy of the flow is bounded, see Backflow.h, and
        ///          the prescribed pressure is a total one, p + rho |u_n|^2/2. The
        ///          second part reaches 30 Pa here, as much as the data, so this
        ///          is a choice of the model. With 0 the energy has no bound.
        Real backflowScale = 1.0;

        Real dt = 1.0e-3; ///< Time step (s).
        int flowCycles = 2; ///< Cycles without the species.
        int speciesCycles = 10; ///< Cycles with them.

        /// @brief Steps between two outputs. The end of each cycle is always
        ///        written, and with 0 nothing else.
        int outputEvery = 20;

        bool useVMS = true; ///< Subscales of convection and divergence.
        Real vmsScale = 1.0; ///< Factor of the subscale of the convection.
        Real gradDivScale = 1.0; ///< Factor of the subscale of the divergence.
        Real pressureScale = 1.0; ///< Factor of the subscale of grad p.

        ThrombosisParameters thrombosis;

        /// @brief Codina crosswind constant. 0 disables it.
        Real crosswindC = 0.7;
        bool solveKinetics = true;

        /// @brief Thrombin of the blood of the veins (mol/m^3).
        /// @details A circulating level of 1 nmol/m^3: it consumes fibrinogen
        ///          everywhere at a slow rate, and the appendage is compared
        ///          with this background and not with zero.
        Real inletThrombin = 1.0e-6;

        /// @brief Fibrin of the blood of the veins (mol/m^3).
        Real inletFibrin = 0.0;

        /// @brief The run stops above this velocity (m/s).
        /// @details The measured pressures give sqrt(2 max|dp|/rho) = 0.24 m/s at
        ///          most. The run prints its own ratio when it starts.
        Real maxVelocity = 1.0;
      };

      /// @brief Seconds that each phase of a step takes.
      struct Timing
      {
        Real vms = 0.0;
        Real assembly = 0.0;
        Real solve = 0.0;
        Real shear = 0.0;
        Real fluxes = 0.0;
        Real species = 0.0;
        Real output = 0.0;
        Real total = 0.0;
      };

      /// @brief A number that a solver adds to the table and to the messages.
      struct Diagnostic
      {
        std::string name;
        Real value;
      };

      /**
       * @brief Reads the options, the mesh and the pressures.
       * @param[in] context Processes of the run.
       * @param[in] name Name of the solver and of its output files.
       */
      PlaneAtrium(const Rodin::Context::MPI& context, const std::string& name);

      /// @brief Defines the flow problem, the stress of the wall and the fields
      ///        of the solver.
      virtual void setupFlow() = 0;

      /// @brief Solves the flow of a step and moves m_uOld to its velocity.
      /// @return Whether the linear solver converged.
      virtual bool solveFlow() = 0;

      /// @brief Numbers of the last step that only this solver has.
      /// @return Their names and values, always in the same order.
      virtual std::vector<Diagnostic> getDiagnostics() const
      {
        return {};
      }

      /// @return Whether this is the process that writes the messages.
      bool isRoot() const;

      /**
       * @brief Adds the conditions of the boundary to the flow problem.
       *
       * The pressures of the veins and of the orifice, the impedance and the
       * tangential damping of the veins, the damping of the fluid that enters, and
       * no slip on the wall. The damping has the same sign on both openings,
       * because it depends on the sign of u.n alone.
       *
       * @tparam Problem Type of the problem.
       * @param[in,out] flow Problem of the unknowns m_u and m_p, among others.
       */
      template <class Problem>
      void addBoundaryConditions(Problem& flow)
      {
        using namespace Rodin::Variational;
        using Rodin::Geometry::Point;
        const auto normal = BoundaryNormal(m_mesh);
        const auto uNormal = Dot(m_u, normal) * normal;
        const auto uTangential = m_u - uNormal;
        const auto damping =
          0.5 * m_cfg.rho * m_cfg.backflowScale * Copos::Flow::entering(m_uOld, normal);
        // The forms read these pressures each time they are assembled.
        const RealFunction pIn([this](const Point&) { return m_pIn; });
        const RealFunction pOut([this](const Point&) { return m_pOut; });
        const auto outlet = m_cfg.labels.outlet;

        flow += BoundaryIntegral(pIn * Dot(m_v, normal)).over(m_inletSet);
        flow += BoundaryIntegral(pOut * Dot(m_v, normal)).over(outlet);
        flow +=
          m_cfg.inletImpedance * BoundaryIntegral(Dot(uNormal, m_v)).over(m_inletSet);
        flow += m_cfg.inletTangentialDamping *
          BoundaryIntegral(Dot(uTangential, m_v)).over(m_inletSet);
        flow += BoundaryIntegral(damping * Dot(m_u, m_v)).over(m_inletSet);
        flow += BoundaryIntegral(damping * Dot(m_u, m_v)).over(outlet);
        flow += DirichletBC(m_u, Zero(m_mesh.getSpaceDimension())).on(m_wallSet);
      }

      /**
       * @brief Assembles a flow problem and solves it once.
       * @tparam Problem Type of the problem.
       * @param[in,out] flow Problem.
       * @param[in,out] solver Its linear solver.
       * @return Whether the solver converged.
       */
      template <class Problem>
      bool solveOnce(Problem& flow, Rodin::Solver::KSP& solver)
      {
        const auto assemblyStart = CoronaryClock::now();
        flow.assemble();
        m_timing.assembly += secondsSince(assemblyStart);
        if (!m_hasFieldSplits)
          flow.setFieldSplits();
        m_hasFieldSplits = true;

        const auto solveStart = CoronaryClock::now();
        flow.solve(solver);
        m_timing.solve += secondsSince(solveStart);
        ::KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
        const PetscErrorCode ierr = KSPGetConvergedReason(solver.getHandle(), &reason);
        assert(ierr == PETSC_SUCCESS);
        (void)ierr;
        return reason > 0;
      }

      Config m_cfg;
      Copos::Run::TimeSeries m_inletWave;
      Copos::Run::TimeSeries m_outletWave;

      MeshType m_mesh;
      Rodin::IO::XDMF m_xdmf;
      AttributeSet m_inletSet;
      AttributeSet m_wallSet;

      VectorFESType m_vh;
      ScalarFESType m_sh;

      VectorTrialFunctionType m_u;
      ScalarTrialFunctionType m_p;
      VectorTestFunctionType m_v;
      ScalarTestFunctionType m_q;

      /// @brief Velocity of the last step. It advects the fluid and the species.
      VectorGridFunctionType m_uOld;

      Copos::Flow::PlanarWallShear m_wallShear;

      int m_step = 0; ///< Index of the step.
      Real m_t = 0.0; ///< Time at its end (s).
      Timing m_timing;

    private:
      using SpeciesProblemType = Rodin::Variational::Problem<LinearSystemType,
        ScalarTrialFunctionType, ScalarTrialFunctionType, ScalarTrialFunctionType,
        ScalarTestFunctionType, ScalarTestFunctionType, ScalarTestFunctionType>;

      /// @return The options of the command line over the default values.
      static Config readConfig();

      void setupFields();
      void setupSpecies();
      void solveSpecies();

      /// @brief Weight of the wall flux of thrombin, from TAWSS and OSI.
      void computeActivation();
      void computeFluxes();

      /// @brief Codina crosswind coefficient of one species.
      Real crosswind(const Rodin::Geometry::Point& p, Real cur, Real prev,
        const Rodin::Math::SpatialVector<Real>& gradient, Real diffusivity,
        Real reaction) const;

      void writeTableHeader();
      void writeTableRow(int cycle);
      void report(int cycle, int cycles, Real secondsLeft) const;

      std::string m_name;
      int m_stepsPerCycle;

      ScalarTrialFunctionType m_th;
      ScalarTrialFunctionType m_fg;
      ScalarTrialFunctionType m_fn;
      ScalarTestFunctionType m_vth;
      ScalarTestFunctionType m_vfg;
      ScalarTestFunctionType m_vfn;
      ScalarGridFunctionType m_thCur;
      ScalarGridFunctionType m_fgCur;
      ScalarGridFunctionType m_fnCur;
      ScalarGridFunctionType m_thPrev;
      ScalarGridFunctionType m_fgPrev;
      ScalarGridFunctionType m_fnPrev;
      ScalarGridFunctionType m_activation;
      SpeciesProblemType m_species;
      Rodin::Solver::KSP m_speciesKSP;

      Copos::Flow::BoundaryFunctional<ScalarFESType> m_boundary;
      Real m_outletLength = 0.0; ///< Of the mitral orifice (m).

      Real m_pIn = 0.0; ///< Pressure of the veins (Pa).
      Real m_pOut = 0.0; ///< Pressure at the orifice (Pa).
      Real m_outletPressure = 0.0; ///< Mean of the computed one there (Pa).
      Real m_qIn = 0.0; ///< Outward flow rate of the veins (m^2/s).
      Real m_qOut = 0.0; ///< Outward flow rate of the orifice.
      std::array<Real, 4> m_qInPatch{}; ///< Flow rate of each vein.

      Real m_speed = 0.0; ///< Largest component of the velocity (m/s).

      /// @brief sqrt(2 max|dp| / rho), the velocity that the pressures can give.
      Real m_velocityScale = 0.0;
      bool m_hasFieldSplits = false;

      std::ofstream m_csv;
  };

  /**
   * @brief The main function of a plane atrium program.
   * @tparam Solver Solver to run. Its constructor takes the processes.
   * @param[in] argc Number of arguments.
   * @param[in] argv Arguments.
   * @return Exit code.
   */
  template <class Solver>
  int runPlaneAtrium(int argc, char** argv)
  {
    return Copos::Run::program(argc, argv, [&] {
      Copos::Run::setDirectSolver();
      boost::mpi::environment environment(argc, argv);
      const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
      Solver(Rodin::Context::MPI(environment, world)).run();
      return EXIT_SUCCESS;
    });
  }
}

#endif

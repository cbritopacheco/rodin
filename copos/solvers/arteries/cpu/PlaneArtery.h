/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PlaneArtery.h
 * @brief Pulsatile flow of blood through the lesion of an artery, on a plane mesh:
 *        what the channel and the axisymmetric pipe share.
 *
 * Fluid. T = 2 eta_s eps(u) + sigma, sigma = (eta_p/lambda0)(exp(psi) - I), with one
 * sPTT mode; ptt_epsilon = 0 is Oldroyd-B. The equation of psi, its Newton iterations
 * and the split orthogonal subscales are those of
 * LeftAtrium2D_viscous_logarithmic_implicit. All the unknowns are P1.
 *
 * Domain. A straight vessel of width or diameter D with a lesion around x = 0. The
 * wall is
 *
 *   h(x)/R = 1 + a f(x),  f(x) = (1 + cos(pi x/ell))/2 for |x| <= ell,
 *
 * with a = sqrt(1 - S) - 1 for a stenosis and a = Gam - 1 for an aneurysm.
 * make_lesion_mesh.py writes the meshes in units of D, and the solver scales them.
 *
 * Inlet. The velocity is the developed pulsatile flow of the same fluid with the flow
 * rate Q(t) = Ubar A q(t), A the area of the section (PulsatileInflow.h). In a
 * straight vessel the upper-convected terms leave the shear stress on the linear
 * Maxwell equation. So the profile is exact for Oldroyd-B, and it is the limit of
 * linear viscoelasticity for sPTT. The run starts from rest, and the flow rate grows
 * over ramp_cycles cycles with r(t) = (1 - cos(pi t/T_r))/2.
 *
 * Outlet. The traction p_out n, with p_out constant, and the damping of the fluid that
 * enters (Backflow.h). The walls are rigid and there is one outlet, so p_out only
 * shifts the pressure.
 *
 * Dimensionless numbers, with eta the reference viscosity:
 *
 *   Re = rho Ubar D/eta,  Wo = (D/2) sqrt(omega rho/eta),
 *   Wi = lambda Ubar/D,   De = lambda/T,   Wi/De = Ubar T/D = (pi/2) Re/Wo^2.
 *
 * Re and Wo give the velocity and the period, and one of Wi, De and lambda the
 * elasticity.
 *
 * Options, all with the prefix -al_:
 *
 *   mesh, xdmf, csv                 mesh in units of D, names of the output files
 *   diameter, rho                   D (m), density (kg/m^3)
 *   eta_s, eta_p, lambda            viscosities (Pa s), relaxation time (s)
 *   ptt_epsilon                     epsilon of the sPTT fluid
 *   lambda0_factor, lambda0_min     lambda0 = max(factor lambda, min), the scale of psi
 *   re, wo                          Reynolds and Womersley numbers
 *   wi, de                          if positive they give lambda; de goes first
 *   amplitude                       A of q(t) = 1 + A sin(omega t); 0 is steady
 *   waveform, harmonics             file (time, flow rate) that gives the shape of q
 *                                   in place of the sine, and harmonics kept
 *   ramp_cycles, cycles             cycles of the start from rest, and of the run
 *   steps_per_cycle                 time steps of a cycle
 *   time_order                      1, 2 or 3: backward differences of that order. The
 *                                   blood was at rest before the run, so the first step
 *                                   has it too. BDF3 is not stable for an undamped
 *                                   oscillation: see BackwardDifferences.h
 *   bdf2_extrapolate                projections of the subscales that an order above 1
 *                                   extrapolates, as a sum of Copos::Flow::SplitTerm.
 *                                   The default is 8, that of eps(u). The viscosity of
 *                                   the solvent pays for its sum if beta >= 1/9, but not
 *                                   in each step. That of grad p, 2, is unstable
 *   output_every                    steps between two outputs of the fields
 *   outlet_pressure                 p_out (Pa)
 *   vms                             subscales of the convection and of the divergence
 *   vms_scale, graddiv_scale,       factors of the subscales: convection, divergence,
 *   pressure_scale,                 grad p,
 *   stress_div_scale, stress_scale  div sigma, and eps(u) with the advection of psi
 *   conformation_its,               largest number of Newton iterations, and the
 *   conformation_tol                relative increment of psi that ends them
 *   newton_max_step                 largest increment of psi in one iteration
 *   inlet_conformation              whether psi is imposed at the inlet
 *   trace_newton                    whether the iterations of every step are printed,
 *                                   and not only those of the first three
 *   max_velocity_factor             the run stops above this multiple of the largest
 *                                   mean velocity of the inlet
 *
 * The table of the run has a row for each step: time, cycle, flow rates (imposed, in
 * and out; m^2/s in a channel, m^3/s in a pipe), mean pressures of the inlet and of the
 * outlet and their difference, largest components of the velocity and of the stress of
 * the polymer, Newton iterations and last increment, and the largest TAWSS and OSI of
 * the last closed cycle, on the whole wall and on the lesion.
 */
#ifndef COPOS_ARTERIES_PLANEARTERY_H
#define COPOS_ARTERIES_PLANEARTERY_H

#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <string>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/DampedNewton.h"
#include "Copos/Flow/ExtrapolatedProjection.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Flow/PlanarWallShear.h"
#include "Copos/Flow/PulsatileInflow.h"
#include "Copos/Flow/SubscaleFunction.h"
#include "Copos/Flow/SubscaleParameters.h"
#include "Copos/Run/BackwardDifferences.h"
#include "Copos/Run/FieldHistory.h"
#include "Copos/Run/LinearSolve.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  /**
   * @brief Pulsatile flow through a lesion on a plane mesh.
   *
   * A solver derives from this class and gives the geometry of the section, the weak
   * form and the step.
   */
  class PlaneArtery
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

      virtual ~PlaneArtery() = default;

      PlaneArtery(const PlaneArtery&) = delete;
      PlaneArtery& operator=(const PlaneArtery&) = delete;

      /// @brief Solves all the cycles. It throws if the flow diverges.
      void run();

    protected:
      using CellFESType = Rodin::Variational::P0<Real, MeshType>;
      using CellGridFunctionType = Rodin::PETSc::Variational::GridFunction<CellFESType>;

      /// @brief Blood of Elhanafy, Guaily and Elsaid, Adv. Mech. Eng. 11 (2019),
      ///        Table 1, after Bodnar et al.: eta_s + eta_p = 3.59e-3 Pa s, eta_s 0.889
      ///        of it.
      struct OldroydB
      {
        Real etaS = 3.19e-3; ///< Viscosity of the solvent (Pa s).
        Real etaP = 4.0e-4; ///< Viscosity of the polymer (Pa s).
        Real lambda = 0.06; ///< Relaxation time (s).
        Real lambda0Factor = 1.0;
        Real lambda0Min = 0.0; ///< (s)
        Real pttEpsilon = 0.1;
      };

      /// @brief Labels that make_lesion_mesh.py writes.
      struct Labels
      {
        Attribute inlet = 1;
        Attribute outlet = 2;
        Attribute lesion = 5; ///< Wall of the lesion, |x| <= ell.
        std::array<Attribute, 2> wall{{3, 5}};
      };

      struct Config
      {
        std::string meshPath;
        std::string xdmfBasename;
        std::string csvPath;
        Labels labels;

        Real diameter = 4.0e-3; ///< (m)
        Real rho = 1060.0; ///< (kg/m^3)
        OldroydB oldroydB;

        /// @brief Weight of (p, q) in the continuity equation.
        Real pressurePenalty = 1.0e-12;

        Real reynolds = 300.0;
        Real womersley = 4.0;
        Real weissenberg = 0.0;
        Real deborah = 0.0;
        Real amplitude = 0.5;
        std::string flowWaveformPath;
        std::size_t harmonics = 10;

        Real rampCycles = 1.0;
        int cycles = 5;
        int stepsPerCycle = 400;
        std::size_t timeOrder = 1; ///< Order of the backward differences.

        /// @brief Projections that an order above one extrapolates, a sum of
        ///        Copos::Flow::SplitTerm.
        unsigned extrapolated = Copos::Flow::SplitStrain;

        /// @brief Steps between two outputs. The end of each cycle is always
        ///        written, and with 0 nothing else.
        int outputEvery = 20;

        Real outletPressure = 0.0; ///< (Pa)

        bool useVMS = true; ///< Subscales of convection and divergence.
        Real vmsScale = 1.0;
        Real gradDivScale = 1.0;
        Real pressureScale = 1.0;
        Real stressDivScale = 1.0;
        Real stressScale = 1.0;

        int conformationIterations = 6;
        Real conformationTolerance = 1.0e-6;
        Real newtonMaxStep = 2.0;
        bool traceNewton = false;
        bool inletConformation = true;

        Real maxVelocityFactor = 20.0;
      };

      /// @brief A section of the vessel, the inlet or the outlet.
      struct Section
      {
        Real area = 0.0; ///< Per unit depth in a channel.
        Real flowRate = 0.0; ///< Flow rate that leaves the domain there.
        Real pressure = 0.0; ///< Mean pressure (Pa).
      };

      /**
       * @brief Reads the options and the mesh.
       * @param[in] context Processes of the run.
       * @param[in] name Name of the solver and of its output files.
       * @param[in] mesh Default mesh, a file of the folder of the examples.
       */
      PlaneArtery(const Rodin::Context::MPI& context, const std::string& name,
        const std::string& mesh);

      /**
       * @brief Computes the velocity, the period and lambda from the dimensionless
       *        numbers, and reads the shape of the flow rate.
       * @param[in] viscosity Viscosity of Re and Wo (Pa s).
       * @param[in] area Area of the section, per unit depth in a channel.
       */
      void setScales(Real viscosity, Real area);

      /// @return Developed flow of the inlet.
      virtual Copos::Flow::PulsatileInflow& getInflow() = 0;

      /// @brief Integrates the last solution over a section.
      /// @param[in] label Label of the inlet or of the outlet.
      /// @return Its area, flow rate and mean pressure.
      virtual Section getSection(Attribute label) = 0;

      /// @brief Defines the problem of the flow, the stress of the wall and the fields
      ///        of psi in the output.
      virtual void setupFlow() = 0;

      /// @brief Solves the flow of a step, and moves the histories and the solution of
      ///        the velocity to it.
      /// @return Whether the linear solver converged and psi is finite.
      virtual bool solveFlow() = 0;

      /// @brief Viscosity of the solvent at the velocity that advects the step.
      /// @param[in] p Point of a cell.
      /// @return Viscosity (Pa s).
      virtual Real getSolventViscosity(const Rodin::Geometry::Point& p) const = 0;

      /// @brief Factor f = 1 + epsilon (lambda/lambda0)(tr c - 3) at the last step.
      /// @param[in] p Point of a cell.
      /// @return 1 for Oldroyd-B.
      virtual Real getPTTFactor(const Rodin::Geometry::Point& p) const = 0;

      /// @return Whether this is the process that writes the messages.
      bool isRoot() const;

      /// @brief Velocity of the inlet at the time of the step.
      /// @return Coefficient that a form reads each time it is assembled.
      auto getInletVelocity()
      {
        using Rodin::Geometry::Point;
        return Rodin::Variational::VectorFunction(
          2, [this](const Point& p) -> Rodin::Math::SpatialVector<Real> {
            const Real r = p.getPhysicalCoordinates()(1);
            return Rodin::Math::SpatialVector<Real>{
              {m_meanVelocity * getRamp() * getInflow().velocity(r, m_t), 0.0}};
          });
      }

      /// @brief Computes the parameters of the subscales.
      /// @param[in] transport Velocity that convects them.
      void updateParameters(const VectorGridFunctionType& transport);

      /// @brief Order in time of a projection of the subscales.
      /// @param[in] term Term that it projects.
      /// @return That of the scheme if the projection is extrapolated, or 1.
      std::size_t getOrder(Copos::Flow::SplitTerm term) const
      {
        return (m_cfg.extrapolated & term) ? m_cfg.timeOrder : 1;
      }

      /**
       * @brief Newton iterations on the velocity and on psi, from their iterates.
       *
       * An increment of psi above newton_max_step is scaled down to it, together with
       * that of the velocity.
       *
       * @tparam Problem Type of the problem.
       * @param[in,out] flow Problem, linearised about the iterates.
       * @param[in,out] solver Its linear solver.
       * @param[in] psi Solution and iterate of each part of psi.
       * @return Whether the linear solver converged and psi is finite.
       */
      template <class Problem>
      bool solveNewton(Problem& flow, Rodin::Solver::KSP& solver,
        const std::vector<Copos::Flow::Iterate>& psi)
      {
        for (bool isLast = false; !isLast;)
        {
          if (!solveOnce(flow, solver))
            return false;
          isLast = endIteration(psi);
          if (!std::isfinite(m_increment))
            return false;
        }
        return true;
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
        ++m_iterations;
        return Copos::Run::assembleAndSolve(flow, solver, m_hasFieldSplits, m_timing);
      }

      /// @brief Moves the solution of psi to its iterate, and computes the nodal stress.
      virtual void updateStress();

      Config m_cfg;
      Real m_meanVelocity = 0.0; ///< Ubar (m/s).
      Real m_omega = 0.0; ///< Angular frequency (1/s).
      Real m_dt = 0.0; ///< Time step (s).
      Copos::Run::BackwardDifferences m_scheme;
      Copos::Flow::LogModel m_model;
      Real m_modulus = 0.0; ///< eta_p/lambda0 (Pa).

      MeshType m_mesh;
      Rodin::IO::XDMF m_xdmf;
      AttributeSet m_wallSet;

      VectorFESType m_vh;
      ScalarFESType m_sh;
      VectorFESType m_tauh; ///< Symmetric tensors, as (xx, xy, yy).
      CellFESType m_ch;

      VectorTrialFunctionType m_u;
      ScalarTrialFunctionType m_p;
      VectorTrialFunctionType m_psi;
      VectorTestFunctionType m_v;
      ScalarTestFunctionType m_q;
      VectorTestFunctionType m_chi;

      Copos::Run::FieldHistory<VectorGridFunctionType> m_uHistory;
      Copos::Run::FieldHistory<VectorGridFunctionType> m_psiHistory;
      VectorGridFunctionType m_uIt; ///< Newton iterate of the velocity.
      VectorGridFunctionType m_psiIt; ///< Newton iterate of psi.
      Copos::Flow::Planar::LogRevision m_revision;
      VectorGridFunctionType m_sigma; ///< Nodal stress of the polymer.

      CellGridFunctionType m_tauK; ///< alpha of the convection.
      CellGridFunctionType m_alphaP; ///< alpha of grad p.
      CellGridFunctionType m_alpha1; ///< alpha of div sigma.
      CellGridFunctionType m_alpha2; ///< alpha of div u.
      CellGridFunctionType m_alpha3; ///< alpha of eps(u) and of the advection of psi.

      /// @brief Projections Pi_h[sqrt(alpha) b] of the terms b of the last steps.
      /// @details A projection does not increase a norm. So the energy
      ///          dt/2 |sqrt(alpha^n) b^n|^2 that a step stores bounds what the next
      ///          one receives, if the projection is the last one and it keeps the
      ///          parameters and the advecting velocity of its own step.
      Copos::Flow::ExtrapolatedProjection<ScalarFESType> m_piDiv;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piGradP;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piDivSigma;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piEps;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piAdvPsi;
      Copos::Flow::ExtrapolatedProjection<VectorFESType> m_piConv; ///< Without its root.
      Copos::Flow::ConvectiveSubscale m_subscale;

      Copos::Flow::PlanarWallShear m_wallShear;
      Copos::Flow::BoundaryFunctional<ScalarFESType> m_boundary;

      int m_step = 0; ///< Index of the step.
      Real m_t = 0.0; ///< Time at its end (s).
      Real m_maxSigma = 0.0; ///< Largest component of the stress of the polymer (Pa).

    private:
      /// @brief Seconds that each phase of a step takes.
      struct Timing
      {
        Real assembly = 0.0;
        Real solve = 0.0;
        Real vms = 0.0; ///< The rest of the flow: subscales and history.
        Real shear = 0.0;
        Real sections = 0.0;
        Real output = 0.0;
        Real total = 0.0;
      };

      /**
       * @brief The options of the command line over the default values.
       * @param[in] name Name of the solver and of its output files.
       * @param[in] mesh Default mesh.
       * @return Options.
       */
      static Config readConfig(const std::string& name, const std::string& mesh);

      /// @brief Moves the iterates of a Newton iteration to its solution.
      /// @param[in] psi Solution and iterate of each part of psi.
      /// @return Whether the iterations end: the increment of psi is below the tolerance
      ///         or their number is the largest one.
      bool endIteration(const std::vector<Copos::Flow::Iterate>& psi);

      /// @return r(t), the factor of the start from rest.
      Real getRamp() const;

      void setupFields();
      void advanceFlow();
      void closeCycle(int cycle);
      void writeTableRow(int cycle);
      void report(int cycle, Real secondsLeft) const;

      Real m_area = 0.0; ///< Area of the section.
      bool m_hasFieldSplits = false;
      int m_iterations = 0; ///< Newton iterations of the last step.
      Real m_increment = 0.0; ///< Relative change of psi in the last iteration.

      ScalarGridFunctionType m_tawssLesion; ///< TAWSS, on the lesion only.
      ScalarGridFunctionType m_osiLesion; ///< OSI, on the lesion only.

      Real m_flowRate = 0.0; ///< q(t) of the step, with the start from rest.
      Section m_inlet;
      Section m_outlet;
      Real m_speed = 0.0; ///< Largest component of the velocity (m/s).
      Real m_maxSpeed = 0.0; ///< The run stops above it (m/s).
      Timing m_timing;

      std::ofstream m_csv;
  };
}

#endif

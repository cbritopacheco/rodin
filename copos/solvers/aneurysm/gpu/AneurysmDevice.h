/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AneurysmDevice.h
 * @brief Blood of an artery with an aneurysm on the device: its fields, the data of a
 *        step and the stages of the solver, each one in its own translation unit.
 *
 * The blood is the P1/P1 flow of the device solvers of the atrium
 * (solvers/atrium/gpu/rheology), whose pieces each unit includes unchanged: backward
 * Euler on a moving mesh, convection in skew-symmetric form by the velocity relative to
 * the mesh, the algebraic subgrid scales and the three fluids. What is new here is the
 * boundary:
 *
 *  - on the wall the Robin condition of the coupling,
 *    @f$ \sigma n + \alpha u = \alpha w - \lambda @f$, with the velocity @f$ w @f$ and
 *    the traction @f$ \lambda @f$ of the wall as P1 fields of its vertices;
 *  - on the inlet the pressure of the ventricle and a damping of the tangential
 *    velocity;
 *  - on each outlet the pressure @f$ b + Z Q @f$ of its windkessel, taken as
 *    @f$ b + Z A (u - w) \cdot n @f$ point by point, which is symmetric, positive and
 *    equal to the first for a flat profile;
 *  - on every opening @f$ \tfrac12 \rho ((u^* - w) \cdot n)^+ u @f$: the convection
 *    is skew-symmetric, so no flow brings kinetic energy in, and this term lets the
 *    flow that leaves carry its own out. Both together are the convective form with the
 *    backflow stabilisation of the host solvers.
 *
 * The units share the views of BloodState and nothing else: the pieces of the atrium
 * live in an anonymous namespace, so each unit builds its own structures over the same
 * memory.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_GPU_ANEURYSMDEVICE_H
#define COPOS_SOLVERS_ANEURYSM_GPU_ANEURYSMDEVICE_H

#include <memory>

#include <Kokkos_Core.hpp>
#include <petscksp.h>

#include "BloodMesh.h"

namespace Copos::Aneurysm::Device
{
  /// Execution space of the kernels.
  using Exec = ::Kokkos::DefaultExecutionSpace;

  /// Memory of the device.
  using Memory = Exec::memory_space;

  /// Values of a field in the memory of the device.
  using RealView = ::Kokkos::View<Real*, Memory>;

  /// Indices in the memory of the device.
  using IntView = ::Kokkos::View<int*, Memory>;

  /// @brief Law of the blood.
  enum class Law
  {
    Newtonian, ///< Constant viscosity.
    CarreauYasuda, ///< Viscosity that falls with the shear rate.
    Viscoelastic ///< Owens' blood with the logarithm of the conformation.
  };

  /**
   * @brief Constants of the blood.
   *
   * Carreau-Yasuda has the constants that COPOS uses for blood (solvers/atrium), with
   * the viscosity of the run as its plateau of high shear rate. The viscoelastic blood
   * is that of Owens with the size of the aggregates at equilibrium, as the fluid VE of
   * the atrium: its steady shear viscosity is the Carreau-Yasuda one.
   */
  struct BloodLaw
  {
    Law law = Law::Newtonian; ///< Law.
    Real viscosity =
      3.5e-3; ///< Viscosity, the one of high shear rate for CY and VE (Pa s).
    Real zeroShearViscosity = 0.0720; ///< Carreau-Yasuda at rest (Pa s).
    Real shearTime = 6.1529; ///< Time of the Carreau-Yasuda law (s).
    Real shearIndex = 0.2081; ///< Its power index.
    Real shearYasuda = 1.4173; ///< Its Yasuda exponent.
    Real plasmaViscosity = 1.2e-3; ///< Solvent of the viscoelastic blood (Pa s).
    Real relaxationTime = 0.005; ///< Relaxation time of high shear rate (s).
    Real stretchFactor =
      0.0; ///< Linear Phan-Thien-Tanner factor that bounds the stretch.
    Real gradientFactor = 1.0; ///< Factor of the DEVSS-G viscosity.
    Real implicitFactor = 2.0; ///< Factor of the implicit increment of the stress.

    /**
     * Whether the conformation is carried by the velocity relative to the mesh. False is
     * the control of the checks: the nodes carry their values and the absolute velocity
     * carries them again.
     */
    bool isCarriedRelative = true;
  };

  /// @brief Fields of the blood and its mesh in the memory of the device.
  struct BloodState
  {
    int nodes = 0; ///< Number of vertices.
    int cells = 0; ///< Number of tetrahedra.
    int faces = 0; ///< Number of faces of the boundary.
    int openings = 0; ///< Number of openings.

    IntView cellVertices; ///< Four vertices per cell.
    IntView cellNeighbours; ///< As BloodMesh::cellNeighbours.
    IntView nodeOffsets; ///< As BloodMesh::nodeOffsets.
    IntView nodeCells; ///< As BloodMesh::nodeCells.
    IntView faceVertices; ///< Three vertices per face, counter-clockwise from outside.
    IntView faceKind; ///< Opening of each face, or WallFace.
    IntView onWall; ///< One at the vertices of the wall.
    IntView cap; ///< Opening of each vertex of a cap, rims included, or -1.
    RealView axes; ///< Unit normal of opening `k` at `3 k`.

    /**
     * Points of the rule of the stabilisation time in a cell: four barycentric
     * coordinates and the weight of each one, over the volume of the reference cell.
     */
    RealView rule;
    int points = 0; ///< Number of those points.

    RealView reference; ///< Observed positions (m).
    RealView coordinates; ///< Present positions (m).
    RealView displacement; ///< Present less observed positions (m).
    RealView displacementOld; ///< That of the start of the step (m).
    RealView meshVelocity; ///< Displacement of the step over the time step (m/s).
    RealView wallDisplacement; ///< Given displacement at the vertices of the wall (m).
    RealView volumeOld; ///< Volumes of the cells that the last step left (m^3).
    RealView volumeNew; ///< Those that the assembly of this step leaves (m^3).

    RealView velocity; ///< Velocity at the start of the step (m/s).
    RealView next; ///< Velocity of the last solve of the step (m/s).
    RealView pressure; ///< Pressure at the start of the step (Pa).
    RealView pressureNext; ///< Pressure of the last solve of the step (Pa).

    RealView viscosity; ///< Implicit viscosity at the vertices (Pa s).
    RealView increment; ///< Part of it that acts on the change of the velocity (Pa s).
    RealView extra0; ///< First row of the explicit stress (Pa).
    RealView extra1; ///< Second row.
    RealView extra2; ///< Third row.

    RealView wallVelocity; ///< Velocity of the wall at its vertices (m/s).
    RealView traction; ///< Traction of the blood on the wall at its vertices (Pa).
  };

  /**
   * @brief Sends the mesh to the device and allocates the fields.
   * @param[in] mesh Mesh on the host.
   * @return State with the blood at rest, without pressure, on the observed mesh.
   */
  BloodState makeBloodState(const BloodMesh& mesh);

  /**
   * @brief Copies host values into a view of the same size.
   * @param[in] host Values.
   * @param[out] device View.
   */
  void sendToDevice(const std::vector<Real>& host, const RealView& device);

  /**
   * @brief Copies a view to the host.
   * @param[in] device View.
   * @return Its values.
   */
  std::vector<Real> fetchToHost(const RealView& device);

  /// @brief Scalars of a step of the blood.
  struct StepData
  {
    Real dt = 0; ///< Time step (s).
    Real density = 1060.0; ///< Density of the blood (kg/m^3).
    Law law = Law::Newtonian; ///< Law of the blood.
    Real robin = 0; ///< Robin coefficient @f$ \alpha @f$ (Pa s/m).
    Real inletPressure = 0; ///< Pressure of the inlet (Pa).
    Real inletDamping =
      0; ///< Damping of the tangential velocity of the inlet (Pa s/m).
    Real outletBase[MaxOpenings - 1] = {
      0, 0}; ///< Pressure without flow of each outlet.

    /// Resistance of each outlet times its area, @f$ Z A @f$ (Pa s/m).
    Real outletResistance[MaxOpenings - 1] = {0, 0};

    /**
     * Sign of the traction of the wall in the blood. Minus one is the control of the
     * checks.
     */
    Real tractionSign = 1;
  };

  /// Terms of the system of a step, to assemble some of them alone.
  enum Terms : unsigned
  {
    CellTerm = 1u, ///< Volume terms.
    OpeningTerm = 2u, ///< Inlet and outlets.
    WallTerm = 4u, ///< Robin condition of the wall.
    AllTerms = 7u ///< The system of a step.
  };

  /**
   * @brief Linear system of a step of the blood, assembled on the device.
   *
   * The volume terms are those of the fused assembly of the atrium
   * (rheology/fused.inc), on the same pattern; the terms of the boundary enter through
   * its hook for the wall.
   */
  class FlowSystem
  {
    public:
      /// @brief Builds the pattern and the vectors. @param[in] state Blood.
      explicit FlowSystem(const BloodState& state);

      /// @brief Frees the matrix and the vectors.
      ~FlowSystem();

      FlowSystem(const FlowSystem&) = delete;
      FlowSystem& operator=(const FlowSystem&) = delete;

      /**
       * @brief Assembles the system of a step on the present mesh.
       *
       * With the volume terms it writes BloodState::volumeNew. The guess of the solver
       * is the velocity and the pressure of the last solve.
       *
       * @param[in] state Blood.
       * @param[in] step Scalars of the step.
       * @param[in] terms Terms to assemble.
       */
      void assemble(
        const BloodState& state, const StepData& step, unsigned terms = AllTerms);

      /// @brief Matrix. @return Handle of PETSc, of the sequential Kokkos type.
      ::Mat getOperator() const;

      /// @brief Right-hand side. @return Handle of PETSc.
      ::Vec getVector() const;

      /// @brief Solution, and guess of the solver. @return Handle of PETSc.
      ::Vec getSolution() const;

      /**
       * @brief Copies the solution into the fields of the last solve.
       * @param[in] state Blood, whose next and pressureNext are written.
       */
      void store(const BloodState& state) const;

      /**
       * @brief Power of the system at the solution, @f$ x \cdot (A x - b) @f$.
       * @return Power (W): zero for a solved system.
       */
      Real getResidualPower() const;

      /**
       * @brief Size of the residual of the system at its solution.
       * @return @f$ \| A x - b \| / \| b \| @f$.
       */
      Real getResidualNorm() const;

    private:
      struct Data;
      std::unique_ptr<Data> m_data; ///< Matrix, vectors and the tables of the assembly.
  };

  /**
   * @brief Solver of the system of a step: BiCGStab(4) with the vertex blocks of the
   *        atrial FSI as preconditioner, unless the options of PETSc say otherwise.
   */
  class FlowSolver
  {
    public:
      /**
       * @brief Sets the solver up.
       * @param[in] system System of the blood.
       * @param[in] nodes Number of vertices.
       */
      FlowSolver(const FlowSystem& system, int nodes);

      /// @brief Frees the solver.
      ~FlowSolver();

      FlowSolver(const FlowSolver&) = delete;
      FlowSolver& operator=(const FlowSolver&) = delete;

      /**
       * @brief Solves the assembled system from the guess in its solution.
       * @param[in] system System of the blood.
       * @return Iterations. A solve that fails throws.
       */
      int solve(const FlowSystem& system);

    private:
      struct Data;
      std::unique_ptr<Data> m_data; ///< Solver of PETSc and its preconditioner.
  };

  /// @brief What a motion of the mesh left.
  struct MeshReport
  {
    int capIterations = 0; ///< Iterations of the extension over the caps.
    int iterations = 0; ///< Iterations of the extension into the blood.
    Real volume = 0; ///< Volume of the blood (m^3).
    Real worst = 1; ///< Smallest volume of a cell over its observed one.
    Real largest = 0; ///< Largest component of the displacement (m).
    Real axial = 0; ///< Largest displacement of a cap along its axis (m).
  };

  /**
   * @brief Motion of the mesh of the blood on the device.
   *
   * The vertices of the wall take the displacement of the wall. Those of each cap take
   * its harmonic extension over the cap, without its part along the axis of the opening:
   * the rim expands and the cap stays in its plane. The rest take the harmonic extension
   * into the blood, with the conjugate gradient of the atrial FSI (fsi/mesh.inc).
   */
  class MeshMover
  {
    public:
      /**
       * @brief Builds the two Laplacians on the observed mesh.
       * @param[in] mesh Mesh on the host.
       */
      explicit MeshMover(const BloodMesh& mesh);

      /// @brief Frees the Laplacians.
      ~MeshMover();

      MeshMover(const MeshMover&) = delete;
      MeshMover& operator=(const MeshMover&) = delete;

      /**
       * @brief Takes the mesh to the wall.
       * @param[in] state Blood: wallDisplacement and displacementOld are read;
       *            displacement, coordinates and meshVelocity are written.
       * @param[in] dt Time step (s).
       * @return What the motion left. A cell squeezed below MeshMover::SmallestRatio
       *         throws.
       */
      MeshReport move(const BloodState& state, Real dt);

      /// Smallest volume of a cell over its observed one that a run accepts.
      static constexpr Real SmallestRatio = 0.05;

    private:
      struct Data;
      std::unique_ptr<Data> m_data; ///< Laplacians and their work vectors.
  };

  /**
   * @brief Sets the volumes of the cells of the present mesh.
   * @param[in] state Blood.
   * @param[out] volumes One per cell (m^3).
   */
  void setCellVolumes(const BloodState& state, const RealView& volumes);

  /**
   * @brief Areas of the openings of the present mesh.
   * @param[in] state Blood.
   * @return Area of each opening (m^2).
   */
  std::array<Real, MaxOpenings> getOpeningAreas(const BloodState& state);

  /// @brief What the stress of the blood is like after a step.
  struct StressReport
  {
    Real largestShearRate = 0; ///< Largest shear rate (1/s).
    Real largestViscosity = 0; ///< Largest implicit viscosity (Pa s).
    Real smallestViscosity = 0; ///< Smallest implicit viscosity (Pa s).
    Real largestTrace = 3; ///< Largest trace of the conformation.
    Real largestWeissenberg = 0; ///< Largest relaxation time times shear rate.
    Real elasticEnergy = 0; ///< Elastic energy of the blood (J).
  };

  /**
   * @brief Stress of the blood: the viscosity and the explicit stress that the momentum
   *        equation takes, for the three laws.
   *
   * The kernels are those of the atrium (rheology/flow.inc and transport.inc). On a
   * moving mesh the values of the vertices ride with them, so the conformation is taken
   * at the foot of the characteristic of the velocity relative to the mesh, and the
   * vertices of the wall, which the blood does not leave, keep theirs. The velocity
   * gradient at a vertex of the wall is that of a fluid that sticks to a wall that
   * moves: the derivatives along the wall of the velocity of the wall, a shear across it
   * and the normal stretch that keeps the volume.
   */
  class BloodRheology
  {
    public:
      /**
       * @brief Allocates the fields of the stress.
       * @param[in] state Blood.
       * @param[in] law Constants of the blood.
       */
      BloodRheology(const BloodState& state, const BloodLaw& law);

      /// @brief Frees the fields.
      ~BloodRheology();

      BloodRheology(const BloodRheology&) = delete;
      BloodRheology& operator=(const BloodRheology&) = delete;

      /**
       * @brief Viscosity and explicit stress of the step, from the velocity at its start
       *        on the present mesh.
       * @param[in] state Blood; viscosity, increment and extra0 to extra2 are written.
       * @param[in] dt Time step (s).
       */
      void predict(const BloodState& state, Real dt);

      /**
       * @brief Ends a step: the conformation with the new velocity.
       * @param[in] state Blood, with the velocity of the last solve.
       * @param[in] dt Time step (s).
       * @return What the stress is like.
       */
      StressReport correct(const BloodState& state, Real dt);

      /**
       * @brief Logarithm of the conformation.
       * @return Components xx, yy, zz, xy, xz and yz, each one over the vertices.
       */
      RealView getLogConformation() const;

      /// @brief Velocity gradient of the last recovery. @return Nine per vertex.
      RealView getGradient() const;

      /// @brief Relaxation time of the last update. @return One per vertex (s).
      RealView getRelaxation() const;

    private:
      struct Data;
      std::unique_ptr<Data> m_data; ///< Fields of the kernels of the atrium.
  };

  /// @brief Integrals over an opening.
  struct OpeningSums
  {
    Real area = 0; ///< Area (m^2).
    Real flow = 0; ///< Flow out of the blood relative to the mesh (m^3/s).
    Real pressure = 0; ///< Mean pressure (Pa).
    Real pressurePower = 0; ///< Power of the pressure datum on the blood (W).
    Real resistancePower = 0; ///< Power of the resistance of an outlet (W), negative.
    Real dampingPower = 0; ///< Power of the damping of the inlet (W), negative.
    Real outflowPower = 0; ///< Kinetic energy that the flow carries out (W), negative.
  };

  /**
   * @brief Point of the rule of degree four of Dunavant on a triangle, which has two
   *        orbits of three points.
   * @param[in] orbit Orbit, 0 or 1.
   * @param[in] isCorner Whether the coordinate is that of the corner of the point.
   * @return Barycentric coordinate.
   */
  KOKKOS_INLINE_FUNCTION Real getFacePoint(int orbit, bool isCorner)
  {
    const Real corner = orbit == 0 ? 0.108103018168070 : 0.816847572980459;
    return isCorner ? corner : Real(0.5) * (1 - corner);
  }

  /**
   * @brief Weight of each point of an orbit of getFacePoint(), over the area.
   * @param[in] orbit Orbit, 0 or 1.
   * @return Weight.
   */
  KOKKOS_INLINE_FUNCTION Real getFaceWeight(int orbit)
  {
    return orbit == 0 ? 0.223381589678011 : 0.109951743655322;
  }

  /// @brief Integrals of the blood after a solve, each one from the fields alone.
  struct BloodSums
  {
    OpeningSums openings[MaxOpenings]; ///< Of each opening.
    Real kinetic = 0; ///< Kinetic energy of the new velocity on the new volumes (J).
    Real kineticOld = 0; ///< That of the old velocity on the old volumes (J).
    Real timePower = 0; ///< Power that backward Euler dissipates (W).
    Real viscousPower = 0; ///< Power of the implicit viscosity (W).
    Real stabilizationPower = 0; ///< Power of the subgrid scales (W).
    Real stressPower = 0; ///< Power that the explicit stress takes (W).
    Real interfacePower = 0; ///< Power that the blood gives the wall (W).
    Real slip = 0; ///< Largest difference of the two velocities on the wall (m/s).
    Real largestSpeed = 0; ///< Largest velocity (m/s).
    Real wallArea = 0; ///< Area of the wall (m^2).

    /// @brief Power that the inlet and the outlets give the blood. @return Power (W).
    Real getBoundaryPower() const
    {
      Real power = 0;
      for (const OpeningSums& o : openings)
        power += o.pressurePower + o.resistancePower + o.dampingPower + o.outflowPower;
      return power;
    }

    /// @brief Power that the blood dissipates inside. @return Power (W).
    Real getDissipatedPower() const
    {
      return timePower + viscousPower + stabilizationPower + stressPower;
    }

    /**
     * @brief Defect of the balance of the kinetic energy of the step.
     * @param[in] dt Time step (s).
     * @return Rate of the energy plus what is dissipated and given to the wall, less
     *         what the openings give (W): zero for a solved step.
     */
    Real getDefect(Real dt) const
    {
      return (kinetic - kineticOld) / dt + getDissipatedPower() + interfacePower -
        getBoundaryPower();
    }
  };

  /**
   * @brief Integrals of the blood with the fields of the last solve.
   * @param[in] state Blood.
   * @param[in] step Scalars of the step that was solved.
   * @return Integrals.
   */
  BloodSums getBloodSums(const BloodState& state, const StepData& step);
}

#endif

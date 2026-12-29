# Manufactured benchmarks of COPOS. Each one states what it proves and carries
# a negative control: see copos/benchmarks/README.md.
#
#   ctest --test-dir <build>/copos -L copos

# copos_benchmark(<name> SUBJECT <subject> [PETSC] [MPI] [PROCESSES <n>...]
#   SOURCES <source>...)
#
# PROCESSES adds one more run for each given number of processes. A test that starts
# PETSc or MPI has its own main; the others take that of GoogleTest.
function(copos_benchmark name)
  cmake_parse_arguments(ARG "PETSC;MPI" "SUBJECT" "PROCESSES;SOURCES" ${ARGN})
  copos_program(${name} ${ARGN})
  if (TARGET ${name})
    target_link_libraries(${name} PUBLIC GTest::gtest_main)
    add_test(NAME ${name} COMMAND ${name})
    set(tests ${name})
    foreach(np ${ARG_PROCESSES})
      add_test(NAME ${name}_np${np}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
          $<TARGET_FILE:${name}>)
      list(APPEND tests ${name}_np${np})
    endforeach()
    # The problems are small: threads only make them wait for each other.
    set_tests_properties(${tests} PROPERTIES LABELS "copos;${ARG_SUBJECT}"
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
endfunction()

copos_benchmark(BackflowTest SUBJECT flow SOURCES flow/BackflowTest.cpp)
copos_benchmark(StabilizedFlowTest SUBJECT flow PETSC SOURCES flow/StabilizedFlowTest.cpp)
copos_benchmark(OrthogonalProjectionTest SUBJECT flow PETSC SOURCES
  flow/OrthogonalProjectionTest.cpp)
copos_benchmark(ConvectiveSubscaleTest SUBJECT flow SOURCES
  flow/ConvectiveSubscaleTest.cpp)
copos_benchmark(WallRecoveryTest SUBJECT flow SOURCES flow/WallRecoveryTest.cpp)
copos_benchmark(PlanarWallShearTest SUBJECT flow PETSC MPI PROCESSES 2
  SOURCES flow/PlanarWallShearTest.cpp)
copos_benchmark(ExactFlowTest SUBJECT flow PETSC SOURCES flow/ExactFlowTest.cpp)
copos_benchmark(CylinderTest SUBJECT flow PETSC SOURCES flow/CylinderTest.cpp)
copos_benchmark(GeneralizedNewtonianTest SUBJECT flow PETSC SOURCES
  flow/GeneralizedNewtonianTest.cpp)
# The solver of the 3D atrium, whole.
copos_benchmark(AtriumRunTest SUBJECT flow PETSC MPI PROCESSES 2
  SOURCES flow/AtriumRunTest.cpp)
if (TARGET AtriumRunTest)
  target_link_libraries(AtriumRunTest PRIVATE AtriumP1)
  target_include_directories(AtriumRunTest PRIVATE ../solvers/atrium/cpu)
  target_compile_definitions(AtriumRunTest PRIVATE
    $<TARGET_PROPERTY:AtriumP1,COMPILE_DEFINITIONS>)
endif()
copos_benchmark(TubeViscosityTest SUBJECT flow SOURCES flow/TubeViscosityTest.cpp)
copos_benchmark(InterfaceTest SUBJECT fsi SOURCES fsi/InterfaceTest.cpp)
copos_benchmark(ExplicitCouplingTest SUBJECT fsi SOURCES fsi/ExplicitCouplingTest.cpp)
copos_benchmark(MultistepCouplingTest SUBJECT fsi PETSC SOURCES
  fsi/MultistepCouplingTest.cpp)
copos_benchmark(CouplingConvergenceTest SUBJECT fsi SOURCES fsi/CouplingConvergenceTest.cpp)
copos_benchmark(ThickWallTest SUBJECT fsi PETSC SOURCES fsi/ThickWallTest.cpp)
copos_benchmark(WindkesselTest SUBJECT fsi SOURCES fsi/WindkesselTest.cpp)
copos_benchmark(WallStressTest SUBJECT fsi PETSC SOURCES fsi/WallStressTest.cpp)
copos_benchmark(MovingMeshTest SUBJECT fsi PETSC SOURCES fsi/MovingMeshTest.cpp)
# The benchmark of Turek and Hron, and the cavity with a flexible bottom.
copos_benchmark(TurekHronTest SUBJECT fsi PETSC SOURCES fsi/TurekHronTest.cpp)
copos_benchmark(FlexibleCavityTest SUBJECT fsi PETSC SOURCES fsi/FlexibleCavityTest.cpp)
copos_benchmark(SubscaleRecursionTest SUBJECT fsi PETSC MPI PROCESSES 2
  SOURCES fsi/SubscaleRecursionTest.cpp)
copos_benchmark(ScalarTransportTest SUBJECT transport SOURCES
  transport/ScalarTransportTest.cpp)
copos_benchmark(ResidenceTimeTest SUBJECT transport
  SOURCES transport/ResidenceTimeTest.cpp)
copos_benchmark(KaplanMeierTest SUBJECT transport
  SOURCES transport/KaplanMeierTest.cpp)
copos_benchmark(IncompressibleSolidTest SUBJECT solid PETSC
  SOURCES solid/IncompressibleSolidTest.cpp)
copos_benchmark(SolidBenchmarkTest SUBJECT solid PETSC
  SOURCES solid/SolidBenchmarkTest.cpp)
copos_benchmark(GeneralizedAlphaTest SUBJECT solid PETSC
  SOURCES solid/GeneralizedAlphaTest.cpp)
copos_benchmark(CirculationTest SUBJECT ventricle SOURCES ventricle/CirculationTest.cpp)
copos_benchmark(ThickSphereTest SUBJECT ventricle SOURCES ventricle/ThickSphereTest.cpp)
copos_benchmark(TerminalCompartmentTest SUBJECT ventricle
  SOURCES ventricle/TerminalCompartmentTest.cpp)
copos_benchmark(HeartBeatTest SUBJECT ventricle SOURCES ventricle/HeartBeatTest.cpp)
# The layered wall compares itself with the exact inflation of a thick sphere.
foreach(check passive-inflation passive-equilibrium-shell)
  add_test(NAME PoroelasticWall_Layers.${check}
    COMMAND PoroelasticWall_Layers --${check})
  set_tests_properties(PoroelasticWall_Layers.${check}
    PROPERTIES LABELS "copos;ventricle")
endforeach()

copos_benchmark(TimeSeriesTest SUBJECT run SOURCES run/TimeSeriesTest.cpp)
# The time derivative that the programs share, with uneven steps.
copos_benchmark(BackwardDifferencesTest
  SUBJECT run SOURCES run/BackwardDifferencesTest.cpp)
# The heart that fills in the line of each step, and that a file never sees.
copos_benchmark(ProgressTest SUBJECT run SOURCES run/ProgressTest.cpp)
# How the programs read their options and how they end. With an error in one
# process the others must not wait for it.
copos_benchmark(SettingsTest SUBJECT run SOURCES run/SettingsTest.cpp)
copos_benchmark(OptionsTest SUBJECT run PETSC SOURCES run/OptionsTest.cpp)
if (TARGET OptionsTest)
  add_test(NAME ProgramErrorEndsAll
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
      $<TARGET_FILE:OptionsTest> -fail)
  set_tests_properties(ProgramErrorEndsAll PROPERTIES LABELS "copos;run"
    TIMEOUT 60 PASS_REGULAR_EXPRESSION "Fatal error: this error is on purpose")
endif()

# The comparison of a tangent with finite differences, which the programs also have.
copos_benchmark(JacobianCheckTest SUBJECT run PETSC SOURCES run/JacobianCheckTest.cpp)

# Whether the energy blows up after many steps.
copos_benchmark(StabilizedFlowEnergyTest SUBJECT energy PETSC SOURCES
  energy/StabilizedFlowEnergyTest.cpp)
copos_benchmark(CouplingEnergyTest SUBJECT energy SOURCES energy/CouplingEnergyTest.cpp)

# Pointwise kernel of the log-conformation against 60-digit differences of the
# definitions. It needs Eigen and Boost.Multiprecision only.
copos_program(LogConformationTest SOURCES arteries/LogConformationTest.cpp)
add_test(NAME LogConformationTest COMMAND LogConformationTest)
set_tests_properties(LogConformationTest PROPERTIES LABELS "copos;arteries")
copos_benchmark(PlanarLogConformationTest SUBJECT arteries
  SOURCES arteries/PlanarLogConformationTest.cpp)
copos_benchmark(PulsatileInflowTest SUBJECT arteries
  SOURCES arteries/PulsatileInflowTest.cpp)

# Convergence studies of the log-conformation solver in the plane: channel flow
# in space and time, and the Kolmogorov flow. Their headers give the options.
copos_program(test_viscoelastic_implicit PETSC MPI SOURCES
  arteries/test_viscoelastic_implicit.cpp)
copos_program(test_kolmogorov_viscoelastic PETSC MPI SOURCES
  arteries/test_kolmogorov_viscoelastic.cpp)

# The steady channel on two coarse meshes, with a threshold on the observed
# orders. In the control the fluid enters relaxed, and the order of the stress
# has to fall below it. The full studies are run by hand.
if (TARGET test_viscoelastic_implicit)
  set(CHANNEL_STUDY test_viscoelastic_implicit
    -vt_study space -vt_n0 4 -vt_levels 2 -vt_dt0 1 -vt_order_slack 0.1)
  add_test(NAME ViscoelasticChannelTest COMMAND ${CHANNEL_STUDY})
  add_test(NAME ViscoelasticChannelControl
    COMMAND ${CHANNEL_STUDY} -vt_inlet_stress 0)
  set_tests_properties(ViscoelasticChannelTest ViscoelasticChannelControl
    PROPERTIES LABELS "copos;arteries")
  set_tests_properties(ViscoelasticChannelControl
    PROPERTIES PASS_REGULAR_EXPRESSION "Order of sigma L2 is")

  # A pulsatile channel with two time steps shorter than tau_1. In the control the
  # parameter of the pressure gradient has no inertia, and its error does not decay.
  set(PRESSURE_STUDY test_viscoelastic_implicit -vt_study time -vt_wo 5 -vt_n 4
    -vt_steps0 20 -vt_levels 2 -vt_order_slack 0.1)
  add_test(NAME ViscoelasticPressureTest COMMAND ${PRESSURE_STUDY})
  add_test(NAME ViscoelasticPressureControl
    COMMAND ${PRESSURE_STUDY} -vt_pressure_inertia 0)
  set_tests_properties(ViscoelasticPressureTest ViscoelasticPressureControl
    PROPERTIES LABELS "copos;arteries")
  set_tests_properties(ViscoelasticPressureControl
    PROPERTIES PASS_REGULAR_EXPRESSION "Order of p L2 is")

  # A manufactured flow at a low and a high Weissenberg number, on two meshes. In the
  # control the source of psi lacks the upper-convected terms, and no error decays.
  function(copos_manufactured_flow name weissenberg beta)
    set(MANUFACTURED_STUDY test_viscoelastic_implicit -vt_study manufactured
      -vt_lambda ${weissenberg} -vt_beta ${beta} -vt_n0 8 -vt_levels 2 -vt_dt0 0.125
      -vt_order_slack 0.1)
    add_test(NAME ${name}Test COMMAND ${MANUFACTURED_STUDY})
    add_test(NAME ${name}Control COMMAND ${MANUFACTURED_STUDY} -vt_upper_convected 0)
    set_tests_properties(${name}Test ${name}Control PROPERTIES LABELS "copos;arteries")
    set_tests_properties(${name}Control
      PROPERTIES PASS_REGULAR_EXPRESSION "Order of psi L2 is")
  endfunction()
  copos_manufactured_flow(ViscoelasticLowWeissenberg 0.1 0.5)
  copos_manufactured_flow(ViscoelasticHighWeissenberg 100 0.9)

  # The energy of a vortex in a closed box. In the first control the split terms
  # are projected with the parameters of the new step, and the energy grows. In the
  # second one the advection of psi is projected with the new velocity.
  add_test(NAME ViscoelasticEnergyTest
    COMMAND test_viscoelastic_implicit -vt_study energy)
  add_test(NAME ViscoelasticEnergyControl
    COMMAND test_viscoelastic_implicit -vt_study energy -vt_own_parameters 0)
  add_test(NAME ViscoelasticEnergyVelocityControl
    COMMAND test_viscoelastic_implicit -vt_study energy -vt_own_velocity 0)
  set_tests_properties(ViscoelasticEnergyTest ViscoelasticEnergyControl
    ViscoelasticEnergyVelocityControl PROPERTIES LABELS "copos;energy")
  set_tests_properties(ViscoelasticEnergyControl
    PROPERTIES PASS_REGULAR_EXPRESSION "GAINS ENERGY")
  set_tests_properties(ViscoelasticEnergyVelocityControl
    PROPERTIES PASS_REGULAR_EXPRESSION "A TERM GIVES MORE THAN IT KEPT")

  # P2/P1 with BDF2 and BDF3 at Wi = 10: the orders in time, and that of BDF2 in space. In
  # the control all the projections but that of eps(u) are those of the last step.
  set(HIGH_ORDER_STUDY test_viscoelastic_implicit -vt_velocity_degree 2 -vt_lambda 10
    -vt_iterate_projections 0 -vt_order_slack 0.1)
  set(TIME_ORDER_STUDY ${HIGH_ORDER_STUDY} -vt_study manufactured_time -vt_vms_scale 0
    -vt_n 4 -vt_steps0 10 -vt_levels 2 -vt_warm_up 0.5)
  foreach (order 2 3)
    add_test(NAME ViscoelasticOrder${order}Test
      COMMAND ${TIME_ORDER_STUDY} -vt_time_order ${order})
  endforeach()
  add_test(NAME ViscoelasticOrder3Control
    COMMAND ${TIME_ORDER_STUDY} -vt_time_order 3 -vt_extrapolate 8)
  set_tests_properties(ViscoelasticOrder3Control
    PROPERTIES PASS_REGULAR_EXPRESSION "Order of p L2 is")
  # The order in space needs psi of degree two: with degree one the stress cannot follow
  # the gradient of the velocity on these meshes.
  set(TAYLOR_HOOD_STUDY ${HIGH_ORDER_STUDY} -vt_study manufactured -vt_time_order 2
    -vt_n0 4 -vt_levels 2 -vt_dt0 0.1 -vt_step_ratio 2)
  add_test(NAME ViscoelasticTaylorHoodTest
    COMMAND ${TAYLOR_HOOD_STUDY} -vt_stress_degree 2)
  add_test(NAME ViscoelasticTaylorHoodControl
    COMMAND ${TAYLOR_HOOD_STUDY} -vt_stress_degree 1)
  set_tests_properties(ViscoelasticTaylorHoodControl
    PROPERTIES PASS_REGULAR_EXPRESSION "Order of sigma L2 is")
  # The energy of BDF2, with the projections of the new time and with extrapolated ones.
  add_test(NAME ViscoelasticSecondOrderEnergyTest COMMAND test_viscoelastic_implicit
    -vt_study energy -vt_time_order 2 -vt_velocity_degree 2)
  add_test(NAME ViscoelasticSecondOrderEnergyControl COMMAND test_viscoelastic_implicit
    -vt_study energy -vt_time_order 2 -vt_velocity_degree 2 -vt_iterate_projections 0)
  set_tests_properties(ViscoelasticOrder2Test ViscoelasticOrder3Test
    ViscoelasticOrder3Control ViscoelasticTaylorHoodTest ViscoelasticTaylorHoodControl
    PROPERTIES LABELS "copos;arteries")
  set_tests_properties(ViscoelasticSecondOrderEnergyTest
    ViscoelasticSecondOrderEnergyControl PROPERTIES LABELS "copos;energy")
  set_tests_properties(ViscoelasticSecondOrderEnergyControl
    PROPERTIES PASS_REGULAR_EXPRESSION "GAINS ENERGY")
endif()

# The Kolmogorov flow from rest to its laminar fixed point, with one forcing period
# in the box and on two processes, which share the periodic pairs. In the control
# the run ends before the polymer is stretched.
if (TARGET test_kolmogorov_viscoelastic)
  set(KOLMOGOROV_STUDY ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
    $<TARGET_FILE:test_kolmogorov_viscoelastic> -kf_L 1 -kf_n 16 -kf_dt 1
    -kf_steady_tol 1e-4 -kf_max_error 0.04)
  add_test(NAME ViscoelasticKolmogorovTest COMMAND ${KOLMOGOROV_STUDY})
  add_test(NAME ViscoelasticKolmogorovControl COMMAND ${KOLMOGOROV_STUDY} -kf_T 1)
  set_tests_properties(ViscoelasticKolmogorovTest ViscoelasticKolmogorovControl
    PROPERTIES LABELS "copos;arteries" PROCESSORS 2)
  set_tests_properties(ViscoelasticKolmogorovControl
    PROPERTIES PASS_REGULAR_EXPRESSION "the distance is above")
endif()

# The solvers themselves, run and compared by a script.
find_package(Python3 COMPONENTS Interpreter)
if (Python3_FOUND)
  # The two programs of the ventricular wall against each other.
  add_test(NAME PoroelasticWallPrograms COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/ventricle/wall_programs.py
    $<TARGET_FILE:PoroelasticWall_Layers> $<TARGET_FILE:PoroelasticWall_Radial>)
  set_tests_properties(PoroelasticWallPrograms PROPERTIES LABELS "copos;ventricle")
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import h5py, numpy"
    RESULT_VARIABLE COPOS_H5PY_MISSING OUTPUT_QUIET ERROR_QUIET)
endif()
if (Python3_FOUND AND NOT COPOS_H5PY_MISSING)
  # copos_solver_test(<name> <subject> <script> <solver> [<option>...])
  function(copos_solver_test name subject script solver)
    if (TARGET ${solver})
      add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/${subject}/${script}.py
        $<TARGET_FILE:${solver}> ${CMAKE_CURRENT_BINARY_DIR}/${name} ${ARGN})
      set_tests_properties(${name} PROPERTIES LABELS "copos;${subject}"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endif()
  endfunction()

  # The plane atrium: its energy under a pressure that reverses, and the stress of a
  # developed channel. In the first control the fluid that enters is not damped, and
  # the second one compares with another relaxation time.
  function(copos_solver_energy name)
    copos_solver_test(${name} energy plane_atrium_energy ${ARGN})
  endfunction()
  function(copos_solver_channel name)
    copos_solver_test(${name} atrium plane_atrium_channel ${ARGN})
  endfunction()
  copos_solver_energy(PlaneAtriumEnergy LeftAtrium2D)
  copos_solver_energy(PlaneAtriumViscousEnergy LeftAtrium2D_viscous)
  copos_solver_energy(PlaneAtriumLogarithmicEnergy LeftAtrium2D_viscous_logarithmic)
  copos_solver_energy(PlaneAtriumImplicitEnergy
    LeftAtrium2D_viscous_logarithmic_implicit)
  copos_solver_energy(PlaneAtriumEnergyControl LeftAtrium2D -la2d_backflow_scale 0)
  if (TEST PlaneAtriumEnergyControl)
    set_tests_properties(PlaneAtriumEnergyControl
      PROPERTIES PASS_REGULAR_EXPRESSION "GAINS ENERGY")
  endif()
  # A negative drop makes the fluid leave through the veins.
  copos_solver_channel(PlaneAtriumViscousChannel LeftAtrium2D_viscous
    --lambda 0.004 --epsilon 0)
  copos_solver_channel(PlaneAtriumLogarithmicChannel LeftAtrium2D_viscous_logarithmic)
  copos_solver_channel(PlaneAtriumImplicitChannel
    LeftAtrium2D_viscous_logarithmic_implicit)
  copos_solver_channel(PlaneAtriumImplicitReversedChannel
    LeftAtrium2D_viscous_logarithmic_implicit --drop -2.4)
  copos_solver_channel(PlaneAtriumChannelControl
    LeftAtrium2D_viscous_logarithmic_implicit --exact-lambda 0.04)
  if (TEST PlaneAtriumChannelControl)
    set_tests_properties(PlaneAtriumChannelControl
      PROPERTIES PASS_REGULAR_EXPRESSION "THE STRESS IS WRONG")
  endif()

  # The device programs in a round tube, against its exact flows. Each run also compares
  # itself with another fluid, the control, which must be over the limit.
  # copos_device_tube(<name> <solver> <case> [<key>=<value>...])
  function(copos_device_tube name solver)
    copos_solver_test(${name} atrium device_tube ${solver} ${ARGN})
    if (TEST ${name})
      set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "OMP_PROC_BIND=false")
    endif()
  endfunction()
  copos_device_tube(AtriumFlow_tube KokkosAtriumFlowPETSc newtonian)
  copos_device_tube(AtriumFlow_tubeWomersley KokkosAtriumFlowPETSc womersley)
  copos_device_tube(AtriumRheology_tubeCY KokkosAtriumRheologyPETSc carreau_yasuda)
  copos_device_tube(AtriumRheology_tubeWallControl KokkosAtriumRheologyPETSc
    carreau_yasuda wall_shear=gradient)
  if (TEST AtriumRheology_tubeWallControl)
    set_tests_properties(AtriumRheology_tubeWallControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL wall shear")
  endif()
  copos_device_tube(PTAGX_tubeCY KokkosAtriumThrombosisPETSc carreau_yasuda
    species=0 cycle_out=run.cycle replay_every=1)
  copos_device_tube(PTAGX_tubeMembrane KokkosAtriumThrombosisPETSc carreau_yasuda
    species=0 cycle_out=run.cycle replay_every=1 wall=membrane order=1 wall_support=1e7)
  # The region of the wall indices as a file of vertices (region_file) against the same
  # sphere. Its controls, half of the vertices and a point off the mesh, are in the script.
  copos_solver_test(PTAGX_tubeRegionFile atrium device_region KokkosAtriumThrombosisPETSc)
  if (TEST PTAGX_tubeRegionFile)
    set_property(TEST PTAGX_tubeRegionFile APPEND PROPERTY ENVIRONMENT "OMP_PROC_BIND=false")
  endif()
  copos_device_tube(AtriumRheology_tubeOldroyd KokkosAtriumRheologyPETSc oldroyd)
  copos_device_tube(AtriumRheology_tubeWomersley KokkosAtriumRheologyPETSc womersley_bdf2)
  copos_device_tube(AtriumRheology_tubeOldroydWomersley KokkosAtriumRheologyPETSc
    oldroyd_womersley)

  # The exact pulsatile flow of a pipe with BDF2, of a Newtonian fluid and of an
  # Oldroyd-B one. The controls run with BDF1 and compare the second fluid with the
  # solution of the first one.
  function(copos_solver_womersley name)
    copos_solver_test(${name} arteries axisymmetric_womersley
      ArterialLesionAxi_viscous_logarithmic_implicit ${ARGN})
  endfunction()
  copos_solver_womersley(AxisymmetricWomersleyTest)
  copos_solver_womersley(AxisymmetricWomersleyControl -al_time_order 1)
  copos_solver_womersley(AxisymmetricOldroydTest --deborah 0.3)
  copos_solver_womersley(AxisymmetricOldroydControl --deborah 0.3 --exact-deborah 0)
  if (TEST AxisymmetricWomersleyControl)
    set_tests_properties(AxisymmetricWomersleyControl AxisymmetricOldroydControl
      PROPERTIES PASS_REGULAR_EXPRESSION "THE FLOW IS WRONG")
  endif()

  # The same in a channel, with an Oldroyd-B fluid and BDF2. The control compares with
  # the Newtonian solution.
  copos_solver_test(PlaneWomersleyTest arteries plane_womersley
    ArterialLesion2D_viscous_logarithmic_implicit)
  copos_solver_test(PlaneWomersleyControl arteries plane_womersley
    ArterialLesion2D_viscous_logarithmic_implicit --exact-deborah 0)
  if (TEST PlaneWomersleyControl)
    set_tests_properties(PlaneWomersleyControl
      PROPERTIES PASS_REGULAR_EXPRESSION "THE FLOW IS WRONG")
  endif()

  # The wall stress of the axisymmetric arteries with BDF2 and a viscosity that
  # depends on the shear rate. The control takes the viscosity of the velocity that
  # advects the next step.
  copos_solver_test(AxisymmetricWallViscosityTest arteries axisymmetric_wall_viscosity
    ArterialLesionAxi_viscous_logarithmic_implicit)
  copos_solver_test(AxisymmetricWallViscosityControl arteries
    axisymmetric_wall_viscosity ArterialLesionAxi_viscous_logarithmic_implicit
    --extrapolated)
  if (TEST AxisymmetricWallViscosityControl)
    set_tests_properties(AxisymmetricWallViscosityControl
      PROPERTIES PASS_REGULAR_EXPRESSION "THE VISCOSITY OF THE WALL IS WRONG")
  endif()

  # The drag of a cylinder in a channel, in a creeping flow of an Oldroyd-B fluid,
  # against the published one. The fluid of the control is an sPTT one.
  copos_solver_test(ConfinedCylinderTest arteries confined_cylinder
    ArterialLesion2D_viscous_logarithmic_implicit --cycles 2)
  copos_solver_test(ConfinedCylinderControl arteries confined_cylinder
    ArterialLesion2D_viscous_logarithmic_implicit --cycles 2 -al_ptt_epsilon 0.1)
  if (TEST ConfinedCylinderControl)
    set_tests_properties(ConfinedCylinderControl
      PROPERTIES PASS_REGULAR_EXPRESSION "THE DRAG IS WRONG")
  endif()

  set(ARTERY ArterialLesion3D_viscous_logarithmic_implicit)
  # The artery in three dimensions against the exact flows of an Oldroyd-B fluid in a
  # tube: Poiseuille and a pulsatile one. Each run also compares itself with the flow of
  # two other fluids, which must be over the limit. In the control the polymer enters
  # relaxed, the default of the program, and is still developing where it is compared. It
  # starts relaxed too, but the error is about the same after four cycles.
  copos_solver_test(ArteryTubeSteady arteries lesion3d_tube ${ARTERY} steady)
  copos_solver_test(ArteryTubePulsatile arteries lesion3d_tube ${ARTERY} pulsatile)
  copos_solver_test(ArteryTubeControl arteries lesion3d_tube ${ARTERY} pulsatile
    -al_inlet_pulsatile_conformation 0)
  if (TEST ArteryTubeControl)
    set_tests_properties(ArteryTubeControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL normal stress")
  endif()

  set(ARTERY_MESH ${CMAKE_CURRENT_BINARY_DIR}/Artery.mesh)
  if (TARGET ${ARTERY} OR TARGET Pathlines3D)
    add_test(NAME ArteryMesh COMMAND ${Python3_EXECUTABLE}
      ${PROJECT_SOURCE_DIR}/copos/solvers/arteries/cpu/${ARTERY}/verification/make_check_mesh.py
      ${ARTERY_MESH})
    set_tests_properties(ArteryMesh PROPERTIES LABELS "copos;arteries"
      FIXTURES_SETUP ArteryMesh)
  endif()

  # The Jacobian of the artery in three dimensions against finite differences, in
  # each formulation. The control drops the second derivative of the exponential.
  if (TARGET ${ARTERY})
    # copos_artery_jacobian(<name> [<option>...])
    function(copos_artery_jacobian name)
      set(output ${CMAKE_CURRENT_BINARY_DIR}/${name}/case)
      add_test(NAME ${name} COMMAND ${ARTERY} -al_mesh ${ARTERY_MESH}
        -al_xdmf ${output} -al_csv ${output}.csv
        -al_fluid gsptt -al_eta_p 0.0068 -al_ptt_epsilon 0.5 -al_lambda 0.114
        -al_inlet_developed_conformation 1 -al_re 600 -al_wo 5.5
        -al_steps_per_cycle 20 -al_time_order 2 -al_psi_order 2
        -al_jacobian_check 2 -al_jacobian_perturbation 0.3 ${ARGN})
      set_tests_properties(${name} PROPERTIES LABELS "copos;arteries"
        FIXTURES_REQUIRED ArteryMesh
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endfunction()
    copos_artery_jacobian(ArteryJacobian)
    copos_artery_jacobian(ArteryJacobianExp -al_formulation exp)
    copos_artery_jacobian(ArteryJacobianPsi -al_formulation psi)
    copos_artery_jacobian(ArteryJacobianOwens -al_fluid owens)
    copos_artery_jacobian(ArteryJacobianControl -al_newton_d2 0)
    set_tests_properties(ArteryJacobianControl
      PROPERTIES PASS_REGULAR_EXPRESSION "verdict: INCONSISTENT")

    # The wall shear with one and with two processes. In the control the run of two
    # has another Reynolds number.
    set(WALL_SHEAR ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/arteries/wall_shear_processes.py
      ${MPIEXEC_EXECUTABLE} $<TARGET_FILE:${ARTERY}> ${ARTERY_MESH}
      ${CMAKE_CURRENT_BINARY_DIR})
    add_test(NAME ArteryWallShearTest COMMAND ${WALL_SHEAR}/ArteryWallShearTest)
    add_test(NAME ArteryWallShearControl
      COMMAND ${WALL_SHEAR}/ArteryWallShearControl -al_re 100)
    set_tests_properties(ArteryWallShearTest ArteryWallShearControl PROPERTIES
      LABELS "copos;arteries" FIXTURES_REQUIRED ArteryMesh
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    set_tests_properties(ArteryWallShearControl
      PROPERTIES PASS_REGULAR_EXPRESSION "DEPENDS ON THE PROCESSES")
  endif()

  # Trajectories with a known residence. The control takes one sub-step per snapshot
  # interval.
  if (TARGET Pathlines3D)
    set(PATHLINES ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/transport/pathlines_shear.py
      $<TARGET_FILE:Pathlines3D> ${ARTERY_MESH} ${CMAKE_CURRENT_BINARY_DIR})
    add_test(NAME PathlinesShearTest COMMAND ${PATHLINES}/PathlinesShearTest)
    add_test(NAME PathlinesShearControl
      COMMAND ${PATHLINES}/PathlinesShearControl -pl_substeps 1)
    set_tests_properties(PathlinesShearTest PathlinesShearControl PROPERTIES
      LABELS "copos;transport" FIXTURES_REQUIRED ArteryMesh
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    set_tests_properties(PathlinesShearControl PROPERTIES
      PASS_REGULAR_EXPRESSION "THE RESIDENCE IS WRONG")
  endif()

  # copos_coronary_tube(<name> <solver> <p1p1 or p2p1> [<option>...])
  # Blood and wall of a small tube: the meshes stay together, the volume follows the
  # flow and the pressures of the outlets do not oscillate.
  function(copos_coronary_tube name solver variant)
    if (TARGET ${solver})
      add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/fsi/coronary_tube.py
        $<TARGET_FILE:${solver}> ${CMAKE_CURRENT_BINARY_DIR}/${name} ${variant} ${ARGN})
      set_tests_properties(${name} PROPERTIES LABELS "copos;fsi"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endif()
  endfunction()
  copos_coronary_tube(CoronaryTubeP1P1 CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq p1p1)
  copos_coronary_tube(CoronaryTubeP2P1 CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1)
  copos_coronary_tube(CoronaryTubeSecondOrder CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    -coronary_time_order 2)
  copos_coronary_tube(CoronaryTubeIterated CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    -coronary_time_order 2 -coronary_convection iterated)
  copos_coronary_tube(CoronaryTubeAitken CoronaryArtery_FSI_Explicit_PETSc_MPI p2p1)
  # Without relaxation and with six exchanges in each step, several times less blood goes
  # through the wall with Theta than with Robin, which is the control of the limit.
  copos_coronary_tube(CoronaryTubeTheta CoronaryArtery_FSI_Theta_PETSc_Seq p1p1
    --volume 0.05)
  copos_coronary_tube(CoronaryTubeThetaP2P1 CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    --volume 0.05 -coronary_coupling theta)
  copos_coronary_tube(CoronaryTubeThetaAitken CoronaryArtery_FSI_Explicit_PETSc_MPI p2p1
    --volume 0.05 -coronary_coupling theta)
  # With the two sides in agreement, the error of the volume is small.
  copos_coronary_tube(CoronaryTubeVolume CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq p1p1
    --steps 3 --volume 1e-2 -coronary_coupling_iterations 40 -coronary_coupling_tolerance 0)
  # Every node of the wall of this tube has a prescribed transmural coordinate, and the
  # multigrid needs at least one that is free.
  set(COPOS_POROELASTIC_TUBE p1p1 --steps 3 --volume 1e-2 --no-heart
    -coronary_prestress_ramp_steps 1 -coronary_aux_pc_type jacobi)
  copos_coronary_tube(CoronaryTubePoroelasticSerial CoronaryArtery_Explicit_PoroElastic
    ${COPOS_POROELASTIC_TUBE} -coronary_coupling_iterations 40)
  copos_coronary_tube(CoronaryTubePoroelastic CoronaryArtery_Explicit_PoroElastic_MPI
    ${COPOS_POROELASTIC_TUBE} -coronary_coupling_iterations 40)
  copos_coronary_tube(CoronaryTubePoroelasticSerialTheta CoronaryArtery_Explicit_PoroElastic
    ${COPOS_POROELASTIC_TUBE} -coronary_coupling_iterations 40 -coronary_coupling theta)
  copos_coronary_tube(CoronaryTubePoroelasticTheta CoronaryArtery_Explicit_PoroElastic_MPI
    ${COPOS_POROELASTIC_TUBE} -coronary_coupling_iterations 40 -coronary_coupling theta)
  # The exchanges end by their tolerance, after so few that the volume is not checked: the
  # mesh of the blood must be on the wall that the step keeps.
  copos_coronary_tube(CoronaryTubePoroelasticSerialTolerance
    CoronaryArtery_Explicit_PoroElastic ${COPOS_POROELASTIC_TUBE} --volume 1
    -coronary_coupling_iterations 40 -coronary_coupling_tolerance 1e-4)
  copos_coronary_tube(CoronaryTubeMonolithic CoronaryArtery_Monolithic_PoroElastic_MPI
    ${COPOS_POROELASTIC_TUBE} --gap 1e-3 -coronary_geometry_iterations 8
    -coronary_geometry_rtol 1e-6)
  # The first step starts from the equilibrium of the prestress, also when the contact
  # with the heart is measured from the position at rest and holds the wall before the
  # first step. The heart of the control moves in that step, and its force is about a
  # tenth of the one that a prestress without the contact leaves.
  set(COPOS_RESTING_CONTACT --start 1e-6 --no-heart -coronary_subtract_heart_offset 0)
  copos_coronary_tube(CoronaryTubeStartP1P1 CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 ${COPOS_RESTING_CONTACT} -coronary_heart_disp_scale 0)
  copos_coronary_tube(CoronaryTubeStartP2P1 CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    ${COPOS_RESTING_CONTACT} -coronary_heart_disp_scale 0)
  copos_coronary_tube(CoronaryTubeStartControl CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 ${COPOS_RESTING_CONTACT})
  # The exchanges of these programs also end by their tolerance, in every step here. The
  # mesh of the blood must be on the wall that the step keeps. The volume is not checked,
  # as in CoronaryTubePoroelasticSerialTolerance.
  set(COPOS_TOLERANCE_END --volume 1 -coronary_coupling_iterations 40
    -coronary_coupling_tolerance 1e-4)
  copos_coronary_tube(CoronaryTubeToleranceP1P1 CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 ${COPOS_TOLERANCE_END})
  copos_coronary_tube(CoronaryTubeToleranceP2P1 CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    ${COPOS_TOLERANCE_END})
  copos_coronary_tube(CoronaryTubeToleranceTheta CoronaryArtery_FSI_Theta_PETSc_Seq p1p1
    ${COPOS_TOLERANCE_END})
  copos_coronary_tube(CoronaryTubeToleranceAitken CoronaryArtery_FSI_Explicit_PETSc_MPI
    p2p1 ${COPOS_TOLERANCE_END})
  # The tangent of the wall against finite differences, inside each program. A state a
  # tenth away is the control: the program stops if its tangent also fits.
  copos_coronary_tube(CoronaryJacobianP1P1 CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 -copos_jacobian_check 3)
  copos_coronary_tube(CoronaryJacobianP2P1 CoronaryArtery_FSI_Explicit_PETSc_Seq p2p1
    -copos_jacobian_check 3)
  copos_coronary_tube(CoronaryJacobianSecondOrder CoronaryArtery_FSI_Explicit_PETSc_Seq
    p2p1 -copos_jacobian_check 3 -coronary_time_order 2)
  copos_coronary_tube(CoronaryJacobianMPI CoronaryArtery_FSI_Explicit_PETSc_MPI p2p1
    -copos_jacobian_check 3)
  # This wall starts in equilibrium: in the first solves it moves too little.
  copos_coronary_tube(CoronaryJacobianPoroelasticSerial
    CoronaryArtery_Explicit_PoroElastic ${COPOS_POROELASTIC_TUBE} -copos_jacobian_check 20
    -coronary_coupling_iterations 40)
  copos_coronary_tube(CoronaryJacobianPoroelastic CoronaryArtery_Explicit_PoroElastic_MPI
    ${COPOS_POROELASTIC_TUBE} -copos_jacobian_check 20 -coronary_coupling_iterations 40)
  # Controls: Robin with the limit of Theta, one exchange of data per step, a heart that pulls, outlets without implicit
  # resistance and a Newton iteration that is not enough.
  copos_coronary_tube(CoronaryTubeThetaControl CoronaryArtery_FSI_Theta_PETSc_Seq p1p1
    --volume 0.05 -coronary_coupling robin)
  copos_coronary_tube(CoronaryTubeVolumeControl CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 -coronary_coupling_iterations 1)
  copos_coronary_tube(CoronaryTubeHeartControl CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq
    p1p1 -coronary_coupling_iterations 1 -coronary_heart_disp_scale -1)
  copos_coronary_tube(CoronaryTubeOutletControl CoronaryArtery_FSI_Explicit_PETSc_Seq
    p2p1 -coronary_coupling_iterations 1 -coronary_outlet_resistance_scale 0)
  copos_coronary_tube(CoronaryTubeNewtonControl CoronaryArtery_FSI_Explicit_PETSc_Seq
    p2p1 -snes_max_it 1)
  # Atrium with a wall extruded from its surface, in a small chamber. The control has a
  # coefficient so small that the two velocities stay apart.
  if (TARGET AtriumFSI_Theta_PETSc_MPI)
    foreach(case "" Beat Parallel Robin Jacobian Control)
      set(options "")
      if (case STREQUAL Parallel)
        set(options --launcher
          "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
      elseif (case STREQUAL Beat)
        set(options --steps 170 --volume 0.1 -atrium_dt 5e-3)
      elseif (case STREQUAL Robin)
        set(options --volume 0.1 -atrium_coupling robin)
      elseif (case STREQUAL Jacobian)
        set(options -copos_jacobian_check 3)
      elseif (case STREQUAL Control)
        set(options -atrium_robin_gamma 0.05)
      endif()
      add_test(NAME AtriumChamber${case} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/fsi/atrium_chamber.py
        $<TARGET_FILE:AtriumFSI_Theta_PETSc_MPI>
        ${CMAKE_CURRENT_BINARY_DIR}/AtriumChamber${case} ${options})
      set_tests_properties(AtriumChamber${case} PROPERTIES LABELS "copos;fsi"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    set_tests_properties(AtriumChamberControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL error of the volume")
  endif()
  if (TEST CoronaryTubeVolumeControl)
    set_tests_properties(CoronaryTubeVolumeControl CoronaryTubeThetaControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL error of the volume")
    set_tests_properties(CoronaryTubeHeartControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL approach of the wall")
    set_tests_properties(CoronaryTubeOutletControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL part of the pressure changes")
    set_tests_properties(CoronaryTubeNewtonControl
      PROPERTIES PASS_REGULAR_EXPRESSION "prestress of the wall stopped")
    set_tests_properties(CoronaryTubeStartControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL residual of the wall at the start")
  endif()
else()
  message(STATUS "COPOS: no h5py, so the whole solvers are not tested")
endif()

# The numbers of the plot scripts, against exact values.
if (Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import matplotlib.pyplot, pandas"
    RESULT_VARIABLE COPOS_PLOTS_MISSING OUTPUT_QUIET ERROR_QUIET)
  if (NOT COPOS_PLOTS_MISSING)
    add_test(NAME PlotScripts COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_plots.py)
    set_tests_properties(PlotScripts PROPERTIES LABELS copos)
  else()
    message(STATUS "COPOS: no matplotlib or pandas, so the plot scripts are not tested")
  endif()
endif()

# These programs are small too.
foreach (name LogConformationTest ViscoelasticChannelTest ViscoelasticChannelControl
    ViscoelasticPressureTest ViscoelasticPressureControl ViscoelasticLowWeissenbergTest
    ViscoelasticLowWeissenbergControl ViscoelasticHighWeissenbergTest
    ViscoelasticHighWeissenbergControl ViscoelasticEnergyTest
    ViscoelasticEnergyControl ViscoelasticEnergyVelocityControl
    ViscoelasticOrder2Test ViscoelasticOrder3Test ViscoelasticOrder3Control
    ViscoelasticTaylorHoodTest ViscoelasticTaylorHoodControl
    ViscoelasticSecondOrderEnergyTest ViscoelasticSecondOrderEnergyControl
    ViscoelasticKolmogorovTest ViscoelasticKolmogorovControl)
  if (TEST ${name})
    set_tests_properties(${name} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
endforeach()

# copos_device_test(<name> <subject> <target>)
#
# Registers a check of the device solvers under the label "copos".
function(copos_device_test name subject target)
  add_test(NAME ${name} COMMAND ${target})
  set_tests_properties(${name} PROPERTIES LABELS "copos;${subject}"
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
endfunction()

if (RODIN_BUILD_COPOS_TESTS)
  # Checks of PTAGX-c on the CPU. The tests compile the solver's own pieces
  # (ptagx/*.inc) with Kokkos stubbed out by a serial loop, so they need
  # neither a device nor Rodin and run in about a second.
  foreach(check formulation chem film mesh residence distal e1 v24 indices
      column column3d layer)
    add_executable(TestPTAGX_${check} test_${check}.cpp $<TARGET_OBJECTS:CoposBanner>)
    target_include_directories(TestPTAGX_${check} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    copos_device_test(PTAGX_${check} transport TestPTAGX_${check})
  endforeach()

  # Material functions and local updates of the viscoelastic blood
  # (rheology/owens.inc), on the CPU as those above.
  add_executable(TestAtriumRheology_owens test_owens.cpp $<TARGET_OBJECTS:CoposBanner>)
  target_include_directories(TestAtriumRheology_owens PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  copos_device_test(AtriumRheology_owens flow TestAtriumRheology_owens)

  # Checks of the wall of the atrial FSI (fsi/*.inc), on the CPU as those above:
  # the membrane law, and the fibres and the prestress, which need Eigen.
  foreach(check membrane wall)
    add_executable(TestAtriumFSI_${check} test_${check}.cpp $<TARGET_OBJECTS:CoposBanner>)
    target_include_directories(TestAtriumFSI_${check} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    copos_device_test(AtriumFSI_${check} fsi TestAtriumFSI_${check})
  endforeach()
  target_link_libraries(TestAtriumFSI_wall PRIVATE Eigen3::Eigen)

  # Checks of the electromechanics of the wall (electromechanics/*.inc), on the CPU as
  # those above, against the active law of Rodin.
  add_executable(TestAtriumElectromechanics_wall test_electromechanics.cpp
    $<TARGET_OBJECTS:CoposBanner>)
  target_include_directories(TestAtriumElectromechanics_wall
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  copos_link(TestAtriumElectromechanics_wall)
  copos_device_test(AtriumElectromechanics_wall solid TestAtriumElectromechanics_wall)
endif()

# The column_g6 closure on a real mesh of the atrium, without flow and on the CPU:
#   PTAGXColumnAtrium Coarse.mesh [seconds] [out.csv]
# It is not a test, because it needs the mesh in resources/examples/Heart/Atrium.
copos_program(PTAGXColumnAtrium SOURCES column_atrium.cpp)
target_include_directories(PTAGXColumnAtrium PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# Graded remeshing of the atrium towards the appendage, to a target cell count.
# Needs MMG but not the device.
if (TARGET Rodin::MMG)
  copos_program(KokkosAtriumRemesh SOURCES atrium_remesh.cpp)
  target_link_libraries(KokkosAtriumRemesh PUBLIC Rodin::MMG)
endif()

if (NOT RODIN_USE_KOKKOS)
  return()
endif()

# copos_device_program(<name> <source> [<library>...])
function(copos_device_program name source)
  add_executable(${name} ${source} $<TARGET_OBJECTS:CoposBanner>)
  copos_link(${name})
  target_link_libraries(${name} PUBLIC Rodin::Kokkos::Kernels ${ARGN})
endfunction()

copos_device_program(KokkosAtriumFlow AtriumFlow.cpp)

# The wall alone: eikonal activation, active stress and a cavity with its circulation.
copos_device_program(KokkosAtriumElectromechanics AtriumElectromechanics.cpp)

if (RODIN_BUILD_COPOS_TESTS)
  # The program itself on a sphere with two openings (test_electromechanics_run.py):
  # the energy and the blood of a contraction. In the control the wall has no
  # contractility, and must not contract.
  find_package(Python3 COMPONENTS Interpreter)
  if (Python3_FOUND)
    # copos_electromechanics_test(<name> [<key>=<value>...])
    function(copos_electromechanics_test name)
      add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_electromechanics_run.py
        $<TARGET_FILE:KokkosAtriumElectromechanics>
        ${CMAKE_CURRENT_BINARY_DIR}/${name} ${ARGN})
      set_tests_properties(${name} PROPERTIES LABELS "copos;solid"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
    endfunction()
    copos_electromechanics_test(AtriumElectromechanics_run)
    copos_electromechanics_test(AtriumElectromechanics_runControl contractility=0)
    set_tests_properties(AtriumElectromechanics_runControl
      PROPERTIES PASS_REGULAR_EXPRESSION "FAIL the wall contracts")
  endif()
endif()

if (TARGET Rodin::Kokkos::PETSc)
  # The same solver on the PETSc Kokkos path: COO assembly into a PETSc matrix
  # of the Kokkos type and an iterative KSP on the device.
  copos_device_program(KokkosAtriumFlowPETSc AtriumFlow.cpp Rodin::Kokkos::PETSc)
  target_compile_definitions(KokkosAtriumFlowPETSc PRIVATE RODIN_ATRIUM_PETSC)

  # Newtonian, Carreau-Yasuda and Owens (log-conformation) blood, PETSc only.
  copos_device_program(KokkosAtriumRheologyPETSc AtriumRheology.cpp Rodin::Kokkos::PETSc)

  # The same fluids carrying the reduced coagulation model PTAGX-c: the flow of
  # one cycle is stored and replayed while the species run with their own time
  # step, so minutes of blood cost no linear system at all.
  copos_device_program(KokkosAtriumThrombosisPETSc AtriumThrombosis.cpp
    Rodin::Kokkos::PETSc)

  if (RODIN_BUILD_COPOS_TESTS)
    # The species stage of the solver itself, with the real Kokkos, on a box.
    copos_device_program(TestPTAGXSpeciesKokkos test_species_kokkos.cpp
      Rodin::Kokkos::PETSc)
    copos_device_test(PTAGX_species_kokkos transport TestPTAGXSpeciesKokkos)

    # The moving wall of the solver with the real Kokkos: the flow kernel on a
    # moving mesh, the velocity stored for the species and the wall terms.
    copos_device_program(TestAtriumFSI_ale test_ale.cpp Rodin::Kokkos::PETSc)
    copos_device_test(AtriumFSI_ale fsi TestAtriumFSI_ale)

    # The flow programs themselves in a small box (test_flow.py): the fused assembly
    # against the generic one, and the two linear solvers against each other. With a
    # loose tolerance, the control, the two solvers do not agree.
    find_package(Python3 COMPONENTS Interpreter)
    if (Python3_FOUND)
      # copos_flow_test(<name> <target> [<key>=<value>...])
      function(copos_flow_test name target)
        add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE}
          ${CMAKE_CURRENT_SOURCE_DIR}/test_flow.py $<TARGET_FILE:${target}>
          ${CMAKE_CURRENT_BINARY_DIR}/${name} ${ARGN})
        set_tests_properties(${name} PROPERTIES LABELS "copos;flow"
          ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
      endfunction()
      copos_flow_test(AtriumFlow_box KokkosAtriumFlowPETSc)
      copos_flow_test(AtriumFlow_boxControl KokkosAtriumFlowPETSc tolerance=1e-2)
      copos_flow_test(AtriumRheology_boxCY KokkosAtriumRheologyPETSc fluid=CY)
      copos_flow_test(AtriumRheology_boxVE KokkosAtriumRheologyPETSc fluid=VE)
      set_tests_properties(AtriumFlow_boxControl
        PROPERTIES PASS_REGULAR_EXPRESSION "FAIL Jacobi against Schur")
    endif()
  endif()
endif()

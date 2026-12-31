# Artery with an aneurysm with the blood on the device (Kokkos): the fused assembly
# and the fluids of the device solvers of the atrium (solvers/atrium/gpu), on a mesh
# that follows the wall of include/Copos/Aneurysm, which is solved on the host. The
# conditions are those of the device programs of the atrium that solve with PETSc.
if (NOT RODIN_USE_KOKKOS OR NOT TARGET Rodin::Kokkos::PETSc)
  return()
endif()

# Each stage is its own small translation unit: none includes the variational layer
# of Rodin, and the compiler of the device takes them one at a time.
add_library(AneurysmDevice STATIC
  BloodMesh.cpp BloodState.cpp FlowSystem.cpp FlowSolver.cpp MeshMover.cpp
  BloodRheology.cpp BloodSums.cpp Simulation.cpp)
copos_link(AneurysmDevice)
target_link_libraries(AneurysmDevice
  PUBLIC Rodin::Kokkos::Kernels Rodin::Kokkos::PETSc Eigen3::Eigen)
target_include_directories(AneurysmDevice
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/copos/solvers/atrium/gpu)
find_package(OpenMP QUIET)
if (OpenMP_CXX_FOUND)
  target_link_libraries(AneurysmDevice PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(KokkosAneurysmFSI AneurysmFSI.cpp $<TARGET_OBJECTS:CoposBanner>)
target_link_libraries(KokkosAneurysmFSI PRIVATE AneurysmDevice)

if (NOT RODIN_BUILD_COPOS_TESTS)
  return()
endif()

# copos_aneurysm_device_test(<name> <mesh>)
#
# A check of the device program, each one with a control that must fail inside it.
# The checks run the program itself on a coarse mesh and write into the build tree. More
# arguments make one test of each of them, which the executable takes as a third one.
function(copos_aneurysm_device_test name mesh)
  add_executable(TestAneurysmDevice_${name} test_${name}.cpp
    $<TARGET_OBJECTS:CoposBanner>)
  target_link_libraries(TestAneurysmDevice_${name} PRIVATE AneurysmDevice)
  set(cases ${ARGN})
  if (NOT cases)
    set(cases "all")
  endif()
  foreach(case ${cases})
    set(test ${name})
    if (NOT case STREQUAL "all")
      set(test ${name}_${case})
    endif()
    add_test(NAME AneurysmDevice_${test}
      COMMAND TestAneurysmDevice_${name} ${COPOS_ANEURYSM_MESHES}/${mesh}.mesh
        ${CMAKE_CURRENT_BINARY_DIR}/results_${test} ${case})
    set_tests_properties(AneurysmDevice_${test} PROPERTIES
      LABELS "copos;aneurysm;device" TIMEOUT 600
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
  endforeach()
endfunction()

copos_aneurysm_device_test(rest bif_h090)
copos_aneurysm_device_test(robin bif_h090)
copos_aneurysm_device_test(translation bif_h090)
copos_aneurysm_device_test(energy bif_h090 N CY VE)
copos_aneurysm_device_test(wave tube_h080)
copos_aneurysm_device_test(elastic tube_h080)
copos_aneurysm_device_test(preload bif_h090)

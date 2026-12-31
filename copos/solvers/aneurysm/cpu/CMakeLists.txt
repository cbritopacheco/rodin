# Artery with an aneurysm on the CPU: the blood of Copos (degree one with orthogonal
# subscales on a moving mesh) coupled with Robin conditions to the wall of
# include/Copos/Aneurysm, on one process.
if (NOT RODIN_USE_PETSC)
  return()
endif()

# The blood is one heavy translation unit; the time loop and the elastic stress are
# light, and the checks only link them.
add_library(AneurysmBlood STATIC Blood.cpp Run.cpp BloodElasticity.cpp
  BloodShear.cpp)
copos_link(AneurysmBlood PETSC)
target_link_libraries(AneurysmBlood PUBLIC Eigen3::Eigen)
find_package(OpenMP QUIET)
if (OpenMP_CXX_FOUND)
  target_link_libraries(AneurysmBlood PUBLIC OpenMP::OpenMP_CXX)
endif()

copos_program(AneurysmFSI PETSC SOURCES AneurysmFSI.cpp)
target_link_libraries(AneurysmFSI PRIVATE AneurysmBlood)

# The checks of the program: one executable, and one test per check. Each one runs
# the whole program on the coarsest meshes, bif_h090 and tube_h080, with one thread.
if (RODIN_BUILD_COPOS_TESTS)
  add_executable(TestAneurysmFSI test_fsi.cpp test_rest.cpp test_energy.cpp
    test_wave.cpp test_tube.cpp test_laws.cpp test_elastic.cpp
    $<TARGET_OBJECTS:CoposBanner>)
  target_link_libraries(TestAneurysmFSI PRIVATE AneurysmBlood)
  foreach(check rest motion energy coupling wave tube laws elastic owens limit)
    add_test(NAME AneurysmFSI_${check}
      COMMAND TestAneurysmFSI ${check} ${COPOS_ANEURYSM_MESHES}
        ${CMAKE_CURRENT_BINARY_DIR}/checks)
    set_tests_properties(AneurysmFSI_${check} PROPERTIES LABELS "copos;aneurysm"
      TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
  endforeach()
endif()

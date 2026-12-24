# Manufactured benchmarks of COPOS. Each one states what it proves and carries
# a negative control: see copos/benchmarks/README.md.
#
#   ctest --test-dir <build>/copos -L copos

# copos_benchmark(<name> SUBJECT <subject> [PETSC] [MPI] [PROCESSES <n>...]
#   SOURCES <source>...)
#
# PROCESSES adds one more run for each given number of processes.
function(copos_benchmark name)
  cmake_parse_arguments(ARG "PETSC;MPI" "SUBJECT" "PROCESSES;SOURCES" ${ARGN})
  copos_program(${name} ${ARGN})
  if (TARGET ${name})
    target_link_libraries(${name} PUBLIC GTest::gtest)
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES LABELS "copos;${ARG_SUBJECT}")
    foreach(np ${ARG_PROCESSES})
      add_test(NAME ${name}_np${np}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
          $<TARGET_FILE:${name}>)
      set_tests_properties(${name}_np${np} PROPERTIES
        LABELS "copos;${ARG_SUBJECT}")
    endforeach()
  endif()
endfunction()

copos_benchmark(BackflowTest SUBJECT flow SOURCES flow/BackflowTest.cpp)
copos_benchmark(StabilizedFlowTest SUBJECT flow PETSC SOURCES flow/StabilizedFlowTest.cpp)
copos_benchmark(MovingMeshTest SUBJECT fsi PETSC SOURCES fsi/MovingMeshTest.cpp)
copos_benchmark(SubscaleRecursionTest SUBJECT fsi PETSC MPI PROCESSES 2
  SOURCES fsi/SubscaleRecursionTest.cpp)

# Pointwise kernel of the log-conformation against 60-digit differences of the
# definitions. It needs Eigen and Boost.Multiprecision only.
copos_program(LogConformationTest SOURCES arteries/LogConformationTest.cpp)
add_test(NAME LogConformationTest COMMAND LogConformationTest)
set_tests_properties(LogConformationTest PROPERTIES LABELS "copos;arteries")

# Convergence studies of the log-conformation solver in the plane: channel flow
# in space and time, and the Kolmogorov flow. They are run by hand; their
# headers give the options.
copos_program(test_viscoelastic_implicit PETSC MPI SOURCES
  arteries/test_viscoelastic_implicit.cpp)
copos_program(test_kolmogorov_viscoelastic PETSC MPI SOURCES
  arteries/test_kolmogorov_viscoelastic.cpp)

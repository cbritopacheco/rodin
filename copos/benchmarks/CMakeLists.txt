# Manufactured benchmarks of COPOS. Each one states what it proves and carries
# a negative control: see copos/benchmarks/README.md.
#
#   ctest --test-dir <build>/copos -L copos

# copos_benchmark(<name> SUBJECT <subject> [PETSC] [MPI] SOURCES <source>...)
function(copos_benchmark name)
  cmake_parse_arguments(ARG "PETSC;MPI" "SUBJECT" "SOURCES" ${ARGN})
  copos_program(${name} ${ARGN})
  if (TARGET ${name})
    target_link_libraries(${name} PUBLIC GTest::gtest)
    add_test(NAME ${name} COMMAND ${name})
    # The problems are small: threads only make them wait for each other.
    set_tests_properties(${name} PROPERTIES LABELS "copos;${ARG_SUBJECT}"
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
endfunction()

copos_benchmark(BackflowTest SUBJECT flow SOURCES flow/BackflowTest.cpp)
copos_benchmark(StabilizedFlowTest SUBJECT flow PETSC SOURCES flow/StabilizedFlowTest.cpp)
copos_benchmark(WallRecoveryTest SUBJECT flow SOURCES flow/WallRecoveryTest.cpp)
copos_benchmark(ExactFlowTest SUBJECT flow PETSC SOURCES flow/ExactFlowTest.cpp)
copos_benchmark(GeneralizedNewtonianTest SUBJECT flow PETSC SOURCES
  flow/GeneralizedNewtonianTest.cpp)
copos_benchmark(ScalarTransportTest SUBJECT transport SOURCES
  transport/ScalarTransportTest.cpp)
copos_benchmark(CirculationTest SUBJECT ventricle SOURCES ventricle/CirculationTest.cpp)
copos_benchmark(ThickSphereTest SUBJECT ventricle SOURCES ventricle/ThickSphereTest.cpp)

# Whether the energy blows up after many steps.
copos_benchmark(StabilizedFlowEnergyTest SUBJECT energy PETSC SOURCES
  energy/StabilizedFlowEnergyTest.cpp)
copos_benchmark(CouplingEnergyTest SUBJECT energy SOURCES energy/CouplingEnergyTest.cpp)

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

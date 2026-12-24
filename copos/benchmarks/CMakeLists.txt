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
    set_tests_properties(${name} PROPERTIES LABELS "copos;${ARG_SUBJECT}")
  endif()
endfunction()

copos_benchmark(BackflowTest SUBJECT flow SOURCES flow/BackflowTest.cpp)
copos_benchmark(StabilizedFlowTest SUBJECT flow PETSC SOURCES flow/StabilizedFlowTest.cpp)
copos_benchmark(OrthogonalProjectionTest SUBJECT flow PETSC SOURCES
  flow/OrthogonalProjectionTest.cpp)
copos_benchmark(ResidenceTimeTest SUBJECT transport
  SOURCES transport/ResidenceTimeTest.cpp)

# Pointwise kernel of the log-conformation against 60-digit differences of the
# definitions. It needs Eigen and Boost.Multiprecision only.
copos_program(LogConformationTest SOURCES arteries/LogConformationTest.cpp)
add_test(NAME LogConformationTest COMMAND LogConformationTest)
set_tests_properties(LogConformationTest PROPERTIES LABELS "copos;arteries")
copos_benchmark(PlanarLogConformationTest SUBJECT arteries
  SOURCES arteries/PlanarLogConformationTest.cpp)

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

  # The energy of a vortex in a closed box. In the control the split terms are
  # projected with the parameters of the new step, and the energy grows.
  add_test(NAME ViscoelasticEnergyTest
    COMMAND test_viscoelastic_implicit -vt_study energy)
  add_test(NAME ViscoelasticEnergyControl
    COMMAND test_viscoelastic_implicit -vt_study energy -vt_own_parameters 0)
  set_tests_properties(ViscoelasticEnergyTest ViscoelasticEnergyControl
    PROPERTIES LABELS "copos;energy")
  set_tests_properties(ViscoelasticEnergyControl
    PROPERTIES PASS_REGULAR_EXPRESSION "GAINS ENERGY")
endif()

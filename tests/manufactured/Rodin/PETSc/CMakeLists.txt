add_executable(RodinManufacturedPETScPoisson Poisson.cpp)
target_link_libraries(RodinManufacturedPETScPoisson
  PUBLIC
  GTest::gtest
  Rodin::Geometry
  Rodin::Variational
  Rodin::PETSc)
add_test(
  NAME RodinManufacturedPETScPoisson
  COMMAND $<TARGET_FILE:RodinManufacturedPETScPoisson>
)
set_tests_properties(RodinManufacturedPETScPoisson PROPERTIES
  LABELS "manufactured;petsc"
)
rodin_suppress_external_mpi_lsan_for_test(RodinManufacturedPETScPoisson)

add_executable(RodinManufacturedPETScTargetedAssemblyTest TargetedAssemblyTest.cpp)
target_link_libraries(RodinManufacturedPETScTargetedAssemblyTest
  PUBLIC
  GTest::gtest
  Rodin::Geometry
  Rodin::Variational
  Rodin::PETSc)
add_test(
  NAME RodinManufacturedPETScTargetedAssemblyTest
  COMMAND $<TARGET_FILE:RodinManufacturedPETScTargetedAssemblyTest>
)
set_tests_properties(RodinManufacturedPETScTargetedAssemblyTest PROPERTIES
  LABELS "manufactured;petsc"
)
rodin_suppress_external_mpi_lsan_for_test(RodinManufacturedPETScTargetedAssemblyTest)

add_executable(RodinManufacturedPETScReferenceALEFluidTest ReferenceALEFluidTest.cpp)
target_include_directories(RodinManufacturedPETScReferenceALEFluidTest
  PRIVATE
  ${PROJECT_SOURCE_DIR}/examples/PETSc/PDEs)
target_link_libraries(RodinManufacturedPETScReferenceALEFluidTest
  PUBLIC
  GTest::gtest
  Rodin::Geometry
  Rodin::Variational
  Rodin::Solid
  Rodin::Solver
  Rodin::PETSc)
add_test(
  NAME RodinManufacturedPETScReferenceALEFluidTest
  COMMAND $<TARGET_FILE:RodinManufacturedPETScReferenceALEFluidTest>
)
set_tests_properties(RodinManufacturedPETScReferenceALEFluidTest PROPERTIES
  LABELS "manufactured;petsc"
)
rodin_suppress_external_mpi_lsan_for_test(RodinManufacturedPETScReferenceALEFluidTest)

add_executable(RodinManufacturedPETScStabilizedFlowTest StabilizedFlowTest.cpp)
target_include_directories(RodinManufacturedPETScStabilizedFlowTest
  PRIVATE
  ${PROJECT_SOURCE_DIR}/examples/Heart/CoronaryArtery)
target_link_libraries(RodinManufacturedPETScStabilizedFlowTest
  PUBLIC
  GTest::gtest
  Rodin::Geometry
  Rodin::Variational
  Rodin::Solver
  Rodin::PETSc)
add_test(
  NAME RodinManufacturedPETScStabilizedFlowTest
  COMMAND $<TARGET_FILE:RodinManufacturedPETScStabilizedFlowTest>
)
set_tests_properties(RodinManufacturedPETScStabilizedFlowTest PROPERTIES
  LABELS "manufactured;petsc"
)
rodin_suppress_external_mpi_lsan_for_test(RodinManufacturedPETScStabilizedFlowTest)

if (RODIN_USE_MPI)
  add_subdirectory(MPI)
endif()

add_executable(RodinAdaptationDeformationMapTest DeformationMapTest.cpp)
target_link_libraries(RodinAdaptationDeformationMapTest
  PUBLIC GTest::gtest GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationDeformationMapTest PROPERTIES LABELS unit)

add_executable(RodinAdaptationCellDeformationTest CellDeformationTest.cpp)
target_link_libraries(RodinAdaptationCellDeformationTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Variational)
rodin_discover_tests(RodinAdaptationCellDeformationTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinAdaptationSWIFTHingeStateTest
  SWIFTHingeStateTest.cpp)
target_link_libraries(RodinAdaptationSWIFTHingeStateTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTHingeStateTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinAdaptationSWIFTLossTest SWIFTLossTest.cpp)
target_link_libraries(RodinAdaptationSWIFTLossTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTLossTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinAdaptationSWIFTSolverTest SWIFTSolverTest.cpp)
add_executable(RodinAdaptationSWIFTAdaptTest SWIFTAdaptTest.cpp)
target_link_libraries(RodinAdaptationSWIFTAdaptTest
  PUBLIC GTest::gtest GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTAdaptTest PROPERTIES LABELS unit)

add_executable(RodinAdaptationSWIFTExampleParametersTest SWIFTExampleParametersTest.cpp)
target_link_libraries(RodinAdaptationSWIFTExampleParametersTest
  PUBLIC GTest::gtest GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTExampleParametersTest PROPERTIES LABELS unit)

add_executable(RodinAdaptationSWIFTRegularityMetricTest SWIFTRegularityMetricTest.cpp)
add_executable(RodinAdaptationSWIFTDirectionalNewtonTest SWIFTDirectionalNewtonTest.cpp)
target_link_libraries(RodinAdaptationSWIFTDirectionalNewtonTest
  PUBLIC GTest::gtest GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTDirectionalNewtonTest PROPERTIES LABELS unit)
target_link_libraries(RodinAdaptationSWIFTRegularityMetricTest
  PUBLIC GTest::gtest GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTRegularityMetricTest PROPERTIES LABELS unit)
target_link_libraries(RodinAdaptationSWIFTSolverTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTSolverTest
  PROPERTIES
    LABELS unit
)

if(TARGET SWIFT_ReconstructionP1)
  add_executable(RodinAdaptationSWIFTOutputTest SWIFTOutputTest.cpp)
  target_link_libraries(RodinAdaptationSWIFTOutputTest
    PRIVATE GTest::gtest GTest::gtest_main Rodin::IO)
  foreach(degree IN ITEMS 1 2 3)
    add_dependencies(RodinAdaptationSWIFTOutputTest SWIFT_ReconstructionP${degree})
    foreach(dimension IN ITEMS 2 3)
      # At n=4, h=1/3: retain physical smoothing 0.008 (2D) or 0.004 (3D).
      if(dimension EQUAL 2)
        set(classification_smoothing 0.024)
      else()
        set(classification_smoothing 0.012)
      endif()
      set(output_dir "${CMAKE_CURRENT_BINARY_DIR}/swift-output-p${degree}-d${dimension}")
      file(MAKE_DIRECTORY "${output_dir}")
      # The fixture producer belongs to this test group even though its source
      # is also a runnable example. Include it in build and runtime inventories.
      set_property(TARGET SWIFT_ReconstructionP${degree} PROPERTY
        RODIN_TEST_OWNER "tests/unit/Rodin/Adaptation")
      set_property(TARGET SWIFT_ReconstructionP${degree} PROPERTY
        RODIN_TEST_PROFILES unit)
      set(fixture "SWIFT.Output.P${degree}.D${dimension}")
      add_test(NAME ${fixture}.Generate
        COMMAND $<TARGET_FILE:SWIFT_ReconstructionP${degree}>
          --n=4 --dimension=${dimension} --convergence-iterations-outer=1
          --classification-fidelity=1 --classification-smoothing=${classification_smoothing}
          --output=${output_dir}/reconstruction)
      set_tests_properties(${fixture}.Generate PROPERTIES
        LABELS unit FIXTURES_SETUP ${fixture} TIMEOUT 120
        PASS_REGULAR_EXPRESSION "MinSTCut classification: [1-9][0-9]* solid cells, [1-9][0-9]* fluid cells, [1-9][0-9]* interface facets"
        WORKING_DIRECTORY "${output_dir}"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
      add_test(NAME ${fixture}.Verify COMMAND RodinAdaptationSWIFTOutputTest)
      set_tests_properties(${fixture}.Verify PROPERTIES
        LABELS unit FIXTURES_REQUIRED ${fixture}
        ENVIRONMENT "SWIFT_OUTPUT=${output_dir}/reconstruction;SWIFT_DIMENSION=${dimension}")
    endforeach()
  endforeach()
endif()

add_executable(RodinAdaptationSWIFTReportTest SWIFTReportTest.cpp)
target_link_libraries(RodinAdaptationSWIFTReportTest PRIVATE
  GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTReportTest PROPERTIES LABELS unit)

add_executable(RodinAdaptationSWIFTLinearSolverTest SWIFTLinearSolverTest.cpp)
target_link_libraries(RodinAdaptationSWIFTLinearSolverTest PRIVATE
  GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTLinearSolverTest PROPERTIES LABELS unit)

add_executable(RodinAdaptationSWIFTFittingCoefficientTest SWIFTFittingCoefficientTest.cpp)
target_link_libraries(RodinAdaptationSWIFTFittingCoefficientTest
  PRIVATE GTest::gtest_main Rodin::Adaptation)
rodin_discover_tests(RodinAdaptationSWIFTFittingCoefficientTest PROPERTIES LABELS unit)

# Math module tests

add_executable(RodinMathSpatialMatrixVectorTest SpatialMatrixVectorTest.cpp)
target_link_libraries(RodinMathSpatialMatrixVectorTest
  PRIVATE GTest::gtest GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialMatrixVectorTest PROPERTIES LABELS unit)

add_executable(RodinMathSpatialTensorTest SpatialTensorTest.cpp)
target_link_libraries(RodinMathSpatialTensorTest
  PRIVATE GTest::gtest GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialTensorTest PROPERTIES LABELS unit)

add_executable(RodinMathSpatialScalarProductTest SpatialScalarProductTest.cpp)
target_link_libraries(RodinMathSpatialScalarProductTest
  PRIVATE GTest::gtest GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialScalarProductTest PROPERTIES LABELS unit)

add_executable(RodinMathMatrixTest MatrixTest.cpp)
target_link_libraries(RodinMathMatrixTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathMatrixTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathVectorTest VectorTest.cpp)
target_link_libraries(RodinMathVectorTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathVectorTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathSparseMatrixTest SparseMatrixTest.cpp)
target_link_libraries(RodinMathSparseMatrixTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathSparseMatrixTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathCommonTest CommonTest.cpp)
target_link_libraries(RodinMathCommonTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathCommonTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathConstantsTest ConstantsTest.cpp)
target_link_libraries(RodinMathConstantsTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathConstantsTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathUnitTest UnitTest.cpp)
target_link_libraries(RodinMathUnitTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathUnitTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathRadTest RadTest.cpp)
target_link_libraries(RodinMathRadTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathRadTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathTraitsTest TraitsTest.cpp)
target_link_libraries(RodinMathTraitsTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathTraitsTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathLinearSystemTest LinearSystemTest.cpp)
target_link_libraries(RodinMathLinearSystemTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathLinearSystemTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathNewtonRaphsonTest NewtonRaphsonTest.cpp)
target_link_libraries(RodinMathNewtonRaphsonTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathNewtonRaphsonTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathRungeKuttaTest RungeKuttaTest.cpp)
target_link_libraries(RodinMathRungeKuttaTest
  PUBLIC
  GTest::gtest
  GTest::gtest_main
  Rodin::Math)
rodin_discover_tests(RodinMathRungeKuttaTest
  PROPERTIES
    LABELS unit
)

add_executable(RodinMathSpatialBoundaryTest SpatialBoundaryTest.cpp)
target_link_libraries(RodinMathSpatialBoundaryTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialBoundaryTest PROPERTIES LABELS unit)

add_executable(RodinMathSpatialEigenInteropTest SpatialEigenInteropTest.cpp)
target_link_libraries(RodinMathSpatialEigenInteropTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialEigenInteropTest PROPERTIES LABELS unit)

add_executable(RodinMathSparseEliminationTest SparseEliminationTest.cpp)
target_link_libraries(RodinMathSparseEliminationTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSparseEliminationTest PROPERTIES LABELS unit TIMEOUT 120)

add_executable(RodinMathSpatialComplexTest SpatialComplexTest.cpp)
target_link_libraries(RodinMathSpatialComplexTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathSpatialComplexTest PROPERTIES LABELS unit)

add_executable(RodinMathVectorContractTest VectorContractTest.cpp)
target_link_libraries(RodinMathVectorContractTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathVectorContractTest PROPERTIES LABELS unit)

add_executable(RodinMathMatrixContractTest MatrixContractTest.cpp)
target_link_libraries(RodinMathMatrixContractTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathMatrixContractTest PROPERTIES LABELS unit)

add_executable(RodinMathBackwardDifferencesTest BackwardDifferencesTest.cpp)
target_link_libraries(RodinMathBackwardDifferencesTest PRIVATE GTest::gtest_main Rodin::Math)
rodin_discover_tests(RodinMathBackwardDifferencesTest PROPERTIES LABELS unit)

add_executable(RodinKokkosSWIFTLossTest LossTest.cpp ../Main.cpp)
target_link_libraries(RodinKokkosSWIFTLossTest PRIVATE GTest::gtest Rodin::Kokkos)
rodin_discover_tests(RodinKokkosSWIFTLossTest
  DISCOVERY_MODE PRE_TEST PROPERTIES LABELS unit TIMEOUT 120)

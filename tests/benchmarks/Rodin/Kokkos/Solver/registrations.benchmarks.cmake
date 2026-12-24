rodin_register_benchmark(RodinKokkosBiCGSTABBenchmarks
  PATH Rodin/Kokkos/Solver/BiCGSTAB
  DESCRIPTION "${CMAKE_CURRENT_LIST_DIR}/RodinKokkosBiCGSTABBenchmarks.html"
  FORMAT googlecpp PROFILE regular METRIC real_time RANKS 1
  CASE_BATCH 256)

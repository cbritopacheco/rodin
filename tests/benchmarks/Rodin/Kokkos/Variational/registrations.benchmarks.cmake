rodin_register_benchmark(RodinKokkosInternalVirtualWorkBenchmarks
  PATH Rodin/Kokkos/Variational/InternalVirtualWork
  DESCRIPTION "${CMAKE_CURRENT_LIST_DIR}/RodinKokkosInternalVirtualWorkBenchmarks.html"
  FORMAT googlecpp PROFILE regular METRIC real_time RANKS 1
  CASE_BATCH 256)

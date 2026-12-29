add_executable(RodinKokkosInternalVirtualWorkBenchmarks EXCLUDE_FROM_ALL
  InternalVirtualWork.cpp)
target_link_libraries(RodinKokkosInternalVirtualWorkBenchmarks PRIVATE
  Rodin::Kokkos Rodin::Solid Rodin::Variational Rodin::Assembly benchmark::benchmark)

include(registrations.benchmarks.cmake)

add_executable(RodinKokkosBiCGSTABBenchmarks EXCLUDE_FROM_ALL BiCGSTAB.cpp)
target_link_libraries(RodinKokkosBiCGSTABBenchmarks PRIVATE
  Rodin::Kokkos Rodin::Variational Rodin::Solver Rodin::Assembly benchmark::benchmark)

include(registrations.benchmarks.cmake)

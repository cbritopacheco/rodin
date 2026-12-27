# COPOS: the cardiovascular solvers built on Rodin. See copos/README.md.

# Every program of COPOS is built into one folder.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/copos/bin)

# Headers shared by the solvers: "Copos/<subject>/<name>.h", and the general
# ALE kernels of the examples, "PETSc/PDEs/<name>.h".
add_library(Copos INTERFACE)
add_library(Copos::Copos ALIAS Copos)
target_include_directories(Copos INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${PROJECT_SOURCE_DIR}/examples)
target_link_libraries(Copos INTERFACE
  Rodin::Heart
  Rodin::Solid
  Rodin::Variational
  Rodin::Assembly
  Rodin::Solver
  Rodin::Geometry
  Rodin::IO
  Rodin::Alert)

# copos_link(<target> [PETSC] [MPI])
#
# Links COPOS and the backends: PETSC adds Rodin::PETSc; MPI adds Rodin::MPI
# and the partitioner.
function(copos_link target)
  cmake_parse_arguments(ARG "PETSC;MPI" "" "" ${ARGN})
  target_link_libraries(${target} PUBLIC Copos::Copos)
  if (ARG_PETSC)
    target_link_libraries(${target} PUBLIC Rodin::PETSc)
  endif()
  if (ARG_MPI)
    target_link_libraries(${target} PUBLIC Rodin::MPI)
    if (RODIN_USE_SCOTCH)
      target_link_libraries(${target} PUBLIC Rodin::Scotch)
    endif()
  endif()
endfunction()

# The banner is an object that every program contains, and it shows itself.
add_library(CoposBanner OBJECT run/Banner.cpp)
add_custom_target(CoposRevision
  COMMAND ${CMAKE_COMMAND} -DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}
    -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/run/Revision.h
    -P ${CMAKE_CURRENT_SOURCE_DIR}/run/Revision.cmake
  BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/run/Revision.h
  COMMENT "Looking up the revision of COPOS")
add_dependencies(CoposBanner CoposRevision)
target_include_directories(CoposBanner PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/run)

# copos_program(<name> [PETSC] [MPI] SOURCES <source>...)
#
# Adds a program with the banner, or nothing when the build lacks a backend it asks for.
function(copos_program name)
  cmake_parse_arguments(ARG "PETSC;MPI" "" "SOURCES" ${ARGN})
  if ((ARG_PETSC AND NOT RODIN_USE_PETSC) OR (ARG_MPI AND NOT RODIN_USE_MPI))
    return()
  endif()
  set(backends)
  foreach(backend PETSC MPI)
    if (ARG_${backend})
      list(APPEND backends ${backend})
    endif()
  endforeach()
  add_executable(${name} ${ARG_SOURCES} $<TARGET_OBJECTS:CoposBanner>)
  copos_link(${name} ${backends})
endfunction()

if (RODIN_BUILD_COPOS_TESTS)
  enable_testing()
  if (NOT TARGET GTest::gtest)
    rodin_add_googletest()
  endif()
endif()
add_subdirectory(solvers)
# After the solvers: some benchmarks run them whole.
if (RODIN_BUILD_COPOS_TESTS)
  add_subdirectory(benchmarks)
endif()

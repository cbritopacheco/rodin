if (NOT (RODIN_USE_PETSC AND RODIN_USE_MPI AND RODIN_USE_SCOTCH))
  return()
endif()

# Passive atrial wall inflated by a follower pulmonary-venous pressure.
# Reuses the Atrium wall data (ProblemData: wedge checks and harmonic fibers).
add_executable(AtriumShell AtriumShell.cpp)
target_link_libraries(AtriumShell PRIVATE AtriumSolid)

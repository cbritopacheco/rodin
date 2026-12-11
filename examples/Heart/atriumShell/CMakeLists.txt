if (NOT (RODIN_USE_PETSC AND RODIN_USE_MPI AND RODIN_USE_SCOTCH))
  return()
endif()

# Electromechanics of the left atrial wall in the stabilized u-p and u-p-S
# formulations, coupled to the lumped pulmonary veins, mitral valve and left
# ventricle. The wall data (wedge checks, fibers) and the ventricle are those
# of the Atrium example; the activation is eikonal or the plane wave of Atrium.
add_library(AtriumShellModel STATIC
  Parameters.cpp Activation.cpp Wall.cpp Cavity.cpp Circulation.cpp Newton.cpp)
target_include_directories(AtriumShellModel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(AtriumShellModel PUBLIC AtriumSolid AtriumFluid Rodin::Heart Rodin::Eikonal)

add_executable(AtriumShellUP UP.cpp)
target_link_libraries(AtriumShellUP PRIVATE AtriumShellModel)

add_executable(AtriumShellUPS UPS.cpp)
target_link_libraries(AtriumShellUPS PRIVATE AtriumShellModel)

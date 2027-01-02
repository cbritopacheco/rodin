foreach(degree IN ITEMS 1 2 3)
  add_executable(SWIFT_ReconstructionP${degree} Reconstruction.cpp)
  target_compile_definitions(SWIFT_ReconstructionP${degree}
    PRIVATE RODIN_SWIFT_RECONSTRUCTION_DEGREE=${degree})
  target_link_libraries(SWIFT_ReconstructionP${degree}
    PRIVATE Rodin::Geometry Rodin::Solver Rodin::Variational)
endforeach()

add_subdirectory(Witness)

add_executable(SWIFT_BackgroundFitting BackgroundFitting.cpp)
target_link_libraries(SWIFT_BackgroundFitting
  PRIVATE Rodin::Geometry Rodin::Solver Rodin::Variational Rodin::MMG)

add_executable(SWIFT_InterfaceFitting InterfaceFitting.cpp)
target_link_libraries(SWIFT_InterfaceFitting
  PRIVATE Rodin::Geometry Rodin::Solver Rodin::Variational)

add_executable(SWIFT_ConormalSphere ConormalSphere.cpp)
target_link_libraries(SWIFT_ConormalSphere PRIVATE Rodin::Geometry Rodin::QF)

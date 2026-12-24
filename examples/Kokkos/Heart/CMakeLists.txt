# Checks of PTAGX-c on the CPU. The tests compile the solver's own pieces
# (ptagx/*.inc) with Kokkos stubbed out by a serial loop, so they need
# neither a device nor Rodin and run in about a second.
foreach(check formulation chem film mesh residence distal e1 v24 indices)
  add_executable(TestPTAGX_${check} test_${check}.cpp)
  target_include_directories(TestPTAGX_${check} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME PTAGX_${check} COMMAND TestPTAGX_${check})
endforeach()

# Material functions and local updates of the viscoelastic blood
# (rheology/owens.inc), on the CPU as those above.
add_executable(TestAtriumRheology_owens test_owens.cpp)
target_include_directories(TestAtriumRheology_owens PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
add_test(NAME AtriumRheology_owens COMMAND TestAtriumRheology_owens)

# Checks of the wall of the atrial FSI (fsi/*.inc), on the CPU as those above:
# the membrane law, and the fibres and the prestress, which need Eigen.
foreach(check membrane wall)
  add_executable(TestAtriumFSI_${check} test_${check}.cpp)
  target_include_directories(TestAtriumFSI_${check} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME AtriumFSI_${check} COMMAND TestAtriumFSI_${check})
endforeach()
target_link_libraries(TestAtriumFSI_wall PRIVATE Eigen3::Eigen)

add_executable(KokkosAtriumFlow AtriumFlow.cpp)
target_link_libraries(KokkosAtriumFlow
  PUBLIC
  Rodin::Kokkos::Kernels
  Rodin::Heart
  Rodin::Solver
  Rodin::Geometry
  Rodin::Assembly
  Rodin::Variational
  Rodin::IO
  )

# The same example on the PETSc Kokkos path: COO assembly into a PETSc matrix
# of the Kokkos type and an iterative KSP on the device.
if (TARGET Rodin::Kokkos::PETSc)
  add_executable(KokkosAtriumFlowPETSc AtriumFlow.cpp)
  target_compile_definitions(KokkosAtriumFlowPETSc PRIVATE RODIN_ATRIUM_PETSC)
  target_link_libraries(KokkosAtriumFlowPETSc
    PUBLIC
    Rodin::Kokkos::PETSc
    Rodin::Kokkos::Kernels
    Rodin::Heart
    Rodin::Solver
    Rodin::Geometry
    Rodin::Assembly
    Rodin::Variational
    Rodin::IO
    )

  # Newtonian, Carreau-Yasuda and Owens (log-conformation) blood, PETSc only.
  add_executable(KokkosAtriumRheologyPETSc AtriumRheology.cpp)
  target_link_libraries(KokkosAtriumRheologyPETSc
    PUBLIC
    Rodin::Kokkos::PETSc
    Rodin::Kokkos::Kernels
    Rodin::Heart
    Rodin::Solver
    Rodin::Geometry
    Rodin::Assembly
    Rodin::Variational
    Rodin::IO
    )

  # The same fluids carrying the reduced coagulation model PTAGX-c: the flow of
  # one cycle is stored and replayed while the species run with their own time
  # step, so minutes of blood cost no linear system at all.
  add_executable(KokkosAtriumThrombosisPETSc AtriumThrombosis.cpp)
  target_link_libraries(KokkosAtriumThrombosisPETSc
    PUBLIC
    Rodin::Kokkos::PETSc
    Rodin::Kokkos::Kernels
    Rodin::Heart
    Rodin::Solver
    Rodin::Geometry
    Rodin::Assembly
    Rodin::Variational
    Rodin::IO
    )


  # The species stage of the solver itself, with the real Kokkos, on a box.
  add_executable(TestPTAGXSpeciesKokkos test_species_kokkos.cpp)
  target_link_libraries(TestPTAGXSpeciesKokkos
    PUBLIC
    Rodin::Kokkos::PETSc
    Rodin::Kokkos::Kernels
    Rodin::Heart
    Rodin::Solver
    Rodin::Geometry
    Rodin::Assembly
    Rodin::Variational
    Rodin::IO
    )
  add_test(NAME PTAGX_species_kokkos COMMAND TestPTAGXSpeciesKokkos)

  # The moving wall of the solver with the real Kokkos: the flow kernel on a
  # moving mesh, the velocity stored for the species and the wall terms.
  add_executable(TestAtriumFSI_ale test_ale.cpp)
  target_link_libraries(TestAtriumFSI_ale
    PUBLIC
    Rodin::Kokkos::PETSc
    Rodin::Kokkos::Kernels
    Rodin::Heart
    Rodin::Solver
    Rodin::Geometry
    Rodin::Assembly
    Rodin::Variational
    Rodin::IO
    )
  add_test(NAME AtriumFSI_ale COMMAND TestAtriumFSI_ale)

  # Graded remeshing of the atrium towards the appendage, to a target cell
  # count. Needs MMG but not Kokkos, so it builds on any machine.
  if (TARGET Rodin::MMG)
    add_executable(KokkosAtriumRemesh atrium_remesh.cpp)
    target_link_libraries(KokkosAtriumRemesh
      PUBLIC
      Rodin::MMG
      Rodin::Geometry
      Rodin::Variational
      Rodin::IO
      )
  endif()
endif()

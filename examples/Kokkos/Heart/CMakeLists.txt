# The atrial wall of the fluid-structure interaction (fsi/shell.inc) against
# atriumShell, on the host; its argument is AtriumShell_Wedges_1mm.mesh.
find_package(Threads)
add_executable(TestAtriumShell fsi/test_shell.cpp)
target_link_libraries(TestAtriumShell PRIVATE Eigen3::Eigen Threads::Threads)

# Checks of PTAGX-c on the CPU. The tests compile the solver's own pieces
# (ptagx/*.inc) with Kokkos stubbed out by a serial loop, so they need
# neither a device nor Rodin and run in about a second.
foreach(check formulation chem film mesh residence distal e1 v24)
  add_executable(TestPTAGX_${check} test_${check}.cpp)
  target_include_directories(TestPTAGX_${check} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME PTAGX_${check} COMMAND TestPTAGX_${check})
endforeach()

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

  # The device kernels of the fluid-structure interaction (fused assembly on
  # a moving mesh, motion of the mesh, forces on the wall) on a cube, with
  # the few names of Rodin they use stubbed: Kokkos, PETSc and Eigen only.
  add_executable(TestAtriumFSIKernels fsi/test_fsi_kernels.cpp)
  target_link_libraries(TestAtriumFSIKernels PRIVATE Kokkos::kokkos PETSc::PETSc Eigen3::Eigen)
  add_test(NAME Atrium_fsi_kernels COMMAND TestAtriumFSIKernels)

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

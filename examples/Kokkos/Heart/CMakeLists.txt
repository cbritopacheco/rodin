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


  # Standalone checks of the coagulation model and of the residence time. They
  # compile the structs and the kernels of AtriumThrombosis.cpp verbatim
  # (chem_extract.inc, chem_v1_extract.inc, foot_extract.inc,
  # residence_extract.inc) with Kokkos stubbed out by a serial loop, so they
  # need neither a GPU nor Rodin and run in under a second. What they check is
  # the shipped code, not a transcription of it.
  add_executable(TestPTAGXChemistryV21 test_v21.cpp)
  target_include_directories(TestPTAGXChemistryV21 PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_executable(TestPTAGXResidence test_residence.cpp)
  target_include_directories(TestPTAGXResidence PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_executable(TestPTAGXDistal test_distal.cpp)
  target_include_directories(TestPTAGXDistal PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME PTAGXChemistryV21 COMMAND TestPTAGXChemistryV21)
  add_test(NAME PTAGXResidence COMMAND TestPTAGXResidence)
  add_test(NAME PTAGXDistal COMMAND TestPTAGXDistal)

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

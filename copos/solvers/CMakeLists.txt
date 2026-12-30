# Solvers by application and by device: <application>/cpu and <application>/gpu.

# ---- Ventricle, 0D ---------------------------------------------------------
copos_program(CCMLC2014_0D SOURCES ventricle/cpu/CCMLC2014_0D.cpp)
copos_program(PoroelasticSphere_0D SOURCES ventricle/cpu/PoroelasticSphere_0D.cpp)

# ---- Coronary arteries -----------------------------------------------------
# Rigid wall: P2/P1 generalized-Newtonian flow coupled to the 0D ventricle.
copos_program(CoronaryArtery PETSC MPI SOURCES
  coronary/cpu/flow/CoronaryArtery.cpp
  coronary/cpu/flow/CoupledLV0DCoronary3D.cpp)

# Wall alone.
copos_program(CoronarySolid PETSC SOURCES coronary/cpu/solid/CoronarySolid.cpp)
copos_program(CoronaryArterySolid_PETSc_MPI PETSC MPI SOURCES
  coronary/cpu/solid/CoronaryArterySolid_PETSc_MPI.cpp)

# Fluid-structure interaction: monolithic, and Robin-Robin explicit.
foreach(variant PETSc_MPI Explicit_PETSc_MPI)
  copos_program(CoronaryArtery_FSI_${variant} PETSC MPI SOURCES
    coronary/cpu/fsi/CoronaryArtery_FSI_${variant}.cpp)
endforeach()
copos_program(CoronaryArtery_FSI_Explicit_PETSc_Seq PETSC SOURCES
  coronary/cpu/fsi/CoronaryArtery_FSI_Explicit_PETSc_Seq.cpp)
# The same tree with P1/P1 blood, with one program for each coupling.
if (RODIN_USE_PETSC)
  add_library(ExplicitCoronaryArtery STATIC
    coronary/cpu/fsi/ExplicitCoronaryArtery.cpp)
  copos_link(ExplicitCoronaryArtery PETSC)
  foreach(coupling Explicit_P1P1 Theta)
    set(name CoronaryArtery_FSI_${coupling}_PETSc_Seq)
    copos_program(${name} PETSC SOURCES coronary/cpu/fsi/${name}.cpp)
    target_link_libraries(${name} PRIVATE ExplicitCoronaryArtery)
  endforeach()
endif()

# Poroelastic wall in closed loop with the 0D ventricle, and its radial models.
copos_program(PoroelasticWall_Radial SOURCES
  coronary/cpu/poroelastic/PoroelasticWall_Radial.cpp)
copos_program(PoroelasticWall_Layers SOURCES
  coronary/cpu/poroelastic/PoroelasticWall_Layers.cpp)
copos_program(CoronaryArtery_Explicit_PoroElastic PETSC SOURCES
  coronary/cpu/poroelastic/CoronaryArtery_Explicit_PoroElastic.cpp)
foreach(variant Explicit Monolithic)
  copos_program(CoronaryArtery_${variant}_PoroElastic_MPI PETSC MPI SOURCES
    coronary/cpu/poroelastic/CoronaryArtery_${variant}_PoroElastic_MPI.cpp)
endforeach()

# ---- Arteries, viscoelastic flow -------------------------------------------
# The same log-conformation formulation in the plane, in a pipe and on the
# meridian half-plane. The two on a plane mesh share a library.
copos_program(ArterialLesion2D_viscous_logarithmic_implicit PETSC MPI SOURCES
  arteries/cpu/ArterialLesion2D_viscous_logarithmic_implicit.cpp)
foreach(geometry 3D Axi)
  set(name ArterialLesion${geometry}_viscous_logarithmic_implicit)
  copos_program(${name} PETSC MPI SOURCES arteries/cpu/${name}/${name}.cpp)
endforeach()
if (TARGET ArterialLesion2D_viscous_logarithmic_implicit)
  add_library(PlaneArtery STATIC arteries/cpu/PlaneArtery.cpp)
  copos_link(PlaneArtery PETSC MPI)
  foreach(geometry 2D Axi)
    target_link_libraries(ArterialLesion${geometry}_viscous_logarithmic_implicit
      PRIVATE PlaneArtery)
  endforeach()
endif()
copos_program(Pathlines3D PETSC SOURCES arteries/cpu/Pathlines3D/Pathlines3D.cpp)
if (TARGET Pathlines3D)
  target_link_libraries(Pathlines3D PUBLIC Rodin::Location)
endif()

# ---- Species ---------------------------------------------------------------
copos_program(ProteinTest PETSC SOURCES species/cpu/ProteinTest.cpp)

# ---- Atrium ----------------------------------------------------------------
# In the plane, with one program for each fluid: Carreau-Yasuda, and viscoelastic
# blood with the stress as the unknown (viscous), with the exponential of the
# logarithm of the conformation (viscous_logarithmic), and with the logarithm itself
# and Newton (viscous_logarithmic_implicit). They share everything but the fluid.
copos_program(LeftAtrium2D PETSC MPI SOURCES atrium/cpu/LeftAtrium2D.cpp)
if (TARGET LeftAtrium2D)
  add_library(PlaneAtrium STATIC atrium/cpu/PlaneAtrium.cpp
    atrium/cpu/viscoelastic/ViscoelasticPlaneAtrium.cpp
    atrium/cpu/viscoelastic/LogarithmicPlaneAtrium.cpp)
  copos_link(PlaneAtrium PETSC MPI)
  target_link_libraries(LeftAtrium2D PRIVATE PlaneAtrium)
  foreach(variant viscous viscous_logarithmic viscous_logarithmic_implicit)
    copos_program(LeftAtrium2D_${variant} PETSC MPI SOURCES
      atrium/cpu/viscoelastic/LeftAtrium2D_${variant}.cpp)
    target_link_libraries(LeftAtrium2D_${variant} PRIVATE PlaneAtrium)
  endforeach()
endif()

# Atrium in three dimensions with a thick wall, coupled step by step.
copos_program(AtriumFSI_Theta_PETSc_MPI PETSC MPI SOURCES
  atrium/cpu/fsi/AtriumFSI_Theta_PETSc_MPI.cpp)

# Atrium in three dimensions. Its flow step also runs on the device, under
# -atrium_device.
#
# Atrium<1> and Atrium<2> are instantiated in one object library each, and the
# device flow step is spread over several sources, so that the device compiler
# works on ten small units in parallel instead of one: under NVCC the single
# unit took hours. Each source instantiates the members it defines for the
# degree RODIN_EXAMPLES_ATRIUM_K.
copos_program(Atrium PETSC MPI SOURCES atrium/cpu/Atrium.cpp)
if (TARGET Atrium)
  set(units atrium/cpu/AtriumHost.cpp)
  if (TARGET Rodin::Kokkos::MPI AND TARGET Rodin::Kokkos::PETSc)
    foreach(unit Setup Assemble Project Shear)
      list(APPEND units atrium/gpu/AtriumDevice${unit}.cpp)
    endforeach()
  endif()
  foreach(degree 1 2)
    add_library(AtriumP${degree} OBJECT ${units})
    copos_link(AtriumP${degree} PETSC MPI)
    target_compile_definitions(AtriumP${degree}
      PRIVATE RODIN_EXAMPLES_ATRIUM_K=${degree})
    target_link_libraries(Atrium PRIVATE AtriumP${degree})
  endforeach()
  foreach(target Atrium AtriumP1 AtriumP2)
    target_include_directories(${target} PRIVATE atrium/cpu atrium/gpu)
    if (TARGET Rodin::Kokkos::MPI AND TARGET Rodin::Kokkos::PETSc)
      target_link_libraries(${target} PUBLIC Rodin::Kokkos::MPI Rodin::Kokkos::PETSc)
      target_compile_definitions(${target} PRIVATE RODIN_EXAMPLES_ATRIUM_DEVICE)
    endif()
  endforeach()
endif()

# Flow, rheology, thrombosis and wall of the atrium on the device. The checks
# of its pieces run on the CPU and do not need Kokkos.
add_subdirectory(atrium/gpu)

# Artery with an aneurysm: shell wall, preload and Robin-Robin coupling.
add_subdirectory(aneurysm)

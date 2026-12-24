cmake_minimum_required (VERSION 3.16)

cmake_policy(SET CMP0048 NEW)
cmake_policy(SET CMP0054 NEW)
cmake_policy(SET CMP0074 NEW)
cmake_policy(SET CMP0076 NEW)

# Use modern Boost finding mechanism (CMake 3.30+)
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

# Normalize the DESTINATION of install() (CMake 3.31+)
if(POLICY CMP0177)
  cmake_policy(SET CMP0177 NEW)
endif()

# Prohibit in-source builds
if ("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_BINARY_DIR}")
  message(FATAL_ERROR "In-source builds are prohibited.")
endif ("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_BINARY_DIR}")

project(Rodin VERSION 0.0.1 LANGUAGES CXX C)

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
include(RodinUtilities)
include(RodinThirdParty)
include(RodinInstall)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# Compute version components
set(RODIN_VERSION         "${PROJECT_VERSION}")
set(RODIN_VERSION_MAJOR   "${PROJECT_VERSION_MAJOR}")
set(RODIN_VERSION_MINOR   "${PROJECT_VERSION_MINOR}")
set(RODIN_VERSION_PATCH   "${PROJECT_VERSION_PATCH}")

# ---- Define install paths --------------------------------------------------
set(RODIN_INSTALL_BINARY_PATH   ${CMAKE_INSTALL_BINDIR}   CACHE PATH
    "Installation directory for executables")
set(RODIN_INSTALL_LIBRARY_PATH  ${CMAKE_INSTALL_LIBDIR}   CACHE PATH
    "Installation directory for libraries")
set(RODIN_INSTALL_INCLUDE_PATH  ${CMAKE_INSTALL_INCLUDEDIR} CACHE PATH
    "Installation directory for headers")
set(RODIN_INSTALL_SHARE_PATH    ${CMAKE_INSTALL_DATADIR}  CACHE PATH
    "Installation directory for read-only architecture-independent data")

# Compute version code: major * 10000 + minor * 100 + patch
math(EXPR RODIN_VERSION_CODE "${PROJECT_VERSION_MAJOR} * 10000 + ${PROJECT_VERSION_MINOR} * 100 + ${PROJECT_VERSION_PATCH}")
# Pad to 6 digits manually
if(RODIN_VERSION_CODE LESS 10)
  set(RODIN_VERSION_CODE "00000${RODIN_VERSION_CODE}")
elseif(RODIN_VERSION_CODE LESS 100)
  set(RODIN_VERSION_CODE "0000${RODIN_VERSION_CODE}")
elseif(RODIN_VERSION_CODE LESS 1000)
  set(RODIN_VERSION_CODE "000${RODIN_VERSION_CODE}")
elseif(RODIN_VERSION_CODE LESS 10000)
  set(RODIN_VERSION_CODE "00${RODIN_VERSION_CODE}")
elseif(RODIN_VERSION_CODE LESS 100000)
  set(RODIN_VERSION_CODE "0${RODIN_VERSION_CODE}")
endif()


# ---- Options ---------------------------------------------------------------
option(RODIN_BUILD_SRC                "Build the Rodin source code"               ON)
option(RODIN_BUILD_EXAMPLES           "Build the Rodin examples"                  ON)
option(RODIN_BUILD_COPOS              "Build the cardiovascular solvers"          ${RODIN_BUILD_EXAMPLES})
option(RODIN_BUILD_COPOS_TESTS        "Build the manufactured benchmarks of COPOS" OFF)
option(RODIN_BUILD_UNIT_TESTS         "Build Rodin unit tests"                    OFF)
option(RODIN_BUILD_MANUFACTURED_TESTS "Build Rodin manufactured solution tests"   OFF)
option(RODIN_BUILD_CONVERGENCE_TESTS  "Build Rodin numerical convergence tests"    OFF)
option(RODIN_BUILD_BENCHMARKS         "Build Rodin benchmarks"                    OFF)
option(RODIN_BUILD_DOC                "Build the Rodin documentation"             OFF)
option(RODIN_BUILD_TIDY               "Configure the clang-tidy aggregate target" OFF)
option(RODIN_WITH_PY                  "Build Python bindings"                     OFF)
option(RODIN_USE_MCSS                 "Build documentation with m.css"            OFF)
option(RODIN_USE_MPI                  "Use Rodin with MPI support"                OFF)
option(RODIN_USE_KOKKOS               "Use Rodin with Kokkos support"             OFF)
set(RODIN_KOKKOS_INTEGRATION_THREADS 256 CACHE STRING "Maximum threads per Kokkos integration block")
if(NOT RODIN_KOKKOS_INTEGRATION_THREADS MATCHES "^[1-9][0-9]*$")
  message(FATAL_ERROR "RODIN_KOKKOS_INTEGRATION_THREADS must be a positive integer")
endif()
option(RODIN_USE_OPENMP               "Use Rodin with OpenMP support"             OFF)
option(RODIN_USE_UMFPACK              "Use Rodin with UMFPACK support"            OFF)
option(RODIN_USE_PARU                 "Use Rodin with ParU support"               OFF)
option(RODIN_USE_MUMPS                "Use Rodin with MUMPS support"              OFF)
option(RODIN_USE_CUDSS                "Use Rodin with NVIDIA cuDSS support"       OFF)
option(RODIN_USE_ROCSOLVER            "Use Rodin with AMD rocSOLVER support"      OFF)
option(RODIN_USE_HYPRE                "Use Rodin with hypre support"              OFF)
option(RODIN_USE_PASTIX               "Use Rodin with PaStiX support"             OFF)
option(RODIN_USE_KLU                  "Use Rodin with KLU support"                OFF)
option(RODIN_USE_SUPERLU              "Use Rodin with SuperLU support"            OFF)
option(RODIN_USE_SPQR                 "Use Rodin with SPQR support"               OFF)
option(RODIN_USE_CHOLMOD              "Use Rodin with CHOLMOD support"            OFF)
option(RODIN_USE_PARDISO              "Use Rodin with Pardiso support"            OFF)
option(RODIN_USE_APPLE_ACCELERATE     "Use Rodin with Apple Accelerate support"   OFF)
option(RODIN_USE_SCOTCH               "Use Rodin with Scotch support"             OFF)
option(RODIN_USE_PETSC                "Use Rodin with PETSc support"              ON)
option(RODIN_SILENCE_WARNINGS         "Silence warnings outputted by Rodin"       OFF)
option(RODIN_SILENCE_EXCEPTIONS       "Silence exceptions thrown by Rodin"        ON)
option(RODIN_CODE_COVERAGE            "Compile with code coverage flags"          OFF)
option(RODIN_LTO                      "Compile with link time optimization"       OFF)
option(RODIN_FEATURE_SUMMARY          "Print Rodin feature summary"               ON)
option(RODIN_THREAD_SAFE              "Enforces thread-safety."                   OFF)
option(RODIN_MULTITHREADED            "Utilizes multithreading capabalities."     ON)
option(RODIN_USE_ASAN                 "Enable AddressSanitizer"                   OFF)
option(RODIN_USE_UBSAN                "Enable UndefinedBehaviorSanitizer"         OFF)
option(RODIN_USE_TSAN                 "Enable ThreadSanitizer"                    OFF)
option(RODIN_USE_MSAN                 "Enable MemorySanitizer (Linux)"            OFF)
option(RODIN_INSTALL_RESOURCES        "Install Rodin example and test resources"  ON)
option(BUILD_SHARED_LIBS              "Build using shared libraries"              OFF)

set(RODIN_RESOURCES_DIR "${PROJECT_SOURCE_DIR}/resources/")
set(RODIN_THIRD_PARTY_DIR "${PROJECT_SOURCE_DIR}/third-party/")

if(RODIN_INSTALL_RESOURCES)
  include("${PROJECT_SOURCE_DIR}/cmake/CheckLFSResources.cmake")
  rodin_check_lfs_resources("${RODIN_RESOURCES_DIR}")
endif()

# ---- Configure compiler ----------------------
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "")

# ---- Set compile options for all the submodules ----------------------------

# Incompatibilities
if(RODIN_WITH_TSAN AND (RODIN_WITH_ASAN OR RODIN_WITH_UBSAN OR RODIN_WITH_MSAN))
  message(FATAL_ERROR "TSan must be used alone.")
endif()
if(RODIN_WITH_MSAN AND (RODIN_WITH_ASAN OR RODIN_WITH_UBSAN OR RODIN_WITH_TSAN))
  message(FATAL_ERROR "MSan must be used alone.")
endif()

if (RODIN_MULTITHREADED)
  set(RODIN_THREAD_SAFE ON CACHE BOOL "" FORCE)
  set(RODIN_USE_OPENMP ON CACHE BOOL "" FORCE)
  set(Boost_USE_MULTITHREADED ON)
else()
  set(RODIN_THREAD_SAFE OFF CACHE BOOL "" FORCE)
  set(RODIN_USE_OPENMP OFF CACHE BOOL "" FORCE)
  # set(Boost_USE_MULTITHREADED OFF)
endif()

# Compose flags once, then apply to all targets defined after this point
set(_SAN_COMPILE "")
set(_SAN_LINK    "")

if(RODIN_USE_ASAN)
  list(APPEND _SAN_COMPILE -fsanitize=address -fno-omit-frame-pointer
                           -fsanitize-address-use-after-scope)
  list(APPEND _SAN_LINK    -fsanitize=address)
endif()

if(RODIN_USE_UBSAN)
  list(APPEND _SAN_COMPILE -fsanitize=undefined)
  list(APPEND _SAN_LINK    -fsanitize=undefined)
  # Optional hard fail:
  # list(APPEND _SAN_COMPILE -fno-sanitize-recover=undefined)
endif()

if(RODIN_USE_TSAN)
  list(APPEND _SAN_COMPILE -fsanitize=thread)
  list(APPEND _SAN_LINK    -fsanitize=thread)
endif()

if(RODIN_USE_MSAN)
  list(APPEND _SAN_COMPILE -fsanitize=memory -fsanitize-memory-track-origins=2
                           -fno-omit-frame-pointer)
  list(APPEND _SAN_LINK    -fsanitize=memory)
endif()

# Apply globally (affects all following targets)
if(_SAN_COMPILE)
  list(APPEND _SAN_COMPILE -fno-inline -fno-inline-functions
                           -fno-omit-frame-pointer -fno-optimize-sibling-calls)
  message(STATUS "Enabling sanitizers with compile options: ${_SAN_COMPILE}")
  add_compile_options(${_SAN_COMPILE})
endif()
if(_SAN_LINK)
  list(APPEND _SAN_LINK -fno-inline -fno-inline-functions
                        -fno-omit-frame-pointer -fno-optimize-sibling-calls)
  add_link_options(${_SAN_LINK})
endif()

rodin_add_compile_options(LANG CXX OPTIONS -fvisibility=hidden)
rodin_add_compile_options(LANG C CXX OPTIONS -fcolor-diagnostics)
rodin_add_compile_options(LANG C CXX OPTIONS -Wno-error=double-promotion -Wno-error=maybe-uninitialized)
rodin_add_compile_options(LANG C CXX OPTIONS -Wno-old-style-cast -Wno-deprecated-anon-enum-enum-conversion)
rodin_add_compile_options(LANG C CXX OPTIONS -Wno-error=array-bounds)
rodin_add_compile_options(LANG C CXX OPTIONS -Wno-error=nontrivial-memcall)

# icx and icpx default to -fp-model=fast, which assumes finite values and
# reassociates sums: Rodin relies on the IEEE semantics of the other compilers.
foreach(LANG C CXX)
  if(CMAKE_${LANG}_COMPILER_ID STREQUAL "IntelLLVM")
    add_compile_options($<$<COMPILE_LANGUAGE:${LANG}>:-fp-model=precise>)
  endif()
endforeach()

# Apple's ld (Xcode >= 15) warns whenever a static library appears more than
# once on the link line, which CMake's transitive component dependencies
# produce by design. Silence it where the linker understands the flag.
include(CheckLinkerFlag)
check_linker_flag(CXX "-Wl,-no_warn_duplicate_libraries" RODIN_LINKER_NO_WARN_DUPLICATE_LIBRARIES)
if(RODIN_LINKER_NO_WARN_DUPLICATE_LIBRARIES)
  add_link_options(-Wl,-no_warn_duplicate_libraries)
endif()

add_compile_definitions(_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION)
# Do not override Apple's SDK deployment macro here.  CMake/the compiler set it
# from CMAKE_OSX_DEPLOYMENT_TARGET; forcing 10.8 breaks current libc++ headers.

if (RODIN_LTO)
  rodin_add_compile_options(LANG CXX C OPTIONS -flto)
endif()

if(RODIN_CODE_COVERAGE)
  add_compile_options(--coverage -fprofile-update=atomic -fprofile-arcs -ftest-coverage)
  add_link_options(--coverage)

  find_program(LCOV lcov REQUIRED)

  # Prefer GCOV from env, else gcov-14, else gcov. Never gcov-tool.
  if(DEFINED ENV{GCOV} AND NOT "$ENV{GCOV}" STREQUAL "")
    find_program(GCOV "$ENV{GCOV}" REQUIRED)
  else()
    find_program(GCOV gcov-14)
    if(NOT GCOV)
      find_program(GCOV gcov REQUIRED)
    endif()
  endif()

  get_filename_component(GCOV_NAME "${GCOV}" NAME)
  if(GCOV_NAME STREQUAL "gcov-tool")
    message(FATAL_ERROR "GCOV resolved to gcov-tool (${GCOV}). Set GCOV to gcov or gcov-14.")
  endif()

  # RODIN_LCOV_FLAGS is already a cache var in CI; make list
  string(REPLACE " " ";" RODIN_LCOV_FLAGS_LIST "${RODIN_LCOV_FLAGS}")

  add_custom_target(RodinCoverageInitial
    COMMAND ${LCOV} ${RODIN_LCOV_FLAGS_LIST}
            --gcov-tool ${GCOV}
            --capture --initial
            --directory ${CMAKE_BINARY_DIR}
            --base-directory ${CMAKE_SOURCE_DIR}
            --include "${PROJECT_SOURCE_DIR}/src/Rodin/*"
            --exclude "${PROJECT_SOURCE_DIR}/src/Rodin/Test/*"
            --output-file RodinCoverage.initial.info
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    VERBATIM
  )

  add_custom_target(RodinCoverage
    COMMAND ${LCOV} ${RODIN_LCOV_FLAGS_LIST}
            --gcov-tool ${GCOV}
            --capture
            --directory ${CMAKE_BINARY_DIR}
            --base-directory ${CMAKE_SOURCE_DIR}
            --include "${PROJECT_SOURCE_DIR}/src/Rodin/*"
            --exclude "${PROJECT_SOURCE_DIR}/src/Rodin/Test/*"
            --output-file RodinCoverage.runtime.info
    COMMAND ${LCOV} ${RODIN_LCOV_FLAGS_LIST}
            --add-tracefile RodinCoverage.initial.info
            --add-tracefile RodinCoverage.runtime.info
            --output-file RodinCoverage.base.info
    COMMAND ${LCOV} ${RODIN_LCOV_FLAGS_LIST}
            --gcov-tool ${GCOV}
            --extract RodinCoverage.base.info
            "${PROJECT_SOURCE_DIR}/src/Rodin/*"
            --exclude "${PROJECT_SOURCE_DIR}/src/Rodin/Test/*"
            --output-file RodinCoverage.info
    COMMAND ${CMAKE_COMMAND} -E rm -f RodinCoverage.base.info
            RodinCoverage.initial.info RodinCoverage.runtime.info
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    DEPENDS RodinCoverageInitial
    VERBATIM
  )
endif()

if (RODIN_BUILD_SRC)
  # ---- Find and build dependencies -----------------------------------------
  # ---- Boost ----
  add_compile_definitions(PRIVATE BOOST_ASIO_HAS_STD_INVOKE_RESULT=1)

  find_package(Boost 1.74 REQUIRED
    COMPONENTS
    filesystem
    serialization
    headers
    )
  include_directories(${Boost_INCLUDE_DIRS})

  # ---- Eigen ----
  find_package(Eigen3 CONFIG REQUIRED NO_MODULE)

  # ---- HDF5 ----
  find_package(HDF5 REQUIRED COMPONENTS C)

  # ---- Threads ----
  if (RODIN_MULTITHREADED)
    set(THREADS_PREFER_PTHREAD_FLAG ON)
    find_package(Threads REQUIRED)
  endif()

  # ---- MPI ----
  if (RODIN_USE_MPI)
    find_package(Boost REQUIRED COMPONENTS mpi)
  endif()

  # ---- PETSc ----
  if (RODIN_USE_PETSC)
    find_package(PETSc REQUIRED)
  endif()

  # ---- Kokkos ----
  if (RODIN_USE_KOKKOS)
    find_package(Kokkos 4.2 CONFIG REQUIRED)
  endif()

  # ---- Kokkos-Kernels ----
  if (RODIN_USE_KOKKOS)
    # On SYCL, Kokkos-Kernels links oneMKL through the targets of MKLConfig
    # but its package does not look for them. PETSc takes the 32-bit integer
    # interface of oneMKL, which MKLConfig must then take as well.
    if (Kokkos_ENABLE_SYCL AND NOT TARGET MKL::MKL)
      set(MKL_INTERFACE lp64 CACHE STRING "Integer interface of oneMKL")
      find_package(MKL CONFIG QUIET)
    endif()
    find_package(KokkosKernels CONFIG REQUIRED)
  endif()

  # ---- Scotch ----
  if (RODIN_USE_SCOTCH)
    find_package(Scotch REQUIRED)
  endif()

  # ---- MUMPS ----
  if (RODIN_USE_MUMPS)
    find_package(MUMPS REQUIRED)
  endif()

  # ---- cuDSS ----
  if (RODIN_USE_CUDSS)
    if (NOT RODIN_USE_KOKKOS OR NOT Kokkos_ENABLE_CUDA)
      message(FATAL_ERROR "RODIN_USE_CUDSS requires RODIN_USE_KOKKOS and a CUDA-enabled Kokkos installation.")
    endif()
    find_package(CUDAToolkit REQUIRED)
    find_package(cudss CONFIG REQUIRED)
  endif()

  # ---- rocSOLVER ----
  # The refactorization of rocSOLVER needs a first pivot order, which
  # UMFPACK computes on the host.
  if (RODIN_USE_ROCSOLVER)
    if (NOT RODIN_USE_UMFPACK)
      message(FATAL_ERROR "RODIN_USE_ROCSOLVER requires RODIN_USE_UMFPACK.")
    endif()
    if (NOT RODIN_USE_KOKKOS OR NOT Kokkos_ENABLE_HIP)
      message(FATAL_ERROR "RODIN_USE_ROCSOLVER requires RODIN_USE_KOKKOS and a HIP-enabled Kokkos installation.")
    endif()
    find_package(hip CONFIG REQUIRED)
    find_package(rocblas CONFIG REQUIRED)
    find_package(rocsparse CONFIG REQUIRED)
    find_package(rocsolver CONFIG REQUIRED)
  endif()

  # ---- hypre ----
  if (RODIN_USE_HYPRE)
    if (NOT RODIN_USE_KOKKOS)
      message(FATAL_ERROR "RODIN_USE_HYPRE requires RODIN_USE_KOKKOS.")
    endif()
    find_package(HYPRE REQUIRED)
  endif()

  # ---- SuiteSparse ---------------------------------------------------------
  set(_RODIN_SUITESPARSE_COMPONENTS)

  if (RODIN_USE_UMFPACK)
    list(APPEND _RODIN_SUITESPARSE_COMPONENTS UMFPACK)
  endif()

  if (RODIN_USE_PARU)
    list(APPEND _RODIN_SUITESPARSE_COMPONENTS ParU)
  endif()

  if (RODIN_USE_SPQR)
    list(APPEND _RODIN_SUITESPARSE_COMPONENTS SPQR)
  endif()

  if (RODIN_USE_CHOLMOD)
    list(APPEND _RODIN_SUITESPARSE_COMPONENTS CHOLMOD)
  endif()

  if (_RODIN_SUITESPARSE_COMPONENTS)
    find_package(SuiteSparse REQUIRED
      COMPONENTS ${_RODIN_SUITESPARSE_COMPONENTS})
  endif()
  unset(_RODIN_SUITESPARSE_COMPONENTS)

  # ---- OpenMP ----
  if (RODIN_USE_OPENMP)
    find_package(OpenMP REQUIRED)
  endif()

  add_subdirectory(src)

  if (RODIN_BUILD_TIDY)
    add_library(RodinTidyTU OBJECT EXCLUDE_FROM_ALL dev/TidyTU.cpp)
    target_link_libraries(RodinTidyTU PRIVATE Rodin::MMG Rodin::Solver)

    if (RODIN_USE_MPI)
      target_link_libraries(RodinTidyTU PRIVATE Rodin::MPI)
    endif()

    if (RODIN_USE_PETSC)
      target_link_libraries(RodinTidyTU PRIVATE Rodin::PETSc)
    endif()

    if (RODIN_USE_SCOTCH)
      target_link_libraries(RodinTidyTU PRIVATE Rodin::Scotch)
    endif()
  endif()

  if (RODIN_BUILD_EXAMPLES)
    add_subdirectory(examples)
  endif()

  if (RODIN_BUILD_UNIT_TESTS OR RODIN_BUILD_BENCHMARKS OR
      RODIN_BUILD_MANUFACTURED_TESTS OR RODIN_BUILD_CONVERGENCE_TESTS)
    # ---- GoogleTest ----
    rodin_add_googletest()
    if (RODIN_BUILD_BENCHMARKS)
      rodin_add_benchmark()
    endif()

    add_subdirectory(tests)
  endif()

  if (RODIN_BUILD_COPOS)
    add_subdirectory(copos)
  endif()

  if (RODIN_WITH_PY)
    rodin_add_pybind11()
    add_subdirectory(py)
  endif()

  # The OpenMP lowering of icpx (-fiopenmp) miscompiles the assembly loops of
  # Rodin from -O1 on (oneAPI 2026.2): in an omp for, a test on an Optional
  # under a loop-invariant branch skips every iteration, so a form restricted
  # to attributes assembles to zero. The front end of Clang lowers them right
  # and calls the same runtime, libiomp5, which the link keeps through
  # -fiopenmp. Each find_package(OpenMP) resets the target, hence the place.
  if (RODIN_USE_OPENMP AND CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set_property(TARGET OpenMP::OpenMP_CXX PROPERTY INTERFACE_COMPILE_OPTIONS
      $<$<COMPILE_LANGUAGE:CXX>:-fopenmp=libomp>)
  endif()
endif()

if (RODIN_BUILD_DOC)
  add_subdirectory(doc)
endif()

if (RODIN_BUILD_UNIT_TESTS OR RODIN_BUILD_MANUFACTURED_TESTS OR
    RODIN_BUILD_CONVERGENCE_TESTS)
  include(RodinTestManifest)
endif()

if (RODIN_FEATURE_SUMMARY)
  message(STATUS "Rodin feature summary:")
  include(FeatureSummary)
  feature_summary(INCLUDE_QUIET_PACKAGES WHAT ALL)
endif()

if (RODIN_BUILD_SRC)
  install(
    EXPORT     RodinTargets
    NAMESPACE  Rodin::
    FILE       RodinTargets.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Rodin
  )
endif()

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/RodinConfigVersion.cmake"
  VERSION       ${PROJECT_VERSION}
  COMPATIBILITY AnyNewerVersion
)

configure_package_config_file(
  "${PROJECT_SOURCE_DIR}/cmake/RodinConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/RodinConfig.cmake"
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Rodin
)

configure_file(
  "${PROJECT_SOURCE_DIR}/cmake/RodinDependencies.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/RodinDependencies.cmake"
  @ONLY
)

install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/RodinConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/RodinDependencies.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/RodinConfigVersion.cmake"
  "${PROJECT_SOURCE_DIR}/cmake/FindPETSc.cmake"
  "${PROJECT_SOURCE_DIR}/cmake/FindScotch.cmake"
  "${PROJECT_SOURCE_DIR}/cmake/FindSuiteSparse.cmake"
  "${PROJECT_SOURCE_DIR}/cmake/FindMUMPS.cmake"
  "${PROJECT_SOURCE_DIR}/cmake/FindHYPRE.cmake"
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Rodin
)

if(RODIN_INSTALL_RESOURCES)
  install(
    DIRECTORY "${RODIN_RESOURCES_DIR}"
    DESTINATION "${RODIN_INSTALL_SHARE_PATH}/Rodin/resources"
    FILES_MATCHING
      PATTERN "*"
      PATTERN ".*"      EXCLUDE
      PATTERN "*/.*"    EXCLUDE
  )
endif()

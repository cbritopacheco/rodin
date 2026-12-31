# Artery with an aneurysm: wall of wedges with displacement and pressure, coupled
# to the blood with Robin conditions. The wall (include/Copos/Aneurysm) needs only
# Eigen, so its checks compile in seconds and are the same for the CPU and the
# device programs.
if (RODIN_BUILD_COPOS_TESTS)
  find_package(OpenMP QUIET)
  foreach(check wall_law shell_wall preload wall_shear)
    add_executable(TestAneurysm_${check} test_${check}.cpp $<TARGET_OBJECTS:CoposBanner>)
    target_include_directories(TestAneurysm_${check}
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/copos/include)
    target_link_libraries(TestAneurysm_${check} PRIVATE Eigen3::Eigen)
    if (OpenMP_CXX_FOUND)
      target_link_libraries(TestAneurysm_${check} PRIVATE OpenMP::OpenMP_CXX)
    endif()
    add_test(NAME Aneurysm_${check} COMMAND TestAneurysm_${check})
    set_tests_properties(Aneurysm_${check} PROPERTIES LABELS "copos;aneurysm"
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
  endforeach()
endif()

# The scripts of the cases, run_cases.sh and summarise_cases.py, with programs that
# only write the files of a run.
if (RODIN_BUILD_COPOS_TESTS)
  find_package(Python3 COMPONENTS Interpreter)
  find_program(COPOS_BASH bash)
  if (Python3_FOUND AND COPOS_BASH)
    add_test(NAME Aneurysm_case_scripts
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_case_scripts.py
        ${CMAKE_CURRENT_BINARY_DIR}/case_scripts)
    set_tests_properties(Aneurysm_case_scripts PROPERTIES LABELS "copos;aneurysm")
  endif()
endif()

# The meshes of the blood are kept as plain gzip files; the programs and their
# checks read them from the build tree.
set(COPOS_ANEURYSM_MESHES ${CMAKE_CURRENT_BINARY_DIR}/meshes)
file(MAKE_DIRECTORY ${COPOS_ANEURYSM_MESHES})
file(GLOB archives ${CMAKE_CURRENT_SOURCE_DIR}/meshes/*.mesh.gz)
find_program(COPOS_GZIP gzip)
foreach(archive ${archives})
  get_filename_component(name ${archive} NAME_WLE)
  if (COPOS_GZIP AND ${archive} IS_NEWER_THAN ${COPOS_ANEURYSM_MESHES}/${name})
    execute_process(COMMAND ${COPOS_GZIP} -dc ${archive}
      OUTPUT_FILE ${COPOS_ANEURYSM_MESHES}/${name})
  endif()
endforeach()

# The blood on the CPU and on the device, each with the wall above.
foreach(side cpu gpu)
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${side}/CMakeLists.txt)
    add_subdirectory(${side})
  endif()
endforeach()

# The two programs against each other, where both are built.
if (RODIN_BUILD_COPOS_TESTS AND TARGET AneurysmFSI AND TARGET KokkosAneurysmFSI)
  find_package(Python3 COMPONENTS Interpreter)
  if (Python3_FOUND)
    foreach(law N CY VE)
      add_test(NAME AneurysmPrograms_${law}
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_programs.py
          $<TARGET_FILE:AneurysmFSI> $<TARGET_FILE:KokkosAneurysmFSI>
          ${COPOS_ANEURYSM_MESHES}/bif_h090.mesh
          ${CMAKE_CURRENT_BINARY_DIR}/programs_${law} ${law})
      set_tests_properties(AneurysmPrograms_${law} PROPERTIES
        LABELS "copos;aneurysm;device" TIMEOUT 600
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_PROC_BIND=false")
    endforeach()
  endif()
endif()

# Artery with an aneurysm: wall of wedges with displacement and pressure, coupled
# to the blood with Robin conditions. The wall (include/Copos/Aneurysm) needs only
# Eigen, so its checks compile in seconds and are the same for the CPU and the
# device programs.
if (RODIN_BUILD_COPOS_TESTS)
  find_package(OpenMP QUIET)
  foreach(check wall_law shell_wall preload)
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

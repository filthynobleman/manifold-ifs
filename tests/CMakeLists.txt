add_executable(IFSTests "${CMAKE_CURRENT_SOURCE_DIR}/tests.cpp")
target_link_libraries(IFSTests PRIVATE IFS_3D IFS_2D)
target_compile_definitions(IFSTests PRIVATE IFS_SAMPLES_DIR="${PROJECT_SOURCE_DIR}/samples")

foreach(IFS_TEST mesh geodesics walk traversal image config points gpu)
    add_test(NAME ${IFS_TEST} COMMAND IFSTests ${IFS_TEST})
endforeach()

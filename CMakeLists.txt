cmake_minimum_required(VERSION 3.23)
project(ManifoldIFS LANGUAGES C CXX)


# Include dependencies
include_directories("${CMAKE_SOURCE_DIR}/deps/eigen")
include_directories("${CMAKE_SOURCE_DIR}/deps/libigl/include")
include_directories("${CMAKE_SOURCE_DIR}/deps/stb")
include_directories("${CMAKE_SOURCE_DIR}/deps/json/include")

# Try find OpenMP
find_package(OpenMP)
if (OpenMP_FOUND)
    message("Found OpenMP.")
else()
    message("OpenMP not found.")
endif()


# Project includes
include_directories("${CMAKE_SOURCE_DIR}/include")


# Project libraries
add_library(IFS_UTILS STATIC    "${CMAKE_SOURCE_DIR}/src/utils/image.cpp"
                                "${CMAKE_SOURCE_DIR}/src/utils/baker.cpp"
                                "${CMAKE_SOURCE_DIR}/src/utils/io.cpp")
set_target_properties(IFS_UTILS PROPERTIES CXX_STANDARD 17)
if (OpenMP_FOUND)
    target_link_libraries(IFS_UTILS OpenMP::OpenMP_CXX)
endif()
add_library(IFS_2D STATIC   "${CMAKE_SOURCE_DIR}/src/2d/ifs2d.cpp"
                            "${CMAKE_SOURCE_DIR}/src/2d/simulation2d.cpp")
set_target_properties(IFS_2D PROPERTIES CXX_STANDARD 17)
if (OpenMP_FOUND)
    target_link_libraries(IFS_2D IFS_UTILS OpenMP::OpenMP_CXX)
else()
    target_link_libraries(IFS_2D IFS_UTILS)
endif()
add_library(IFS_3D STATIC   "${CMAKE_SOURCE_DIR}/src/3d/mesh.cpp"
                            "${CMAKE_SOURCE_DIR}/src/3d/particle.cpp"
                            "${CMAKE_SOURCE_DIR}/src/3d/ifs3d.cpp"
                            "${CMAKE_SOURCE_DIR}/src/3d/expuv.cpp"
                            "${CMAKE_SOURCE_DIR}/src/3d/simulation3d.cpp")
set_target_properties(IFS_3D PROPERTIES CXX_STANDARD 17)
if (OpenMP_FOUND)
    target_link_libraries(IFS_3D IFS_UTILS OpenMP::OpenMP_CXX)
else()
    target_link_libraries(IFS_3D IFS_UTILS)
endif()


# Applications
add_executable(Sierpinski "${CMAKE_SOURCE_DIR}/src/apps/sierpinski.cpp")
set_target_properties(Sierpinski PROPERTIES CXX_STANDARD 17)
target_link_libraries(Sierpinski IFS_2D IFS_UTILS)

add_executable(IFS2D "${CMAKE_SOURCE_DIR}/src/apps/ifs2d.cpp")
set_target_properties(IFS2D PROPERTIES CXX_STANDARD 17)
target_link_libraries(IFS2D IFS_2D IFS_UTILS)

add_executable(IFS3D "${CMAKE_SOURCE_DIR}/src/apps/ifs3d.cpp")
set_target_properties(IFS3D PROPERTIES CXX_STANDARD 17)
target_link_libraries(IFS3D IFS_3D IFS_UTILS)
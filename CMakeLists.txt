cmake_minimum_required(VERSION 3.16)
project(ManifoldIFS LANGUAGES C CXX)


# Options
option(IFS_USE_OPENMP   "Parallelize with OpenMP when available"                 ON)
option(IFS_ENABLE_LTO   "Enable link-time optimization when supported"           ON)
option(IFS_NATIVE_ARCH  "Optimize for the CPU of the build machine (not portable)" OFF)
option(IFS_BUILD_TESTS  "Build the test suite"                                   ON)
option(IFS_BUILD_GUI    "Build the interactive viewer (fetches Polyscope)"       ON)
option(IFS_USE_OPENCL "GPU acceleration with OpenCL (falls back to the CPU)"    ON)
option(IFS_OPENCL_USE_SYSTEM "Use an installed OpenCL SDK instead of fetching one" OFF)


# Single-config generators (Makefiles, Ninja) default to an unoptimized build,
# which makes the simulation dramatically slower: default to Release instead.
get_property(IFS_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if (NOT IFS_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    message(STATUS "No build type specified: defaulting to Release.")
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()


# Dependencies (git submodules)
set(IFS_DEPS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/deps")
foreach(IFS_DEP_CHECK eigen/Eigen/Dense libigl/include/igl/igl_inline.h json/include/nlohmann/json.hpp stb/stb_image.h)
    if (NOT EXISTS "${IFS_DEPS_DIR}/${IFS_DEP_CHECK}")
        message(FATAL_ERROR "Missing dependency file deps/${IFS_DEP_CHECK}.\n"
                            "Run: git submodule update --init --recursive")
    endif()
endforeach()

add_library(ifs_deps INTERFACE)
target_include_directories(ifs_deps SYSTEM INTERFACE
    "${IFS_DEPS_DIR}/eigen"
    "${IFS_DEPS_DIR}/libigl/include"
    "${IFS_DEPS_DIR}/stb"
    "${IFS_DEPS_DIR}/json/include")
target_include_directories(ifs_deps INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_features(ifs_deps INTERFACE cxx_std_17)

if (MSVC)
    # Large template-heavy translation units, standard conformance, UTF-8 sources
    target_compile_options(ifs_deps INTERFACE /bigobj /permissive- /utf-8)
    target_compile_definitions(ifs_deps INTERFACE NOMINMAX _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
elseif (MINGW)
    target_compile_options(ifs_deps INTERFACE -Wa,-mbig-obj)
endif()


# OpenMP (optional). AppleClang needs Homebrew's libomp to be pointed at explicitly.
if (IFS_USE_OPENMP)
    if (APPLE AND NOT DEFINED OpenMP_ROOT AND NOT DEFINED ENV{OpenMP_ROOT})
        foreach(IFS_LIBOMP_DIR /opt/homebrew/opt/libomp /usr/local/opt/libomp)
            if (EXISTS "${IFS_LIBOMP_DIR}/include/omp.h")
                set(OpenMP_ROOT "${IFS_LIBOMP_DIR}")
                break()
            endif()
        endforeach()
    endif()
    find_package(OpenMP COMPONENTS CXX)
    if (OpenMP_CXX_FOUND)
        message(STATUS "OpenMP found: parallel build enabled.")
        target_link_libraries(ifs_deps INTERFACE OpenMP::OpenMP_CXX)
    else()
        message(WARNING "OpenMP not found: everything will run on a single thread.")
    endif()
endif()


if (IFS_NATIVE_ARCH)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-march=native" IFS_HAS_MARCH_NATIVE)
    if (IFS_HAS_MARCH_NATIVE)
        target_compile_options(ifs_deps INTERFACE -march=native)
    endif()
endif()


# Polyscope (GUI only): fetched at configure time. To build offline, point
# FETCHCONTENT_SOURCE_DIR_POLYSCOPE to a local checkout (with its submodules).
# Added before the LTO settings so that Polyscope and its dependencies build as usual.
if (IFS_BUILD_GUI)
    include(FetchContent)
    set(POLYSCOPE_BACKEND_OPENGL3_EGL OFF CACHE STRING "" FORCE)
    FetchContent_Declare(polyscope
        GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
        GIT_TAG        v2.6.1
        GIT_SHALLOW    TRUE
        GIT_PROGRESS   TRUE)
    message(STATUS "Fetching Polyscope (set IFS_BUILD_GUI=OFF to skip the GUI)...")
    FetchContent_MakeAvailable(polyscope)
    # Headless builds (-DPOLYSCOPE_BACKEND_OPENGL3_GLFW=OFF, mock backend only, no X11
    # needed): Polyscope then forgets the include folders of its ImGui add-ons.
    if (NOT POLYSCOPE_BACKEND_OPENGL3_GLFW AND TARGET imgui)
        target_include_directories(imgui PUBLIC "${polyscope_SOURCE_DIR}/deps/imgui/implot"
                                                "${polyscope_SOURCE_DIR}/deps/imgui/ImGuizmo")
    endif()
endif()


# OpenCL (optional GPU acceleration). The Khronos headers and ICD loader are fetched and
# the loader is linked statically, so the executables also start on machines without any
# OpenCL runtime (everything then runs on the CPU). Set IFS_OPENCL_USE_SYSTEM=ON to use
# an installed OpenCL SDK instead.
set(IFS_HAS_OPENCL OFF)
if (IFS_USE_OPENCL)
    if (IFS_OPENCL_USE_SYSTEM)
        find_package(OpenCL)
        if (OpenCL_FOUND)
            set(IFS_HAS_OPENCL ON)
        else()
            message(WARNING "OpenCL SDK not found: GPU acceleration disabled.")
        endif()
    else()
        include(FetchContent)
        message(STATUS "Fetching the OpenCL headers and ICD loader (set IFS_USE_OPENCL=OFF to skip)...")
        set(OPENCL_SDK_BUILD_TESTING OFF CACHE BOOL "" FORCE)
        set(OPENCL_ICD_LOADER_BUILD_TESTING OFF CACHE BOOL "" FORCE)
        set(OPENCL_HEADERS_BUILD_TESTING OFF CACHE BOOL "" FORCE)
        set(OPENCL_HEADERS_BUILD_CXX_TESTS OFF CACHE BOOL "" FORCE)
        set(ENABLE_OPENCL_LAYERINFO OFF CACHE BOOL "" FORCE)
        FetchContent_Declare(OpenCLHeaders
            GIT_REPOSITORY https://github.com/KhronosGroup/OpenCL-Headers.git
            GIT_TAG        v2025.07.22
            GIT_SHALLOW    TRUE)
        FetchContent_Declare(OpenCLICDLoader
            GIT_REPOSITORY https://github.com/KhronosGroup/OpenCL-ICD-Loader.git
            GIT_TAG        v2025.07.22
            GIT_SHALLOW    TRUE)
        set(IFS_SAVED_BUILD_SHARED_LIBS ${BUILD_SHARED_LIBS})
        set(BUILD_SHARED_LIBS OFF)
        FetchContent_MakeAvailable(OpenCLHeaders OpenCLICDLoader)
        set(BUILD_SHARED_LIBS ${IFS_SAVED_BUILD_SHARED_LIBS})
        set(IFS_HAS_OPENCL ON)
    endif()
endif()
if (IFS_HAS_OPENCL)
    message(STATUS "OpenCL enabled: GPU acceleration available at run time.")
endif()


if (IFS_ENABLE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT IFS_IPO_SUPPORTED OUTPUT IFS_IPO_MESSAGE LANGUAGES CXX)
    if (IFS_IPO_SUPPORTED)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELWITHDEBINFO ON)
    endif()
endif()


# Project libraries
add_library(IFS_UTILS STATIC    "${CMAKE_CURRENT_SOURCE_DIR}/src/utils/image.cpp"
                                "${CMAKE_CURRENT_SOURCE_DIR}/src/utils/io.cpp"
                                "${CMAKE_CURRENT_SOURCE_DIR}/src/gpu/opencl.cpp")
target_link_libraries(IFS_UTILS PUBLIC ifs_deps)

set(IFS_GPU_2D_SOURCES "")
set(IFS_GPU_3D_SOURCES "")
if (IFS_HAS_OPENCL)
    # Kernels are embedded in the library as a byte array (regenerated when edited)
    set(IFS_KERNELS_FILE "${CMAKE_CURRENT_SOURCE_DIR}/src/gpu/kernels.cl")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${IFS_KERNELS_FILE}")
    file(READ "${IFS_KERNELS_FILE}" IFS_KERNELS_HEX HEX)
    string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," IFS_KERNELS_HEX "${IFS_KERNELS_HEX}")
    set(IFS_KERNELS_HEADER "${CMAKE_CURRENT_BINARY_DIR}/generated/ifs_kernels_src.h")
    file(WRITE "${IFS_KERNELS_HEADER}.tmp"
         "// Generated from src/gpu/kernels.cl: do not edit.\n#pragma once\n"
         "static const unsigned char IFS_KERNELS_SRC[] = { ${IFS_KERNELS_HEX} 0x00 };\n")
    configure_file("${IFS_KERNELS_HEADER}.tmp" "${IFS_KERNELS_HEADER}" COPYONLY)

    target_include_directories(IFS_UTILS PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
    target_compile_definitions(IFS_UTILS PUBLIC IFS_HAS_OPENCL CL_TARGET_OPENCL_VERSION=120)
    target_link_libraries(IFS_UTILS PUBLIC OpenCL::OpenCL)
    set(IFS_GPU_2D_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/gpu/device2d.cpp")
    set(IFS_GPU_3D_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/gpu/device3d.cpp")
endif()

add_library(IFS_2D STATIC   "${CMAKE_CURRENT_SOURCE_DIR}/src/2d/ifs2d.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/2d/simulation2d.cpp"
                            ${IFS_GPU_2D_SOURCES})
target_link_libraries(IFS_2D PUBLIC IFS_UTILS)

add_library(IFS_3D STATIC   "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/mesh.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/geodesics.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/particle.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/ifs3d.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/expuv.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/simulation3d.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/config3d.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/3d/pointcloud.cpp"
                            "${CMAKE_CURRENT_SOURCE_DIR}/src/utils/baker.cpp"
                            ${IFS_GPU_3D_SOURCES})
target_link_libraries(IFS_3D PUBLIC IFS_UTILS)


# Applications
add_executable(Sierpinski "${CMAKE_CURRENT_SOURCE_DIR}/src/apps/sierpinski.cpp")
target_link_libraries(Sierpinski PRIVATE IFS_2D)

add_executable(IFS2D "${CMAKE_CURRENT_SOURCE_DIR}/src/apps/ifs2d.cpp")
target_link_libraries(IFS2D PRIVATE IFS_2D)

add_executable(IFS3D "${CMAKE_CURRENT_SOURCE_DIR}/src/apps/ifs3d.cpp")
target_link_libraries(IFS3D PRIVATE IFS_3D)

if (IFS_BUILD_GUI)
    add_executable(IFS3DGUI "${CMAKE_CURRENT_SOURCE_DIR}/src/apps/ifs3d_gui.cpp")
    target_link_libraries(IFS3DGUI PRIVATE IFS_3D polyscope)
endif()


# Tests
if (IFS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

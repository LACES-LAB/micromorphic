cmake_minimum_required(VERSION 3.20)

if(MFEM_USE_CUDA)
    project(micromorphic CXX CUDA)
else()
    project(micromorphic CXX)
endif()

option(BUILD_AFFINE "Build the elastic equlivalents of the implemented micromorphic problems." OFF)
option(TEST_MODE "Build the tests instead of the problems." OFF)

find_package(MFEM REQUIRED)
add_subdirectory(micromorphic)
add_subdirectory(utilities)

if(BUILD_AFFINE)
    add_subdirectory(affine)
endif()

if(TEST_MODE)
    find_package(Catch2 3 REQUIRED)
    include(CTest)
    include(Catch)
    add_subdirectory(tests)
else()
    add_subdirectory(problems)
endif()

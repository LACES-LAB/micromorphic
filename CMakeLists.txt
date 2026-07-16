cmake_minimum_required(VERSION 3.20)

if(MFEM_USE_CUDA)
    project(micromorphic CXX CUDA)
else()
    project(micromorphic CXX)
endif()

option(BUILD_AFFINE "Build the elastic equlivalents of the implemented micromorphic problems." OFF)
option(TEST_MODE "Build the tests instead of the problems." OFF)
option(ENABLE_ADDRESS_SANITIZER "Enable address sanitizer." OFF)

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

if(ENABLE_ADDRESS_SANITIZER)
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address)
endif()

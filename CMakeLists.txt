cmake_minimum_required(VERSION 3.20)
project(MicromorphicProject CXX CUDA)

find_package(MFEM REQUIRED)
find_package(CUDAToolkit REQUIRED)

set(BUILD_ELASTIC_PROBLEMS TRUE)
set(TEST_MICROMORPHIC FALSE)
set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
set(CUDA_FLAGS "--expt-extended-lambda")
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${CUDA_FLAGS}")

add_subdirectory(MicromorphicLibrary)
add_subdirectory(src)
if (TEST_MICROMORPHIC)
    add_subdirectory(MethodOfManufacturedSolutions)
endif()

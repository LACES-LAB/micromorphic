set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if (NOT MFEM_USE_CUDA)

    if (BUILD_ELASTIC)

        add_executable(ElasticCrack ElasticCrack.cpp)
        target_link_libraries(ElasticCrack PUBLIC mfem micromorphic)

        add_executable(ElasticSingleInclusion ElasticSingleInclusion.cpp)
        target_link_libraries(ElasticSingleInclusion PUBLIC mfem)

        add_executable(ElasticUniaxialExtension ElasticUniaxialExtension.cpp)
        target_link_libraries(ElasticUniaxialExtension PUBLIC mfem)
    
    endif()
    
    add_executable(MicromorphicCrack MicromorphicCrack.cpp)
    target_link_libraries(MicromorphicCrack PUBLIC mfem micromorphic)

    add_executable(MicromorphicSingleInclusion MicromorphicSingleInclusion.cpp)
    target_link_libraries(MicromorphicSingleInclusion PUBLIC mfem micromorphic)

    add_executable(MicromorphicUniaxialExtension MicromorphicUniaxialExtension.cpp)
    target_link_libraries(MicromorphicUniaxialExtension PUBLIC mfem micromorphic)

    add_executable(MicromorphicFDSingleInclusion MicromorphicFDSingleInclusion.cpp)
    target_link_libraries(MicromorphicFDSingleInclusion PUBLIC mfem micromorphic)

    add_executable(MicromorphicFDUniaxialExtension MicromorphicFDUniaxialExtension.cpp)
    target_link_libraries(MicromorphicFDUniaxialExtension PUBLIC mfem micromorphic)

    add_executable(MicromorphicFDDoubleInclusion MicromorphicFDDoubleInclusion.cpp)
    target_link_libraries(MicromorphicFDDoubleInclusion PUBLIC mfem micromorphic)

    add_executable(MicromorphicFDSizeEffects MicromorphicFDSizeEffects.cpp)
    target_link_libraries(MicromorphicFDSizeEffects PUBLIC mfem micromorphic)
    
    add_executable(MicromorphicFungFDUniaxialExtension MicromorphicFungFDUniaxialExtension.cpp)
    target_link_libraries(MicromorphicFungFDUniaxialExtension PUBLIC mfem micromorphic)

    add_executable(MicromorphicFungFDSingleInclusion MicromorphicFungFDSingleInclusion.cpp)
    target_link_libraries(MicromorphicFungFDSingleInclusion PUBLIC mfem micromorphic)

    add_executable(MicromorphicFungFDDoubleInclusion MicromorphicFungFDDoubleInclusion.cpp)
    target_link_libraries(MicromorphicFungFDDoubleInclusion PUBLIC mfem micromorphic)

else()

    find_package(CUDAToolkit REQUIRED)

    set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
    set(CUDA_FLAGS "--expt-extended-lambda")
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${CUDA_FLAGS}")

    set_source_files_properties(MicromorphicPAUniaxialExtension.cpp PROPERTIES LANGUAGE CUDA)

endif()

add_executable(MicromorphicPAUniaxialExtension MicromorphicPAUniaxialExtension.cpp)
target_link_libraries(MicromorphicPAUniaxialExtension PUBLIC mfem micromorphic)

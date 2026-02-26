set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if (NOT MFEM_USE_CUDA)

    if (BUILD_ELASTIC)

        add_executable(ElasticSingleInclusion ElasticSingleInclusion.cpp)
        target_link_libraries(ElasticSingleInclusion PUBLIC mfem)

        add_executable(ElasticUniaxialExtension ElasticUniaxialExtension.cpp)
        target_link_libraries(ElasticUniaxialExtension PUBLIC mfem)

        add_executable(ElasticCrack ElasticCrack.cpp)
        target_link_libraries(ElasticCrack PUBLIC mfem micromorphic)
    
    endif()
    
    add_executable(MicromorphicCrack MicromorphicCrack.cpp)
    target_link_libraries(MicromorphicCrack PUBLIC mfem micromorphic)

    add_executable(MicromorphicSingleInclusion MicromorphicSingleInclusion.cpp)
    target_link_libraries(MicromorphicSingleInclusion PUBLIC mfem micromorphic)

    add_executable(MicromorphicSingleInclusionFD MicromorphicSingleInclusionFD.cpp)
    target_link_libraries(MicromorphicSingleInclusionFD PUBLIC mfem micromorphic)
    
    add_executable(MicromorphicUniaxialExtension MicromorphicUniaxialExtension.cpp)
    target_link_libraries(MicromorphicUniaxialExtension PUBLIC mfem micromorphic)

    add_executable(MicromorphicUniaxialExtensionFD MicromorphicUniaxialExtensionFD.cpp)
    target_link_libraries(MicromorphicUniaxialExtensionFD PUBLIC mfem micromorphic)

    add_executable(MicromorphicDoubleInclusionFD MicromorphicDoubleInclusionFD.cpp)
    target_link_libraries(MicromorphicDoubleInclusionFD PUBLIC mfem micromorphic)

    add_executable(MicromorphicSizeEffectsFD MicromorphicSizeEffectsFD.cpp)
    target_link_libraries(MicromorphicSizeEffectsFD PUBLIC mfem micromorphic)
    
    add_executable(MicromorphicFungFDUniaxialExtension MicromorphicFungFDUniaxialExtension.cpp)
    target_link_libraries(MicromorphicFungFDUniaxialExtension PUBLIC mfem micromorphic)

else()

    find_package(CUDAToolkit REQUIRED)

    set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
    set(CUDA_FLAGS "--expt-extended-lambda")
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${CUDA_FLAGS}")

    set_source_files_properties(MicromorphicUniaxialExtensionPA.cpp PROPERTIES LANGUAGE CUDA)

endif()

add_executable(MicromorphicUniaxialExtensionPA MicromorphicUniaxialExtensionPA.cpp)
target_link_libraries(MicromorphicUniaxialExtensionPA PUBLIC mfem micromorphic)

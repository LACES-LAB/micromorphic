if (NOT MFEM_USE_CUDA)

    if (BUILD_ELASTIC)

        add_executable(EC ElasticCrack.cpp)
        target_link_libraries(EC PRIVATE mfem micromorphic)

        add_executable(ESI ElasticSingleInclusion.cpp)
        target_link_libraries(ESI PRIVATE mfem)

        add_executable(EUE ElasticUniaxialExtension.cpp)
        target_link_libraries(EUE PRIVATE mfem)
    
    endif()
    
    add_executable(MC MicromorphicCrack.cpp)
    target_link_libraries(MC PRIVATE mfem micromorphic)

    add_executable(MSI MicromorphicSingleInclusion.cpp)
    target_link_libraries(MSI PRIVATE mfem micromorphic)

    add_executable(MUE MicromorphicUniaxialExtension.cpp)
    target_link_libraries(MUE PRIVATE mfem micromorphic)

    add_executable(MFDSI MicromorphicFDSingleInclusion.cpp)
    target_link_libraries(MFDSI PRIVATE mfem micromorphic)

    add_executable(MFDUE MicromorphicFDUniaxialExtension.cpp)
    target_link_libraries(MFDUE PRIVATE mfem micromorphic)

    add_executable(MFDDI MicromorphicFDDoubleInclusion.cpp)
    target_link_libraries(MFDDI PRIVATE mfem micromorphic)

    add_executable(MFDSE MicromorphicFDSizeEffects.cpp)
    target_link_libraries(MFDSE PRIVATE mfem micromorphic)
    
    add_executable(MFFDUE MicromorphicFungFDUniaxialExtension.cpp)
    target_link_libraries(MFFDUE PRIVATE mfem micromorphic)

    add_executable(MFFDSI MicromorphicFungFDSingleInclusion.cpp)
    target_link_libraries(MFFDSI PRIVATE mfem micromorphic)

    add_executable(MFFDDI MicromorphicFungFDDoubleInclusion.cpp)
    target_link_libraries(MFFDDI PRIVATE mfem micromorphic)

    add_executable(MFFDBE MicromorphicFungFDBiaxialExtension.cpp)
    target_link_libraries(MFFDBE PRIVATE mfem micromorphic)

    add_executable(MFDBE MicromorphicFDBiaxialExtension.cpp)
    target_link_libraries(MFDBE PRIVATE mfem micromorphic)

else()

    find_package(CUDAToolkit REQUIRED)

    set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
    set(CUDA_FLAGS "--expt-extended-lambda")
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${CUDA_FLAGS}")

    set_source_files_properties(MicromorphicPAUniaxialExtension.cpp PROPERTIES LANGUAGE CUDA)

endif()

add_executable(MPAUE MicromorphicPAUniaxialExtension.cpp)
target_link_libraries(MPAUE PRIVATE mfem micromorphic)

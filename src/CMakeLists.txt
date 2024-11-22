set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if (NOT MFEM_USE_CUDA)

    if (BUILD_ELASTIC_PROBLEMS)

        add_executable(ElasticSingleInclusion ElasticSingleInclusion.cpp)
        target_link_libraries(ElasticSingleInclusion PUBLIC mfem)

        add_executable(ElasticGreenFunction ElasticGreenFunction.cpp)
        target_link_libraries(ElasticGreenFunction PUBLIC mfem)

        add_executable(ElasticUniaxialExtension ElasticUniaxialExtension.cpp)
        target_link_libraries(ElasticUniaxialExtension PUBLIC mfem)

        add_executable(ElasticCrack ElasticCrack.cpp)
        target_link_libraries(ElasticCrack PUBLIC mfem MicromorphicLibrary)
    
    endif()

    add_executable(MicromorphicSingleInclusion MicromorphicSingleInclusion.cpp)
    target_link_libraries(MicromorphicSingleInclusion PUBLIC mfem MicromorphicLibrary)

    add_executable(MicromorphicGreenFunction MicromorphicGreenFunction.cpp)
    target_link_libraries(MicromorphicGreenFunction PUBLIC mfem MicromorphicLibrary)

    add_executable(MicromorphicUniaxialExtension MicromorphicUniaxialExtension.cpp)
    target_link_libraries(MicromorphicUniaxialExtension PUBLIC mfem MicromorphicLibrary)

    #add_executable(MicromorphicUniaxialExtensionWeakBC MicromorphicUniaxialExtensionWeakBC.cpp)
    #target_link_libraries(MicromorphicUniaxialExtensionWeakBC PUBLIC mfem MicromorphicLibrary)

    add_executable(MicromorphicCrack MicromorphicCrack.cpp)
    target_link_libraries(MicromorphicCrack PUBLIC mfem MicromorphicLibrary)

else()

    set_source_files_properties(MicromorphicUniaxialExtensionPA.cpp PROPERTIES 
    LANGUAGE CUDA)

endif()

add_executable(MicromorphicUniaxialExtensionPA MicromorphicUniaxialExtensionPA.cpp)
target_link_libraries(MicromorphicUniaxialExtensionPA PUBLIC mfem MicromorphicLibrary)

set(MICROMORPHIC_LIBRARY_SOURCES
    MicromorphicIntegrator.cpp 
    MicromorphicStressStrain.cpp 
    GlobalStaticCondensation.cpp
    MicromorphicPartialAssembly.cpp)

if(MFEM_USE_CUDA)
    set_source_files_properties(${MICROMORPHIC_LIBRARY_SOURCES} PROPERTIES LANGUAGE CUDA)
endif()

add_library(MicromorphicLibrary ${MICROMORPHIC_LIBRARY_SOURCES})
target_include_directories(MicromorphicLibrary PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(MicromorphicLibrary PUBLIC mfem)

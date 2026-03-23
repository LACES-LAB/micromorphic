set(MICROMORPHIC_SOURCES
    MicromorphicMaterial.cpp
    MicromorphicIntegrator.cpp 
    MicromorphicStressStrain.cpp 
    GlobalStaticCondensation.cpp
    MicromorphicPartialAssembly.cpp
    CustomBlockNonlinearForm.cpp
    CustomNewtonSolver.cpp
    BoundaryCondition.cpp)

if(MFEM_USE_CUDA)
    set_source_files_properties(${MICROMORPHIC_SOURCES} PROPERTIES LANGUAGE CUDA)
endif()

add_library(micromorphic ${MICROMORPHIC_SOURCES})
target_include_directories(micromorphic PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(micromorphic PUBLIC mfem)

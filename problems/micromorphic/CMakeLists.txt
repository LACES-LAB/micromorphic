if(NOT MFEM_USE_CUDA)

    add_executable(MISI IsotropicSingleInclusion.cpp)
    target_link_libraries(MISI PRIVATE mfem micromorphic)

    add_executable(MIDI IsotropicDoubleInclusion.cpp)
    target_link_libraries(MIDI PRIVATE mfem micromorphic)

    add_executable(MIUE IsotropicUniaxialExtension.cpp)
    target_link_libraries(MIUE PRIVATE mfem micromorphic)

    add_executable(MIBE IsotropicBiaxialExtension.cpp)
    target_link_libraries(MIBE PRIVATE mfem micromorphic)

    add_executable(MISE IsotropicSizeEffects.cpp)
    target_link_libraries(MISE PRIVATE mfem micromorphic)
    
    add_executable(MFSI FungSingleInclusion.cpp)
    target_link_libraries(MFSI PRIVATE mfem micromorphic)

    add_executable(MFDI FungDoubleInclusion.cpp)
    target_link_libraries(MFDI PRIVATE mfem micromorphic)

    add_executable(MFUE FungUniaxialExtension.cpp)
    target_link_libraries(MFUE PRIVATE mfem micromorphic)

    add_executable(MFBE FungBiaxialExtension.cpp)
    target_link_libraries(MFBE PRIVATE mfem micromorphic)

    add_executable(MICr IsotropicCrack.cpp)
    target_link_libraries(MICr PRIVATE mfem micromorphic)

    add_executable(MFCr FungCrack.cpp)
    target_link_libraries(MFCr PRIVATE mfem micromorphic)

    add_executable(MICyl IsotropicCylinder.cpp)
    target_link_libraries(MICyl PRIVATE mfem micromorphic)

    add_executable(MFCyl FungCylinder.cpp)
    target_link_libraries(MFCyl PRIVATE mfem micromorphic)

else()

    find_package(CUDAToolkit REQUIRED)
    set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
    set(CUDA_FLAGS "--expt-extended-lambda")
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${CUDA_FLAGS}")
    #set_source_files_properties(PA_executable PROPERTIES LANGUAGE CUDA)

endif()

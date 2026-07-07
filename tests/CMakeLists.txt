add_library(MoMS MethodOfManufacturedSolutions.cpp)
target_include_directories(MoMS PRIVATE ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(MoMS PRIVATE mfem micromorphic)

add_executable(VMI VerifyMicromorphicIntegrator.cpp)
target_link_libraries(VMI PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMI)

add_executable(VMIPA VerifyMicromorphicIntegratorPA.cpp)
target_link_libraries(VMIPA PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMIPA)

add_executable(VIFDMI VerifyIsotropicFDMicromorphicIntegrator.cpp)
target_link_libraries(VIFDMI PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VIFDMI)

add_executable(VMSS VerifyMicromorphicStressStrain.cpp)
target_link_libraries(VMSS PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMSS)

add_executable(VFFDMI VerifyFungFDMicromorphicIntegrator.cpp)
target_link_libraries(VFFDMI PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VFFDMI)

add_executable(VFDPK1TI VerifyFDMicromorphicPK1TractionIntegrator.cpp)
target_link_libraries(VFDPK1TI PRIVATE mfem Catch2::Catch2WithMain micromorphic)
catch_discover_tests(VFDPK1TI)

# Affine cases only link with micromorphic because utilities has not been implemented to 
# generalized the "material" framework

add_executable(VAFEI VerifyAffineFungExponentialIntegrator.cpp)
target_link_libraries(VAFEI PRIVATE mfem Catch2::Catch2WithMain affine MoMS micromorphic)
catch_discover_tests(VAFEI)

add_executable(VAHEI VerifyAffineHyperElasticIntegrator.cpp)
target_link_libraries(VAHEI PRIVATE mfem Catch2::Catch2WithMain affine MoMS micromorphic)
catch_discover_tests(VAHEI)

add_executable(VAPK1TI VerifyAffinePK1TractionIntegrator.cpp)
target_link_libraries(VAPK1TI PRIVATE mfem Catch2::Catch2WithMain affine micromorphic)
catch_discover_tests(VAPK1TI)

add_executable(VASS VerifyAffineStressStrain.cpp)
target_link_libraries(VASS PRIVATE mfem Catch2::Catch2WithMain affine MoMS micromorphic)
catch_discover_tests(VASS)

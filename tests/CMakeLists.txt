add_library(MoMS MethodOfManufacturedSolutions.cpp)
target_include_directories(MoMS PRIVATE ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(MoMS PRIVATE mfem micromorphic)

add_executable(VMILI VerifyMicromorphicIsotropicLinearIntegrator.cpp)
target_link_libraries(VMILI PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMILI)

add_executable(VMILIPA VerifyMicromorphicIsotropicLinearIntegratorPA.cpp)
target_link_libraries(VMILIPA PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMILIPA)

add_executable(VMII VerifyMicromorphicIsotropicIntegrator.cpp)
target_link_libraries(VMII PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMII)

add_executable(VMSS VerifyMicromorphicStressStrain.cpp)
target_link_libraries(VMSS PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMSS)

add_executable(VMFI VerifyMicromorphicFungIntegrator.cpp)
target_link_libraries(VMFI PRIVATE mfem Catch2::Catch2WithMain micromorphic MoMS)
catch_discover_tests(VMFI)

add_executable(VMPK1TI VerifyMicromorphicPK1TractionIntegrator.cpp)
target_link_libraries(VMPK1TI PRIVATE mfem Catch2::Catch2WithMain micromorphic)
catch_discover_tests(VMPK1TI)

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

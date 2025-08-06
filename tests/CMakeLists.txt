set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

add_library(MoMS MethodOfManufacturedSolutions.cpp)
target_include_directories(MoMS PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(MoMS PUBLIC mfem micromorphic)

add_executable(VerifyMicromorphic VerifyMicromorphic.cpp)
target_link_libraries(VerifyMicromorphic PUBLIC mfem micromorphic MoMS)
target_link_libraries(VerifyMicromorphic PRIVATE Catch2::Catch2WithMain)
catch_discover_tests(VerifyMicromorphic)

add_executable(VerifyMicromorphicPA VerifyMicromorphicPA.cpp)
target_link_libraries(VerifyMicromorphicPA PUBLIC mfem micromorphic MoMS)
target_link_libraries(VerifyMicromorphicPA PRIVATE Catch2::Catch2WithMain)
catch_discover_tests(VerifyMicromorphicPA)

set(UTILITIES_SOURCES
    GlobalStaticCondensation.cpp
    CustomNonlinearForms.cpp
    CustomNewtonSolver.cpp
    BoundaryCondition.cpp
    Material.cpp)

add_library(utilities ${UTILITIES_SOURCES})
target_include_directories(utilities PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(utilities PUBLIC mfem)
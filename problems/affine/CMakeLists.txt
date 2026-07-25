add_executable(AISI IsotropicSingleInclusion.cpp)
target_link_libraries(AISI PRIVATE mfem affine)

add_executable(AIDI IsotropicDoubleInclusion.cpp)
target_link_libraries(AIDI PRIVATE mfem affine)

add_executable(AIUE IsotropicUniaxialExtension.cpp)
target_link_libraries(AIUE PRIVATE mfem affine)

add_executable(AIBE IsotropicBiaxialExtension.cpp)
target_link_libraries(AIBE PRIVATE mfem affine)

add_executable(AFSI FungSingleInclusion.cpp)
target_link_libraries(AFSI PRIVATE mfem affine)

add_executable(AFDI FungDoubleInclusion.cpp)
target_link_libraries(AFDI PRIVATE mfem affine)

add_executable(AFUE FungUniaxialExtension.cpp)
target_link_libraries(AFUE PRIVATE mfem affine)

add_executable(AFBE FungBiaxialExtension.cpp)
target_link_libraries(AFBE PRIVATE mfem affine)

add_executable(AICr IsotropicCrack.cpp)
target_link_libraries(AICr PRIVATE mfem affine)

add_executable(AFCr FungCrack.cpp)
target_link_libraries(AFCr PRIVATE mfem affine)

add_executable(AICyl IsotropicCylinder.cpp)
target_link_libraries(AICyl PRIVATE mfem affine)

add_executable(AFCyl FungCylinder.cpp)
target_link_libraries(AFCyl PRIVATE mfem affine)

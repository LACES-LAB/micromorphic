cmake -B build -S . \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_CXX_COMPILER=`which g++` \
    -DCMAKE_CUDA_COMPILER=`which nvcc` \
    -DCMAKE_CUDA_ARCHITECHTURES=89 \
    -DMFEM_ROOT="../MFEM/mfem-4.10/build/install/" \
    -DCatch2_ROOT="../Catch2/Catch2-3.16.0/build/install/" \
    -DTEST_MODE=OFF \
    -DBUILD_AFFINE=ON \
    -DENABLE_ADDRESS_SANITIZER=OFF
cmake --build build/ -j 8

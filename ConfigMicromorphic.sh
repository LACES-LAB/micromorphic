cmake -B build -S . \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_CXX_COMPILER=`which g++` \
    -DCMAKE_CUDA_COMPILER=`which nvcc` \
    -DCMAKE_CUDA_ARCHITECHTURES=89 \
    -DMFEM_ROOT="../MFEM/mfem-4.8/build/install/" \
    -DCatch2_ROOT="../Catch2/Catch2-3.10.0/build/install/" \
    -DTEST_MICROMORPHIC=OFF \
    -DBUILD_ELASTIC=ON 
cmake --build build/ -j 8

# Micromorphic

Finite element solvers for micromorphic continuum problems, built on [MFEM](https://mfem.org).
Formulations include:
- Mindlin's linear isotropic micromorphic elasticity
- Eringen's linear isotropic micromorphic elasticity
- Eringen's finite-strain isotropic micromorphic elasticity
- Modified physical finite-strain isotropic micromorphic elasticity
- Eringen Fung-exponential finite-strain micromorphic elasticity
- Modified physical Fung-exponential finite-strain micromorphic elasticity

For more information on these formulations see the Micromorphic_Formulation.pdf document in this repository.
All micromorphic problems are currently set up to use the modified physical finite-strain formulation.

## Requirements

### System tools

- GCC toolchain: `gcc`, `g++`, and `gfortran`
- CMake 3.22 or newer
- CUDA toolkit (`nvcc`) and an NVIDIA GPU (CUDA 11.8+ is needed for compute capability 8.9)
- BLAS and LAPACK (e.g. OpenBLAS), required by SuiteSparse's UMFPACK and CHOLMOD
- `wget` and `tar`

### Dependencies

These are built from source using the steps below. The versions are pinned.

| Library | Version | Used for |
|---|---|---|
| [METIS](https://github.com/KarypisLab/METIS) | 5.1.0 | Mesh partitioning in MFEM |
| [SuiteSparse](https://github.com/DrTimothyAldenDavis/SuiteSparse) | 7.14.1 | Sparse direct solvers (UMFPACK, KLU, CHOLMOD) |
| [MFEM](https://mfem.org) | 4.10 | Finite element discretization |
| [Catch2](https://github.com/catchorg/Catch2) | 3.16.0 | Unit testing |

## Directory layout

The build expects MFEM and Catch2 to be installed in directories next to this repository:

```
<workspace>/
├── MFEM/
│   ├── metis-5.1.0/
│   ├── SuiteSparse-7.14.1/
│   └── mfem-4.10/build/install/       <- MFEM_ROOT
├── Catch2/
│   └── Catch2-3.16.0/build/install/   <- Catch2_ROOT
└── <this repository>/
```

If you install them somewhere else, change `MFEM_ROOT` and `Catch2_ROOT` when you configure the project.

## Building the dependencies

### METIS, SuiteSparse, and MFEM

The script below downloads, builds, and installs everything into the directory it is run from. It builds:

- **METIS 5.1.0**: static library, Release build
- **SuiteSparse 7.14.1**: shared libraries with CUDA off, restricted to the components MFEM needs
- **MFEM 4.10**: serial (no MPI) and no CUDA, with METIS and SuiteSparse enabled

Once MFEM is installed, the script builds MFEM's tests, examples, and miniapps, then runs `make test` to check the install. This last step takes a while.

Save the script as `build_mfem.sh` inside `<workspace>/MFEM/`, then run it from there:

```bash
mkdir -p <workspace>/MFEM && cd <workspace>/MFEM
bash build_mfem.sh
```

Change `-j 8` to match the number of cores you have.

```bash
dir=`pwd`

export CFLAGS="$CFLAGS -Wno-misleading-indentation" # Suppress compiler warnings for METIS
wget https://github.com/mfem/tpls/raw/refs/heads/gh-pages/metis-5.1.0.tar.gz -P "$dir"/
tar -xzvf "$dir"/metis-5.1.0.tar.gz -C "$dir"/
cmake -S "$dir"/metis-5.1.0/ -B "$dir"/metis-5.1.0/build/ \
    -DCMAKE_INSTALL_PREFIX="$dir"/metis-5.1.0/build/install/ \
    -DCMAKE_BUILD_TYPE=Release \
    -DGKLIB_PATH="$dir"/metis-5.1.0/GKlib/ \
    -DBUILD_SHARED_LIBS=OFF \
    -DCMAKE_C_COMPILER=`which gcc` \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build "$dir"/metis-5.1.0/build/ -j 8 --target install
rm "$dir"/metis-5.1.0.tar.gz

wget https://github.com/DrTimothyAldenDavis/SuiteSparse/archive/refs/tags/v7.14.1.tar.gz -P "$dir"/
tar -xzvf "$dir"/v7.14.1.tar.gz -C "$dir"/
cmake -S "$dir"/SuiteSparse-7.14.1/ -B "$dir"/SuiteSparse-7.14.1/build/ \
    -DCMAKE_INSTALL_PREFIX="$dir"/SuiteSparse-7.14.1/build/install/ \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_C_COMPILER=`which gcc` \
    -DCMAKE_CXX_COMPILER=`which g++` \
    -DCMAKE_Fortran_COMPILER=`which gfortran` \
    -DSUITESPARSE_USE_CUDA=OFF \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_STATIC_LIBS=OFF \
    -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;btf;camd;ccolamd;colamd;cholmod;cxsparse;klu;umfpack;"
cmake --build "$dir"/SuiteSparse-7.14.1/build/ -j 8 --target install
rm "$dir"/v7.14.1.tar.gz

wget https://github.com/mfem/mfem/archive/refs/tags/v4.10.tar.gz -P "$dir"/
tar -xzvf "$dir"/v4.10.tar.gz -C "$dir"/
cmake -S "$dir"/mfem-4.10/ -B "$dir"/mfem-4.10/build/ \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$dir"/mfem-4.10/build/install/ \
    -DCMAKE_CXX_COMPILER=`which g++` \
    -DMFEM_ENABLE_TESTING=ON \
    -DMFEM_USE_MPI=OFF \
    -DMFEM_USE_CUDA=OFF \
    -DMFEM_USE_METIS_5=ON \
    -DMETIS_ROOT="$dir"/metis-5.1.0/build/install/ \
    -DMFEM_USE_SUITESPARSE=ON \
    -DSuiteSparse_ROOT="$dir"/SuiteSparse-7.14.1/build/install/
cmake --build "$dir"/mfem-4.10/build/ -j 8 --target install
rm "$dir"/v4.10.tar.gz

# Test MFEM
cd "$dir"/mfem-4.10/build/tests/ && make -j 8
cd "$dir"/mfem-4.10/build/examples/ && make -j 8
cd "$dir"/mfem-4.10/build/miniapps/ && make -j 8
cd "$dir"/mfem-4.10/build/ && make test
cd "$dir"
```

### Catch2

Build and install Catch2 in the same way, from inside `<workspace>/Catch2/`:

```bash
mkdir -p <workspace>/Catch2 && cd <workspace>/Catch2
dir=`pwd`

wget https://github.com/catchorg/Catch2/archive/refs/tags/v3.16.0.tar.gz -P "$dir"/
tar -xzvf "$dir"/v3.16.0.tar.gz -C "$dir"/
cmake -S "$dir"/Catch2-3.16.0/ -B "$dir"/Catch2-3.16.0/build/ \
  -DCMAKE_INSTALL_PREFIX="$dir"/Catch2-3.16.0/build/install/
cmake --build "$dir"/Catch2-3.16.0/build/ -j 8 --target install
rm "$dir"/v3.16.0.tar.gz
```

## Building the project

Run this from the root of this repository:

```bash
cmake -B build -S . \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_CXX_COMPILER=`which g++` \
    -DCMAKE_CUDA_COMPILER=`which nvcc` \
    -DCMAKE_CUDA_ARCHITECTURES=89 \
    -DMFEM_ROOT="../MFEM/mfem-4.10/build/install/" \
    -DCatch2_ROOT="../Catch2/Catch2-3.16.0/build/install/" \
    -DTEST_MODE=OFF \
    -DBUILD_AFFINE=ON \
    -DENABLE_ADDRESS_SANITIZER=OFF
cmake --build build/ -j 8
```

All of these flags are required exactly as shown, except for the two options listed below. `CMAKE_CUDA_ARCHITECTURES` must match your GPU's compute capability. `89` targets Ada Lovelace GPUs (e.g. RTX 40-series, L40) on the SCOREC systems Yahtzee and Life. The only GPU-enabled part of this project is the partial assembly routine for Mindlin's linear isotropic micromorphic formulation.

### Build options

Set each of these to `ON` or `OFF`:

| Option | Description |
|---|---|
| `TEST_MODE` | Builds the project's test suite. |
| `BUILD_AFFINE` | Builds a small, separate library of affine problems that are equivalent to the micromorphic problems solved in this project. |

## Testing the project

To build the tests, reconfigure an existing build directory with `TEST_MODE` on. Then

```bash
cd build
make test
```

## Python scripts

The scripts in `scripts/` need a Python environment with Gmsh, NumPy, SciPy, Matplotlib, and VTK. They aren't needed to build or run the solvers.

Create the conda environment from the repository root:

```bash
conda env create -f scripts/environment.yml
conda activate micromorphic
```

## SCOREC system modules

```bash
module purge
module use /opt/scorec/spack/rhel9/v0222_2/lmod/linux-rhel9-x86_64/Core/
module load gcc/13.2.0-4eahhas
module load cuda/12.6.2-gqq65nw
module load mpich/4.2.3-62uy3hd
module load openblas/0.3.28-eubd5ed
module load cmake/3.30.5-5e54py4
```

# Installation Guide

This guide provides instructions for building and installing the Rodin finite element library.

## Table of Contents

1. [Requirements](#requirements)
2. [Building from Source](#building-from-source)
3. [Installation](#installation)
4. [Using Rodin in Your Project](#using-rodin-in-your-project)
5. [CMake Configuration Options](#cmake-configuration-options)

## Requirements

### Required Dependencies

- **CMake 3.16.0+** - Build system generator
- **C++20 compatible compiler** - GCC 10+, Clang 10+, or MSVC 2019+
- **Boost 1.74+** - Required components: `filesystem`, `serialization`
- **Eigen3 3.4+** - Linear algebra library
- **Git LFS** - Required when cloning or installing resources

### Optional Dependencies

- **OpenMP** - For parallel computations (recommended)
- **MPI** - For distributed computing
- **PETSc** - For advanced solvers
- **Scotch** - For graph partitioning
- **SuiteSparse** - For direct solvers (UMFPACK, CHOLMOD, SPQR, KLU)
- **VTK** - For visualization

## Building from Source

### 1. Clone the Repository

```bash
git clone --recursive https://github.com/cbritopacheco/rodin.git
cd rodin
```

**Important:** Use `--recursive` to initialize git submodules (eigen, googletest, etc.).
All files under `resources/` are Git LFS objects. Install Git LFS and hydrate
them after cloning when building or installing resources:

```bash
git lfs install
git lfs pull
```

If you are building only the library, headers, tests, or CI-style install
checks, you can leave LFS objects unresolved and configure with
`-DRODIN_INSTALL_RESOURCES=OFF`.

If you've already cloned without `--recursive`, run:

```bash
git submodule update --init --recursive
```

### 2. Create Build Directory

```bash
mkdir build
cd build
```

### 3. Configure with CMake

**Basic configuration:**
```bash
cmake ..
```

**Configuration with options:**
```bash
cmake .. \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=/usr/local \
  -DRODIN_BUILD_EXAMPLES=ON \
  -DRODIN_MULTITHREADED=ON
```

### 4. Build

```bash
make -j$(nproc)
```

Or specify the number of parallel jobs:
```bash
make -j4
```

## Installation

### System-wide Installation (requires sudo)

```bash
sudo make install
```

This will install:
- **Libraries** to `${CMAKE_INSTALL_PREFIX}/lib`
- **Headers** to `${CMAKE_INSTALL_PREFIX}/include/Rodin`
- **CMake config files** to `${CMAKE_INSTALL_PREFIX}/lib/cmake/Rodin`
- **Resources** to `${CMAKE_INSTALL_PREFIX}/share/Rodin/resources`

All resource files are stored with Git LFS. Run `git lfs pull` before
installing the full resource tree, or configure with
`-DRODIN_INSTALL_RESOURCES=OFF` for a library-only install.

### User-local Installation

```bash
cmake .. -DCMAKE_INSTALL_PREFIX=$HOME/.local
make -j4
make install
```

### Staged Installation (for packaging)

```bash
make install DESTDIR=/tmp/rodin-install
```

## Using Rodin in Your Project

### CMake Integration

Create a `CMakeLists.txt` file:

```cmake
cmake_minimum_required(VERSION 3.16)
project(MyProject CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find the installed Rodin package
find_package(Rodin REQUIRED)

# Create your executable
add_executable(my_app main.cpp)

# Link against Rodin libraries
target_link_libraries(my_app PRIVATE
  Rodin::Geometry
  Rodin::Variational
)
```

### Example Code

```cpp
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>
#include <iostream>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

int main()
{
  // Create a uniform triangular mesh
  Mesh mesh;
  mesh = mesh.UniformGrid(Polytope::Type::Triangle, {16, 16});
  
  // Define finite element space
  P1 Vh(mesh);
  
  std::cout << "Mesh has " << mesh.getCellCount() << " cells" << std::endl;
  std::cout << "FE space has " << Vh.getSize() << " DOFs" << std::endl;
  
  return 0;
}
```

### Build Your Project

```bash
mkdir build && cd build
cmake ..
make
./my_app
```

If Rodin is installed in a non-standard location:

```bash
cmake .. -DCMAKE_PREFIX_PATH=/path/to/rodin/install
```

## CMake Configuration Options

### Build Options

| Option | Description | Default |
|--------|-------------|---------|
| `RODIN_BUILD_SRC` | Build the Rodin source code | `ON` |
| `RODIN_BUILD_EXAMPLES` | Build the Rodin examples | `ON` |
| `RODIN_BUILD_COPOS` | Build the cardiovascular solvers in `copos/` | same as `RODIN_BUILD_EXAMPLES` |
| `RODIN_BUILD_COPOS_TESTS` | Build the manufactured benchmarks of COPOS | `OFF` |
| `RODIN_BUILD_UNIT_TESTS` | Build Rodin unit tests | `OFF` |
| `RODIN_BUILD_MANUFACTURED_TESTS` | Build manufactured solution tests | `OFF` |
| `RODIN_BUILD_BENCHMARKS` | Build Rodin benchmarks | `OFF` |
| `RODIN_BUILD_DOC` | Build the Rodin documentation | `OFF` |

### Feature Options

| Option | Description | Default |
|--------|-------------|---------|
| `RODIN_USE_OPENMP` | Enable OpenMP support | `OFF` (auto `ON` with `RODIN_MULTITHREADED`) |
| `RODIN_MULTITHREADED` | Enable multithreading capabilities | `ON` |
| `RODIN_THREAD_SAFE` | Enforce thread-safety | `OFF` (auto `ON` with `RODIN_MULTITHREADED`) |
| `RODIN_WITH_PY` | Build Python bindings | `OFF` |

### Solver Options

| Option | Description | Default |
|--------|-------------|---------|
| `RODIN_USE_MPI` | Enable MPI support | `OFF` |
| `RODIN_USE_PETSC` | Enable PETSc support | `ON` |
| `RODIN_USE_UMFPACK` | Enable UMFPACK solver | `OFF` |
| `RODIN_USE_CHOLMOD` | Enable CHOLMOD solver | `OFF` |
| `RODIN_USE_SPQR` | Enable SPQR solver | `OFF` |
| `RODIN_USE_KLU` | Enable KLU solver | `OFF` |
| `RODIN_USE_SUPERLU` | Enable SuperLU solver | `OFF` |
| `RODIN_USE_PASTIX` | Enable PaStiX solver | `OFF` |
| `RODIN_USE_PARDISO` | Enable Pardiso solver | `OFF` |
| `RODIN_USE_SCOTCH` | Enable Scotch support | `OFF` |
| `RODIN_USE_MUMPS` | Enable MUMPS solver | `OFF` |
| `RODIN_USE_PARU` | Enable ParU solver | `OFF` |
| `RODIN_USE_HYPRE` | Enable hypre support (BoomerAMG) | `OFF` |

### GPU Options

| Option | Description | Default |
|--------|-------------|---------|
| `RODIN_USE_KOKKOS` | Build the Rodin::Kokkos module for CUDA, HIP or SYCL GPUs | `OFF` |
| `RODIN_USE_CUDSS` | Enable NVIDIA cuDSS through CUDA-enabled Kokkos (`RODIN_USE_KOKKOS=ON`) | `OFF` |
| `RODIN_USE_ROCSOLVER` | Enable the AMD rocSOLVER direct solver, which requires `RODIN_USE_UMFPACK` | `OFF` |

The [Kokkos guide](https://cbritopacheco.github.io/rodin/docs/refs/heads/master/guides-kokkos.html)
describes the builds of Kokkos and PETSc for each GPU vendor.

### Other Options

| Option | Description | Default |
|--------|-------------|---------|
| `BUILD_SHARED_LIBS` | Build using shared libraries | `OFF` |
| `RODIN_LTO` | Compile with link time optimization | `OFF` |
| `RODIN_CODE_COVERAGE` | Compile with code coverage flags | `OFF` |
| `RODIN_SILENCE_WARNINGS` | Silence warnings outputted by Rodin | `OFF` |
| `RODIN_SILENCE_EXCEPTIONS` | Silence exceptions thrown by Rodin | `ON` |

## Available Rodin CMake Targets

When you `find_package(Rodin)`, the following targets become available:

### Core Targets
- `Rodin::Rodin` - Main interface library
- `Rodin::Geometry` - Mesh and geometry functionality
- `Rodin::Variational` - Variational formulations
- `Rodin::Solver` - Solver interfaces
- `Rodin::Math` - Mathematical utilities
- `Rodin::IO` - Input/output functionality
- `Rodin::QF` - Quadrature formulas
- `Rodin::Assembly` - Assembly routines
- `Rodin::FormLanguage` - Form language support

### Utility Targets
- `Rodin::Alert` - Logging and alerts
- `Rodin::Utility` - General utilities
- `Rodin::Context` - Execution context
- `Rodin::Serialization` - Serialization support
- `Rodin::Test` - Testing utilities

### Model Targets
- `Rodin::Eikonal` - Eikonal equation models
- `Rodin::Advection` - Advection models

### Optional Targets (when enabled)
- `Rodin::PETSc` - PETSc integration (requires `RODIN_USE_PETSC=ON`)
- `Rodin::Scotch` - Scotch integration (requires `RODIN_USE_SCOTCH=ON`)
- `Rodin::MPI` - MPI support (requires `RODIN_USE_MPI=ON`)
- `Rodin::Kokkos` - GPU meshes, assembly and solvers (requires `RODIN_USE_KOKKOS=ON`)
- `Rodin::Kokkos::PETSc` - PETSc systems on the GPU (requires `RODIN_USE_KOKKOS=ON` and `RODIN_USE_PETSC=ON`)
- `Rodin::Kokkos::MPI` - Distributed GPU meshes and spaces (requires `RODIN_USE_KOKKOS=ON`, `RODIN_USE_PETSC=ON` and `RODIN_USE_MPI=ON`)
- `Rodin::Kokkos::Kernels` - Kokkos-Kernels solvers, always available with the Kokkos module (requires `RODIN_USE_KOKKOS=ON`)
- `Rodin::Kokkos::Hypre` - hypre on the GPU (requires `RODIN_USE_KOKKOS=ON` and `RODIN_USE_HYPRE=ON`)

## Troubleshooting

### Missing Dependencies

If CMake cannot find required dependencies:

```bash
# For Eigen3
sudo apt-get install libeigen3-dev  # Ubuntu/Debian
brew install eigen                   # macOS

# For Boost
sudo apt-get install libboost-all-dev  # Ubuntu/Debian
brew install boost                      # macOS

# For Git LFS resources
sudo apt-get install git-lfs  # Ubuntu/Debian
brew install git-lfs          # macOS/Homebrew
```

### Submodules Not Initialized

If you see errors about missing third-party libraries:

```bash
git submodule update --init --recursive
```

### Git LFS Resources

All example, test, and other resource payloads are stored with Git LFS.
If these files are missing or examples fail while reading meshes, install Git
LFS and hydrate the resources:

```bash
git lfs install
git lfs pull
```

For library-only builds and CI jobs that do not need examples or installed
resources, configure with `-DRODIN_INSTALL_RESOURCES=OFF`.

### Custom Dependency Paths

If dependencies are installed in non-standard locations:

```bash
cmake .. \
  -DEigen3_DIR=/path/to/eigen3/share/eigen3/cmake \
  -DBoost_ROOT=/path/to/boost
```

## Getting Help

- **Documentation**: https://cbritopacheco.github.io/rodin/docs/
- **GitHub Issues**: https://github.com/cbritopacheco/rodin/issues
- **Examples**: See the `examples/` directory in the source tree

## License

Rodin is distributed under the Boost Software License, Version 1.0.
See the `LICENSE` file for details.

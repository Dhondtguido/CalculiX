# Building CalculiX

CalculiX can be built using either make or CMake.

Building with make requires manual adjustment of `src/Makefile` to set the correct paths to the required dependencies.

CMake supports Linux and macOS and includes Windows build profiles for MSYS2 UCRT64 (MinGW-w64 GCC and gfortran). CMake will automatically discover dependencies for the standard build if they are installed to standard paths.

## Continuous integration and releases

Ordinary pushes to branches and pull requests run four I4 (LP64) builds:
Windows UCRT64 x86_64, Ubuntu 24.04 x86_64, macOS 15 Apple Silicon (arm64)
and macOS 15 Intel (x86_64). All four run the same analytical SPOOLES test.
Both macOS jobs verify the native Mach-O architecture and use
Homebrew GCC/gfortran, OpenBLAS and ARPACK, with SPOOLES 2.2 built
from a checksum-verified Netlib source archive. Only SPOOLES is linked
statically on macOS; this is not a distributable static build.
The **Build and publish release** workflow runs all five Windows presets and
the Linux GNU LP64 build, with the existing solver, import and ILP64 ABI
checks. Run it manually from Actions to test/package a snapshot without
publishing a release (manual dispatch requires the workflow on the default
branch). Linux and macOS checks can also be run manually. macOS is CI-only;
release assets remain the five Windows variants and one Linux variant.

To publish, create a version tag on the intended, reviewed commit containing
these workflows, then push the tag. Replace the illustrative version below:

```sh
git tag -a v2.23.0 -m "CalculiX v2.23.0"
git push origin v2.23.0
```

The tag starts the full matrix. Only after every build and test succeeds,
GitHub Actions checks that all six archives exist, validates them, generates
`SHA256SUMS.txt`, and creates the GitHub Release with the binary assets and
generated release notes. Manual runs never publish. A tag containing a
hyphen produces a prerelease. Do not pre-create a published release for the
same tag; the workflow creates the release itself.

The Windows static packages need only system DLLs. The dynamic I4 package
requires the matching UCRT64 runtime packages, and the PARDISO variants
require matching Intel oneMKL runtime DLLs (not redistributed in these
archives). Linux requires matching Ubuntu 24.04 runtime packages.
Each archive includes the tested executable, license, build instructions and
dependency/build information. Windows distribution executables are stripped
of debug information after the original solver tests, their DLL imports are
compared against the original, and the stripped copies undergo the same
analytical solver tests and a version smoke test before packaging. The I8
original remains available during CI for GDB, and matching separate debug
symbols are retained as Actions artifacts for 90 days (not in the release
archives). The I8 distribution executable must be smaller than 100 MiB.
Before distributing binaries,
ensure that applicable third-party license notices and corresponding source
obligations are met for the selected dependencies.

## Windows (MSYS2 UCRT64)

Run the following commands in the **UCRT64** shell (not the MSYS shell).
Install the build tools and dependencies:

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-gcc \
  mingw-w64-ucrt-x86_64-gcc-fortran \
  mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
  mingw-w64-ucrt-x86_64-binutils \
  mingw-w64-ucrt-x86_64-openblas mingw-w64-ucrt-x86_64-arpack \
  mingw-w64-ucrt-x86_64-spooles
```

For a standard LP64 build with SPOOLES:

```sh
cmake --preset ucrt64-lp64
cmake --build --preset ucrt64-lp64 --parallel
```

The executable is `build/ucrt64-lp64/CalculiX.exe`.

### Static dependencies (SPOOLES and PaStiX)

Install the static dependencies (including METIS, SCOTCH, hwloc, libltdl and
zlib). The MSYS2 PaStiX package can be built with StarPU support, which brings
additional dependencies such as OpenCL. For this self-contained profile use
PaStiX 6.4.0 built with 32-bit indices and its internal CPU scheduler, without
StarPU, PaRSEC, MPI or CUDA. This does not disable multithreaded CPU PaStiX.
Use its internal scheduler (leave `PASTIX_SCHEDULER` unset or set it to `0`),
not the StarPU or PaRSEC scheduler.

```sh
pacman -S --needed curl tar patch mingw-w64-ucrt-x86_64-pastix \
  mingw-w64-ucrt-x86_64-pkgconf mingw-w64-ucrt-x86_64-libtool \
  mingw-w64-ucrt-x86_64-zlib
bash cmake/build-pastix-ucrt64.sh "$PWD/deps/pastix-static"
cmake --preset ucrt64-static-lp64 \
  -DCCX_STATIC_PASTIX_PREFIX="$(cygpath -am "$PWD/deps/pastix-static")"
cmake --build --preset ucrt64-static-lp64 --parallel
```

The helper builds the versioned Inria release into a separate prefix, without
replacing the MSYS2 package. If you already have a compatible static LP64 PaStiX
build without StarPU, point `CCX_STATIC_PASTIX_PREFIX` to it instead.
`CCX_STATIC_PASTIX_LIBDIR` can override its library directory. CMake rejects
PaStiX archives that require StarPU in this profile rather than importing a DLL.

`CCX_FULL_STATIC=ON` requires GCC/gfortran and PaStiX 6.4.0. The LP64
profile also requires SPOOLES; the ILP64 profile excludes it. The static
configuration does not support PaStiX4CalculiX or MKL as the BLAS/LAPACK provider. It selects the actual `.a` archives rather than `.dll.a` import
libraries. `CCX_STATIC_PREFIX` and `CCX_STATIC_LIBDIR` may be overridden if needed.
The headers and archives must come from matching LP64 builds. The Windows
static CPU-only profile is checked with a small analytical linear-elastic test
in CI. This is not comprehensive validation; verify solver results for your
application before production use.

Check the executable's direct DLL imports:

```sh
objdump -p build/ucrt64-static-lp64/CalculiX.exe | grep 'DLL Name:'
```

Only Windows system DLLs (including the system UCRT) should remain; no MinGW
runtime or solver DLLs should be required. Extra libraries supplied via
`CCX_EXTRA_LIBS` must also be static to preserve this property. Test the
executable outside the UCRT64 shell, without its `bin` directory on PATH.

### Optional multithreaded SPOOLES (Windows I4)

The existing upstream `USE_MT` implementation can be selected without
modifying CalculiX source files. For the MSYS2 UCRT64 LP64 profiles:

```sh
cmake --preset ucrt64-lp64 -DCCX_SPOOLES_MT=ON
cmake --build --preset ucrt64-lp64 --parallel
export CCX_NPROC_EQUATION_SOLVER=4
```

The same option is available for static LP64 profiles with their usual
PaStiX configuration arguments. It requires the matching SPOOLES MT
headers and library (libspoolesMT.a in MSYS2). It is OFF by default and
rejected for ILP64. Snapshot CI includes a separate optional MT build of
the dynamic profile and checks the reported CPU limit plus analytical
displacements; this does not establish a performance improvement.

### Optional dynamic Intel oneMKL PARDISO

The mixed profile keeps OpenBLAS and the other UCRT64 dependencies static,
while linking the oneMKL runtime via its import library. Supply paths to the
matching oneMKL headers and runtime import library:

```sh
cmake --preset ucrt64-pardiso-lp64 \
  -DCCX_STATIC_PASTIX_PREFIX="$(cygpath -am "$PWD/deps/pastix-static")" \
  -DCCX_PARDISO_INCLUDE_DIR=C:/path/to/mkl/include \
  -DCCX_PARDISO_LINK_LIBRARY=C:/path/to/mkl/lib/mkl_rt.lib
cmake --build --preset ucrt64-pardiso-lp64 --parallel
objdump -p build/ucrt64-pardiso-lp64/CalculiX.exe | grep 'DLL Name:'
```

Use the actual import library (`mkl_rt.lib` or `libmkl_rt.dll.a`), not a static
MKL archive. Make the matching oneMKL runtime DLLs available at execution time.
The mixed executable requires these DLLs even when another solver is selected.
Each full release run resolves the pinned Windows x86_64 oneMKL versions
from cmake/mkl-requirements.txt. Both PARDISO presets use the same generated
wheel lock and verify SHA-256 hashes during installation. If the resolution or any solver test fails, no
release is published. The actual installed versions, runtime DLL names and
pip installation report are included in each PARDISO archive. The executable
imports one versioned mkl_rt DLL in addition to Windows system DLLs;
oneMKL may load other runtime DLLs itself. Use the runtime version recorded
in the archive, not an arbitrary newer or older DLL.
Before running it, select the LP64 interface and sequential MKL threading:

```sh
export MKL_INTERFACE_LAYER=LP64
export MKL_THREADING_LAYER=SEQUENTIAL
```

This avoids a second OpenMP runtime alongside the statically linked GNU OpenMP;
PARDISO itself is single-threaded in this configuration. The normal Intel/MKL
build configuration remains unchanged.

### 64-bit integer (I8 / ILP64) Windows profiles

I4 and I8 describe the size of integer indices, not floating-point precision.
Both builds retain CalculiX's double-precision floating-point calculations.

The ILP64 configuration excludes SPOOLES and uses matching 64-bit PaStiX,
SPM, SCOTCH, ARPACK and OpenBLAS libraries. METIS is disabled in this profile.
Use a separate UCRT64 environment: the MSYS2 SCOTCH and SCOTCH64 packages
conflict, and the stock MSYS2 PaStiX package uses 32-bit indices.

In that separate environment, install the same GNU build tools plus:

```sh
pacman -S --needed curl tar patch mingw-w64-ucrt-x86_64-openblas64 \
  mingw-w64-ucrt-x86_64-arpack64 mingw-w64-ucrt-x86_64-scotch64 \
  mingw-w64-ucrt-x86_64-hwloc mingw-w64-ucrt-x86_64-pkgconf \
  mingw-w64-ucrt-x86_64-libtool mingw-w64-ucrt-x86_64-zlib \
  mingw-w64-ucrt-x86_64-bzip2 mingw-w64-ucrt-x86_64-xz
bash cmake/build-pastix-ucrt64.sh "$PWD/deps/pastix-static-i8" 8
cmake --preset ucrt64-static-ilp64 \
  -DCCX_STATIC_PASTIX_PREFIX="$(cygpath -am "$PWD/deps/pastix-static-i8")"
cmake --build --preset ucrt64-static-ilp64 --parallel
```

For dynamic PARDISO, use `ucrt64-pardiso-ilp64` with the same oneMKL
header/import library arguments as for LP64. Set `MKL_INTERFACE_LAYER=ILP64`
and `MKL_THREADING_LAYER=SEQUENTIAL` before execution. Never use an LP64
oneMKL interface with an I8 executable. Keep `PASTIX_ORDERING=0` (SCOTCH).
The I8 helper explicitly selects the ILP64 LAPACKE interface and disables
multi-threaded SCOTCH ordering while retaining multi-threaded PaStiX factorization
and solve. The Windows static I8 profile also forces PaStiX double precision
(`IPARM_MIXED=0`) to avoid a crash observed in the mixed-precision triangular
solve with OpenBLAS64. I4 retains the original mixed-precision behavior.
Existing CalculiX C/Fortran files, including its PaStiX 6.4.0 binding,
are not edited in the checkout. Windows static builds require the MSYS2
`patch` utility and apply a versioned compatibility patch only to a private
copy under the CMake build directory. This is a build-time workaround, not a
fix for the underlying mixed-precision crash. Non-static builds use the
original upstream binding.
The I8 helper uses the OpenBLAS64 CBLAS and LAPACKE headers in place of
the fallback headers bundled with PaStiX and SPM, and checks their integer
widths and TRSM prototypes. This avoids mixing 32-bit BLAS declarations
with 64-bit BLAS binaries on Windows (LLP64). The helper also corrects the
randomized QR kernels' four-element LARNV seed arrays to use `lapack_int`
and treats incompatible pointer types as errors. CI checks the LARNV seed
update and surrounding memory guards. The helper builds only the required
`pastix`, `pastix_kernels` and `spm` library targets, excluding upstream
example and test executables from the private installation. CalculiX CI
still runs its own numerical and ABI tests. CI verifies the actual
compiler header dependencies, the selected precision, the linked OpenBLAS64
triangular solves, ARPACK64 eigenproblem and SCOTCH64 ordering at runtime.

## 1. Prerequisites

Building CalculiX requires the following dependencies installed on your system:

- C and Fortran compilers with OpenMP support (e.g. GCC)
- a BLAS and LAPACK implementation (e.g. OpenBLAS)
- ARPACK/ARPACK-ng

Additionally, at least one of the following sparse linear solvers must be provided:

- SPOOLES (enabled as default)
- PARDISO (provided as part of Intel oneAPI)
- PaStiX (either upstream v6.4.0 or PaStiX4CalculiX, see below for more information)

If you build on Linux, you might be able to install the dependencies from your distributions package manager. For example, on Ubuntu 24.04 you can install all required dependencies for a build with SPOOLES via
```
sudo apt install gfortran libopenblas-dev libarpack2-dev libspooles-dev 
```
and for building with CMake you also need to install CMake via
```
sudo apt install cmake
```

## 2. Building with CMake

CalculiX ships with CMake presets to provide you with several preconfigured build specifications for GCC or Intel (LLVM) compilers and 32- or 64-bit integers.

__Note:__ 64-bit integer support is only needed for *very* large models where e.g. node indices exceed the limits of 32-bit integers. If you enable 64-bit support you need to also provide 64-bit enabled versions of the dependencies (BLAS, ARPACK, and the solvers). SPOOLES does not support 64-bit integers.

Using the `gnu-lp64` preset (GCC, 32-bit integers and SPOOLES solver) distributed with CalculiX, you may configure and then build by running the following commands at the project root:
```
cmake --preset gnu-lp64
cmake --build --preset gnu-lp64 -j
```
Note that the build directory is defined in the preset, see `CMakePresets.json` for more details. Therefore, the executable is found in this case at `build/gnu-lp64/CalculiX`.

Standard CMake workflows apply, for example a debug build next to the release build may be configured and built by
```
cmake -B build/gnu-lp64-debug --preset gnu-lp64 -DCMAKE_BUILD_TYPE=Debug
cmake --build build/gnu-lp64-debug -j
```

**Note:** If the dependencies are not installed to standard paths, CMake might fail discovering them automatically. See section 2.3 below on how to tell CMake where to look in such cases. 

### 2.1 Building with Intel oneAPI compilers

**Note:** If you build using CMake, you need to use Intel oneMKL version 2021.3 or later, since Intel shipped the CMake config module MKLConfig.cmake which we rely on starting from this oneAPI version.

Source your Intel oneAPI installation's `setvars.sh` script and pick one of the two Intel presets from `CMakePresets.json`, i.e. to build CalculiX with the MKL PARDISO solver:
```
source </path/to/intel/compiler/root>/setvars.sh
cmake --preset intel-llvm-lp64 -DPARDISO=ON
cmake --build --preset intel-llvm-lp64 -j
```
You need to substitute the correct path to `setvars.sh` for the Intel oneAPI installation you wish to use. Furthermore, note that the build path is `build/intel-llvm-lp64` as defined in the `intel-llvm-lp64` preset, see `CMakePresets.json` for more details.

### 2.2 Solvers

The CMake build supports the SPOOLES, PARDISO and PaStiX solvers by enabling their corresponding CMake options at CMake configure time. SPOOLES is set as default but you may build CalculiX with any combination of the supported solvers.

#### 2.2.1 SPOOLES

Configure the CalculiX build with SPOOLES with `cmake --preset gnu-lp64 -DSPOOLES=ON`.

#### 2.2.2 PARDISO

Building CalculiX with PARDISO requires Intel oneAPI MKL. See the instructions above for Intel oneAPI compilers, or the Windows mixed static/dynamic profile described at the beginning of this document.

#### 2.2.3 PaStiX

The CMake build supports building CalculiX with either one of currently two variants of PaStiX.

- PaStiX v6.4.0 as released by [Inria](https://gitlab.inria.fr/solverstack/pastix/-/releases/v6.4.0)
- PaStiX4CalculiX ([commit d6b493b](https://github.com/Dhondtguido/PaStiX4CalculiX/tree/d6b493bc431ecf860b3578a2ee6a25f392eb44be)) which has been forked from PaStiX v6.0.1

__Note:__ PaStiX4CalculiX contains some optimizations for reusing reorderings of the sparse matrix structure in case of repeated solves of an equation system where only the values but not the sparsity patterns change. While these optimizations have been [shown](https://mediatum.ub.tum.de/1575696) in the past to improve performance e.g. in some contact problems, they have not been merged in upstream PaStiX.

__Note:__ Inria's official PaStiX v6.4.0 release is supported to allow easier building of CalculiX by

- using the CMake config package provided by upstream PaStiX for automatic discovery 
- supporting PaStiX builds without CUDA
- supporting PaStiX builds with CUDA on current CUDA versions
- supporting PaStiX binary installations installed from package managers (e.g. `pacman` or `Spack`).

To build CalculiX with PaStiX4CalculiX, configure the build with `cmake --preset gnu-ilp64 -DPASTIX4CALCULIX=ON` before building.

To build CalculiX with Inrias official PaStiX v6.4.0, configure the build with `cmake --preset gnu-ilp64 -DPASTIX=ON` before building. CMake will automatically swap in the correct binding for this PaStiX release for the build from the `cmake/compat/pastix/v6.4.0` folder without touching `src/`.

__Note:__ Outside the Windows static CPU-only LP64 profile described above, use the ILP64-flavored presets `gnu-ilp64` or `intel-llvm-ilp64` with matching 64-bit integer dependencies. The Windows LP64 profile has a limited analytical smoke test, not full numerical regression coverage.

### 2.3 Dependencies in non-standard paths

If you have some of the dependencies installed manually into non-standard paths, CMake might not be able to find them on its own. In such cases, you can specify the path(s) to their installation(s) directly in the call to CMake, for example:

- __OpenBLAS:__ Use `CMAKE_PREFIX_PATH`, for example with OpenBLAS installed to `/opt/openblas/` invoke CMake with `cmake --preset gnu-lp64 -DCMAKE_PREFIX_PATH=/opt/openblas/`.
- __ARPACK-ng:__ Use `-Darpackng_DIR`, for example with ARPACK-ng installed to `/opt/arpackng`, invoke CMake with `cmake --preset gnu-lp64 -Darpackng_DIR=/opt/arpackng/lib64/cmake/arpackng`.
- (Legacy) __ARPACK:__ Use `-DARPACK_ROOT` or `-DARPACK_LIBRARY_DIR` to point at your ARPACK installation's root or library directory.
- __SPOOLES:__ Use either `-DSPOOLES_ROOT` or `-DSPOOLES_LIBRARY_DIR` and `-DSPOOLES_INCLUDE_DIR` for your SPOOLES installation's root or library/include directories, respectively.
- __PARDISO__/__MKL__/__Intel oneAPI:__ No intervention needed - handled by Intel oneAPI's `setvars.sh` script, see section 2.1 above. 
- __PaStiX:__ Use `-DPASTIX_DIR` and `-DSCOTCH_DIR`, for example `cmake --preset gnu-ilp64 -DPASTIX_DIR=/opt/pastix/lib/cmake/pastix -DSCOTCH_DIR=/opt/scotch/lib64/cmake/scotch`.
- __PaStiX4CalculiX:__ Append the `pkgconfig` path of your PaStiX4CalculiX installation to `PKG_CONFIG_PATH` and use `-D<libname>_DIR` for the transitive dependencies, for example `PKG_CONFIG_PATH="/opt/pastix4calculix/lib/pkgconfig:${PKG_CONFIG_PATH}" cmake --preset gnu-ilp64 -DSCOTCH_DIR=/opt/scotch/lib64/cmake/scotch`.

### 2.4 Patching hooks

The CMake build exposes a set of patching hooks that allow you to modify or expand on the CalculiX sources without directly overwriting the files in `src/` or patching `CMakeLists.txt`.

They are plain CMake variables, so they can be set via `-D` at configure time (e.g. in a toolchain or custom preset).

| Variable                    | Description                                                                |
|-----------------------------|----------------------------------------------------------------------------|
| `CCX_SOURCE_EXCLUDES`       | List of `src/<basename>` entries to remove from the build (e.g. `utemp.f`) |
| `CCX_SOURCE_ADDITIONS`      | List of absolute paths of extra source files to compile                    |
| `CCX_EXTRA_COMPILE_DEFS`    | Additional compile definitions (e.g. for preprocessor macros )             |
| `CCX_EXTRA_COMPILE_OPTIONS` | Additional compile options (e.g. `-march=native`)                          |
| `CCX_EXTRA_INCLUDE`         | Additional include directories                                             |
| `CCX_EXTRA_LIBS`            | Additional link libraries                                                  |

For example, overriding an existing source file can be done using CMake:
```
cmake --preset gnu-lp64 \
  -DCCX_SOURCE_EXCLUDES=myfile.f \
  -DCCX_SOURCE_ADDITIONS=/path/to/myfile_alt.f
```

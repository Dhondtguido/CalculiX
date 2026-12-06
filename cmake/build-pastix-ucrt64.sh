#!/usr/bin/env bash
# Build CPU-only PaStiX 6.4.0 with matching LP64 or ILP64 indices.
# Use a private prefix so that the installed MSYS2 PaStiX remains untouched.
set -euo pipefail

if [[ "$#" -lt 1 || "$#" -gt 2 || "${MSYSTEM:-}" != UCRT64 ]]; then
  echo "Usage (in MSYS2 UCRT64): $0 INSTALL_PREFIX [4|8]" >&2
  exit 1
fi

index_bytes="${2:-4}"
blas_args=()
case "$index_bytes" in
  4) int64=OFF; metis=ON ;;
  8)
    int64=ON; metis=OFF
    # MSYS2 SCOTCH64 conflicts with SCOTCH; use a separate environment.
    # Select the ILP64 OpenBLAS library and headers, including its C interfaces.
    mingw_prefix="$(cygpath -am "$MINGW_PREFIX")"
    blas_args+=(
      "-DBLA_VENDOR=OpenBLAS"
      "-DBLA_PREFER_PKGCONFIG=ON"
      "-DBLA_PKGCONFIG_BLAS=openblas64"
      "-DBLA_PKGCONFIG_LAPACK=openblas64"
      # LAPACKE's integer typedef is controlled by LAPACK_ILP64, not BLA_SIZEOF_INTEGER.
      "-DCMAKE_C_FLAGS=-I$mingw_prefix/include/openblas64 -DLAPACK_ILP64 -Werror=incompatible-pointer-types"
      # Isolate the SCOTCH64 ordering path from threaded SCOTCH contexts.
      # This does not disable the parallel PaStiX numerical factorization/solve.
      "-DPASTIX_ORDERING_SCOTCH_MT=OFF"
      "-DCBLAS_INCDIR=$mingw_prefix/include/openblas64"
      "-DLAPACKE_INCDIR=$mingw_prefix/include/openblas64"
    )
    ;;
  *) echo "Integer size must be 4 or 8" >&2; exit 1 ;;
esac

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
prefix="$(cygpath -am "$1")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"

curl --fail --location --retry 3 \
  https://files.inria.fr/pastix/releases/v6/pastix-6.4.0.tar.gz \
  --output pastix-6.4.0.tar.gz
echo '891d426188eed56c1075fb34d2d80132593a1536ffc05cf333567f68a4811e55  pastix-6.4.0.tar.gz' | sha256sum --check
mkdir src
tar -xf pastix-6.4.0.tar.gz -C src --strip-components=1

if [[ "$index_bytes" == 8 ]]; then
  # The release ships fallback CBLAS declarations in its own include
  # directories. With Windows x64 (LLP64), both int and long are 32-bit;
  # even a 64-bit PaStiX index is narrowed if a BLAS prototype says int.
  # Use the declarations from the exact OpenBLAS64 installation instead
  # of casting individual TRSM arguments or changing the installed SDK.
  # Do the same for bundled SPM and its LAPACKE declarations.
  test -f "$MINGW_PREFIX/include/openblas64/cblas.h"
  test -f "$MINGW_PREFIX/include/openblas64/lapacke.h"
  for dir in src/include src/spm/include; do
    test -f "$dir/cblas.h"
    test -f "$dir/lapacke.h"
    echo "Original CBLAS TRSM declaration ($dir):"
    grep -A4 -m1 'cblas_dtrsm(' "$dir/cblas.h"
    cp "$script_dir/patches/pastix-6.4.0/cblas.h" "$dir/cblas.h"
    cp "$script_dir/patches/pastix-6.4.0/lapacke.h" "$dir/lapacke.h"
    # Compile an ABI probe through the same local header names used by
    # PaStiX and SPM. Explicitly check the full DTRSM and STRSM signatures,
    # including dimensions passed in 64-bit Windows argument slots.
    cp "$script_dir/patches/pastix-6.4.0/abi-header-check.c" abi-header-check.c
    gcc -std=c11 -I"$dir" -DLAPACK_ILP64 -fsyntax-only abi-header-check.c
    echo "PASS: $dir CBLAS/LAPACKE ILP64 headers and TRSM prototypes"
  done

  # LAPACKE LARNV updates all four elements of ISEED in place. The
  # release's randomized QR kernels use int[4], which is too small
  # for ILP64. Correct the original precision templates, not generated
  # files; retain the exact seed values and do not cast pointers.
  # All three files were present in the pinned archive in the validated build.
  # Fail on missing files, unexpected declarations or partial application.
  for file in src/kernels/core_zrqrcp.c src/kernels/core_zrqrrt.c src/kernels/core_ztqrcp.c; do
    test -f "$file"
    test "$(grep -Ec '^[[:space:]]*int[[:space:]]+SEED[[:space:]]*\[4\]' "$file")" -eq 1
  done
  patch --dry-run --batch --forward --fuzz=0 -d src -p1 < "$script_dir/patches/pastix-6.4.0/ilp64-larnv.patch"
  patch --batch --forward --fuzz=0 -d src -p1 < "$script_dir/patches/pastix-6.4.0/ilp64-larnv.patch"
  for file in src/kernels/core_zrqrcp.c src/kernels/core_zrqrrt.c src/kernels/core_ztqrcp.c; do
    test "$(grep -Ec '^[[:space:]]*lapack_int[[:space:]]+SEED[[:space:]]*\[4\]' "$file")" -eq 1
    echo "PASS: ILP64 random seed in $file"
  done
  # Record all LAPACKE call sites for review, excluding bundled prototypes.
  # Build all enabled kernels with the real ILP64 declarations and make
  # incompatible pointer arguments an error, even with older GCC versions.
  grep -RnE --include='*.c' 'LAPACKE_[[:alnum:]_]+[[:space:]]*\(' src/kernels src/spm/src > lapacke-call-sites.txt
  echo "LAPACKE call sites in kernels and SPM: $(wc -l < lapacke-call-sites.txt)"
  grep -nE 'larnv|geqp3|gesdd|gesvd|[shzcd]getrf|[shzcd]getrs|[shzcd]sytrf|[shzcd]hetrf' lapacke-call-sites.txt || true
fi

cmake -S src -B build -G Ninja \
  -DCMAKE_C_COMPILER=gcc -DCMAKE_Fortran_COMPILER=gfortran \
  -DCMAKE_BUILD_TYPE="${CCX_PASTIX_BUILD_TYPE:-Release}" \
  -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DBUILD_DOCUMENTATION=OFF \
  -DPASTIX_INT64="$int64" -DPASTIX_WITH_STARPU=OFF -DPASTIX_WITH_PARSEC=OFF \
  -DPASTIX_WITH_CUDA=OFF -DPASTIX_WITH_MPI=OFF \
  -DPASTIX_ORDERING_PTSCOTCH=OFF -DPASTIX_ORDERING_SCOTCH=ON \
  -DPASTIX_ORDERING_METIS="$metis" -DPASTIX_WITH_EXTERNAL_SPM=OFF \
  -DPASTIX_WITH_FORTRAN=OFF \
  -DBLA_SIZEOF_INTEGER="$index_bytes" "${blas_args[@]}"
# Only the three archives are needed by CalculiX. The upstream example
# and test targets are included in ALL even with BUILD_TESTING=OFF.
cmake --build build --parallel 4 --target pastix pastix_kernels spm
echo "PASS: required PaStiX, PaStiX kernels and SPM archives built"

if [[ "$index_bytes" == 8 ]]; then
  # Inspect actual compiled dependencies, not just CMake's library search.
  # Fail if the generated triangular-solve kernels did not use OpenBLAS64.
  ninja -C build -t deps | tr '\\' '/' > compiler-dependencies.txt
  for precision in s d; do
    awk -v kernel="solve_${precision}trsmsp.c" '
      /^[^[:space:]]/ { active = index($0, kernel) != 0 }
      active && /\/openblas64\/cblas\.h$/ { found = 1 }
      END { exit !found }
    ' compiler-dependencies.txt
    echo "PASS: PaStiX ${precision}TRSM compiled with OpenBLAS64 CBLAS"
  done
fi

# The SPM bundled with PaStiX 6.4.0 has a generated install script that can contain native Windows
# separators in the paths of its generated precision headers. CMake
# interprets \s as an invalid escape. Normalize only these header paths,
# not arbitrary escape sequences elsewhere in the install script.
sed -i 's@/include\\spm\\@/include/spm/@g' build/spm/cmake_install.cmake
# The top-level install scripts normally recurse into examples which have
# deliberately not been built. Exclude only the example/test subdirectory
# install scripts from this private install, retaining library/header/export
# rules and all other installation diagnostics.
for script in build/cmake_install.cmake build/spm/cmake_install.cmake; do
  test -f "$script"
  sed -i -E '/^[[:space:]]*include\("[^"]*\/(example|examples|test|tests)\/cmake_install\.cmake"\)[[:space:]]*$/d' "$script"
done
# Ensure no example/test install recursion remains at these two levels.
if grep -nE 'include\("[^"]*\/(example|examples|test|tests)\/cmake_install\.cmake"' \
    build/cmake_install.cmake build/spm/cmake_install.cmake; then
  echo "Unexpected PaStiX example/test install rule" >&2
  exit 1
fi
cmake --install build
for archive in pastix pastix_kernels spm; do
  test -f "$prefix/lib/lib$archive.a"
done
test -f "$prefix/include/pastix.h"
test -f "$prefix/include/spm.h"

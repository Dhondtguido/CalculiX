#!/usr/bin/env bash
set -euo pipefail
preset="${1:?preset required}"
case "$preset" in
  ucrt64-lp64)          variant=i4-dynamic; runtime='Requires MSYS2 UCRT64 runtime packages: mingw-w64-ucrt-x86_64-gcc-libs, mingw-w64-ucrt-x86_64-libgfortran, mingw-w64-ucrt-x86_64-openblas, mingw-w64-ucrt-x86_64-arpack, mingw-w64-ucrt-x86_64-spooles. Use the UCRT64 shell or add its bin directory to PATH. SPOOLES only.' ;;
  ucrt64-static-lp64)   variant=i4-static; runtime='Only Windows system DLLs required. SPOOLES and PaStiX.' ;;
  ucrt64-pardiso-lp64)  variant=i4-pardiso; runtime='Requires matching Intel oneMKL runtime DLLs on PATH; see mkl-packages.txt, mkl-runtime.txt and dll-imports.txt. Set MKL_INTERFACE_LAYER=LP64 and MKL_THREADING_LAYER=SEQUENTIAL. SPOOLES, PaStiX and PARDISO.' ;;
  ucrt64-static-ilp64)  variant=i8-static; runtime='Only Windows system DLLs required. PaStiX ILP64, double precision.' ;;
  ucrt64-pardiso-ilp64) variant=i8-pardiso; runtime='Requires matching Intel oneMKL runtime DLLs on PATH; see mkl-packages.txt, mkl-runtime.txt and dll-imports.txt. Set MKL_INTERFACE_LAYER=ILP64 and MKL_THREADING_LAYER=SEQUENTIAL. PaStiX ILP64 and PARDISO.' ;;
  *) exit 1 ;;
esac
mkdir -p release/stage
test -s release/stage/CalculiX.exe
cp LICENSE INSTALL.md packages.txt dll-imports.txt link-command.txt release-sizes.txt release/stage/
printf '%s\n' "CalculiX Windows x86_64 ($variant)" "$runtime" "Commit: $GITHUB_SHA" "Source: $GITHUB_SERVER_URL/$GITHUB_REPOSITORY/tree/$GITHUB_SHA" "The executable has been stripped of debug information and retested. I8 debug symbols are available separately in Actions. See INSTALL.md for build instructions and validation limits. Third-party runtime DLLs are not bundled." > release/stage/README.txt
files=(CalculiX.exe LICENSE INSTALL.md packages.txt dll-imports.txt link-command.txt release-sizes.txt README.txt)
if [[ "$preset" == ucrt64-pardiso-* ]]; then
  cp mkl-packages.txt mkl-runtime.txt mkl-install-report.json release/stage/
  files+=(mkl-packages.txt mkl-runtime.txt mkl-install-report.json)
fi
(cd release/stage && cmake -E tar cf "../CalculiX-windows-x86_64-$variant.zip" --format=zip "${files[@]}")

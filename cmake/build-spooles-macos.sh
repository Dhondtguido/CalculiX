#!/usr/bin/env bash
# Build the legacy SPOOLES dependency only; no CalculiX source is patched.
# Netlib archive checksum and portability fixes are also used by
# https://github.com/costerwi/homebrew-calculix/blob/main/calculix-ccx.rb
set -euo pipefail
prefix="${1:?Usage: build-spooles-macos.sh /path/to/empty/directory}"
mkdir -p "$prefix"
archive="$prefix/spooles.2.2.tgz"
curl --fail --location --retry 3 https://www.netlib.org/linalg/spooles/spooles.2.2.tgz -o "$archive"
printf '%s  %s\n' a84559a0e987a1e423055ef4fdf3035d55b65bbe4bf915efaa1a35bef7f8c5dd "$archive" | shasum -a 256 -c -
tar -xzf "$archive" -C "$prefix"
test -f "$prefix/SPOOLES.h"
# Recursive legacy makefiles include Make.inc and do not reliably propagate CC.
sed -i '' 's|/usr/lang-4.0/bin/cc|/usr/bin/clang|g' "$prefix/Make.inc"
if grep -q '/usr/lang-4.0/bin/cc' "$prefix/Make.inc"; then
  echo 'Legacy compiler path remains in Make.inc' >&2
  exit 1
fi
# Netlib's global makefile references a nonexistent source file on macOS.
sed -i '' 's/drawTree\.c/tree.c/g' "$prefix/Tree/src/makeGlobalLib"
# IVinit takes an integer, not a null pointer.
sed -i '' 's/IVinit(nfront, NULL)/IVinit(nfront, 0)/g' "$prefix/ETree/src/transform.c"
# Legacy C source is built with Apple's native C compiler; CalculiX itself
# uses matching Homebrew GCC and gfortran with GNU OpenMP.
make -C "$prefix" lib CC=/usr/bin/clang CFLAGS='-O2 -std=gnu89 -Wno-int-conversion -Wno-incompatible-pointer-types'
test -s "$prefix/spooles.a"

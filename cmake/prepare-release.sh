#!/usr/bin/env bash
set -euo pipefail
preset="${1:?preset required}"
original="build/$preset/CalculiX.exe"
staged=release/stage/CalculiX.exe
mkdir -p release/stage release/debug
cp "$original" "$staged"
if [[ "$preset" == *-ilp64 ]]; then
  objcopy --only-keep-debug "$original" release/debug/CalculiX.debug
  test -s release/debug/CalculiX.debug
fi
strip --strip-debug "$staged"
if [[ "$preset" == *-ilp64 ]]; then
  objcopy --add-gnu-debuglink=release/debug/CalculiX.debug "$staged"
fi
objdump -h "$staged" > release-sections.txt
if grep -Eq '[[:space:]]\.(debug|zdebug)_' release-sections.txt; then
  echo "Unexpected DWARF section in distribution executable" >&2
  exit 1
fi
objdump -p "$staged" | grep 'DLL Name:' > release-dll-imports.txt
diff -u dll-imports.txt release-dll-imports.txt
before=$(stat -c %s "$original")
after=$(stat -c %s "$staged")
printf 'Original EXE: %s bytes\nRelease EXE: %s bytes\n' "$before" "$after" | tee release-sizes.txt
if [[ "$preset" == *-ilp64 ]]; then
  test "$after" -lt "$before"
  test "$after" -lt 104857600
  objdump -s -j .gnu_debuglink "$staged" > release-debuglink.txt
  sha256sum release/debug/CalculiX.debug "$staged" > release/debug/SHA256SUMS.txt
fi

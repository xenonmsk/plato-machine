#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${FLINT_PREFIX:?point to FLINT}"
kernel="$(cd ../../annulus-witnesses/verification/h1/witness && pwd)"
py="${PYTHON:-python3}"
work=$(mktemp -d)
"$py" -IB bind.py "$kernel"
sed -n '6,/^} \/\/ namespace$/p' minimum.cpp >"$work/kernel.inc"
for exe in minimum transport isolate; do
  "${CXX:-clang++}" -std=c++17 -O3 -UNDEBUG -fno-fast-math -ffp-contract=off -I"$work" -I. -I"$kernel" -I"$FLINT_PREFIX/include" -L"$FLINT_PREFIX/lib" "$exe.cpp" -o "$work/$exe" -lflint -lmpfr -lgmp
done
if [[ -n "${LIBS_DIR:-}" ]]; then export DYLD_LIBRARY_PATH="$LIBS_DIR"; fi
"$work/minimum" 43 >"$work/peak"
cmp run43.txt "$work/peak"
"$work/transport" 45 50 50 51 >"$work/boxes"
cmp charts.txt "$work/boxes"
"$work/isolate" >"$work/tangent"
cmp trace "$work/tangent"
"$py" -IB island-interval.py
for file in minimum transport isolate kernel.inc peak boxes tangent; do unlink "$work/$file"; done
rmdir "$work"

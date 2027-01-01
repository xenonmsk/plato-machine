#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
cpp=(-I.)
ld=()
if [[ -n "${FLINT_PREFIX:-}" ]]; then
  cpp+=("-I$FLINT_PREFIX/include")
  ld+=("-L$FLINT_PREFIX/lib" -lflint -lmpfr -lgmp)
elif command -v pkg-config >/dev/null && pkg-config --exists flint; then
  read -ra cpp <<< "$(pkg-config --cflags flint)"
  read -ra ld <<< "$(pkg-config --libs flint)"
else
  ld+=(-lflint -lmpfr -lgmp)
fi
"${CXX:-c++}" -std=c++17 -O3 -ffp-contract=off -fno-fast-math "${cpp[@]}" family.cpp "${ld[@]}" -o build/family
"${CXX:-c++}" -std=c++17 -O3 -ffp-contract=off -fno-fast-math "${cpp[@]}" quarter.cpp "${ld[@]}" -o build/quarter
"${CXX:-c++}" -DTRISOLARIS_LONG_WINDING -std=c++17 -O3 -ffp-contract=off -fno-fast-math "${cpp[@]}" quarter.cpp "${ld[@]}" -o build/long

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
"${CXX:-c++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
   "${cpp[@]}" shooting.cpp "${ld[@]}" -o build/flight
"${CXX:-c++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
   "${cpp[@]}" fold.cpp "${ld[@]}" -o build/fold

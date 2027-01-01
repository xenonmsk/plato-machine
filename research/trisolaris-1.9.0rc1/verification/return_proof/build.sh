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
out=build/kernel
if [[ "${1:-}" == --arb ]]; then
    cpp+=(-DALL_ARB -DWITH_EVENTS -DWITH_APPROACH -DAPPROACH_NODES)
    "${CXX:-c++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
        "${cpp[@]}" kernel.cpp "${ld[@]}" -o build/arb
    exit
elif [[ "${1:-}" == --bare ]]; then
    out=build/bare
elif [[ "${1:-}" == --events ]]; then
    out=build/events
    cpp+=(-DWITH_EVENTS)
elif [[ -n "${1:-}" ]]; then
    echo 'Usage: bash build.sh [--bare|--events|--arb]' >&2
    exit 2
else
    cpp+=(-DWITH_EVENTS -DWITH_APPROACH -DAPPROACH_NODES)
fi
"${CXX:-clang++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
    -Xclang -fexperimental-max-bitint-width=768 -DTRISOLARIS_DIAGONALS \
    "${cpp[@]}" kernel.cpp "${ld[@]}" -o "$out"

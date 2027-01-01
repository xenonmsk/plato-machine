#!/usr/bin/env bash
# Native kernels for the catalogue and submitted candidates. No network access.
set -eu
cd "$(dirname "$0")"
mkdir -p build
flags=(-std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wno-unqualified-std-cast-call)
libs=(-lgmpxx -lgmp)
if [[ -n "${GMP_DIR:-}" ]]; then
    flags+=("-I$GMP_DIR/include")
    if [[ -r "$GMP_DIR/lib/libgmpxx.a" && -r "$GMP_DIR/lib/libgmp.a" ]]; then
        libs=("$GMP_DIR/lib/libgmpxx.a" "$GMP_DIR/lib/libgmp.a")
    else
        libs=("-L$GMP_DIR/lib" -lgmpxx -lgmp)
    fi
fi
if [[ "${1:-}" == "--narrow-only" ]]; then
    for program in polish segments; do
        "${CXX:-clang++}" "${flags[@]}" -Xclang -fexperimental-max-bitint-width=768 \
            -DEXTENDED -DNARROW "native/$program.cpp" "${libs[@]}" -o "build/${program}_narrow"
    done
    exit 0
fi
if [[ "${1:-}" == "--euler-only" ]]; then
    "${CXX:-clang++}" "${flags[@]}" native/variations.cpp "${libs[@]}" -o build/variations
    "${CXX:-clang++}" "${flags[@]}" native/cartesian.cpp "${libs[@]}" -o build/cartesian
    exit 0
fi
if [[ -n "${1:-}" && "${1:-}" != "--cartesian-only" ]]; then
    echo "Usage: bash verification/build.sh [--cartesian-only | --narrow-only | --euler-only]" >&2
    exit 1
fi
"${CXX:-clang++}" "${flags[@]}" native/cartesian.cpp "${libs[@]}" -o build/cartesian
if [[ "${1:-}" == "--cartesian-only" ]]; then
    exit 0
fi
"${CXX:-clang++}" "${flags[@]}" native/variations.cpp "${libs[@]}" -o build/variations
for bits in 128 192; do
    "${CXX:-clang++}" "${flags[@]}" -Xclang -fexperimental-max-bitint-width=512 \
        -ffp-contract=fast -fno-fast-math -DBITS="$bits" native/interval.cpp "${libs[@]}" -o "build/interval$bits"
done
for digits in 6 8; do
    "${CXX:-clang++}" "${flags[@]}" -DDIGITS="$digits" native/precision.cpp \
        "${libs[@]}" -o "build/precision$digits"
done
for program in polish segments; do
    "${CXX:-clang++}" "${flags[@]}" -Xclang -fexperimental-max-bitint-width=512 \
        "native/$program.cpp" "${libs[@]}" -o "build/$program"
done
for program in polish segments; do
    "${CXX:-clang++}" "${flags[@]}" -Xclang -fexperimental-max-bitint-width=640 -DEXTENDED \
        "native/$program.cpp" "${libs[@]}" -o "build/${program}_extended"
done

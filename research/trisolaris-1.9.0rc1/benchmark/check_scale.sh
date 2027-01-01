#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
flags=(-std=c++17 -O2 -fno-fast-math -ffp-contract=off -Xclang -fexperimental-max-bitint-width=768)
libs=(-lgmpxx -lgmp)
if [[ -n "${GMP_DIR:-}" ]]; then
    flags+=("-I$GMP_DIR/include")
    libs=("$GMP_DIR/lib/libgmpxx.a" "$GMP_DIR/lib/libgmp.a")
fi
for spec in 128:64:44 256:128:88;do
    IFS=: read -r p h n <<< "$spec"
    "${CXX:-clang++}" "${flags[@]}" -DFRACTION="$p" -DHEADROOM="$h" -DDEGREE="$n" check_scale.cpp "${libs[@]}" -o "build/scale$p"
    "build/scale$p"
done

#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
libs=(-lgmpxx -lgmp)
flags=(-std=c++17 -O3 -fno-fast-math -ffp-contract=off -Xclang -fexperimental-max-bitint-width=768 -fPIC)
if [[ -n "${GMP_DIR:-}" ]]; then
    flags+=("-I$GMP_DIR/include")
    libs=("$GMP_DIR/lib/libgmpxx.a" "$GMP_DIR/lib/libgmp.a")
fi
if [[ "${1:-}" == "--check" ]]; then
    for spec in 128:64:44 256:128:88;do
        IFS=: read -r p h n <<< "$spec"
        "${CXX:-clang++}" "${flags[@]}" -DFRACTION="$p" -DHEADROOM="$h" -DDEGREE="$n" check_products.cpp "${libs[@]}" -o "build/check$p"
        "build/check$p"
    done
    exit 0
fi
if [[ "$(uname)" == Darwin ]]; then flags+=(-dynamiclib); else flags+=(-shared); fi
for spec in 128:64:44 256:128:88;do
    IFS=: read -r p h n <<< "$spec"
    "${CXX:-clang++}" "${flags[@]}" -DFRACTION="$p" -DHEADROOM="$h" -DDEGREE="$n" flow.cpp "${libs[@]}" -o "build/flow$p.so"
done

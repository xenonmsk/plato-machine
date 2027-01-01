#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
for setup in 'float 26 0 0' 'middle 42 86 128' 'wide 88 208 256' 'deep 104 260 320'; do
  read -r name order fraction width <<< "$setup"
  more=(-DTRACE_BITS=52)
  if [[ "$fraction" != 0 ]]; then
    more=(-DFRACTION="$fraction" -DWIDTH="$width" -DTRACE_BITS="$fraction")
  fi
  "${CXX:-clang++}" -std=c++17 -Xclang -fexperimental-max-bitint-width=768 -O3 -ffp-contract=off -fno-fast-math \
    -DORDER="$order" "${more[@]}" integrate.cpp -o build/"$name"
done

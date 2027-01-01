#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
"${CXX:-clang++}" -Xclang -fexperimental-max-bitint-width=768 -std=c++17 -O3 -Wall -Wextra kernel.cpp -o build/replay

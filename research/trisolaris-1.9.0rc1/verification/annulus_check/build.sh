#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
"${CXX:-clang++}" -Xclang -fexperimental-max-bitint-width=768 -std=c++17 -Wall -Wextra -O3 edges.cpp -o build/edges
"${CXX:-clang++}" -Xclang -fexperimental-max-bitint-width=768 -std=c++17 -Wall -Wextra -O3 family.cpp -o build/family
"${CXX:-clang++}" -Xclang -fexperimental-max-bitint-width=768 -std=c++17 -Wall -Wextra -O3 probe.cpp -o build/probe

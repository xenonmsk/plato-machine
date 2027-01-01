#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
if [[ $(uname -s) = Darwin ]]; then type=-dynamiclib; else type=-shared; fi
"${CXX:-c++}" -O3 -std=c++17 -fPIC -fno-fast-math -ffp-contract=off "$type" midpoint.cpp -o midpoint.so
python3 -B check_midpoint.py midpoint.so

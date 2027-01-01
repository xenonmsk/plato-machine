#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${H:?point to verification/h1}" "${FLINT_PREFIX:?point to FLINT}"
work=$(mktemp -d)
export EXE="$work/halves"
"${CXX:-clang++}" -std=c++17 -O3 -UNDEBUG -fno-fast-math -ffp-contract=off -I"$H/witness" -I"$FLINT_PREFIX/include" -L"$FLINT_PREFIX/lib" -o "$EXE" halves.cpp -lflint -lmpfr -lgmp
if [[ -n "${LIBS_DIR:-}" ]]; then export DYLD_LIBRARY_PATH="$LIBS_DIR"; fi
"${PYTHON:-python3}" -B repeat.py
unlink "$EXE"
rmdir "$work"

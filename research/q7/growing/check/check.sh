#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ -n "${FLINT_PREFIX:-}" ];then
 set -- -I"$FLINT_PREFIX/include" -L"$FLINT_PREFIX/lib"
else
 set --
fi
"${CXX:-c++}" -O2 -std=c++17 "$@" witness.cpp -lflint -lgmp -lmpfr -o "$tmp/check"
if [ -n "${FLINT_LIB_DIR:-}" ];then export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR";fi
"$tmp/check" 33
"$tmp/check" 49
echo 'Both meshes passed.'

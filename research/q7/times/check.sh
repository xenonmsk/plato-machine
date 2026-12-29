#!/bin/sh
set -eu
cd "$(dirname "$0")"
CXX=${CXX:-c++}
PYTHON=${PYTHON:-python3}
"$PYTHON" -IB bounds.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build(){
 if [ -n "${FLINT_PREFIX:-}" ]; then
    "$CXX" -I"$FLINT_PREFIX/include" -L"$FLINT_PREFIX/lib" -O2 -std=c++17 "$@" split.cpp -lflint -lmpfr -lgmp
 else
    "$CXX" -O2 -std=c++17 "$@" split.cpp -lflint -lmpfr -lgmp
 fi
}
build -o "$tmp/ordinary"
build -DSPLIT_PREC=672 -DSPLIT_DEGREE=125 -o "$tmp/deep"
if [ -n "${FLINT_LIB_DIR:-}" ];then export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR";fi
for h in 65 71; do
 "$tmp/ordinary" moving "$h"
 "$tmp/deep" radial "$h"
 "$tmp/deep" precise "$h"
done
fail(){
 if "$@" >"$tmp/unexpected" 2>&1;then
    echo "Unexpected acceptance of $*"
    exit 1
 fi
 if ! grep -q 'inconclusive step .*: switch$' "$tmp/unexpected";then
    cat "$tmp/unexpected"
    exit 1
 fi
}
# Both controls have two windows and test the failure of the expected order 21 followed by 12.
fail "$tmp/ordinary" 16 .01367 1 65
fail "$tmp/ordinary" 16 .01369 1 65
echo "Both schedules passed and both incorrect switch predictions were rejected."

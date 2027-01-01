#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
cpp=(-I.)
ld=()
if [[ -n "${FLINT_PREFIX:-}" ]]; then
  cpp+=("-I$FLINT_PREFIX/include")
  ld+=("-L$FLINT_PREFIX/lib" -lflint -lmpfr -lgmp)
elif command -v pkg-config >/dev/null && pkg-config --exists flint; then
  read -ra cpp <<< "$(pkg-config --cflags flint)"
  read -ra ld <<< "$(pkg-config --libs flint)"
else
  ld+=(-lflint -lmpfr -lgmp)
fi
programs=(leg)
out=build
backend=diagonals
while [[ $# != 0 ]]; do
  case "$1" in
    --check) programs+=(differential) ;;
    --backend)
      backend=${2:-}
      out="build/$backend"
      shift ;;
    *) echo "usage: bash build.sh [--check] [--backend original|diagonals|rust]" >&2; exit 2 ;;
  esac
  shift
done
case "$backend" in
  original) cpp+=(-DTRISOLARIS_ORIGINAL) ;;
  diagonals) cpp+=(-DTRISOLARIS_DIAGONALS) ;;
  rust)
    mkdir -p "$out"
    rustc --crate-type=lib --emit=obj -C panic=abort -C opt-level=3 \
      -C codegen-units=1 acceleration/dot.rs -o "$out/dot.o"
    cpp+=(-DTRISOLARIS_RUST)
    ld+=("$out/dot.o") ;;
  *) echo "Invalid backend" >&2; exit 2 ;;
esac
mkdir -p "$out"
for name in "${programs[@]}"; do
    "${CXX:-clang++}" -std=c++17 -Xclang -fexperimental-max-bitint-width=768 -O3 -fno-fast-math -ffp-contract=off \
        "${cpp[@]}" "$name.cpp" "${ld[@]}" -o "$out/$name"
done
if [[ ${#programs[@]} != 1 ]]; then
    if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
        export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
    fi
    "$out/differential"
fi

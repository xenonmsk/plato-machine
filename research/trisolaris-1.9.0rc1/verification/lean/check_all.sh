#!/bin/bash
# Lean and a built Mathlib must already be available in the environment.
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d "${TMPDIR:-/tmp}/index-check.XXXXXXXX")
trap 'rm -rf "$d"' EXIT
export LEAN_PATH="$d${LEAN_PATH:+:$LEAN_PATH}"
export LEAN_NUM_THREADS=1
lean --version
python3 twist.py
python3 test_resonance.py
python3 resonance.py ../normal_form/roots/S2.json -o "$d/S2Order.lean"
python3 resonance.py ../normal_form/roots/S6.json --probe 4 19 -o "$d/S6Order.lean"
cmp "$d/S2Order.lean" S2Order.lean
cmp "$d/S6Order.lean" S6Order.lean
lean -j1 -o "$d/Resonance.olean" Resonance.lean
for name in S2Order S6Order S2Twist SideOrder; do
    lean -j1 -o "$d/$name.olean" "$name.lean"
done

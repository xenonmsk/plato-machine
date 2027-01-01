#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/run" "$tmp/report"; rmdir "$tmp"' EXIT
for c in peak/narrow peak/peak peak/review/cosine peak/review/transverse; do
  "${PYTHON:-python3}" -IB "$c.py" > "$tmp/report"
  diff -u "$c.txt" "$tmp/report"
done
"${CXX:-clang++}" -std=c++17 -O3 -UNDEBUG -fno-fast-math -ffp-contract=off barrier/strong.cpp -o "$tmp/run"
"$tmp/run" 1800 .65 .00025 2237
(
  cd long
  "${PYTHON:-python3}" -IB passage.py 1 800
  "${PYTHON:-python3}" -IB fence.py 200 100
  "${PYTHON:-python3}" -IB fence.py 500 200
) > "$tmp/report"
diff -u long/checks.txt "$tmp/report"

#!/usr/bin/env bash
# Read-only with respect to all input data. The native build goes into build/.
set -euo pipefail
cd "$(dirname "$0")/../.."
case "${1:-}" in
  "") args=() ;;
  --fresh-q14) args=(--integrate parent/proof 14-positive-0/proof 14-negative-6/proof) ;;
  --fresh-all) args=(--integrate all) ;;
  *) echo 'usage: bash analysis/returns/check.sh [--fresh-q14|--fresh-all]' >&2; exit 2 ;;
esac
if [[ $# -gt 1 ]]; then exit 2; fi
tmp=$(mktemp -d "${TMPDIR:-/tmp}/s2-check.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
if [[ -n "${1:-}" ]]; then
  bash verification/return_proof/build.sh
  if [[ "$1" == --fresh-all ]]; then
    bash verification/return_proof/build.sh --arb
  fi
fi
export PYTHONDONTWRITEBYTECODE=1
if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
  export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
fi
py=${PYTHON:-python3}
dir=analysis/returns
"$py" "$dir/forecast.py" -o "$tmp/plan.json"
cmp "$tmp/plan.json" "$dir/plan.json"
"$py" "$dir/axis.py" > "$tmp/axis.json"
cmp "$tmp/axis.json" "$dir/axis-plan.json"
"$py" "$dir/verify.py" -o "$tmp/checked" ${args[@]+"${args[@]}"}
cmp "$dir/table.csv" "$tmp/checked/table.csv"
"$py" "$dir/tests.py"
"$py" "$dir/bounds/limits.py" -o "$tmp/limits.json"
"$py" "$dir/bounds/cycle.py" -o "$tmp/cycle.json"
"$py" "$dir/numerical/review.py"
"$py" "$dir/comparison/audit.py"
"$py" "$dir/phase.py"
if [[ "${1:-}" == --fresh-all ]]; then
  "$py" "$dir/score.py" --integrate --control
fi
"$py" "$dir/inventory.py" -o "$tmp/total"
cmp "$dir/inventory.csv" "$tmp/total/inventory.csv"
echo "S2 arithmetic and table checks complete."

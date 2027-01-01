#!/usr/bin/env bash
# Replay arithmetic on saved flight enclosures. See docs/branch-bridge.md for native checks.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
  export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
fi
py=${PYTHON:-python3}
run_group() {
  local directory="$1"
  shift
  echo "Checking $directory"
  (
    cd "$directory"
    for module in "$@"; do
      case "$module" in
        compare-fixed) "$py" verify.py --compare ;;
        *) "$py" "$module.py" ;;
      esac
    done
    "$py" tests.py
  )
}
run_group verification/clock_crossing verify
run_group verification/asymmetric orbit
run_group verification/period_law comparison series
run_group analysis/hypotheses study
run_group analysis/hypotheses/holdout verify
run_group verification/anchor anchor local
run_group verification/fourier connect
run_group verification/cross_replay study slices
run_group verification/fold_replay verify compare
run_group verification/j_replay compare-fixed
run_group verification/equal_clock solve
run_group verification/equal_clock/benchmark report
"$py" lab.py transition 3 1 435 2 --mass 2
echo 'Bridge checks complete on stored interval enclosures.'

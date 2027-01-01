#!/usr/bin/env bash
# Optional native rebuilds and integration profiles are documented per study.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
  export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
fi
py=${PYTHON:-python3}
for name in fixed_j momentum zero_periodic period_law clock_crossing; do
  (
    cd "verification/$name"
    echo "Checking $name"
    case "$name" in
      fixed_j) "$py" verify.py
               "$py" control.py
               "$py" query.py 1/8 1/8 --target 2309 -34
               "$py" query.py 0.124999 0.125001 --target 2309 -34 ;;
      momentum) "$py" monotone.py
                "$py" gap.py
                "$py" optimum.py
                "$py" count_check.py ;;
      zero_periodic) "$py" audit.py ;;
      period_law) "$py" series.py
                  "$py" comparison.py ;;
      clock_crossing) "$py" verify.py
                      "$py" gaps.py ;;
    esac
    "$py" tests.py
  )
done
"$py" analysis/inverse check
"$py" analysis/inverse/tests.py
echo "Inverse checks complete using stored interval enclosures."

#!/usr/bin/env bash
# Offline arithmetic and adversarial tests. See each study for fresh integrations.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
  export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
fi
py=${PYTHON:-python3}
for folder in hierarchy annulus_check asymmetric annulus_spectrum daughter; do
  (
    cd "$folder"
    echo "Checking $folder"
    case "$folder" in
      hierarchy) "$py" region.py
                 "$py" cancel.py
                 "$py" physical.py ;;
      annulus_check) "$py" check.py; "$py" cover.py; "$py" zero.py ;;
      asymmetric) "$py" orbit.py ;;
      annulus_spectrum) "$py" study.py; "$py" isolation.py ;;
      daughter) "$py" bounds.py ;;
    esac
    "$py" tests.py
  )
done
echo "Five studies checked using stored flow enclosures."

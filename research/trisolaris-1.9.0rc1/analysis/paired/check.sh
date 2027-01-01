#!/usr/bin/env bash
# Offline checks for the new experiments. Fresh modes rebuild the named workers.
set -euo pipefail
cd "$(dirname "$0")/../.."
py=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [[ -n "${FLINT_LIB_DIR:-}" && "$(uname)" == Darwin ]]; then
  export DYLD_LIBRARY_PATH="$FLINT_LIB_DIR"
fi
case "${1:-stored}" in
  stored) ;;
  --family) bash verification/annuli/build.sh ;;
  --s2)
    bash verification/first_pass/build.sh
    bash verification/return_proof/build.sh
    bash verification/return_proof/build.sh --arb ;;
  *) echo "usage: bash analysis/paired/check.sh [--family|--s2]" >&2; exit 2 ;;
esac
[[ $# -le 1 ]] || exit 2
v=verification/annuli
if [[ "${1:-}" == --family ]]; then
  "$py" "$v/slab.py" --integrate
  "$py" "$v/audit.py" --integrate
  "$py" "$v/launch.py" --check
  "$py" "$v/tests.py"
  exit
fi
if [[ "${1:-}" == --s2 ]]; then
  "$py" verification/first_pass/gate.py --integrate
  "$py" analysis/paired/examine.py --integrate
  exit
fi
"$py" "$v/slab.py"
"$py" "$v/audit.py"
"$py" "$v/launch.py" --check
"$py" "$v/tests.py"
"$py" verification/first_pass/tests.py
"$py" verification/first_pass/gate.py
"$py" verification/return_events/tests.py
"$py" analysis/paired/examine.py
(
  cd analysis/other_parent
  "$py" ledger.py
  "$py" followup.py
  "$py" tests.py
)
echo "Stored checks complete. Flow and derivative enclosures are inputs."

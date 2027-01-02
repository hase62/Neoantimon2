#!/bin/sh
# Prepare the old case in a new output only after verified synthetic acceptance.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd -P)
: "${NEO_FIXED_HEAD:?Set the reviewed full Git SHA}"
[ "$(git -C "$root" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$root" status --porcelain)" ] || exit 64
export PYTHONDONTWRITEBYTECODE=1
NEO_CORE=$root
NEO_ACCEPT_R_VERSION=4.5.3
NEO_MEMORY_GIB=32
NEO_WGS_MEMORY_MIB=24576
NEO_ENFORCED_MIB=32768
export NEO_CORE NEO_ACCEPT_R_VERSION NEO_MEMORY_GIB NEO_WGS_MEMORY_MIB NEO_ENFORCED_MIB
unset NEO_PREDICTION_BATCH_QUERIES
scripts=$root/scripts/development
case "${1:-}:$#" in
    verify-synthetic:1|receipt:1|run:4|site-run:4|compare-saved:4) ;;
    *) printf '%s\n' 'Usage: reaccept_shirokane_global_memory.sh verify-synthetic|receipt|run|site-run|compare-saved ...' >&2; exit 64 ;;
esac
case "${1:-}" in
    verify-synthetic|run|site-run)
        : "${NEO_SYNTHETIC_32_EVIDENCE:?Set the finished strict synthetic output directory}"
        case "$NEO_SYNTHETIC_32_EVIDENCE" in /*) ;; *) exit 64 ;; esac
        python3 "$scripts/verify_global_memory_acceptance.py" full "$NEO_SYNTHETIC_32_EVIDENCE" \
            --fixed-head "$NEO_FIXED_HEAD" --require-receipt --require-storage-env
        if [ "$1" = verify-synthetic ]; then exit 0; fi
        mode=site-limit
        if [ "$1" = run ]; then mode=full; fi
        python3 "$scripts/shirokane_wgs_accounting.py" "$mode" "$$"
        ;;
esac
: "${NEO_WORKFLOW_R_LIB:?Set the fixed installed R library}"
case "$NEO_WORKFLOW_R_LIB" in /*"$NEO_FIXED_HEAD") ;; *) exit 64 ;; esac
exec sh "$scripts/reaccept_wgs_evidence.sh" "$@"

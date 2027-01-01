#!/bin/sh
# Run the fixed synthetic workload in an allocated AGE job. The smaller
# developer control also works in an ordinary restricted Linux cgroup.
set -eu
umask 077
[ "$#" -eq 2 ] || { printf '%s\n' 'Usage: run_global_memory_acceptance.sh full|site-limit|control NEW_OUTPUT' >&2; exit 64; }
root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
: "${NEO_FIXED_HEAD:?Set the reviewed full Git SHA}"
[ "$(git -C "$root" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$root" status --porcelain)" ] || exit 64
mode=$1
output=$2
profile=${NEO_WGS_FIXTURE:-legacy-both}
case "$profile" in legacy-both|class-i) ;; *) exit 64 ;; esac
[ "$mode" != control ] || [ "$profile" = legacy-both ] || exit 64
case "$output" in /*) ;; *) exit 64 ;; esac
case "$output/" in "$root/"*) exit 64 ;; esac
case "$mode" in
    full|site-limit) limit=32768; loci=31200; germline=24; fusions=600; templates=2200 ;;
    control) limit=12288; loci=120; germline=6; fusions=6; templates=0 ;;
    *) exit 64 ;;
esac
mkdir "$output"
output=$(CDPATH= cd -- "$output" && pwd -P)
case "$output/" in "$root/"*) exit 64 ;; esac
scripts=$root/scripts/development
export PYTHONPATH="$scripts" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export LC_ALL=C.UTF-8
export NEO_WORKFLOW_R_LIB="$output/library-$NEO_FIXED_HEAD"
export NEO_WGS_MEMORY_MIB=$((limit * 3 / 4))
unset NEO_PREDICTION_BATCH_QUERIES
git -C "$root" rev-parse HEAD > "$output/core.sha"
printf '%s\n' "$profile" > "$output/fixture-profile"
if [ "$mode" = control ]; then
    python3 - "$limit" > "$output/limits.json" <<'PY'
import json
import sys
from measure_wgs_memory import cgroup_boundaries
print(json.dumps(dict(cgroup=cgroup_boundaries(int(sys.argv[1]) * 1024**2)), indent=2))
PY
else
    python3 "$scripts/shirokane_wgs_accounting.py" "$mode" "$$" > "$output/limits.json"
    if command -v qstat >/dev/null 2>&1 && [ -n "${JOB_ID:-}" ]; then
        qstat -j "$JOB_ID" > "$output/age-request.txt" 2>&1 || :
    fi
fi
python3 - > "$output/storage-settings.json" <<'PY'
import json
import os
from verify_global_memory_acceptance import storage_environment
print(json.dumps(storage_environment(os.environ), indent=2))
PY
df -Pk "$output" > "$output/disk-before.tsv"
# Build from the fixed source without writing compiled objects into the checkout.
mkdir "$output/package-source"
git -C "$root" archive "$NEO_FIXED_HEAD" | tar -xf - -C "$output/package-source"
export TMPDIR="$output/scratch"
mkdir "$TMPDIR"
"$output/package-source/scripts/neoantimon2" bootstrap > "$output/bootstrap.log" 2>&1
printf '%s\n' "$NEO_FIXED_HEAD" > "$NEO_WORKFLOW_R_LIB/Neoantimon2/setup/workflow-source.txt"
Rscript --vanilla -e 'cat(R.version.string, "\n"); print(sessionInfo())' > "$output/r-environment.log"
set --
if [ "$mode" = control ]; then set -- --class-ii; fi
if [ "$profile" = class-i ]; then set -- --class-i-only; fi
python3 "$scripts/generate_source_phase_workflow.py" "$root" "$output/fixture" \
    --loci "$loci" --seed 291201 --isoforms 3 --phase-block-size 8 --normal-b-phase-block-size 7 \
    --germline-per-locus "$germline" --fusions "$fusions" --indel-every 29 --wt-control-every 8 --sequence-templates "$templates" "$@"
find "$output/fixture" -type f -exec sha256sum {} + > "$output/fixture.sha256"
status=0
set --
case "$mode" in
    full) set -- --expect-limit-mib "$limit" --require-host-cgroup --job-root-pid "$$" ;;
    site-limit) set -- --site-limit ;;
    control) set -- --expect-limit-mib "$limit" ;;
esac
python3 "$scripts/measure_wgs_memory.py" "$@" --work "$output/fixture/candidate" --temp "$TMPDIR" \
    "$output/memory" -- sh "$scripts/run_wgs_acceptance.sh" \
    "$output/fixture/candidate.json" "$output/steps" || status=$?
printf '%s\n' "$status" > "$output/workflow.exit"
df -Pk "$output" > "$output/disk-after.tsv"
[ "$status" -eq 0 ] || exit "$status"
if [ "$mode" = control ]; then
    python3 "$scripts/verify_global_memory_acceptance.py" "$mode" "$output" --publish
fi

#!/bin/sh
# Invoke in a fresh Linux cgroup v2 container with 1 CPU, swap off and a
# dedicated writable output volume. Use only a verified clean checkout.
set -eu
umask 077
[ "$#" -eq 2 ] || { printf '%s\n' 'Usage: run_global_memory_acceptance.sh full|control NEW_OUTPUT' >&2; exit 64; }
root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
: "${NEO_FIXED_HEAD:?Set the reviewed full Git SHA}"
[ "$(git -C "$root" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$root" status --porcelain)" ] || exit 64
mode=$1
output=$2
case "$output" in /*) ;; *) exit 64 ;; esac
case "$output/" in "$root/"*) exit 64 ;; esac
case "$mode" in
    full) limit=32768; loci=31200; germline=24; fusions=600; templates=2200 ;;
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
python3 - "$limit" "$mode" > "$output/limits.json" <<'PY'
import json
from pathlib import Path
import sys
from measure_wgs_memory import cgroup_location, cgroup_values

expected = int(sys.argv[1]) * 1024**2
root = Path("/sys/fs/cgroup").resolve()
group = cgroup_location().resolve()
if root not in (group, *group.parents):
    sys.exit("A visible cgroup v2 mount is required")
values = cgroup_values(group)
host = {}
for line in Path("/proc/meminfo").read_text().splitlines():
    key, _, value = line.partition(":")
    if key in ("MemTotal", "MemAvailable"):
        host[key] = int(value.split()[0]) * 1024
if values.get("memory.max") != str(expected) or values.get("memory.swap.max") != "0":
    sys.exit("Dedicated cgroup memory.max and swap.max do not match")
if sys.argv[2] == "full" and (host.get("MemTotal", 0) <= expected or
                              host.get("MemAvailable", 0) < expected):
    sys.exit("Full mode needs an independent Linux host with the cgroup budget available")
quota, period = (group / "cpu.max").read_text().split()
if quota == "max" or int(quota) != int(period):
    sys.exit("Expected an enforced 1 CPU quota")
parent_limits = []
for node in group.parents:
    if node != root and root not in node.parents:
        break
    memory = node / "memory.max"
    if memory.exists():
        entry = memory.read_text().strip()
        parent_limits.append([str(node), entry])
        if entry != "max" and int(entry) < expected:
            sys.exit("Ancestor enforces a lower memory limit")
print(json.dumps(dict(leaf=values, visible_ancestor_limits=parent_limits,
                      cpu_max=[quota, period], host_memory_bytes=host), indent=2))
PY
git -C "$root" rev-parse HEAD > "$output/core.sha"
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
python3 "$scripts/generate_source_phase_workflow.py" "$root" "$output/fixture" \
    --loci "$loci" --seed 291201 --isoforms 3 --phase-block-size 8 --normal-b-phase-block-size 7 \
    --germline-per-locus "$germline" --fusions "$fusions" --indel-every 29 --wt-control-every 8 --sequence-templates "$templates" "$@"
find "$output/fixture" -type f -exec sha256sum {} + > "$output/fixture.sha256"
status=0
python3 "$scripts/measure_wgs_memory.py" --work "$output/fixture/candidate" --temp "$TMPDIR" \
    --expect-limit-mib "$limit" "$output/memory" -- sh "$scripts/run_wgs_acceptance.sh" \
    "$output/fixture/candidate.json" "$output/steps" || status=$?
printf '%s\n' "$status" > "$output/workflow.exit"
df -Pk "$output" > "$output/disk-after.tsv"
[ "$status" -eq 0 ] || exit "$status"
python3 "$scripts/verify_global_memory_acceptance.py" "$mode" "$output" > "$output/acceptance.json"

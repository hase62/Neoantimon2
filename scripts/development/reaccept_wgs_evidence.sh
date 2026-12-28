#!/bin/sh
# Evidence memory acceptance. Invoke inside an already allocated, single-slot
# SHIROKANE job. This script does not submit jobs or modify original inputs.
# See docs/user/standard-workflow.md#wgs-evidence-recovery-and-acceptance.
#
# Use the existing approved R 4.5.3 environment. Bootstrap a clean detached
# Core at NEO_FIXED_HEAD into a new library with the same SHA in its path.
# Expose matching absolute NEO_CORE, NEO_WORKFLOW_R_LIB, NEO_RECEIPT, NEO_R,
# and NEO_RSCRIPT. The existing WGS runner validates the installed marker
# and code receipt. Keep NetMHCpan 4.2f, models, inputs and reference read-only.
# Use the prior high-load case configuration and original input SHA-256 ledger. Request the
# site's actual enforced job cap with one slot. Run the high-load case first at 32/64
# GiB, then repeat at lower ceilings if appropriate. Use a dedicated empty
# output parent for each trial. NEO_WGS_MEMORY_MIB is a planning hint.
#
#   sh reaccept_wgs_evidence.sh receipt
#   NEO_MEMORY_GIB=32 sh reaccept_wgs_evidence.sh run CONFIG NEW_PARENT INPUT_LIST
#
# "run" uses a dedicated cgroup v2 with swap disabled. NEO_ENFORCED_MIB can be
# set to 12288 for a separate 12 GiB effective-budget experiment. On a site
# without that cgroup layout, use "site-run" and save the actual scheduler
# limits, qacct, stdout/stderr and peak-memory evidence outside the old work
# tree. It does not certify the cgroup budget.
#
# For a report-only acceptance compare two already verified COMPLETE work directories:
#   sh reaccept_wgs_evidence.sh compare-saved PR31_WORK TESTED_WORK NEW_COMPARE_DIR
# Save the original input ledgers and both status-run / status-reopen
# records. The comparison scripts also check the report checksums, project
# and predictor identities. A saved-run comparison launches no predictor.
#
# Keep the earlier failed project untouched. Its source_input_evidence checkpoint was
# incomplete, so resume-report cannot use that run. There is no supported
# migration from its old failed Evidence fingerprint to the new checkpoint.
# Do not change fingerprints, copy completion flags or borrow run IDs.
set -eu
umask 077
: "${NEO_CORE:?}" "${NEO_FIXED_HEAD:?}" "${NEO_WORKFLOW_R_LIB:?}" "${NEO_RECEIPT:?}"
case "$NEO_CORE" in /*) ;; *) exit 64 ;; esac
[ "$(git -C "$NEO_CORE" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$NEO_CORE" status --porcelain)" ] || exit 64
scripts=$NEO_CORE/scripts/development
runner=$scripts/reaccept_wgs_memory.sh

mode=${1:-}
[ "$#" -ge 1 ] || exit 64
shift
case "$mode:$#" in receipt:0|run:3|site-run:3|compare-saved:3) ;; *) exit 64 ;; esac
case "$mode" in
    receipt)
        NEO_MEMORY_GIB=${NEO_MEMORY_GIB:-32} exec sh "$runner" receipt ;;
    compare-saved)
        for path in "$@"; do case "$path" in /*) ;; *) exit 64 ;; esac; done
        baseline=$1
        candidate=$2
        comparison=$3
        [ -f "$1/status-reopen.json" ] && [ -f "$2/status-reopen.json" ] || exit 2
        python3 - "$baseline" "$candidate" "$comparison" <<'PY'
import json
import sys
from pathlib import Path
baseline, candidate, comparison = (Path(x).resolve() for x in sys.argv[1:])
if baseline == candidate:
    sys.exit("Choose independently generated baseline and candidate runs")
for work in (baseline, candidate):
    if comparison == work or work in comparison.parents or comparison in work.parents:
        sys.exit("Comparison output must be outside both saved runs")
    rows = [json.loads((work / f"status-{step}.json").read_text()) for step in ("run", "reopen")]
    if any(row["status"] != "SUCCESS" for row in rows) or any(
            rows[0][field] != rows[1][field] for field in ("report_id", "prediction", "candidates", "origins")):
        sys.exit("Comparison requires the two verified complete reports")
PY
        mkdir "$comparison"
        export PYTHONDONTWRITEBYTECODE=1
        set --
        if [ -n "${NEO_PAIR_NOT_EVALUABLE:-}" ]; then
            case "$NEO_PAIR_NOT_EVALUABLE" in *[!0-9]*) exit 64 ;; esac
            set -- --pair-not-evaluable "$NEO_PAIR_NOT_EVALUABLE"
        fi
        standard=0
        python3 "$scripts/compare_wgs_reports.py" \
            --baseline-report "$baseline/report" --baseline-project "$baseline/project" \
            --report "$candidate/report" --project "$candidate/project" --scratch "$comparison" "$@" \
            >"$comparison/report-comparison.json" 2>"$comparison/report-comparison.err" || standard=$?
        printf '%s\n' "$standard" >"$comparison/report-comparison.exit"
        all=0
        python3 "$scripts/compare_wgs_report_records.py" "$baseline/report" "$baseline/project" \
            "$candidate/report" "$candidate/project" --scratch "$comparison" \
            >"$comparison/all-records.json" 2>"$comparison/all-records.err" || all=$?
        printf '%s\n' "$all" >"$comparison/all-records.exit"
        if [ "$standard" != 0 ]; then exit "$standard"; fi
        exit "$all" ;;
esac
case "${NEO_MEMORY_GIB:-}" in 16|32|64) ;; *) exit 64 ;; esac
for path in "$@"; do case "$path" in /*) ;; *) exit 64 ;; esac; done
[ "${NSLOTS:-1}" = 1 ] || exit 64
[ -s "$3" ] && [ -z "$(ls -A -- "$2")" ] || exit 64
evidence=$(mktemp -d "$2/job-evidence.XXXXXX")
tmp=$(mktemp -d "${TMPDIR:-/tmp}/neo-evidence.XXXXXX")
printf 'evidence=%s\nscratch=%s\n' "$evidence" "$tmp"
df -Pk "$2" "$tmp" >"$evidence/disk-before.txt"
if [ "$mode" = site-run ]; then
    printf '%s\n' SITE_ACCOUNTING_REQUIRED >"$evidence/memory-limit.status"
    code=0
    TMPDIR="$tmp" sh "$runner" run "$@" >"$evidence/workflow.log" 2>&1 || code=$?
else
    limit=${NEO_ENFORCED_MIB:-$((NEO_MEMORY_GIB * 1024))}
    case "$limit" in 12288|16384|32768|65536) ;; *) exit 64 ;; esac
    NEO_JOB_MEMORY_CGROUP=$(PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$scripts" \
        python3 - "$limit" "$evidence/visible-limits.json" <<'PY'
import json
import os
from pathlib import Path
import sys
from measure_wgs_memory import cgroup_location

limit = int(sys.argv[1]) * 1024**2
group = cgroup_location().resolve()
mount = Path("/sys/fs/cgroup").resolve()
if mount not in (group, *group.parents):
    sys.exit("Expected the visible cgroup v2 mount")
ancestors = (group, *(path for path in group.parents if path == mount or mount in path.parents))
fields = ("memory.max", "memory.high", "memory.swap.max", "cpu.max", "cpuset.cpus.effective")
observed = {str(path): {key: (path / key).read_text().strip() for key in fields if (path / key).is_file()}
            for path in ancestors}
Path(sys.argv[2]).write_text(json.dumps(observed, indent=2) + "\n")
if str(os.getpid()) not in (group / "cgroup.procs").read_text().split():
    sys.exit("Measured cgroup does not contain this allocation process")
if any(int(item["memory.max"]) < limit for item in observed.values()
       if item.get("memory.max", "max") != "max"):
    sys.exit("A visible ancestor enforces a smaller memory limit")
print(group)
PY
)
    export NEO_JOB_MEMORY_CGROUP
    code=0
    python3 "$scripts/measure_wgs_memory.py" --expect-limit-mib "$limit" --work "$2" --temp "$tmp" \
        "$evidence/memory" -- sh "$runner" run "$@" || code=$?
fi
printf '%s\n' "$code" >"$evidence/workflow.exit"
df -Pk "$2" "$tmp" >"$evidence/disk-after.txt"
exit "$code"

#!/bin/sh
set -eu

if [ "$#" -ne 2 ]; then
    printf '%s\n' 'Usage: run_wgs_acceptance.sh CONFIG LOG_DIRECTORY' >&2
    exit 64
fi

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
config=$1
logs=$2
umask 077
mkdir "$logs"
NEO_WORKFLOW_PROGRESS=1
export NEO_WORKFLOW_PROGRESS

memory_boundary() {
    [ -n "${NEO_JOB_MEMORY_CGROUP:-}" ] || return 0
    for counter in memory.current memory.peak memory.max memory.stat memory.events memory.swap.current memory.swap.max; do
        if [ -r "$NEO_JOB_MEMORY_CGROUP/$counter" ]; then
            cat "$NEO_JOB_MEMORY_CGROUP/$counter" >"$logs/$stage.$1.$counter"
        fi
    done
}

run_stage() {
    stage=$1
    date -u '+%Y-%m-%dT%H:%M:%SZ' >"$logs/$stage.started"
    memory_boundary before
    if /usr/bin/time -v -o "$logs/$stage.time" \
        "$root/scripts/neoantimon2" "$stage" "$config" >"$logs/$stage.log" 2>&1; then
        stage_status=0
    else
        stage_status=$?
    fi
    printf '%s\n' "$stage_status" >"$logs/$stage.exit"
    memory_boundary after
    date -u '+%Y-%m-%dT%H:%M:%SZ' >"$logs/$stage.finished"
}

finish() {
    printf '%s\n' "$1" >"$logs/job.exit"
    exit "$1"
}

for first_stage in prepare preflight; do
    run_stage "$first_stage"
    if [ "$stage_status" -ne 0 ]; then finish "$stage_status"; fi
done

run_stage run
run_status=$stage_status
case "$run_status" in
    0|4) run_stage reopen ;;
    *) finish "$run_status" ;;
esac

case "$run_status:$stage_status" in
    4:0|4:4) finish 4 ;;
    *) finish "$stage_status" ;;
esac

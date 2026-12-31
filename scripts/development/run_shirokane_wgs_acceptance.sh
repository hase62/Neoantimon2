#!/bin/sh
# Run inside a preallocated AGE batch job. Finalize from an approved session
# after qacct contains the finished job. This script does not submit jobs.
set -eu
umask 077
usage() {
    printf '%s\n' 'Usage: run_shirokane_wgs_acceptance.sh probe full|site-limit' \
        '       run_shirokane_wgs_acceptance.sh run|finalize full|site-limit ABSOLUTE_OUTPUT' >&2
    exit 64
}
[ "$#" -ge 2 ] || usage
root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd -P)
: "${NEO_FIXED_HEAD:?Set the reviewed full Git SHA}"
[ "$(git -C "$root" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$root" status --porcelain)" ] || exit 64
export PYTHONDONTWRITEBYTECODE=1
scripts=$root/scripts/development
action=$1
mode=$2
case "$mode" in full|site-limit) ;; *) usage ;; esac
case "$action:$#" in
    probe:2)
        code=0
        python3 "$scripts/shirokane_wgs_accounting.py" "$mode" "$$" || code=$?
        exit "$code" ;;
    run:3) exec sh "$scripts/run_global_memory_acceptance.sh" "$mode" "$3" ;;
    finalize:3) ;;
    *) usage ;;
esac
case "$3" in /*) ;; *) usage ;; esac
output=$(CDPATH= cd -- "$3" && pwd -P)
case "$output/" in "$root/"*) exit 64 ;; esac
python3 - "$output" "$mode" <<'PY'
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import NamedTemporaryFile

root, mode = Path(sys.argv[1]), sys.argv[2]
limits = json.loads((root / "limits.json").read_text())
if limits["mode"] != mode or (root / "core.sha").read_text().strip() != os.environ["NEO_FIXED_HEAD"]:
    sys.exit("Wrong recorded mode or Core SHA")
job_id = limits["job"]["job_id"]
if not re.fullmatch(r"[1-9]\d*", job_id):
    sys.exit("Invalid AGE job number")
accounting = root / "age-accounting.txt"
if not accounting.exists():
    result = subprocess.run(["qacct", "-j", job_id], stdout=subprocess.PIPE, text=True,
                            env=dict(os.environ, LC_ALL="C"), check=False)
    if result.returncode or not result.stdout.strip():
        sys.exit("AGE accounting is not available yet. Finalize after qacct reports the completed job.")
    with NamedTemporaryFile(mode="w", dir=root, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(result.stdout)
            handle.flush()
            os.fsync(handle.fileno())
            handle.close()
            os.link(temporary, accounting)
        finally:
            temporary.unlink()
PY
exec python3 "$scripts/verify_global_memory_acceptance.py" "$mode" "$output" \
    --fixed-head "$NEO_FIXED_HEAD" --publish

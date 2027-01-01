"""Capture an AGE job's Linux limits and verify its terminal accounting."""

import argparse
import json
import os
from pathlib import Path
import pwd
import re
import resource
import socket

from measure_wgs_memory import cgroup_boundaries, cgroup_values, job_membership, site_v1_memory, visible_site_group


FULL_BYTES = 32 * 1024**3


def host_memory():
    result = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        key, _, value = line.partition(":")
        if key in ("MemTotal", "MemAvailable", "SwapTotal", "SwapFree"):
            result[key] = int(value.split()[0]) * 1024
    return result


def job_identity(root_pid):
    job_id = os.environ.get("JOB_ID", "")
    if (not re.fullmatch(r"[1-9]\d*", job_id) or os.environ.get("NSLOTS") != "1" or
            os.environ.get("SGE_TASK_ID", "undefined") not in ("", "undefined")):
        raise ValueError("Run inside a single-slot, non-array AGE job")
    if os.getppid() != root_pid:
        raise ValueError("The job runner must be the parent of the limits probe")
    return {
        "job_id": job_id, "slots": 1, "hostname": socket.gethostname(),
        "owner": pwd.getpwuid(os.getuid()).pw_name, "job_root_pid": root_pid,
    }


def inspect_job(root_pid, mode):
    group = visible_site_group()
    limits = {
        "mode": mode,
        "job": job_identity(root_pid),
        "host_memory_bytes": host_memory(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "proc_limits": Path("/proc/self/limits").read_text(),
        "address_space_bytes": list(resource.getrlimit(resource.RLIMIT_AS)),
        "proc_cgroup": Path("/proc/self/cgroup").read_text(),
        "visible_v2_cgroup": str(group) if group else None,
        "visible_v2_counters": cgroup_values(group, optional=True) if group else {},
        "visible_v1_memory": site_v1_memory() if not group else None,
    }
    try:
        bounds = cgroup_boundaries(FULL_BYTES, dedicated=True)
        job_membership(Path(bounds["group"]), root_pid)
        leaf = bounds["leaf"]
        if leaf.get("memory.swap.current") != "0" or leaf.get("memory.swap.peak") != "0":
            raise ValueError("Missing or nonzero cgroup swap counters")
        if not {"oom", "oom_kill"} <= dict(x.split() for x in leaf["memory.events"].splitlines()).keys():
            raise ValueError("Missing cgroup OOM counters")
        if limits["host_memory_bytes"].get("MemTotal", 0) <= FULL_BYTES:
            raise ValueError("The compute node lacks capacity for a dedicated 32 GiB job")
        limits["cgroup"] = bounds
        limits["strict_refusal"] = None
    except (ValueError, OSError, KeyError, StopIteration) as error:
        limits["cgroup"] = None
        limits["strict_refusal"] = str(error).strip() or type(error).__name__
    return limits


def read_accounting(text, job):
    expected = {"jobnumber", "hostname", "owner", "slots", "failed", "exit_status", "taskid"}
    values = {}
    for line in text.splitlines():
        fields = line.split(None, 1)
        if len(fields) == 2 and fields[0] in expected:
            key, value = fields
            if key in values:
                raise ValueError("Ambiguous AGE accounting, multiple attempts or records")
            values[key] = value.strip()
    if (values.get("jobnumber") != job["job_id"] or values.get("slots") != str(job["slots"]) or
            values.get("owner") != job["owner"] or
            values.get("hostname", "").split(".", 1)[0].lower() != job["hostname"].split(".", 1)[0].lower()):
        raise ValueError("AGE accounting does not match the recorded execution job")
    if values.get("taskid") not in (None, "undefined", "NONE"):
        raise ValueError("Expected accounting for a non-array job")
    if values.get("failed") != "0" or values.get("exit_status") != "0":
        raise ValueError("AGE did not report successful terminal execution")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("full", "site-limit"))
    parser.add_argument("root_pid", type=int)
    args = parser.parse_args()
    try:
        result = inspect_job(args.root_pid, args.mode)
    except (ValueError, OSError) as error:
        parser.exit(2, f"AGE precheck refused: {error}\n")
    print(json.dumps(result, indent=2))
    if args.mode == "full" and (not result.get("cgroup") or result.get("strict_refusal") is not None):
        reason = result.get("strict_refusal") or "positive dedicated cgroup v2 evidence is missing"
        parser.exit(2, f"Strict 32 GiB precheck refused: {reason}\n")


if __name__ == "__main__":
    main()

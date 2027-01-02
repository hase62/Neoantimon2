#!/usr/bin/env python3
"""Measure one Linux workflow and, where available, its cgroup.

This wrapper samples simultaneous descendant RSS separately from cgroup charges.
"""
import argparse
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import time


def cgroup_location():
    group = proc_cgroup("self")
    if group is None:
        raise ValueError("No unified cgroup v2 membership in /proc/self/cgroup")
    if not group.startswith("/") or ".." in Path(group).parts:
        raise ValueError("Invalid unified cgroup v2 membership")
    root = Path("/sys/fs/cgroup")
    path = root / group.lstrip("/")
    if not (path / "memory.current").is_file():
        raise ValueError("Job cgroup v2 memory controller is not visible")
    return path


def cgroup_values(root, optional=False):
    fields = ("memory.max", "memory.high", "memory.current", "memory.peak", "memory.events", "memory.swap.max",
              "cpu.max", "cpuset.cpus.effective",
              "memory.swap.current", "memory.swap.peak", "memory.stat", "io.stat", "cpu.stat")
    result = {}
    for key in fields:
        path = root / key
        try:
            if path.is_file():
                result[key] = path.read_text().strip()
        except OSError:
            if not optional:
                raise
    return result


def one_cpu(values):
    cpus = values["cpuset.cpus.effective"]
    quota, period = values["cpu.max"].split()
    return int(period) > 0 and bool(cpus) and (quota == period or re.fullmatch(r"\d+", cpus) is not None)


def check_hierarchy(policy, group, expected):
    root = Path("/sys/fs/cgroup")
    nodes = (group, *(p for p in group.parents if p == root or root in p.parents))
    if root not in nodes or set(policy) != {str(node) for node in nodes}:
        raise ValueError("Incomplete ancestor cgroup inventory")
    for node in nodes:
        # The mount root does not impose a controller limit of its own.
        if node == root and node != group:
            continue
        limits = policy[str(node)]
        if not all(field in limits for field in ("memory.max", "memory.high", "cpu.max")):
            raise ValueError(f"Cannot inspect ancestor limits: {node}")
        for field in ("memory.max", "memory.high"):
            maximum = limits[field]
            if maximum != "max" and int(maximum) < expected:
                raise ValueError(f"{node} imposes a lower {field}")
        quota, period = limits["cpu.max"].split()
        if quota != "max" and int(quota) < int(period):
            raise ValueError(f"{node} imposes a lower CPU quota")


def cgroup_boundaries(expected, dedicated=False):
    root = Path("/sys/fs/cgroup").resolve()
    group = cgroup_location().resolve()
    nodes = (group, *(p for p in group.parents if p == root or root in p.parents))
    if root not in nodes:
        raise ValueError("Expected a visible cgroup v2 mount")
    leaf = cgroup_values(group)
    if leaf.get("memory.max") != str(expected) or leaf.get("memory.swap.max") != "0":
        raise ValueError("Dedicated cgroup memory.max and swap.max do not match")
    if dedicated:
        mounts = [line.split(" - ", 1) for line in Path("/proc/self/mountinfo").read_text().splitlines()]
        if group == root or not any(a.split()[3:5] == ["/", str(root)] and
                                    b.split()[0] == "cgroup2" for a, b in mounts):
            raise ValueError("Full acceptance requires a dedicated cgroup with its whole hierarchy visible")
    required = ("memory.current", "memory.peak", "memory.events", "memory.stat",
                "memory.swap.current", "cpu.stat", "io.stat", "cpu.max", "cpuset.cpus.effective")
    if not all(field in leaf for field in required):
        raise ValueError("Required cgroup counters unavailable")
    if not one_cpu(leaf):
        raise ValueError("Expected one enforced CPU equivalent or a single CPU cpuset")
    limits = {}
    for node in nodes:
        values = cgroup_values(node)
        limits[str(node)] = {k: values[k] for k in ("memory.max", "memory.high", "memory.swap.max",
                                                  "cpu.max", "cpuset.cpus.effective") if k in values}
    check_hierarchy(limits, group, expected)
    return {"group": str(group), "hierarchy_visible": group != root, "policy": limits, "leaf": leaf}


def proc_cgroup(pid):
    raw = Path(f"/proc/{pid}/cgroup").read_text()
    return next((line.split(":", 2)[2] for line in raw.splitlines() if line.startswith("0::")), None)


def visible_site_group():
    # Do not mistake the host root for a job cgroup when the job's path is
    # unmounted or a v1 hierarchy is in effect.
    try:
        path = proc_cgroup("self")
        if path and path != "/":
            group = Path("/sys/fs/cgroup") / path.lstrip("/")
            if (group / "memory.current").is_file():
                return group
    except OSError:
        pass
    return None


def site_v1_memory():
    """Raw v1 evidence for site-limit only, with no strict-cap interpretation."""
    fields = ("memory.limit_in_bytes", "memory.memsw.limit_in_bytes", "memory.max_usage_in_bytes",
              "memory.memsw.max_usage_in_bytes", "memory.failcnt", "memory.oom_control", "memory.stat")
    try:
        membership = Path("/proc/self/cgroup").read_text().splitlines()
        group = next(Path(path) for _, names, path in (line.split(":", 2) for line in membership)
                     if "memory" in names.split(","))
        mounts = Path("/proc/self/mountinfo").read_text().splitlines()
        for line in mounts:
            left, right = (part.split() for part in line.split(" - ", 1))
            if right[0] != "cgroup" or "memory" not in right[2].split(","):
                continue
            root = Path(left[3])
            if group.is_relative_to(root):
                path = Path(left[4]) / group.relative_to(root)
                counters = {}
                for field in fields:
                    try:
                        counters[field] = (path / field).read_text().strip()
                    except OSError:
                        continue
                if counters:
                    return {"group": str(group), "mount": str(path), "raw_counters": counters}
    except (OSError, StopIteration):
        pass
    return None


def job_membership(group, root_pid, observed=()):
    if (group / "cgroup.stat").is_file():
        counts = dict(line.split() for line in (group / "cgroup.stat").read_text().splitlines())
        if counts.get("nr_descendants") != "0":
            raise ValueError("Expected a leaf job cgroup with no live subgroups")
    else:
        raise ValueError("Missing cgroup subtree inventory")
    members = {int(x) for x in (group / "cgroup.procs").read_text().split()}
    if root_pid not in members or os.getpid() not in members:
        raise ValueError("Job runner and monitor do not share the measured cgroup")
    def parent(pid):
        return int(Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[1])

    # The job shepherd may be charged to the same leaf. Only the direct
    # ancestor chain can share it with the runner's descendants.
    ancestors = {root_pid}
    current = root_pid
    while current > 1:
        current = parent(current)
        ancestors.add(current)
    for pid in members:
        if pid in ancestors:
            continue
        current = pid
        try:
            while current > 1 and current != root_pid:
                current = parent(current)
        except FileNotFoundError:
            if not Path(f"/proc/{pid}").exists():
                continue
            raise
        if current != root_pid:
            raise ValueError("Measured cgroup contains a process outside the acceptance job")
    expected_path = "/" + str(group.relative_to("/sys/fs/cgroup"))
    for pid in observed:
        try:
            if proc_cgroup(pid) != expected_path:
                raise ValueError("A sampled workflow process left the measured cgroup")
        except FileNotFoundError:
            continue


def current_policy(group):
    return {field: (group / field).read_text().strip() for field in (
        "memory.max", "memory.swap.max", "memory.swap.current", "cpu.max", "cpuset.cpus.effective")}


def process_tree_rss(pid):
    total = 0
    processes = {}
    seen = set()
    pending = [pid]
    while pending:
        child = pending.pop()
        if child in seen:
            continue
        seen.add(child)
        process = Path(f"/proc/{child}")
        try:
            for line in (process / "status").read_text().splitlines():
                if line.startswith("VmRSS:"):
                    processes[child] = int(line.split()[1]) * 1024
                    total += processes[child]
                    break
            for task in (process / "task").iterdir():
                try:
                    pending.extend(map(int, (task / "children").read_text().split()))
                except FileNotFoundError:
                    continue
        except (FileNotFoundError, ProcessLookupError):
            continue
    return total, processes


def memory_sample(root):
    if root is None:
        return {}
    fields = {"anon", "file", "kernel", "shmem", "file_dirty", "file_writeback"}
    stats = root / "memory.stat"
    breakdown = {key: int(value) for key, value in
                 (line.split() for line in (stats.read_text().splitlines() if stats.is_file() else []))
                 if key in fields}
    peak = root / "memory.peak"
    return {"current": int((root / "memory.current").read_text()),
            "kernel_peak": int(peak.read_text()) if peak.is_file() else None, **breakdown}


def directory_bytes(root):
    total = 0
    for parent, _, files in os.walk(root):
        for filename in files:
            try:
                total += (Path(parent) / filename).lstat().st_blocks * 512
            except FileNotFoundError:
                # Atomic publishing can rename a file between walk and stat.
                continue
    return total


def unlinked_open_temp_bytes(pids, root):
    """Sample unlinked regular files still open by the workflow's processes.

    Count each device/inode only once, even if multiple descendants hold it.
    Only paths under the requested temp root are included. A vanished process
    or descriptor is a normal sampling race; a permission/inspection failure
    makes the sample incomplete rather than reporting an invented zero.
    """
    root = os.path.realpath(root)
    seen = set()
    allocated = logical = 0
    complete = True
    suffix = " (deleted)"
    for pid in pids:
        try:
            descriptors = list(Path(f"/proc/{pid}/fd").iterdir())
        except (FileNotFoundError, ProcessLookupError):
            continue
        except OSError:
            complete = False
            continue
        for descriptor in descriptors:
            try:
                target = os.readlink(descriptor)
                if not target.endswith(suffix):
                    continue
                original = os.path.realpath(target[:-len(suffix)])
                if os.path.commonpath((root, original)) != root:
                    continue
                info = descriptor.stat()
                if not stat.S_ISREG(info.st_mode):
                    continue
                identity = (info.st_dev, info.st_ino)
                if identity in seen:
                    continue
                seen.add(identity)
                allocated += info.st_blocks * 512
                logical += info.st_size
            except (FileNotFoundError, ProcessLookupError):
                continue
            except (OSError, ValueError):
                complete = False
    return {"allocated_bytes": allocated if complete else None,
            "logical_bytes": logical if complete else None,
            "unique_files": len(seen) if complete else None,
            "complete": complete}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--temp", type=Path, required=True)
    limits = parser.add_mutually_exclusive_group(required=True)
    limits.add_argument("--expect-limit-mib", type=int)
    limits.add_argument("--site-limit", action="store_true")
    parser.add_argument("--require-host-cgroup", action="store_true")
    parser.add_argument("--job-root-pid", type=int)
    parser.add_argument("--disk-sample-seconds", type=float, default=10)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    # Options precede the evidence path so REMAINDER can preserve CLI args.
    args = parser.parse_args()
    command = args.command
    if command[:1] == ["--"]:
        command = command[1:]
    if not command:
        parser.error("a command is required")
    args.evidence.mkdir(parents=True, exist_ok=False)
    args.temp.mkdir(parents=True, exist_ok=True)
    group = visible_site_group() if args.site_limit else cgroup_location()
    boundaries = (cgroup_boundaries(args.expect_limit_mib * 1024**2,
                                    dedicated=args.require_host_cgroup)
                  if args.require_host_cgroup else None)
    before = cgroup_values(group, optional=args.site_limit) if group else {}
    legacy_before = site_v1_memory() if args.site_limit and not before else None
    if not args.site_limit and (before.get("memory.max") != str(args.expect_limit_mib * 1024**2) or
                                before.get("memory.swap.max") != "0"):
        parser.error("expected dedicated cgroup limit and disabled cgroup swap")
    if args.job_root_pid is not None:
        job_membership(group, args.job_root_pid)
    # Preserve the enforced limits even if the kernel kills the entire group.
    (args.evidence / "cgroup-before.json").write_text(json.dumps(before, indent=2) + "\n")
    env = dict(os.environ, TMPDIR=str(args.temp), NEO_WORKFLOW_PROGRESS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    started = time.monotonic()
    rss = work_peak = temp_peak = 0
    open_temp_allocated_peak = open_temp_logical_peak = None
    open_temp_combined_peak = None
    open_temp_sampling_incomplete = False
    polls = 0
    next_disk = started
    with (args.evidence / "command.log").open("wb") as log, \
            (args.evidence / "samples.jsonl").open("w", buffering=1) as samples:
        child = subprocess.Popen(
            ["/usr/bin/time", "-v", "-o", str(args.evidence / "time.txt"), *command],
            stdout=log, stderr=subprocess.STDOUT, env=env)
        while child.poll() is None:
            current_rss, processes = process_tree_rss(child.pid)
            now = time.monotonic()
            policy = None
            ancestor_policy = None
            policy_error = None
            if args.job_root_pid is not None:
                try:
                    job_membership(group, args.job_root_pid, processes)
                    policy = current_policy(group)
                    if now >= next_disk:
                        ancestor_policy = cgroup_boundaries(args.expect_limit_mib * 1024**2,
                                                            dedicated=True)["policy"]
                except (ValueError, OSError) as error:
                    policy_error = str(error)
            rss = max(rss, current_rss)
            work_bytes = temp_bytes = None
            open_temp = None
            if now >= next_disk:
                work_bytes = directory_bytes(args.work)
                temp_bytes = directory_bytes(args.temp)
                work_peak = max(work_peak, work_bytes)
                temp_peak = max(temp_peak, temp_bytes)
                open_temp = unlinked_open_temp_bytes(processes, args.temp)
                if open_temp["complete"]:
                    allocated = open_temp["allocated_bytes"]
                    logical = open_temp["logical_bytes"]
                    open_temp_allocated_peak = max(open_temp_allocated_peak or 0, allocated)
                    open_temp_logical_peak = max(open_temp_logical_peak or 0, logical)
                    # A rename/unlink concurrent with the directory walk can
                    # make this conservative combined sample overlap briefly.
                    open_temp_combined_peak = max(open_temp_combined_peak or 0, temp_bytes + allocated)
                else:
                    open_temp_sampling_incomplete = True
                next_disk = now + args.disk_sample_seconds
            try:
                observed_memory = memory_sample(group)
            except OSError:
                if not args.site_limit:
                    raise
                observed_memory = {}
            samples.write(json.dumps({"unix_seconds": time.time(), "tree_rss_bytes": current_rss,
                "rss_by_pid": processes, "cgroup_bytes": observed_memory,
                "verified_job_policy": policy, "verified_ancestor_policy": ancestor_policy,
                "job_policy_error": policy_error,
                "work_allocated_bytes": work_bytes, "temp_allocated_bytes": temp_bytes,
                "temp_unlinked_open": open_temp}) + "\n")
            polls += 1
            time.sleep(1)
    final_work = directory_bytes(args.work)
    final_boundaries = (cgroup_boundaries(args.expect_limit_mib * 1024**2, dedicated=True)
                        if args.require_host_cgroup else None)
    if args.job_root_pid is not None:
        job_membership(group, args.job_root_pid)
    stats = {
        "command_exit": child.returncode,
        "wall_seconds_including_sampling": time.monotonic() - started,
        "samples": polls,
        "descendant_rss_peak_bytes_sampled": rss,
        "work_allocated_peak_bytes_sampled": max(work_peak, final_work),
        "temp_allocated_peak_bytes_sampled": max(temp_peak, directory_bytes(args.temp)),
        "temp_unlinked_open_allocated_peak_bytes_sampled": open_temp_allocated_peak,
        "temp_unlinked_open_logical_peak_bytes_sampled": open_temp_logical_peak,
        "temp_visible_plus_unlinked_allocated_peak_bytes_sampled": open_temp_combined_peak,
        "temp_unlinked_open_sampling_incomplete": open_temp_sampling_incomplete,
        "work_allocated_final_bytes": final_work,
        "cgroup_before": before,
        "hierarchy_before": boundaries,
        "hierarchy_after": final_boundaries,
        "verified_job_root_pid": args.job_root_pid,
        "disk_sampling_seconds": args.disk_sample_seconds,
        "cgroup_after": cgroup_values(group, optional=args.site_limit) if group else {},
    }
    if args.site_limit:
        stats["v1_memory_before"] = legacy_before
        stats["v1_memory_after"] = site_v1_memory() if legacy_before else None
    (args.evidence / "memory.json").write_text(json.dumps(stats, indent=2) + "\n")
    return child.returncode


if __name__ == "__main__":
    raise SystemExit(main())

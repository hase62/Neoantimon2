#!/usr/bin/env python3
"""Measure one command in its own Linux cgroup container.

The caller owns the enforced cgroup and captures the container's OOM state.
This wrapper samples simultaneous descendant RSS separately from cgroup charges.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time


def cgroup_location():
    group = next(line.split(":", 2)[2] for line in Path("/proc/self/cgroup").read_text().splitlines()
                 if line.startswith("0::"))
    root = Path("/sys/fs/cgroup")
    return root / group.lstrip("/") if (root / group.lstrip("/") / "memory.current").is_file() else root


def cgroup_values(root):
    fields = ("memory.max", "memory.high", "memory.current", "memory.peak", "memory.events", "memory.swap.max",
              "cpu.max", "cpuset.cpus.effective",
              "memory.swap.current", "memory.swap.peak", "memory.stat", "io.stat", "cpu.stat")
    result = {}
    for key in fields:
        path = root / key
        if path.is_file():
            result[key] = path.read_text().strip()
    return result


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
            raise ValueError("Full acceptance requires --cgroupns=host with the hierarchy visible")
    required = ("memory.current", "memory.peak", "memory.events", "memory.stat",
                "memory.swap.current", "cpu.stat", "io.stat", "cpu.max", "cpuset.cpus.effective")
    if not all(field in leaf for field in required):
        raise ValueError("Required cgroup counters unavailable")
    quota, period = leaf["cpu.max"].split()
    if quota == "max" or int(quota) != int(period) or not leaf["cpuset.cpus.effective"]:
        raise ValueError("Expected one CPU quota and a nonempty effective cpuset")
    limits = {}
    for node in nodes:
        values = cgroup_values(node)
        policy = {k: values[k] for k in ("memory.max", "memory.high", "memory.swap.max",
                                         "cpu.max", "cpuset.cpus.effective") if k in values}
        # The root accounting cgroup does not itself impose a memory or CPU quota.
        if node != root or node == group:
            if not all(field in policy for field in ("memory.max", "memory.high", "cpu.max")):
                raise ValueError(f"Cannot inspect ancestor limits: {node}")
            for field in ("memory.max", "memory.high"):
                maximum = policy[field]
                if maximum != "max" and int(maximum) < expected:
                    raise ValueError(f"{node} imposes a lower {field}")
            quota, period = policy["cpu.max"].split()
            if quota != "max" and int(quota) < int(period):
                raise ValueError(f"{node} imposes a lower CPU quota")
        limits[str(node)] = policy
    return {"group": str(group), "hierarchy_visible": group != root, "policy": limits, "leaf": leaf}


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
    fields = {"anon", "file", "kernel", "shmem", "file_dirty", "file_writeback"}
    breakdown = {key: int(value) for key, value in
                 (line.split() for line in (root / "memory.stat").read_text().splitlines())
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--temp", type=Path, required=True)
    parser.add_argument("--expect-limit-mib", type=int, required=True)
    parser.add_argument("--require-host-cgroup", action="store_true")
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
    group = cgroup_location()
    boundaries = (cgroup_boundaries(args.expect_limit_mib * 1024**2,
                                    dedicated=args.require_host_cgroup)
                  if args.require_host_cgroup else None)
    before = cgroup_values(group)
    if before.get("memory.max") != str(args.expect_limit_mib * 1024**2) or before.get("memory.swap.max") != "0":
        parser.error("expected dedicated cgroup limit and disabled cgroup swap")
    # Preserve the enforced limits even if the kernel kills the entire group.
    (args.evidence / "cgroup-before.json").write_text(json.dumps(before, indent=2) + "\n")
    env = dict(os.environ, TMPDIR=str(args.temp), NEO_WORKFLOW_PROGRESS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    started = time.monotonic()
    rss = work_peak = temp_peak = 0
    polls = 0
    next_disk = started
    with (args.evidence / "command.log").open("wb") as log, \
            (args.evidence / "samples.jsonl").open("w", buffering=1) as samples:
        child = subprocess.Popen(
            ["/usr/bin/time", "-v", "-o", str(args.evidence / "time.txt"), *command],
            stdout=log, stderr=subprocess.STDOUT, env=env)
        while child.poll() is None:
            current_rss, processes = process_tree_rss(child.pid)
            rss = max(rss, current_rss)
            work_bytes = temp_bytes = None
            now = time.monotonic()
            if now >= next_disk:
                work_bytes = directory_bytes(args.work)
                temp_bytes = directory_bytes(args.temp)
                work_peak = max(work_peak, work_bytes)
                temp_peak = max(temp_peak, temp_bytes)
                next_disk = now + args.disk_sample_seconds
            samples.write(json.dumps({"unix_seconds": time.time(), "tree_rss_bytes": current_rss,
                "rss_by_pid": processes, "cgroup_bytes": memory_sample(group),
                "work_allocated_bytes": work_bytes, "temp_allocated_bytes": temp_bytes}) + "\n")
            polls += 1
            time.sleep(1)
    final_work = directory_bytes(args.work)
    final_boundaries = (cgroup_boundaries(args.expect_limit_mib * 1024**2, dedicated=True)
                        if args.require_host_cgroup else None)
    stats = {
        "command_exit": child.returncode,
        "wall_seconds_including_sampling": time.monotonic() - started,
        "samples": polls,
        "descendant_rss_peak_bytes_sampled": rss,
        "work_allocated_peak_bytes_sampled": max(work_peak, final_work),
        "temp_allocated_peak_bytes_sampled": max(temp_peak, directory_bytes(args.temp)),
        "work_allocated_final_bytes": final_work,
        "cgroup_before": before,
        "hierarchy_before": boundaries,
        "hierarchy_after": final_boundaries,
        "disk_sampling_seconds": args.disk_sample_seconds,
        "cgroup_after": cgroup_values(group),
    }
    (args.evidence / "memory.json").write_text(json.dumps(stats, indent=2) + "\n")
    return child.returncode


if __name__ == "__main__":
    raise SystemExit(main())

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
    fields = ("memory.max", "memory.current", "memory.peak", "memory.events", "memory.swap.max",
              "memory.swap.current", "memory.swap.peak", "io.stat", "cpu.stat")
    result = {}
    for key in fields:
        path = root / key
        if path.is_file():
            result[key] = path.read_text().strip()
    return result


def process_tree_rss(pid):
    total = 0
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
                    total += int(line.split()[1]) * 1024
                    break
            for task in (process / "task").iterdir():
                try:
                    pending.extend(map(int, (task / "children").read_text().split()))
                except FileNotFoundError:
                    continue
        except (FileNotFoundError, ProcessLookupError):
            continue
    return total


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
    before = cgroup_values(cgroup_location())
    if before.get("memory.max") != str(args.expect_limit_mib * 1024**2) or before.get("memory.swap.max") != "0":
        parser.error("expected dedicated cgroup limit and disabled cgroup swap")
    env = dict(os.environ, TMPDIR=str(args.temp), NEO_WORKFLOW_PROGRESS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    started = time.monotonic()
    rss = work_peak = temp_peak = 0
    polls = 0
    with (args.evidence / "command.log").open("wb") as log:
        child = subprocess.Popen(
            ["/usr/bin/time", "-v", "-o", str(args.evidence / "time.txt"), *command],
            stdout=log, stderr=subprocess.STDOUT, env=env)
        while child.poll() is None:
            rss = max(rss, process_tree_rss(child.pid))
            work_peak = max(work_peak, directory_bytes(args.work))
            temp_peak = max(temp_peak, directory_bytes(args.temp))
            polls += 1
            time.sleep(1)
    final_work = directory_bytes(args.work)
    stats = {
        "command_exit": child.returncode,
        "wall_seconds_including_sampling": time.monotonic() - started,
        "samples": polls,
        "descendant_rss_peak_bytes_sampled": rss,
        "work_allocated_peak_bytes_sampled": max(work_peak, final_work),
        "temp_allocated_peak_bytes_sampled": max(temp_peak, directory_bytes(args.temp)),
        "work_allocated_final_bytes": final_work,
        "cgroup_before": before,
        "cgroup_after": cgroup_values(cgroup_location()),
    }
    (args.evidence / "memory.json").write_text(json.dumps(stats, indent=2) + "\n")
    return child.returncode


if __name__ == "__main__":
    raise SystemExit(main())

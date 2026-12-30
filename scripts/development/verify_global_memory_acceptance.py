#!/usr/bin/env python3
"""Verify observed synthetic workflow size, successful reopen and cgroup outcome."""
import argparse
import json
from pathlib import Path


def load(path):
    return json.loads(path.read_text())


def require(condition, failure):
    if not condition:
        raise SystemExit(failure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=("full", "control"))
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    evidence = args.evidence
    work = evidence / "fixture/candidate"
    for stage in ("prepare", "preflight", "run", "reopen"):
        require((evidence / "steps" / f"{stage}.exit").read_text().strip() == "0",
                f"{stage} did not complete")
    preflight = load(work / "status-preflight.json")
    run = load(work / "status-run.json")
    reopen = load(work / "status-reopen.json")
    for field in ("candidates", "origins", "prediction", "report_id"):
        require(run[field] == reopen[field], f"Run and reopen disagree on {field}")
    require(run["status"] == reopen["status"] == "SUCCESS" and
            run["report_validation"] == reopen["report_validation"] == "VERIFIED",
            "Expected a complete prediction and verified report")
    observations = {}
    for path in (work / "project/intermediate").glob("progress-*.jsonl"):
        with path.open() as stream:
            for line in stream:
                row = json.loads(line)
                if row["status"] == "COMPLETED":
                    observations.setdefault(row["stage"], []).append(row)

    def latest(stage, key):
        return observations[stage][-1][key]

    summary = dict(scope=args.scope, predictor="deterministic mock",
                   preflight_events=preflight["event_count"],
                   phase_events=latest("phase_assertion_generation", "events"),
                   phase_assertions=latest("phase_assertion_generation", "assertions"),
                   orientation_edges=latest("phase_edge_grouping", "edges"),
                   reconstruction_contexts=latest("reconstruction", "contexts"),
                   translations=latest("translation", "translations"),
                   source_origins=latest("source_validation", "origins"),
                   candidates=run["candidates"], origins=run["origins"], report_id=run["report_id"],
                   max_logical_i_queries=max(x["max_logical_queries"] for x in observations[
                       "prediction_physical_plan"] if x["provider"] == "netmhcpan"),
                   evidence_metrics=latest("source_evidence_batches", "evidence_rows")["records"],
                   wild_type_pairs=sum(x["pairs"] for x in observations["prediction_snv_pair_plan"]),
                   wild_type_queries=sum(x["wild_type_queries"] for x in observations["prediction_snv_pair_plan"]),
                   evaluated_pairs=run["prediction"]["snv_pairs"]["counts"].get("SUCCESS", 0))
    if args.scope == "full":
        host = load(evidence / "limits.json")["host_memory_bytes"]
        require(host["MemTotal"] > 32768 * 1024**2 and host["MemAvailable"] >= 32768 * 1024**2,
                "The host did not have an independent 32 GiB available for the trial")
        for key, minimum in (("preflight_events", 710000), ("phase_events", 710000),
                             ("max_logical_i_queries", 110000), ("evidence_metrics", 17750000)):
            require(summary[key] >= minimum, f"{key} only reached {summary[key]}, expected {minimum}")
    for key in ("phase_assertions", "orientation_edges", "reconstruction_contexts", "translations",
                "source_origins", "candidates", "origins", "wild_type_pairs", "wild_type_queries", "evaluated_pairs"):
        require(summary[key] > 0, f"{key} missing from the workload")
    memory = load(evidence / "memory/memory.json")
    before, after = (dict(x.split() for x in memory[point]["memory.events"].splitlines())
                     for point in ("cgroup_before", "cgroup_after"))
    for count in ("oom", "oom_kill"):
        require(before[count] == after[count], f"cgroup counter changed: {count}")
    require(memory["cgroup_after"].get("memory.swap.peak", "0") == "0" and
            memory["cgroup_after"]["memory.swap.current"] == "0", "Unexpected cgroup swap")
    summary["memory_max_bytes"] = int(memory["cgroup_after"]["memory.max"])
    limit = 32768 if args.scope == "full" else 12288
    require(summary["memory_max_bytes"] == limit * 1024**2 and
            memory["cgroup_after"]["memory.swap.max"] == "0", "Wrong memory or swap cap")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

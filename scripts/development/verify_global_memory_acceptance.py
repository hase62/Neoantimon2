#!/usr/bin/env python3
"""Verify an independently executed synthetic WGS acceptance and publish its receipt."""
import argparse
import hashlib
import json
import os
import re
from pathlib import Path
from tempfile import NamedTemporaryFile


REPORT_TABLES = {
    "events", "event_summary", "event_best_by_channel", "peptide_summary", "pmhc_candidates",
    "pmhc_predictions", "origins", "candidate_origin_links", "origin_event_links",
    "candidate_peptide_links", "molecular_event_evidence", "expression_evidence",
    "source_observations", "long_read_observations", "native_run_statuses",
    "snv_prediction_pairs", "source_hypotheses",
}
EXPORT_FILES = {
    "annotations.json", "peptides.tsv", "pmhc_queries.tsv", "candidates.tsv", "origins.tsv",
    "events.tsv", "source_events.tsv", "long_read_events.tsv", "query_coverage.tsv",
    "candidate_origin_links.tsv",
}


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require(condition, failure):
    if not condition:
        raise ValueError(failure)


def measured_count(value):
    return type(value) is int and value >= 0


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def inventory(directory, records, required):
    prior = set()
    for row in records:
        name = row["file"]
        require(name not in prior and name == Path(name).name and name not in (".", ".."),
                f"Invalid inventory entry: {name}")
        file = directory / name
        require(file.is_file() and not file.is_symlink(), f"Missing or unsafe output: {name}")
        require(sha256(file) == row["sha256"], f"Output checksum mismatch: {name}")
        if "bytes" in row:
            require(file.stat().st_size == row["bytes"], f"Output size mismatch: {name}")
        prior.add(name)
    require(required <= prior, f"Incomplete inventory under {directory}")
    return len(prior)


def compare_limits(before, after, launch, expected, full):
    for values in (before, after):
        require(values["memory.max"] == str(expected) and values["memory.swap.max"] == "0",
                "Wrong enforced memory or swap cap")
        require(values["memory.swap.current"] == "0", "Observed cgroup swap")
        if full or "memory.swap.peak" in values:
            require(values["memory.swap.peak"] == "0", "Observed nonzero cgroup swap peak")
        quota, period = values["cpu.max"].split()
        require(quota != "max" and int(quota) == int(period), "Wrong enforced CPU quota")
        require(values["cpuset.cpus.effective"], "No effective CPUs")
    require(launch["leaf"]["memory.max"] == str(expected) and
            launch["leaf"]["cpu.max"] == before["cpu.max"], "Launch and run limits differ")


def command_measurements(evidence):
    stages = {}
    for stage in ("prepare", "preflight", "run", "reopen"):
        root = evidence / "steps"
        require((root / f"{stage}.exit").read_text().strip() == "0", f"{stage} did not complete")
        log = (root / f"{stage}.time").read_text()
        patterns = {
            "wall": r"Elapsed \(wall clock\) time .*: ([0-9:.]+)",
            "user_s": r"User time \(seconds\): ([0-9.]+)",
            "system_s": r"System time \(seconds\): ([0-9.]+)",
            "max_rss_kib": r"Maximum resident set size \(kbytes\): (\d+)",
            "fs_inputs": r"File system inputs: (\d+)",
            "fs_outputs": r"File system outputs: (\d+)",
        }
        values = {}
        for name, pattern in patterns.items():
            match = re.search(pattern, log)
            require(match is not None, f"Missing {stage} measurement: {name}")
            values[name] = (sum(float(x) * 60**i for i, x in enumerate(reversed(match[1].split(":"))))
                            if name == "wall" else float(match[1]))
        require(values["wall"] > 0 and values["max_rss_kib"] > 0, f"Invalid timing or RSS: {stage}")
        stages[stage] = values
    return stages


def workflow_records(work):
    observations = {}
    paths = list((work / "project/intermediate").glob("progress-*.jsonl")) + list(work.glob("cli-progress-*.jsonl"))
    for path in paths:
        pid = int(path.stem.rsplit("-", 1)[1])
        with path.open(encoding="utf-8") as stream:
            for line in stream:
                row = json.loads(line)
                if row["status"] == "COMPLETED":
                    observations.setdefault(row["stage"], []).append((pid, row))
    return observations


def submitted_class_i_queries(work, run, observed, run_pid):
    # The full fixture deliberately uses one Class I allele. Its physical
    # input files were individually authenticated during independent reopen.
    requests = [request for request in run["prediction"]["requests"]
                if request["provider"] == "netmhcpan"]
    require(len(requests) == 1 and len(requests[0]["prediction_run_ids"]) == 1,
            "Expected one Class I predictor request and completed run")
    run_id = requests[0]["prediction_run_ids"][0]
    require(isinstance(run_id, str) and re.fullmatch(r"predictor-run-[0-9a-f]{64}", run_id),
            "Unexpected prediction run identity")
    batch_dir = work / "project/intermediate/prediction_runs" / run_id
    inputs = sorted(batch_dir.glob("input-*.txt"))
    sizes = sorted(row["unique_queries"] for pid, row in observed["prediction_batch_execution"]
                   if pid == run_pid and row["provider"] == "netmhcpan")
    require(len(inputs) == len(sizes) and len(sizes) > 0, "Incomplete physical query inventory")
    actual_sizes = []
    seen = set()
    for path in inputs:
        require(path.is_file() and not path.is_symlink(), "Invalid physical query input")
        count = 0
        with path.open("rb") as stream:
            for raw in stream:
                query = raw.rstrip(b"\r\n")
                require(re.fullmatch(rb"[ACDEFGHIKLMNPQRSTVWY]+", query) is not None and query not in seen,
                        "Malformed or repeated query in the single-allele inventory")
                seen.add(query)
                count += 1
        actual_sizes.append(count)
    require(sorted(actual_sizes) == sizes, "Physical query telemetry and input sizes differ")
    return len(seen)


def verify(scope, evidence, container_state=None):
    work = evidence / "fixture/candidate"
    full = scope == "full"
    expected = (32768 if full else 12288) * 1024**2
    require((evidence / "workflow.exit").read_text().strip() == "0", "Workflow failed")
    stages = command_measurements(evidence)
    core = (evidence / "core.sha").read_text().strip()
    require(re.fullmatch("[0-9a-f]{40}", core) is not None, "Invalid fixed Core SHA")
    states = {stage: load(work / f"status-{stage}.json") for stage in stages}
    for stage, value in states.items():
        require(value["action"] == stage and value["environment"]["package_source"] == [core] and
                value["environment"]["synthetic"] is True, f"Wrong execution identity: {stage}")
        required = "READY" if stage in ("prepare", "preflight") else "SUCCESS"
        require(value["status"] == required, f"{stage} did not report {required}")
    run, reopen = states["run"], states["reopen"]
    for field in ("candidates", "origins", "prediction", "report_id"):
        require(run[field] == reopen[field], f"Run and independent reopen disagree on {field}")
    for status in (run, reopen):
        require(status["result_validation"] == status["report_validation"] == "VERIFIED",
                "Expected verified results and report")

    manifest_file = work / "project/manifest/run.json"
    manifest = load(manifest_file)
    report = load(work / "report/manifest.json")
    export_dir = work / "project/results/export_bundle"
    export = load(export_dir / "manifest.json")
    manifest_sha = sha256(manifest_file)
    require(report["project_run_id"] == export["run_id"] == manifest["run_id"] and
            report["report_id"] == run["report_id"] and
            report["source_manifest"]["sha256"] == export["source_manifest_sha256"] == manifest_sha,
            "Report and export do not bind the verified project")
    report_files = inventory(work / "report", report["tables"],
                             {f"{name}.tsv.gz" for name in REPORT_TABLES})
    export_files = inventory(export_dir, export["files"], EXPORT_FILES)
    obs = workflow_records(work)

    def latest(name):
        return obs[name][-1][1]

    run_pid = obs["result_serialization"][-1][0]
    reopen_pid = obs["result_reopen_projection"][-1][0]
    require(run_pid != reopen_pid, "Reopen did not use an independent process")
    require(any(pid == run_pid for pid, _ in obs["result_validation"]) and
            any(pid == reopen_pid for pid, _ in obs["result_validation"]), "Missing result validation step")
    for name in ("phase_assertion_generation", "reconstruction", "translation", "peptide",
                 "peptide_self_search", "source_validation", "prediction_physical_plan",
                 "source_evidence_batches", "result_interoperability_export", "cli_reporting"):
        require(any(pid == run_pid and row["rss_kib"] > 0 and
                    row["elapsed_sec"] >= 0 and row["cpu_sec"] >= 0 and
                    set(row["process_io"]) >= {"read_bytes", "write_bytes"}
                    for pid, row in obs[name]), f"Missing stage measurement: {name}")
    for name in ("cli_reopen_snapshot", "cli_saved_prediction_projection", "cli_report_validation"):
        require(any(pid == reopen_pid and row["rss_kib"] > 0 and
                    row["elapsed_sec"] >= 0 and row["cpu_sec"] >= 0 and
                    set(row["process_io"]) >= {"read_bytes", "write_bytes"}
                    for pid, row in obs[name]), f"Missing independent reopen measurement: {name}")
    summary = dict(scope=scope, core_sha=core, predictor="deterministic mock", report_files=report_files,
                   export_payload_files=export_files,
                   preflight_events=states["preflight"]["event_count"],
                   phase_events=latest("phase_assertion_generation")["events"],
                   phase_assertions=latest("phase_assertion_generation")["assertions"],
                   orientation_edges=latest("phase_edge_grouping")["edges"],
                   reconstruction_contexts=latest("reconstruction")["contexts"],
                   translations=latest("translation")["translations"],
                   source_origins=latest("source_validation")["origins"],
                   candidates=run["candidates"], origins=run["origins"], report_id=run["report_id"],
                   max_logical_i_queries=max(row["max_logical_queries"] for _, row in
                       obs["prediction_physical_plan"] if row["provider"] == "netmhcpan"),
                   evidence_events=latest("source_evidence_batches")["event_evidence"]["records"],
                   evidence_metrics=latest("source_evidence_batches")["evidence_rows"]["records"],
                   wild_type_pairs=sum(row["pairs"] for _, row in obs["prediction_snv_pair_plan"]),
                   wild_type_queries=sum(row["wild_type_queries"] for _, row in obs["prediction_snv_pair_plan"]),
                   evaluated_pairs=run["prediction"]["snv_pairs"]["counts"]["SUCCESS"],
                   run_pid=run_pid, reopen_pid=reopen_pid, cli_phases=stages)
    require(summary["preflight_events"] == summary["phase_events"] == summary["evidence_events"] and
            summary["evidence_metrics"] >= summary["evidence_events"] * 25,
            "Event/Phase/Evidence disposition mismatch")
    for key in ("phase_assertions", "orientation_edges", "reconstruction_contexts", "translations",
                "source_origins", "candidates", "origins", "wild_type_pairs", "wild_type_queries", "evaluated_pairs"):
        require(summary[key] > 0, f"{key} missing from the workload")

    launch = load(evidence / "limits.json")
    memory = load(evidence / "memory/memory.json")
    require(memory["command_exit"] == 0 and memory["samples"] > 0 and
            memory["descendant_rss_peak_bytes_sampled"] > 0, "Incomplete process-tree measurement")
    before, after = (memory[f"cgroup_{point}"] for point in ("before", "after"))
    compare_limits(before, after, launch["cgroup"], expected, full)
    counters = [dict(x.split() for x in point["memory.events"].splitlines()) for point in (before, after)]
    for count in ("oom", "oom_kill", "oom_group_kill"):
        if count != "oom_group_kill" or any(count in x for x in counters):
            require(counters[0][count] == counters[1][count], f"cgroup counter changed: {count}")
    group_peak = int(after["memory.peak"])
    require(0 < group_peak <= expected, "Invalid cgroup peak")
    sample_peak = 0
    disk_observations = 0
    samples = 0
    with (evidence / "memory/samples.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            sample = json.loads(line)
            rss = sample["tree_rss_bytes"]
            require(rss >= 0 and rss == sum(sample["rss_by_pid"].values()), "Malformed RSS sample")
            require(all(measured_count(sample["cgroup_bytes"][field])
                        for field in ("current", "anon", "file")), "Incomplete memory breakdown")
            if sample["work_allocated_bytes"] is not None or sample["temp_allocated_bytes"] is not None:
                require(measured_count(sample["work_allocated_bytes"]) and
                        measured_count(sample["temp_allocated_bytes"]), "Incomplete disk sample")
                disk_observations += 1
            sample_peak = max(sample_peak, rss)
            samples += 1
    require(samples == memory["samples"] and sample_peak == memory["descendant_rss_peak_bytes_sampled"],
            "Process-tree summary differs from the observed samples")
    if full:
        require(disk_observations > 0 and measured_count(memory["work_allocated_final_bytes"]) and
                memory["work_allocated_final_bytes"] > 0, "Missing sampled disk measurements")
        for counters_at_boundary in (before, after):
            require({"cpu.stat", "io.stat", "memory.stat"} <= set(counters_at_boundary),
                    "Missing cgroup accounting")
        require(measured_count(memory["work_allocated_peak_bytes_sampled"]) and
                measured_count(memory["temp_allocated_peak_bytes_sampled"]) and
                memory["work_allocated_peak_bytes_sampled"] >= memory["work_allocated_final_bytes"],
                "Invalid disk usage summary")
        require(container_state is not None, "Completed Docker state is required for full acceptance")
        state = load(container_state)
        require(state["Status"] == "exited" and state["Running"] is False and
                state["OOMKilled"] is False and state["ExitCode"] == 0, "Container execution did not pass")
        host = launch["host_memory_bytes"]
        require(host["MemTotal"] > expected and host["MemAvailable"] >= expected,
                "Insufficient independent Linux host capacity")
        for moment in ("before", "after"):
            boundary = memory[f"hierarchy_{moment}"]
            require(boundary["hierarchy_visible"] and boundary["group"] == launch["cgroup"]["group"] and
                    boundary["policy"] == launch["cgroup"]["policy"], "Unverified effective ancestor limits")
        submitted = submitted_class_i_queries(work, run, obs, run_pid)
        require(submitted == summary["max_logical_i_queries"], "Logical and submitted query counts disagree")
        summary["submitted_unique_class_i_queries"] = submitted
        for key, minimum in (("preflight_events", 710000), ("phase_events", 710000),
                             ("max_logical_i_queries", 110000), ("evidence_metrics", 17750000)):
            require(summary[key] >= minimum, f"{key} only reached {summary[key]}, expected {minimum}")
    summary.update(memory_max_bytes=expected, memory_peak_bytes=group_peak, sample_peak_tree_bytes=sample_peak,
                   sampled_work_peak_bytes=memory["work_allocated_peak_bytes_sampled"],
                   sampled_scratch_peak_bytes=memory["temp_allocated_peak_bytes_sampled"])
    return summary


def publish(path, text):
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as temp:
        pending = Path(temp.name)
        try:
            temp.write(text)
            temp.flush()
            os.fsync(temp.fileno())
            temp.close()
            os.link(pending, path)
        finally:
            pending.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=("full", "control"))
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--publish", action="store_true")
    parser.add_argument("--container-state", type=Path)
    args = parser.parse_args()
    try:
        text = json.dumps(verify(args.scope, args.evidence, args.container_state), indent=2) + "\n"
        if args.publish:
            publish(args.evidence / "acceptance.json", text)
        print(text, end="")
    except (KeyError, TypeError, ValueError, IndexError, OSError) as error:
        parser.exit(2, f"WGS acceptance refused: {error}\n")


if __name__ == "__main__":
    main()

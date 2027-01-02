#!/usr/bin/env python3
"""Verify an independently executed synthetic WGS acceptance and publish its receipt."""
import argparse
import hashlib
import json
import os
import re
import sqlite3
from contextlib import closing
from pathlib import Path
from tempfile import NamedTemporaryFile

from measure_wgs_memory import check_hierarchy, one_cpu
from shirokane_wgs_accounting import FULL_BYTES, read_accounting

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

STORAGE_MODES = {
    "NEO_CONTEXT_STORAGE": ("auto", {"auto", "sqlite", "legacy"}),
    "NEO_PHASE_ASSERTION_STORAGE": ("auto", {"auto", "sqlite", "memory"}),
    "NEO_PEPTIDE_STORAGE": ("auto", {"auto", "sqlite", "sqlite-v3", "sqlite-v4", "legacy"}),
    "NEO_SOURCE_STORAGE": ("auto", {"auto", "sqlite-v1"}),
    "NEO_PREDICTION_PLAN_STORAGE": ("auto", {"auto", "sqlite", "legacy"}),
    "NEO_PREDICTION_QUERY_STORAGE": ("auto", {"auto", "sqlite", "legacy"}),
    "NEO_PREDICTION_STORAGE": ("auto", {"auto", "sqlite", "legacy"}),
    "NEO_WGS_RUN_PROCESSES": ("split", {"split", "single"}),
}


def storage_environment(environ):
    values = {name: environ.get(name, default) for name, (default, _) in STORAGE_MODES.items()}
    values["NEO_WGS_MEMORY_MIB"] = environ.get("NEO_WGS_MEMORY_MIB", "")
    if not values["NEO_WGS_RUN_PROCESSES"]:
        values["NEO_WGS_RUN_PROCESSES"] = "split"
    validate_storage_settings(values)
    return values


def validate_storage_settings(values):
    require(isinstance(values, dict) and set(values) == set(STORAGE_MODES) | {"NEO_WGS_MEMORY_MIB"},
            "Missing or unexpected storage settings")
    for name, (_, allowed) in STORAGE_MODES.items():
        require(isinstance(values[name], str) and values[name] in allowed,
                f"Invalid {name}")
    budget = values["NEO_WGS_MEMORY_MIB"]
    require(isinstance(budget, str) and (budget == "" or
            (re.fullmatch(r"[0-9]+", budget) is not None and int(budget) >= 256)),
            "Invalid NEO_WGS_MEMORY_MIB")
    if values["NEO_SOURCE_STORAGE"] == "sqlite-v1":
        require(values["NEO_PEPTIDE_STORAGE"] in {"sqlite-v3", "sqlite-v4"},
                "Staged Source requires Peptide v3 or v4")
        require(values["NEO_PREDICTION_QUERY_STORAGE"] != "legacy",
                "Staged Source requires indexed Prediction queries")
        require(values["NEO_PREDICTION_STORAGE"] != "legacy",
                "Staged Source requires indexed Prediction results")


def verify_storage_environment(recorded, environ):
    validate_storage_settings(recorded)
    require(storage_environment(environ) == recorded,
            "Current storage settings differ from synthetic acceptance")


def verify_storage_artifacts(values, manifest, project):
    validate_storage_settings(values)
    ids = [x["step_id"] for x in manifest["checkpoints"]]
    require(len(ids) == len(set(ids)), "Duplicate checkpoint identity")
    checkpoints = {x["step_id"]: x for x in manifest["checkpoints"]}
    for step in ("source_event_extension", "peptide_candidates"):
        cp = checkpoints.get(step, {})
        require(cp.get("status") == "COMPLETED" and cp.get("output_records"),
                f"Missing completed {step} checkpoint")
        names = [item["path"] for item in cp["output_records"]]
        require(len(names) == len(set(names)), "Duplicate checkpoint output")
        for item in cp["output_records"]:
            name = item["path"]
            require(isinstance(name, str) and re.fullmatch(r"intermediate/[A-Za-z0-9._/-]+", name)
                    and all(part not in ("", ".", "..") for part in name.split("/")),
                    "Unsafe checkpoint path")
            path = project / name
            require(path.is_file() and not path.is_symlink(), "Missing or unsafe checkpoint file")
            try:
                path.resolve(strict=True).relative_to(project.resolve(strict=True))
            except ValueError as error:
                raise ValueError("Checkpoint escapes the project") from error
            checksum = item["checksum"]
            require(checksum.get("algorithm") == "sha256" and checksum.get("scope") == "file"
                    and sha256(path) == checksum.get("value"), "Checkpoint checksum mismatch")
    source = checkpoints.get("source_event_extension", {})
    source_paths = [x["path"] for x in source.get("output_records", [])]
    staged = any(re.fullmatch(r"intermediate/source-store-[A-Za-z0-9._-]+/inventory[.]rds", x)
                 for x in source_paths)
    require(staged == (values["NEO_SOURCE_STORAGE"] == "sqlite-v1"),
            "Source checkpoint does not match recorded storage mode")
    require("intermediate/source_event_extension.rds" in source_paths, "Missing Source descriptor")
    if staged:
        inventories = [x for x in source_paths if x.endswith("/inventory.rds")]
        require(len(inventories) == 1, "Ambiguous Source inventory")
        directory = inventories[0].rsplit("/", 1)[0]
        require(set(source_paths) == {"intermediate/source_event_extension.rds"} |
                {directory + "/" + name for name in ("inventory.rds", "hypotheses.sqlite", "origins.sqlite",
                                                         "self.sqlite", "candidates.sqlite")},
                "Incomplete Source checkpoint inventory")
    if values["NEO_PEPTIDE_STORAGE"] in {"sqlite-v3", "sqlite-v4"}:
        peptide = checkpoints.get("peptide_candidates", {})
        require(any(x["path"] == "intermediate/peptide_candidates.rds"
                    for x in peptide.get("output_records", [])), "Missing Peptide descriptor")
        paths = [x["path"] for x in peptide.get("output_records", [])
                 if re.fullmatch(r"intermediate/peptide-store-[A-Za-z0-9._-]+[.]sqlite", x["path"])]
        require(len(paths) == 1, "Missing Peptide v3 storage")
        path = project / paths[0]
        require(path.is_file() and not path.is_symlink(), "Missing or unsafe Peptide database")
        try:
            with closing(sqlite3.connect(path.resolve(strict=True).as_uri() + "?mode=ro", uri=True)) as db:
                found = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                                   ("candidate_origin_links",)).fetchone()
                group_lookup = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                                          ("origin_group_lookup",)).fetchone()
        except sqlite3.Error as error:
            raise ValueError("Cannot inspect Peptide database") from error
        require(found is not None, "Peptide checkpoint is not v3")
        if values["NEO_PEPTIDE_STORAGE"] == "sqlite-v4":
            require(group_lookup is not None, "Peptide checkpoint is not v4")
        else:
            require(group_lookup is None, "Peptide checkpoint is v4, not v3")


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
        require(one_cpu(values), "Wrong enforced CPU limit")
    for field in ("memory.max", "memory.swap.max", "cpu.max", "cpuset.cpus.effective"):
        require(launch["leaf"][field] == before[field] == after[field], "Launch and run limits differ")


def oom_unchanged(*boundaries):
    counters = None
    complete = True
    for values in boundaries:
        if "memory.events" not in values:
            complete = False
            continue
        current = {key: int(value) for key, value in
                   (line.split() for line in values["memory.events"].splitlines())
                   if key in ("oom", "oom_kill", "oom_group_kill")}
        if not {"oom", "oom_kill"} <= current.keys():
            complete = False
            continue
        if counters is not None:
            require(counters == current, "cgroup OOM counters changed")
        counters = current
    return True if complete else None


def verify_fixture(evidence):
    root = (evidence / "fixture").resolve()
    checked = set()
    for line in (evidence / "fixture.sha256").read_text().splitlines():
        record = re.fullmatch(r"([a-f0-9]{64})  (.+)", line)
        require(record is not None, "Invalid fixture checksum inventory")
        path = Path(record[2])
        require(path.is_absolute() and path.is_file() and not path.is_symlink() and
                path.resolve().is_relative_to(root), f"Invalid fixture file: {path}")
        name = str(path.resolve().relative_to(root))
        require(name not in checked and sha256(path) == record[1], f"Changed fixture file: {name}")
        checked.add(name)
    require({"candidate.json", "baseline.json", "tumor.vcf", "normal-a.vcf", "normal-b.vcf",
             "savana135-model.vcf", "severus-v15-writer.vcf", "synthetic-netmhcpan.zip",
             "reference/genome.fa", "reference/genome.fa.fai", "reference/annotation.gtf",
             "reference/coding.fa", "reference/proteins.fa", "reference/transcripts.fa"} <= checked,
            "Incomplete fixture inventory")
    return len(checked)


def verify_fixture_scope(profile, policy, observed):
    require(profile in ("legacy-both", "class-i"), "Unknown fixture profile")
    class_i_only = profile == "class-i"
    class_i_lengths = list(range(8, 13))
    require((policy.get("classes") == ["I"] if class_i_only else "classes" not in policy) and
            policy["class_i_lengths"] == class_i_lengths and policy["class_ii_lengths"] == [15],
            "Fixture peptide policy does not match its declared profile")
    expected = dict(mode="EXPLICIT_CLASSES" if class_i_only else "LEGACY_BOTH_CLASSES",
                    classes=["I"] if class_i_only else ["I", "II"],
                    class_i_lengths=class_i_lengths, class_ii_lengths=[] if class_i_only else [15])
    require(observed == expected, "Saved preflight peptide scope does not match the fixture profile")


def verify_job(scope, evidence, launch, memory):
    require(launch["mode"] == scope, "Evidence was collected for a different acceptance mode")
    job = launch["job"]
    require(re.fullmatch(r"[1-9]\d*", job["job_id"]) is not None and job["slots"] == 1 and
            job["job_root_pid"] > 1, "Invalid recorded AGE job identity")
    account = evidence / "age-accounting.txt"
    terminal = read_accounting(account.read_text(), job)
    if scope == "full":
        require(launch["strict_refusal"] is None and
                memory["verified_job_root_pid"] == job["job_root_pid"], "Missing dedicated job membership")
        require(launch["host_memory_bytes"]["MemTotal"] > FULL_BYTES, "Insufficient Linux host capacity")
        group = Path(launch["cgroup"]["group"])
        require(group != Path("/sys/fs/cgroup"), "Expected a non-root job cgroup")
        check_hierarchy(launch["cgroup"]["policy"], group, FULL_BYTES)
        for moment in ("before", "after"):
            boundary = memory[f"hierarchy_{moment}"]
            require(boundary["hierarchy_visible"] and boundary["group"] == launch["cgroup"]["group"] and
                    boundary["policy"] == launch["cgroup"]["policy"], "Unverified effective ancestor limits")
    return dict(job_id=job["job_id"], hostname=terminal["hostname"], slots=1,
                exit_status=0, accounting_sha256=sha256(account))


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


def verify_run_processes(run, obs, run_pid, reopen_pid):
    processes = run.get("run_processes")
    if processes is None:
        return dict(science=run_pid, export=run_pid, report=run_pid)
    require(isinstance(processes, dict) and set(processes) == {"science", "export", "report"},
            "Invalid workflow worker inventory")
    require(all(type(pid) is int and pid > 0 for pid in processes.values()) and
            processes["science"] == run_pid and len(set(processes.values()) | {reopen_pid}) == 4,
            "Workflow workers and reopen must use independent processes")
    for phase in ("export", "report"):
        require(any(pid == processes[phase] for pid, _ in obs.get("cli_committed_snapshot", [])) and
                any(pid == processes[phase] for pid, _ in obs.get("result_validation", [])),
                f"Missing committed snapshot verification in {phase} worker")
    require(any(pid == processes["report"] for pid, _ in obs.get("cli_report_validation", [])),
            "Missing report validation in report worker")
    return processes


def verify(scope, evidence, fixed_head=None):
    work = evidence / "fixture/candidate"
    full = scope == "full"
    site = scope == "site-limit"
    expected = FULL_BYTES if full else 12288 * 1024**2
    core = (evidence / "core.sha").read_text().strip()
    require(re.fullmatch("[0-9a-f]{40}", core) is not None, "Invalid fixed Core SHA")
    require(fixed_head is None or core == fixed_head, "Wrong evidence Core SHA")
    launch = load(evidence / "limits.json")
    storage = load(evidence / "storage-settings.json")
    validate_storage_settings(storage)
    if scope != "control":
        require(launch.get("mode") == scope, "Evidence was collected for a different acceptance mode")
    require((evidence / "workflow.exit").read_text().strip() == "0", "Workflow failed")
    stages = command_measurements(evidence)
    memory = load(evidence / "memory/memory.json")
    age = verify_job(scope, evidence, launch, memory) if scope != "control" else None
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
    verify_storage_artifacts(storage, manifest, work / "project")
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
    workers = verify_run_processes(run, obs, run_pid, reopen_pid)
    require(any(pid == run_pid for pid, _ in obs["result_validation"]) and
            any(pid == reopen_pid for pid, _ in obs["result_validation"]), "Missing result validation step")
    for name in ("phase_assertion_generation", "reconstruction", "translation", "peptide",
                 "peptide_self_search", "source_validation", "prediction_physical_plan",
                 "source_evidence_batches", "result_interoperability_export", "cli_reporting"):
        stage_pid = {"result_interoperability_export": workers["export"],
                     "cli_reporting": workers["report"]}.get(name, run_pid)
        require(any(pid == stage_pid and row["rss_kib"] > 0 and
                    row["elapsed_sec"] >= 0 and row["cpu_sec"] >= 0 and
                    set(row["process_io"]) >= {"read_bytes", "write_bytes"}
                    for pid, row in obs[name]), f"Missing stage measurement: {name}")
    for name in ("cli_reopen_snapshot", "cli_saved_prediction_projection", "cli_report_validation"):
        require(any(pid == reopen_pid and row["rss_kib"] > 0 and
                    row["elapsed_sec"] >= 0 and row["cpu_sec"] >= 0 and
                    set(row["process_io"]) >= {"read_bytes", "write_bytes"}
                    for pid, row in obs[name]), f"Missing independent reopen measurement: {name}")
    summary = dict(scope=scope, core_sha=core, predictor="deterministic mock", storage_settings=storage, report_files=report_files,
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
                   run_pid=run_pid, reopen_pid=reopen_pid, run_processes=workers, cli_phases=stages)
    require(summary["preflight_events"] == summary["phase_events"] == summary["evidence_events"] and
            summary["evidence_metrics"] >= summary["evidence_events"] * 25,
            "Event/Phase/Evidence disposition mismatch")
    for key in ("phase_assertions", "orientation_edges", "reconstruction_contexts", "translations",
                "source_origins", "candidates", "origins", "wild_type_pairs", "wild_type_queries", "evaluated_pairs"):
        require(summary[key] > 0, f"{key} missing from the workload")

    require(memory["command_exit"] == 0 and memory["samples"] > 0 and
            memory["descendant_rss_peak_bytes_sampled"] > 0, "Incomplete process-tree measurement")
    before, after = (memory[f"cgroup_{point}"] for point in ("before", "after"))
    if not site:
        compare_limits(before, after, launch["cgroup"], expected, full)
    launch_counters = launch["cgroup"]["leaf"] if not site else launch["visible_v2_counters"]
    oom_verified = oom_unchanged(launch_counters, before, after)
    group_peak = int(after["memory.peak"]) if "memory.peak" in after else None
    if not site:
        require(oom_verified is True, "Missing cgroup OOM counters")
        require(group_peak is not None and 0 < group_peak <= expected, "Invalid cgroup peak")
    sample_peak = 0
    disk_observations = 0
    samples = 0
    with (evidence / "memory/samples.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            sample = json.loads(line)
            rss = sample["tree_rss_bytes"]
            require(rss >= 0 and rss == sum(sample["rss_by_pid"].values()), "Malformed RSS sample")
            if not site:
                require(all(measured_count(sample["cgroup_bytes"][field])
                            for field in ("current", "anon", "file")), "Incomplete memory breakdown")
            if full:
                policy = sample["verified_job_policy"]
                require(sample["job_policy_error"] is None and policy is not None and
                        all(policy[key] == before[key] for key in (
                            "memory.max", "memory.swap.max", "memory.swap.current",
                            "cpu.max", "cpuset.cpus.effective")), "Job cgroup changed or membership unverified")
            if sample["work_allocated_bytes"] is not None or sample["temp_allocated_bytes"] is not None:
                require(measured_count(sample["work_allocated_bytes"]) and
                        measured_count(sample["temp_allocated_bytes"]), "Incomplete disk sample")
                if full:
                    require(sample["verified_ancestor_policy"] == launch["cgroup"]["policy"],
                            "Ancestor cgroup changed during the job")
                disk_observations += 1
            sample_peak = max(sample_peak, rss)
            samples += 1
    require(samples == memory["samples"] and sample_peak == memory["descendant_rss_peak_bytes_sampled"],
            "Process-tree summary differs from the observed samples")
    if scope != "control":
        summary["age"] = age
        summary["evidence_sha256"] = {
            name: sha256(evidence / name) for name in ("limits.json", "storage-settings.json", "memory/memory.json", "memory/samples.jsonl",
                                                     "fixture.sha256", "fixture-profile", "workflow.exit")}
        require(disk_observations > 0 and measured_count(memory["work_allocated_final_bytes"]) and
                memory["work_allocated_final_bytes"] > 0, "Missing sampled disk measurements")
        require(measured_count(memory["work_allocated_peak_bytes_sampled"]) and
                measured_count(memory["temp_allocated_peak_bytes_sampled"]) and
                memory["work_allocated_peak_bytes_sampled"] >= memory["work_allocated_final_bytes"],
                "Invalid disk usage summary")
        summary["fixture_files"] = verify_fixture(evidence)
        profile = (evidence / "fixture-profile").read_text().strip()
        verify_fixture_scope(profile, load(work.parent / "candidate.json")["core"]["peptides"],
                             states["preflight"]["peptide_scope"])
        summary["fixture_profile"] = profile
        submitted = submitted_class_i_queries(work, run, obs, run_pid)
        require(submitted == summary["max_logical_i_queries"], "Logical and submitted query counts disagree")
        summary["submitted_unique_class_i_queries"] = submitted
        for key, minimum in (("preflight_events", 710000), ("phase_events", 710000),
                             ("max_logical_i_queries", 110000), ("evidence_metrics", 17750000)):
            require(summary[key] >= minimum, f"{key} only reached {summary[key]}, expected {minimum}")
    if full:
        for counters_at_boundary in (before, after):
            require({"cpu.stat", "io.stat", "memory.stat"} <= set(counters_at_boundary),
                    "Missing cgroup accounting")
    summary.update(strict_32g_verified=full, memory_max_bytes=None if site else expected,
                   visible_cgroup_memory_max=after.get("memory.max"), memory_peak_bytes=group_peak,
                   cgroup_oom_verified=oom_verified, sample_peak_tree_bytes=sample_peak,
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
    parser.add_argument("scope", choices=("full", "site-limit", "control"))
    parser.add_argument("evidence", type=Path)
    receipt = parser.add_mutually_exclusive_group()
    receipt.add_argument("--publish", action="store_true")
    receipt.add_argument("--require-receipt", action="store_true")
    parser.add_argument("--fixed-head")
    parser.add_argument("--require-storage-env", action="store_true")
    args = parser.parse_args()
    try:
        path = args.evidence / ("site-limit.json" if args.scope == "site-limit" else "acceptance.json")
        prior = load(path) if args.require_receipt else None
        if args.require_storage_env:
            verify_storage_environment(load(args.evidence / "storage-settings.json"), os.environ)
        result = verify(args.scope, args.evidence, args.fixed_head)
        if args.require_storage_env:
            verify_storage_environment(result["storage_settings"], os.environ)
        if result.get("fixture_profile") == "class-i":
            require(not args.require_receipt, "Class I supplemental fixture cannot authorize the real-data gate")
            path = path.with_name("class-i-" + path.name)
        text = json.dumps(result, indent=2) + "\n"
        if args.publish:
            publish(path, text)
        if args.require_receipt:
            require(prior == result, "Receipt does not match the verified execution")
        print(text, end="")
    except (KeyError, TypeError, ValueError, IndexError, OSError) as error:
        parser.exit(2, f"WGS acceptance refused: {error}\n")


if __name__ == "__main__":
    main()

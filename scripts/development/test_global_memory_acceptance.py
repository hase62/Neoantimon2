"""Independent tests for the full acceptance gate. No workflow or licence needed."""
import tempfile
import unittest
import sqlite3
import os
import json
import io
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from measure_wgs_memory import cgroup_location, one_cpu, proc_cgroup
from shirokane_wgs_accounting import main as age_precheck, read_accounting
from verify_global_memory_acceptance import (compare_limits, inventory, oom_unchanged, publish,
                                              sha256, storage_environment, validate_storage_settings,
                                              verify_storage_artifacts, verify_storage_environment,
                                              verify_fixture_scope, verify_job,
                                              verify_run_processes, main as verify_main)


class AcceptanceGate(unittest.TestCase):
    def test_storage_settings_bind_requested_mode_to_checked_artifacts(self):
        values = storage_environment({"NEO_PEPTIDE_STORAGE": "sqlite-v3", "NEO_SOURCE_STORAGE": "sqlite-v1"})
        v4 = storage_environment({"NEO_PEPTIDE_STORAGE": "sqlite-v4", "NEO_SOURCE_STORAGE": "sqlite-v1"})
        verify_storage_environment(values, {"NEO_PEPTIDE_STORAGE": "sqlite-v3", "NEO_SOURCE_STORAGE": "sqlite-v1"})
        with self.assertRaisesRegex(ValueError, "differ from synthetic"):
            verify_storage_environment(values, {})
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "storage-settings.json").write_text(json.dumps(values))
            (root / "acceptance.json").write_text("{}")
            errors = io.StringIO()
            with patch.dict(os.environ, {}, clear=True), patch("sys.stderr", errors), \
                    patch("sys.argv", ["verify", "full", str(root), "--require-receipt", "--require-storage-env"]):
                with self.assertRaises(SystemExit) as refused:
                    verify_main()
            self.assertEqual(refused.exception.code, 2)
            self.assertIn("storage settings differ", errors.getvalue())
        with self.assertRaisesRegex(ValueError, "requires Peptide v3"):
            storage_environment({"NEO_SOURCE_STORAGE": "sqlite-v1"})
        with self.assertRaisesRegex(ValueError, "requires indexed Prediction"):
            storage_environment({"NEO_PEPTIDE_STORAGE": "sqlite-v3", "NEO_SOURCE_STORAGE": "sqlite-v1",
                                 "NEO_PREDICTION_QUERY_STORAGE": "legacy"})
        with self.assertRaisesRegex(ValueError, "requires indexed Prediction results"):
            storage_environment({"NEO_PEPTIDE_STORAGE": "sqlite-v3", "NEO_SOURCE_STORAGE": "sqlite-v1",
                                 "NEO_PREDICTION_STORAGE": "legacy"})
        with self.assertRaisesRegex(ValueError, "Invalid NEO_SOURCE_STORAGE"):
            storage_environment({"NEO_SOURCE_STORAGE": "typo"})
        with self.assertRaisesRegex(ValueError, "Missing or unexpected"):
            validate_storage_settings({})
        planned = storage_environment({"NEO_PHASE_ASSERTION_STORAGE": "sqlite",
                                       "NEO_WGS_MEMORY_MIB": "24576"})
        verify_storage_environment(planned, {"NEO_PHASE_ASSERTION_STORAGE": "sqlite",
                                             "NEO_WGS_MEMORY_MIB": "24576"})
        for changed in ({"NEO_PHASE_ASSERTION_STORAGE": "memory", "NEO_WGS_MEMORY_MIB": "24576"},
                        {"NEO_PHASE_ASSERTION_STORAGE": "sqlite", "NEO_WGS_MEMORY_MIB": "12288"},
                        {"NEO_PHASE_ASSERTION_STORAGE": "sqlite"}):
            with self.assertRaisesRegex(ValueError, "differ from synthetic"):
                verify_storage_environment(planned, changed)
        for changed in ({"NEO_PHASE_ASSERTION_STORAGE": "typo"},
                        {"NEO_WGS_MEMORY_MIB": "255"}, {"NEO_WGS_MEMORY_MIB": "not-a-number"}):
            with self.assertRaisesRegex(ValueError, "Invalid NEO_"):
                storage_environment(changed)
        legacy = dict(planned)
        legacy.pop("NEO_PHASE_ASSERTION_STORAGE")
        with self.assertRaisesRegex(ValueError, "Missing or unexpected"):
            validate_storage_settings(legacy)
        with tempfile.TemporaryDirectory() as temp:
            project = Path(temp)
            source = project / "intermediate/source-store-fixture"
            source.mkdir(parents=True)
            (project / "intermediate/source_event_extension.rds").write_bytes(b"source")
            (project / "intermediate/peptide_candidates.rds").write_bytes(b"peptide")
            for name in ("inventory.rds", "hypotheses.sqlite", "origins.sqlite", "self.sqlite", "candidates.sqlite"):
                (source / name).write_bytes(name.encode())
            dbpath = project / "intermediate/peptide-store-fixture.sqlite"
            with closing(sqlite3.connect(dbpath)) as db:
                db.execute("CREATE TABLE candidate_origin_links(id TEXT)")
                db.commit()
            def record(path):
                return {"path": str(path.relative_to(project)), "checksum":
                        {"algorithm": "sha256", "scope": "file", "value": sha256(path)}}
            source_records = [record(project / "intermediate/source_event_extension.rds")]
            source_records += [record(source / name) for name in
                               ("inventory.rds", "hypotheses.sqlite", "origins.sqlite", "self.sqlite", "candidates.sqlite")]
            peptide_records = [record(project / "intermediate/peptide_candidates.rds"), record(dbpath)]
            manifest = {"checkpoints": [{"step_id": "source_event_extension", "status": "COMPLETED",
                                         "output_records": source_records},
                                        {"step_id": "peptide_candidates", "status": "COMPLETED",
                                         "output_records": peptide_records}]}
            verify_storage_artifacts(values, manifest, project)
            verify_storage_artifacts(values, manifest, Path(os.path.relpath(project, Path.cwd())))
            with self.assertRaisesRegex(ValueError, "not v4"):
                verify_storage_artifacts(v4, manifest, project)
            with closing(sqlite3.connect(dbpath)) as db:
                db.execute("CREATE TABLE origin_group_lookup(grp TEXT,id TEXT,PRIMARY KEY(grp,id)) WITHOUT ROWID")
                db.commit()
            manifest["checkpoints"][1]["output_records"][1] = record(dbpath)
            verify_storage_artifacts(v4, manifest, project)
            with self.assertRaisesRegex(ValueError, "v4, not v3"):
                verify_storage_artifacts(values, manifest, project)
            with closing(sqlite3.connect(dbpath)) as db:
                db.execute("DROP TABLE origin_group_lookup")
                db.commit()
            manifest["checkpoints"][1]["output_records"][1] = record(dbpath)
            with self.assertRaisesRegex(ValueError, "does not match"):
                verify_storage_artifacts(storage_environment({}), manifest, project)
            missing = {"checkpoints": [{**manifest["checkpoints"][0], "output_records": source_records[:-1]},
                                       manifest["checkpoints"][1]]}
            with self.assertRaisesRegex(ValueError, "Incomplete Source"):
                verify_storage_artifacts(values, missing, project)
            (source / "origins.sqlite").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "checksum"):
                verify_storage_artifacts(values, manifest, project)
            (source / "origins.sqlite").write_bytes(b"origins.sqlite")
            dbpath.write_bytes(b"not a sqlite database")
            manifest["checkpoints"][1]["output_records"][1] = record(dbpath)
            with self.assertRaisesRegex(ValueError, "Cannot inspect Peptide database"):
                verify_storage_artifacts(values, manifest, project)

    def test_unified_membership_cannot_fall_back_to_root(self):
        with patch.object(Path, "read_text", return_value="4:memory:/age/345\n"):
            self.assertIsNone(proc_cgroup("self"))
            with self.assertRaisesRegex(ValueError, "No unified cgroup v2"):
                cgroup_location()
        with patch.object(Path, "read_text", return_value="4:memory:/age/345\n0::/age/345\n"):
            with patch.object(Path, "is_file", return_value=False):
                with self.assertRaisesRegex(ValueError, "not visible"):
                    cgroup_location()
            with patch.object(Path, "is_file", return_value=True):
                self.assertEqual(cgroup_location(), Path("/sys/fs/cgroup/age/345"))
            with patch.object(Path, "is_file", side_effect=PermissionError):
                with self.assertRaises(PermissionError):
                    cgroup_location()

    def test_strict_requires_positive_evidence_even_with_empty_refusal(self):
        for failure in ("", "shared cgroup", None):
            result = {"cgroup": None, "strict_refusal": failure}
            with patch("shirokane_wgs_accounting.inspect_job", return_value=result), patch("builtins.print"):
                with patch("sys.argv", ["probe", "full", "42"]), patch("sys.stderr"):
                    with self.assertRaises(SystemExit) as refused:
                        age_precheck()
                    self.assertEqual(refused.exception.code, 2)
                with patch("sys.argv", ["probe", "site-limit", "42"]):
                    age_precheck()


    def test_fixture_class_profiles_are_independent(self):
        lengths = dict(class_i_lengths=[8, 9, 10, 11, 12], class_ii_lengths=[15])
        legacy = dict(lengths, mode="LEGACY_BOTH_CLASSES", classes=["I", "II"])
        class_i = dict(lengths, mode="EXPLICIT_CLASSES", classes=["I"], class_ii_lengths=[])
        verify_fixture_scope("legacy-both", lengths, legacy)
        verify_fixture_scope("class-i", dict(lengths, classes=["I"]), class_i)
        with self.assertRaisesRegex(ValueError, "declared profile"):
            verify_fixture_scope("legacy-both", dict(lengths, classes=["I"]), class_i)
        with self.assertRaisesRegex(ValueError, "Saved preflight"):
            verify_fixture_scope("class-i", dict(lengths, classes=["I"]), legacy)

    def test_leaf_measurement_rejects_missing_or_invalid_counters(self):
        budget = 32 * 1024**3
        leaf = {"memory.max": str(budget), "memory.swap.max": "0", "memory.swap.current": "0",
                "memory.swap.peak": "0", "cpu.max": "100000 100000", "cpuset.cpus.effective": "0-3"}
        launch = {"leaf": leaf}
        compare_limits(leaf, leaf, launch, budget, full=True)
        missing = {k: v for k, v in leaf.items() if k != "memory.swap.peak"}
        with self.assertRaises(KeyError):
            compare_limits(leaf, missing, launch, budget, full=True)
        for key, value in (("memory.swap.current", "4096"), ("memory.max", str(budget // 2)),
                           ("cpu.max", "max 100000"), ("cpuset.cpus.effective", "")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                compare_limits(leaf, {**leaf, key: value}, launch, budget, full=True)

    def test_one_cpu_can_be_a_quota_or_a_single_effective_cpuset(self):
        self.assertTrue(one_cpu({"cpu.max": "max 100000", "cpuset.cpus.effective": "17"}))
        self.assertTrue(one_cpu({"cpu.max": "100000 100000", "cpuset.cpus.effective": "2-21"}))
        self.assertFalse(one_cpu({"cpu.max": "200000 100000", "cpuset.cpus.effective": "2-21"}))

    def test_age_identity_terminal_state_and_ambiguous_records(self):
        job = dict(job_id="145", slots=1, hostname="compute01", owner="researcher", job_root_pid=23)
        text = ("jobnumber 145\nhostname compute01.site\nowner researcher\n"
                "taskid undefined\nslots 1\nfailed 0\nexit_status 0\n")
        self.assertEqual(read_accounting(text, job)["exit_status"], "0")
        for bad in (text + text, text.replace("145", "146"), text.replace("researcher", "other"),
                    text.replace("compute01", "compute02"), text.replace("slots 1", "slots 2"),
                    text.replace("taskid undefined", "taskid 1"), text.replace("failed 0", "failed 1"),
                    text.replace("exit_status 0", "exit_status 137"), text.replace("exit_status 0", "")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                read_accounting(bad, job)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "age-accounting.txt").write_text(text)
            site = dict(mode="site-limit", job=job)
            self.assertEqual(verify_job("site-limit", root, site, {})["job_id"], "145")
            with self.assertRaisesRegex(ValueError, "different acceptance mode"):
                verify_job("full", root, site, {})
            parent = "/sys/fs/cgroup/age"
            leaf = parent + "/145"
            limits = {"memory.max": "max", "memory.high": "max", "cpu.max": "max 100000"}
            bounds = dict(hierarchy_visible=True, group=leaf,
                          policy={"/sys/fs/cgroup": {}, parent: limits,
                                  leaf: {**limits, "memory.max": str(32 * 1024**3), "cpu.max": "100000 100000"}})
            full = dict(mode="full", job=job, strict_refusal=None, cgroup=bounds,
                        host_memory_bytes={"MemTotal": 64 * 1024**3})
            measured = dict(verified_job_root_pid=23, hierarchy_before=bounds, hierarchy_after=bounds)
            self.assertEqual(verify_job("full", root, full, measured)["job_id"], "145")
            with self.assertRaisesRegex(ValueError, "ancestor limits"):
                verify_job("full", root, full, {**measured, "hierarchy_after": {**bounds, "policy": {}}})
            with self.assertRaisesRegex(ValueError, "membership"):
                verify_job("full", root, full, {**measured, "verified_job_root_pid": None})
            lower_parent = {**bounds, "policy": {**bounds["policy"], parent: {**limits, "memory.max": "17179869184"}}}
            with self.assertRaisesRegex(ValueError, "lower memory.max"):
                verify_job("full", root, {**full, "cgroup": lower_parent}, measured)

    def test_oom_counters_distinguish_no_events_from_unobserved(self):
        clear = {"memory.events": "oom 0\noom_kill 0"}
        failure = {"memory.events": "oom 1\noom_kill 1"}
        self.assertIs(oom_unchanged(clear, clear, clear), True)
        self.assertIsNone(oom_unchanged({}, clear, clear))
        self.assertIsNone(oom_unchanged({"memory.events": "max 1"}, {}, {}))
        with self.assertRaisesRegex(ValueError, "OOM counters changed"):
            oom_unchanged({}, clear, failure)

    def test_inventory_rejects_missing_duplicate_and_changed_payload(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            table = root / "table.tsv"
            table.write_text("test\n")
            rows = [{"file": table.name, "sha256": sha256(table), "bytes": table.stat().st_size}]
            self.assertEqual(inventory(root, rows, {table.name}), 1)
            with self.assertRaises(ValueError):
                inventory(root, rows * 2, {table.name})
            with self.assertRaises(ValueError):
                inventory(root, rows, {"extra.tsv"})
            table.write_text("edit\n")
            with self.assertRaises(ValueError):
                inventory(root, rows, {table.name})

    def test_split_workers_bind_to_their_own_measured_stages(self):
        run = {"run_processes": {"science": 101, "export": 102, "report": 103}}
        obs = {"cli_committed_snapshot": [(102, {}), (103, {})],
               "result_validation": [(101, {}), (102, {}), (103, {}), (104, {})],
               "cli_report_validation": [(103, {}), (104, {})]}
        self.assertEqual(verify_run_processes(run, obs, 101, 104), run["run_processes"])
        self.assertEqual(set(verify_run_processes({}, {}, 101, 104).values()), {101})
        with self.assertRaisesRegex(ValueError, "independent processes"):
            verify_run_processes(run, obs, 101, 103)
        with self.assertRaisesRegex(ValueError, "Missing committed snapshot verification"):
            verify_run_processes(run, {**obs, "cli_committed_snapshot": [(102, {})]}, 101, 104)
        with self.assertRaisesRegex(ValueError, "Missing report validation"):
            verify_run_processes(run, {**obs, "cli_report_validation": [(104, {})]}, 101, 104)

    def test_first_publishing_preserves_existing_receipt(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            receipt = root / "acceptance.json"
            publish(receipt, "original\n")
            with self.assertRaises(FileExistsError):
                publish(receipt, "replacement\n")
            self.assertEqual(receipt.read_text(), "original\n")
            self.assertEqual(list(root.iterdir()), [receipt])


if __name__ == "__main__":
    unittest.main()

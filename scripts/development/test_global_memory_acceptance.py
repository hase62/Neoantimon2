"""Independent tests for the full acceptance gate. No workflow or licence needed."""
import tempfile
import unittest
from pathlib import Path

from verify_global_memory_acceptance import compare_limits, inventory, publish, sha256


class AcceptanceGate(unittest.TestCase):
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

#!/usr/bin/env python3
"""Tests for sampled unlinked temporary-file accounting."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from measure_wgs_memory import unlinked_open_temp_bytes


@unittest.skipUnless(Path("/proc/self/fd").is_dir(), "Linux /proc file descriptors required")
class UnlinkedTempTests(unittest.TestCase):
    def test_unlinked_files_are_scoped_and_deduplicated(self):
        with tempfile.TemporaryDirectory() as directory, tempfile.TemporaryDirectory() as other:
            path = Path(directory) / "sqlite-temp"
            outsider = Path(other) / "outside"
            with path.open("w+b") as file, outsider.open("w+b") as ignored:
                file.write(b"x" * 16384)
                file.flush()
                ignored.write(b"y" * 32768)
                ignored.flush()
                expected = os.fstat(file.fileno())
                duplicate = os.dup(file.fileno())
                self.addCleanup(os.close, duplicate)
                path.unlink()
                outsider.unlink()
                visible = Path(directory) / "visible"
                visible.write_bytes(b"not unlinked")
                result = unlinked_open_temp_bytes([os.getpid()], directory)
                self.assertTrue(result["complete"])
                self.assertEqual(result["unique_files"], 1)
                self.assertEqual(result["logical_bytes"], expected.st_size)
                self.assertEqual(result["allocated_bytes"], expected.st_blocks * 512)

    def test_inaccessible_descriptor_directory_is_unknown(self):
        with tempfile.TemporaryDirectory() as directory:
            with mock.patch.object(Path, "iterdir", side_effect=PermissionError("denied")):
                result = unlinked_open_temp_bytes([os.getpid()], directory)
            self.assertFalse(result["complete"])
            self.assertIsNone(result["allocated_bytes"])
            self.assertIsNone(result["logical_bytes"])
            self.assertIsNone(result["unique_files"])


if __name__ == "__main__":
    unittest.main()

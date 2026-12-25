"""Refuse stale auxiliary work and references before starting a long replay."""

import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/replay_reconsider.sh"


class ReplayReconsiderTest(unittest.TestCase):
    def test_no_writes_on_bad_invocation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for bank, digest, count in (
                ("aa", "0" * 64, "2"),
                ("j", "not-sha", "1"),
                ("n", "b" * 64, "0"),
                ("x", "b" * 64, "1"),
            ):
                trial = subprocess.run(
                    ["bash", SCRIPT, bank, digest, count], capture_output=True, cwd=root
                )
                self.assertNotEqual(trial.returncode, 0)
                self.assertFalse(list(root.iterdir()))

    def test_existing_raw_predictions_and_reference_fail_closed(self):
        for item in ("anchor-j", "pool-raw-j", "runs/jreconsider", "pxrd-challenge/reference"):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                path = root / item
                path.parent.mkdir(parents=True, exist_ok=True)
                path.symlink_to(root / "missing")
                trial = subprocess.run(
                    ["bash", SCRIPT, "j", "0" * 64, "2"], capture_output=True, cwd=root
                )
                self.assertEqual(trial.returncode, 2)
                self.assertNotIn(b"sha256sum", trial.stderr)
                self.assertTrue(path.is_symlink())

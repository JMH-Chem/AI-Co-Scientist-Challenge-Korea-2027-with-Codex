"""Safety and stage boundaries for A through W80 from a clean catalogue."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class PairedReplayTest(unittest.TestCase):
    def test_reject_bad_input_archive_or_existing_destination(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            source = folder / "known"
            source.mkdir()
            inputs = folder / "inputs"
            inputs.mkdir()
            (inputs / "samples.json").write_text("changed")
            (inputs / "profiles.npz").write_bytes(b"changed")
            archive = folder / "wrong.tar.zst"
            archive.write_bytes(b"changed")
            stale = folder / "stale"
            stale.symlink_to(folder / "nonexistent")
            for name, jobs in (("known", "1"), ("stale", "1"), ("new", "0"), ("new", "1")):
                with self.subTest(name=name, jobs=jobs):
                    result = subprocess.run(
                        ["bash", SCRIPTS / "replay_retry.sh", archive, inputs, name, jobs],
                        env={**os.environ, "PYTHONPATH": str(SCRIPTS.parent)},
                        cwd=tmp,
                        capture_output=True,
                    )
                    self.assertEqual(result.returncode, 2)
                    if name == "new" and jobs == "1":
                        self.assertIn(b"Unexpected SHA-256", result.stderr)
                    self.assertTrue(stale.is_symlink())
                    self.assertFalse(list(source.iterdir()))
                    self.assertFalse((folder / "new").exists())

    def test_shared_entry_does_not_overwrite_intermediates(self):
        for name in ("runs", "proposals.json", "rank_train.json", "stage_fits.json"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                stale = Path(tmp, name)
                stale.symlink_to(Path(tmp, "missing"))
                result = subprocess.run(
                    ["bash", SCRIPTS / "paired_predict.sh", sys.executable],
                    cwd=tmp,
                    env={**os.environ, "JOBS": "2"},
                    capture_output=True,
                )
                self.assertEqual(result.returncode, 1)
                self.assertIn(b"use a fresh workdir", result.stderr)
                self.assertEqual(list(Path(tmp).iterdir()), [stale])
                self.assertTrue(stale.is_symlink())

    def test_prediction_has_no_scoring_entrypoints(self):
        shared = (SCRIPTS / "paired_predict.sh").read_text()
        clean = (SCRIPTS / "replay_retry.sh").read_text()
        original = (SCRIPTS / "paired.sh").read_text()
        self.assertIn("paired_predict.sh", clean)
        self.assertIn("paired_predict.sh", original)
        for token in ("score_submission", "paired_audit", "retry_grade", "reference/"):
            self.assertNotIn(token, clean + shared)
        self.assertIn("pxrd.refit.retry_pack", clean)
        self.assertIn("pxrd.refit.retry_records", clean)
        self.assertIn("pxrd.search.count --simulate", shared)
        self.assertIn("pxrd.search.manifest rank_train.json", shared)
        self.assertIn("pxrd.search.paired --training rank_train.json", shared)

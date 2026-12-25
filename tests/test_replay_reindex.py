"""A REINDEX replay consumes only its own frozen development prediction inputs."""

import re
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLAY = ROOT / "scripts/replay_reindex.sh"
PACK = ROOT / "scripts/package_reindex.sh"


class ReplayReindexTest(unittest.TestCase):
    def test_fixed_prototype_set(self):
        rows = (ROOT / "docs/reindex-inputs.sha256").read_text().splitlines()
        self.assertEqual(len(rows), 5)
        self.assertTrue(all(re.fullmatch(r"[0-9a-f]{64}  precision/[a-z0-9.-]+", r) for r in rows))
        self.assertEqual(
            {r.split()[1] for r in rows},
            {
                "precision/donor-mask.bin",
                "precision/anrl.json",
                "precision/ordered.json",
                "precision/axis-templates.json",
                "precision/alex.json",
            },
        )

    def test_unsupported_or_incomplete_runs_do_not_write(self):
        with tempfile.TemporaryDirectory() as tmp:
            for bank, digest, workers in (
                ("n", "0" * 64, "0"),
                ("j", "z" * 64, "3"),
                ("x", "0" * 64, "1"),
                ("n", "0" * 64, "2"),
            ):
                trial = subprocess.run(
                    ["bash", REPLAY, bank, digest, workers], cwd=tmp, capture_output=True
                )
                self.assertNotEqual(trial.returncode, 0)
                self.assertFalse(list(Path(tmp).iterdir()))

    def test_stale_outputs_or_reference_rejected_before_hashing(self):
        for item in (
            "reindex-n",
            "runs/nreindex",
            "runs/nreindex.sha256",
            "nreindex.zip",
            "nreindex.zip.partial",
            "pxrd-challenge/reference",
        ):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / item
                path.parent.mkdir(parents=True, exist_ok=True)
                path.symlink_to(Path(tmp) / "missing")
                trial = subprocess.run(
                    ["bash", REPLAY, "n", "b" * 64, "1"], cwd=tmp, capture_output=True
                )
                self.assertEqual(trial.returncode, 2)
                self.assertIn(item.encode(), trial.stderr)
                self.assertTrue(path.is_symlink())

    def test_modified_prototypes_cannot_be_distributed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "precision").mkdir()
            for row in (ROOT / "docs/reindex-inputs.sha256").read_text().splitlines():
                (root / row.split()[1]).write_bytes(b"replacement")
            output = root / "unexpected.tar.zst"
            trial = subprocess.run(["bash", PACK, output], cwd=tmp, capture_output=True)
            self.assertNotEqual(trial.returncode, 0)
            self.assertFalse(output.exists())

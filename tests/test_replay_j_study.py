"""Reject unpinned data and pre-existing destinations before a long rebuild."""

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLAY = ROOT / "scripts/replay_j_study.sh"
SCORE = ROOT / "scripts/grade_j_reindex.sh"


class RegisteredReplayTest(unittest.TestCase):
    def test_exact_archive_set(self):
        rows = (ROOT / "docs/j-reindex-archives.sha256").read_text().splitlines()
        names = {row.split()[1] for row in rows}
        self.assertEqual(len(rows), 4)
        self.assertEqual(
            names,
            {
                "pxrd-db-3983209.tar.zst",
                "pxrd-db-extensions.tar.zst",
                "pxrd-db-j.tar.zst",
                "pxrd-reindex-templates.tar.zst",
            },
        )
        for row in rows:
            self.assertRegex(row, re.compile(r"^[a-f0-9]{64}  pxrd-[a-z0-9-]+\.tar\.zst$"))

    def test_bad_data_and_worker_counts_do_not_start_the_rebuild(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = root / "inputs"
            inputs.mkdir()
            for name in ("samples.json", "profiles.npz"):
                (inputs / name).write_text("unregistered")
            for args in (
                ["check", root],
                ["check-variants", root],
                ["variants", root, inputs, "new", "2"],
                ["variants-compact", root, inputs, "new", "2"],
                ["variants-compact", root, inputs, "inputs", "2"],
                ["build", root, inputs, "new", "1"],
                ["all", root, inputs, "new", "0"],
                ["all", root, inputs, "new", "2"],
                ["unsupported", root],
            ):
                status = subprocess.run(["bash", REPLAY, *args], cwd=root, capture_output=True)
                self.assertNotEqual(status.returncode, 0)
                self.assertEqual(list(root.iterdir()), [inputs])

    def test_variants_requires_registered_inputs_and_new_outputs(self):
        script = ROOT / "scripts/replay_variants.sh"
        for args in (("x", "1"), ("n", "0"), ("j", "1"), ("j", "2", "3")):
            with tempfile.TemporaryDirectory() as tmp:
                result = subprocess.run(["bash", script, *args], cwd=tmp, capture_output=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(list(Path(tmp).iterdir()))
        for item in (
            "pxrd-challenge/reference",
            "variants-j",
            "runs/jvariants.sha256",
            "jvariants.zip",
        ):
            with self.subTest(item=item), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / item
                path.parent.mkdir(parents=True, exist_ok=True)
                path.symlink_to(Path(tmp) / "missing")
                result = subprocess.run(["bash", script, "j", "2"], cwd=tmp, capture_output=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn(item.encode(), result.stderr)
                self.assertTrue(path.is_symlink())

    def test_only_registered_banks_enter_grading(self):
        script = SCORE.read_text()
        registry = (ROOT / "docs/official-scores.tsv").read_text().splitlines()
        for bank in ("n", "j"):
            for method in ("reindex", "variants"):
                choice = ("n-" if bank == "n" else "") + method
                (row,) = (s for s in registry if s.endswith(f"\t{bank.upper()} · {method.upper()}"))
                block = script.split(f"    {choice})\n", 1)[1].split(";;", 1)[0]
                self.assertIn("grade_hash=" + row.split("\t")[0], block)
                self.assertRegex(block, r"zip_hash=[0-9a-f]{64}\n")

    def test_never_unzip_an_unregistered_submission(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "other.zip"
            archive.write_bytes(b"unregistered")
            (root / "old").mkdir()
            (root / "dangling").symlink_to(root / "missing")
            for dest in ("old", "dangling", "fresh"):
                status = subprocess.run(
                    ["bash", SCORE, archive, root, sys.executable, dest],
                    cwd=root,
                    capture_output=True,
                )
                self.assertNotEqual(status.returncode, 0)
            self.assertFalse((root / "fresh").exists())
            self.assertFalse(list((root / "old").iterdir()))
            self.assertTrue((root / "dangling").is_symlink())
            self.assertFalse((root / "missing").exists())

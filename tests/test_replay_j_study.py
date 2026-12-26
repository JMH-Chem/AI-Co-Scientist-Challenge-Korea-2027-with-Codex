"""Reject unpinned data and pre-existing destinations before a long rebuild."""

import hashlib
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
                ["check-bands", root],
                ["check-replace", root],
                ["replace", root, inputs, "new", "1"],
                ["replace-compact", root, inputs, "new", "2"],
                ["check-ensemble", root],
                ["ensemble", root, inputs, "new", "1"],
                ["ensemble-compact", root, inputs, "new", "2"],
                ["check-symprec", root],
                ["symprec", root, inputs, "new", "1"],
                ["symprec-compact", root, inputs, "new", "2"],
                ["check-contact", root],
                ["contact", root, inputs, "new", "1"],
                ["contact-compact", root, inputs, "new", "2"],
                ["check-fine", root],
                ["fine", root, inputs, "new", "1"],
                ["fine-compact", root, inputs, "new", "2"],
                ["check-branches", root],
                ["branches", root, inputs, "new", "1"],
                ["branches-compact", root, inputs, "new", "2"],
                ["check-routed", root],
                ["routed", root, inputs, "new", "1"],
                ["routed-compact", root, inputs, "new", "2"],
                ["check-excess", root],
                ["excess", root, inputs, "new", "1"],
                ["excess-compact", root, inputs, "new", "2"],
                ["check-inclined", root],
                ["inclined", root, inputs, "new", "1"],
                ["inclined-compact", root, inputs, "new", "2"],
                ["check-tilt", root],
                ["tilt", root, inputs, "new", "1"],
                ["tilt-compact", root, inputs, "new", "2"],
                ["bands-compact", root, inputs, "new", "2"],
                ["wyckoff", root, inputs, "new", "2"],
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

    def test_two_alternatives_need_a_clean_variants_export(self):
        script = ROOT / "scripts/replay_motifs.sh"
        for args in (("n", "unknown"), ("x", "bands"), ("n", "wyckoff", "0"), ("j", "bands")):
            with self.subTest(args=args), tempfile.TemporaryDirectory() as folder:
                status = subprocess.run(["bash", script, *args], cwd=folder, capture_output=True)
                self.assertNotEqual(status.returncode, 0)
                self.assertEqual(list(Path(folder).iterdir()), [])
        for name in ("bands-n", "runs/nbands.sha256", "pxrd-challenge/reference", "nbands.zip"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as folder:
                path = Path(folder, name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.symlink_to("missing")
                status = subprocess.run(
                    ["bash", script, "n", "bands"], cwd=folder, capture_output=True
                )
                self.assertIn(b"Unexpected file", status.stderr)
                self.assertNotEqual(status.returncode, 0)
                self.assertTrue(path.is_symlink())

    def test_replay_checks_only_one_upstream_path_change(self):
        script = (ROOT / "scripts/replay_motifs.sh").read_text()
        block = script[
            script.index('entry="  ${upstream}-') : script.index("python -m pxrd.refit.bundle")
        ]
        for prior, proposal in (("variants", "bands"), ("bands", "tilt")):
            record = "a" * 64 + f"  {prior}-n/frozen.sha256\n"
            other = "c" * 64 + f"  {proposal}-n/final.jsonl\n"
            digest = hashlib.sha256(("b" * 64 + record[64:] + other).encode()).hexdigest()
            setup = (
                f"set -euo pipefail; out=.; source={'a' * 64}; original={'b' * 64}; "
                f"bank=n; upstream={prior}; freeze={digest}\n"
            )
            with tempfile.TemporaryDirectory() as tmp:
                manifest = Path(tmp) / "frozen.sha256"
                for body, valid in [
                    (record + other, True),
                    (other, False),
                    (record * 2 + other, False),
                    (record.replace(prior, "unregistered") + other, False),
                    (record + other.replace("final", "changed"), False),
                ]:
                    with self.subTest(prior=prior, body=body):
                        manifest.write_text(body)
                        result = subprocess.run(
                            ["bash", "-c", setup + block], cwd=tmp, capture_output=True
                        )
                        self.assertEqual(result.returncode == 0, valid)
                        self.assertEqual(manifest.read_text(), body)

    def test_replay_checks_all_three_parents_exactly_once(self):
        script = (ROOT / "scripts/replay_motifs.sh").read_text()
        block = script[
            script.index('entry="  ${upstream}-') : script.index("python -m pxrd.refit.bundle")
        ]
        names = ["bands", "replace", "tilt"]
        observed, original = [
            [letter * 64 + f"  {parent}-n/frozen.sha256" for letter, parent in zip(codes, names)]
            for codes in ["abc", "def"]
        ]
        links = "".join(f";{x}={y}" for x, y in zip(observed[1:], original[1:]))
        digest = hashlib.sha256(("\n".join(original) + "\n").encode()).hexdigest()
        setup = (
            f"set -euo pipefail; out=.; source={'a' * 64}; original={'d' * 64}; "
            f"bank=n; upstream=bands; freeze={digest}; links='{links}'\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "frozen.sha256"
            for lines, success in [
                (observed, True),
                (observed[:2], False),
                (observed + observed[2:], False),
                ([*observed[:2], original[2]], False),
                (list(reversed(observed)), False),
            ]:
                with self.subTest(lines=lines):
                    contents = "\n".join(lines) + "\n"
                    manifest.write_text(contents)
                    result = subprocess.run(
                        ["bash", "-c", setup + block], cwd=tmp, capture_output=True
                    )
                    self.assertEqual(result.returncode == 0, success)
                    self.assertEqual(manifest.read_text(), contents)

    def test_tilt_cannot_reuse_previous_prediction(self):
        for bank in ("n", "j"):
            with self.subTest(bank=bank), tempfile.TemporaryDirectory() as tmp:
                script = ROOT / "scripts/replay_motifs.sh"
                path = Path(tmp, f"tilt-{bank}")
                path.symlink_to("missing")
                task = subprocess.run(["bash", script, bank, "tilt"], cwd=tmp, capture_output=True)
                self.assertIn(b"Unexpected file in bands replay", task.stderr)
                self.assertEqual(task.returncode, 2)
                self.assertTrue(path.is_symlink())

    def test_only_registered_banks_enter_grading(self):
        script = SCORE.read_text()
        registry = (ROOT / "docs/official-scores.tsv").read_text().splitlines()
        for bank in ("n", "j"):
            for method in ("reindex", "variants", "wyckoff", "bands"):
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

"""Input-only inference accepts the competition schema and fails closed."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.refit import forward

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class ForwardInputsTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.inputs = self.root / "inputs"
        self.inputs.mkdir()
        self.rows = [
            {"sample_id": str(i), "elements": ["Se", "W"], "wavelength_angstrom": 1.54184}
            for i in range(2)
        ]
        self.data = dict(
            sample_ids=["0", "1"],
            profiles=np.ones((2, 8501), np.float32),
            two_theta_deg=np.linspace(5, 90, 8501),
        )
        self.save()

    def save(self, **extra):
        (self.inputs / "samples.json").write_text(json.dumps(self.rows))
        np.savez(self.inputs / "profiles.npz", **(self.data | extra))

    def test_schema_and_atom_list(self):
        rows, x, y = forward.read(self.inputs)
        self.assertEqual(self.rows, rows)
        self.assertEqual((x.shape, y.shape), ((8501,), (2, 8501)))
        for change in (
            {"sample_id": ""},
            {"sample_id": 1},
            {"wavelength_angstrom": 1.54},
            {"reference": []},
            {"elements": []},
            {"elements": ["SE"]},
            {"elements": ["O", "O"]},
        ):
            old = self.rows[0]
            self.rows[0] = old | change
            self.save()
            with self.subTest(change=change), self.assertRaises(ValueError):
                forward.read(self.inputs)
            self.rows[0] = old

    def test_profile_alignment_and_no_label_fields(self):
        for extra in (
            {"sample_ids": ["1", "0"]},
            {"two_theta_deg": np.linspace(5, 90, 8500)},
            {"two_theta_deg": self.data["two_theta_deg"] + 0.0001},
            {"target": [1, 2]},
            {"profiles": np.ones((1, 8501))},
        ):
            self.save(**extra)
            with self.subTest(extra=list(extra)), self.assertRaises(ValueError):
                forward.read(self.inputs)
        self.rows[1] = self.rows[0]
        self.save(sample_ids=["0", "0"])
        with self.assertRaises(ValueError):
            forward.read(self.inputs)

    def test_profiles_must_be_normalized(self):
        for bad in (0, -1, np.nan, np.inf, 2):
            y = self.data["profiles"].copy()
            if bad:
                y[1, 17] = bad
            else:
                y[1] = 0
            self.save(profiles=y)
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                forward.read(self.inputs)

    def test_public_build_requires_no_observations_and_rejects_bad_archives(self):
        dest = self.root / "ready"
        call = ["bash", SCRIPTS / "replay_j_study.sh", "public", self.root, dest]
        process = subprocess.run(call, capture_output=True)
        self.assertNotEqual(process.returncode, 0)
        self.assertIn(b"pxrd-db-3983209.tar.zst", process.stderr)
        self.assertNotIn(b"samples.json", process.stderr)
        self.assertFalse(dest.exists())
        dest.mkdir()
        self.assertEqual(subprocess.run(call, capture_output=True).returncode, 2)

    def test_no_old_outputs_invalid_workers_or_symlinked_inputs(self):
        dest = self.root / "new"
        call = ["bash", SCRIPTS / "predict_j.sh", self.root, self.root, self.inputs, dest]
        for suffix in (("0", "routed"), ("1", "unregistered")):
            self.assertEqual(subprocess.run([*call, *suffix], capture_output=True).returncode, 2)
        dest.mkdir()
        keep = dest / "old"
        keep.write_bytes(b"untouched")
        self.assertNotEqual(
            subprocess.run(call + ["1", "bands"], capture_output=True).returncode, 0
        )
        self.assertEqual(list(dest.iterdir()), [keep])
        self.assertEqual(keep.read_bytes(), b"untouched")
        other = self.inputs / "extra.json"
        path = self.inputs / "samples.json"
        path.rename(other)
        path.symlink_to(other)
        fresh = self.root / "safe"
        process = subprocess.run([*call[:-1], fresh, "1", "routed"], capture_output=True)
        self.assertEqual(process.returncode, 2)
        self.assertFalse(fresh.exists())

    def test_forward_combination_requires_local_seal_and_fresh_folder(self):
        folder = self.root / "j"
        (folder / "pxrd-challenge").mkdir(parents=True)
        (folder / "pxrd-challenge/inputs").symlink_to(self.inputs, target_is_directory=True)
        cmd = ["bash", SCRIPTS / "ensemble_study.sh", "forward", "j", "1", "ensemble"]
        process = subprocess.run(cmd, cwd=folder, capture_output=True)
        self.assertNotEqual(process.returncode, 0)
        self.assertIn(b"forward.sha256", process.stderr)
        self.assertFalse((folder / "ensemble-j").exists())

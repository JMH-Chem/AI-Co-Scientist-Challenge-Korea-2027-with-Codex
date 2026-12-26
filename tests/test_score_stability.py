"""Paired bootstrap and complementarity in a toy benchmark."""

import hashlib
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.refit import score_stability as study


class Stability(unittest.TestCase):
    def test_miss_conditions_are_disjoint(self):
        rows = np.array(
            [[1, 1, 1], [0, 1, 0], [1, 0, 0], [0, 0, 1], [1, 0, 1], [0, 0, 0]],
            dtype=bool,
        )
        stats = study.coverage(rows, 1, 1)
        self.assertEqual(stats["correct"], 2)
        for key in ("all_correct", "only_primary", "early", "late", "both", "none"):
            self.assertEqual(stats[key], 1)
        with self.assertRaises(ValueError):
            study.coverage(rows, 0, 1)

    def test_collapse_only_after_stacking(self):
        a = np.array([[True, True, True, True]])
        b = np.array([[False, True, False, True]])
        self.assertEqual(study.distinct([a, b], 3), ([0, 1], 1))
        result = study.resample([a, b], 3, draws=31)
        self.assertEqual(result["first"], 31)
        self.assertEqual(result["gap"], [1, 1, 1])
        self.assertEqual(result["unique"], 2)
        with self.assertRaises(ValueError):
            study.resample([a], 3, draws=10)

    def test_fixed_strata_force_tie(self):
        a = np.array([[True, False]] * 4)
        b = np.array([[False, True]] * 4)
        out = study.resample([a, b], 1, draws=31)
        self.assertEqual(out["tied"], 31)
        self.assertEqual(out["gap"], [0, 0, 0])

    def test_reproducible_joint_draws(self):
        a = np.array([[True, False], [False, True]])
        r = study.resample([a], 0, draws=4000)
        self.assertEqual(study.resample([a[::-1]], 0, draws=4000), r)
        self.assertEqual(r["gap"], [-2, 0, 2])
        self.assertEqual(r["first"] + r["tied"] + r["behind"], 4000)
        self.assertTrue(1800 < r["tied"] < 2200)

    def test_registered_snapshots(self):
        source = Path(__file__).resolve().parents[1] / "docs/official-scores.tsv"
        lines = source.read_bytes().splitlines(keepends=True)
        for cohort in study.COHORTS.values():
            rows = lines[: cohort.size]
            self.assertEqual(len(rows), cohort.size)
            self.assertEqual(hashlib.sha256(b"".join(rows)).hexdigest(), cohort.digest)
            self.assertEqual(
                sum(row.decode().strip().split("\t")[-1] == cohort.primary for row in rows), 1
            )

    def test_refuse_unregistered_input(self):
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / "toy.tsv"
            path.write_text("incomplete")
            with self.assertRaisesRegex(ValueError, "frozen 107"):
                study.load(path, path)
            with self.assertRaisesRegex(ValueError, "frozen 111"):
                study.load(path, path, "bands")

"""Check strain sign, archive isolation and shortlist weighting on synthetic data."""

import importlib.util
import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.expand.stress_cell import build, perturbations


class StressControls(unittest.TestCase):
    def test_repeatable_and_separate(self):
        a = perturbations(100)
        np.testing.assert_array_equal(a, perturbations(100))
        self.assertTrue(np.all((abs(a) >= 0.012) & (abs(a) <= 0.032)))
        self.assertTrue(a.min() < 0 < a.max())
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            path = root / "aflow1.db"
            lat = np.diag([3.2, 4.5, 3.8]).astype("<f8")
            with sqlite3.connect(path) as db:
                db.execute("create table parts(label, z, frac, lat)")
                db.execute(
                    "insert into parts values(?,?,?,?)",
                    ("A", bytes([14]), bytes(24), lat.tobytes()),
                )
            before = path.read_bytes()
            build(root)
            self.assertEqual(path.read_bytes(), before)
            with sqlite3.connect(root / "stress_aflow1.db") as db:
                label, z, f, cell = db.execute("select * from parts").fetchone()
                self.assertEqual((label, z, f), ("synthetic-A", bytes([14]), bytes(24)))
                np.testing.assert_allclose(
                    np.frombuffer(cell, "<f8").reshape(3, 3), lat * (1 + perturbations(1)[0])
                )
            with self.assertRaises(FileExistsError):
                build(root)


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class ShiftedSearch(unittest.TestCase):
    def test_bragg_sign_and_doublet(self):
        from pxrd.common import GRID
        from pxrd.prototypes.shard_metric import axes

        self.assertEqual(axes(False)[0].shape, (61, len(GRID)))
        np.testing.assert_allclose(axes(False)[0][30], GRID)
        self.assertTrue((axes(False)[0][0] > axes(False)[0][-1]).all())
        first, second = axes(True)
        self.assertTrue(np.all(first < second))

    def test_separate_noisy_and_weighted_screen(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        from pxrd.prototypes.shard_metric import SCALES, shortlist

        key = (11, 17)
        bank = SimpleNamespace(groups={key: np.array([2, 1])}, spans=np.zeros((3, 2)), data=None)
        probes = [None, None]
        left = np.zeros((2, len(SCALES)))
        right = np.zeros_like(left)
        left[0, 41] = 1
        right[1, 13] = 2
        right[0, 29] = 0.5
        with patch("pxrd.prototypes.shard_metric.project_blocks", side_effect=[left, right]):
            self.assertEqual(shortlist(bank, key, probes), {2: SCALES[41], 1: SCALES[13]})
        self.assertEqual(shortlist(bank, (3,), probes), {})

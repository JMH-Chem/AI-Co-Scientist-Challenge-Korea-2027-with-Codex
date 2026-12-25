"""Separate errors caused by a shortlist, a veto, and an unrelated co-phase."""

import gzip
import importlib.util
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + x) for x in ("cpu", "rings", "response")),
    "requires diffraction modules",
)
class StageTests(unittest.TestCase):
    def test_absolute_veto_counts_beneficial_and_harmful_changes(self):
        from pxrd.prototypes.selection_stats import STAGES, classify

        stages = dict.fromkeys(STAGES, True)
        for before, after in [(True, False), (False, True), (True, True), (False, False)]:
            stats = classify(
                before, stages, winner=after, absolute=False, relative=True, accepted=False
            )
            self.assertEqual(stats["veto_n"], 1)
            self.assertEqual(stats["veto_hit"], int(after))
            self.assertEqual(stats["veto_gain"], int(after and not before))
            self.assertEqual(stats["veto_loss"], int(before and not after))
            self.assertEqual(stats["accepted_n"], 0)

    def test_geometry_can_change_match_but_compression_cannot_create_one(self):
        from pxrd.prototypes.selection_stats import classify

        stages = dict(broad=False, narrow=False, fitted=True, finalists=True)
        flags = dict(winner=True, absolute=True, relative=True, accepted=True)
        self.assertEqual(classify(False, stages, **flags)["accepted_gain"], 1)
        with self.assertRaises(ValueError):
            classify(False, dict(stages, narrow=True), **flags)
        with self.assertRaises(ValueError):
            classify(False, stages, **dict(flags, absolute=False))
        with self.assertRaises(ValueError):
            classify(False, stages, **dict(flags, winner=None))

    def test_preserve_atomic_assignments_and_unrounded_cell(self):
        from pymatgen.core import Structure

        from pxrd.prototypes import decorate, selection_stats, selection_trace

        lattice = np.diag([5.123456789, 5.123456789, 5.8])
        sites = np.array([1, 0])
        frac = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        model = decorate.Model(decorate.Pattern("example", "axial", lattice, frac, sites), (8, 23))
        target = Structure(lattice, [23, 8], frac)
        packed = selection_trace.pack(model, lattice)
        self.assertEqual(packed[0], [23, 8])
        np.testing.assert_array_equal(packed[2], lattice)
        self.assertTrue(selection_stats.matched(target, packed))
        self.assertFalse(selection_stats.matched(target, ([23, 23], *packed[1:])))
        self.assertIsNone(selection_trace.pack(model, lattice * 0.1))
        # The same two sites with c=6.1 exceed the 80 Å³/atom filter.
        large = lattice.copy()
        large[2, 2] = 6.1
        self.assertIsNone(selection_trace.pack(model, large))

    def test_digest_order_and_replay_certification(self):
        from pxrd.prototypes.selection_stats import digest, sealed
        from pxrd.prototypes.selection_trace import OUTPUT, line

        rows = line("a", None) + line("b", {"broad": []})
        marker = line("verified", OUTPUT)
        with TemporaryDirectory() as directory:
            p = Path(directory) / "sealed.gz"
            p.write_bytes(gzip.compress(rows + marker))
            sealed(p, digest(p), ["a", "b"])
            with self.assertRaises(ValueError):
                sealed(p, digest(p), ["b", "a"])
            with self.assertRaises(ValueError):
                sealed(p, "f" * 64, ["a", "b"])
            for extra in (line("verified", "wrong"), marker + line("c", None)):
                p.write_bytes(gzip.compress(rows + extra))
                with self.assertRaises(ValueError):
                    sealed(p, digest(p), ["a", "b"])

"""Tuning diagnostics check support without constructing true-metric trials."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + name) for name in ("cpu", "response", "rings")),
    "needs native diffraction kernels",
)
class ReachTest(unittest.TestCase):
    def test_nearby_indexed_cells_only(self):
        from pxrd.prototypes.metric_reach import compare
        from pxrd.prototypes.motif_reach import axis_matches

        samples = np.array([[5.01, 7.05], [4.995, 6.99], [5.2, 7.01], [5.02, 6.70]])
        target = np.array([5.0, 7.0])
        np.testing.assert_array_equal(axis_matches(samples, target), samples[:2])
        self.assertEqual(axis_matches(samples[:0], target).shape, (0, 2))
        self.assertEqual(compare(0.002, 0.0021, 0.002), "only_10")
        self.assertEqual(compare(0.003, 0.002, 0.002), "only_24")

    def test_pairwise_root_only_counts_additions_for_a_wrong_incumbent(self):
        from collections import Counter

        from pxrd.prototypes.root_reach import record

        totals = Counter()
        for old, raw, new in (
            (True, False, True),
            (False, False, True),
            (False, True, False),
            (False, True, True),
        ):
            record(totals, old, raw, new)
        self.assertEqual(totals["ordinary"], 2)
        self.assertEqual(totals["root"], 3)
        self.assertEqual(totals["extra"], 2)
        self.assertEqual(totals["extra_other"], 1)
        self.assertEqual(totals["lost_other"], 1)
        self.assertEqual(totals["root_other"], totals["ordinary_other"])

    def test_all_four_root_screens_share_the_original_inputs(self):
        from types import SimpleNamespace

        from pxrd.prototypes.variants import square_root

        def trial(shape, elements, bank, *, root=False):
            return shape, elements, bank, root

        original = [SimpleNamespace(proposals=trial, library=i) for i in range(4)]
        families = square_root(original)
        self.assertEqual(len(families), 4)
        for i, view in enumerate(families):
            self.assertEqual(view.proposals("same", {8}, view.library), ("same", {8}, i, True))
            self.assertFalse(original[i].proposals("same", {8}, i)[-1])

    def test_ratios_and_duplicates(self):
        from pxrd.prototypes.motif_reach import formula

        self.assertEqual(formula([8, 12, 8]), formula([8, 8, 8, 8, 12, 12]))
        self.assertNotEqual(formula([8, 12, 8]), formula([8, 12, 12]))

    def test_potential_requires_fit_and_plausible_axes(self):
        from types import SimpleNamespace

        from pymatgen.core import Structure

        from pxrd.prototypes import decorate, motif_reach

        lengths = np.array([3.22, 3.5, 4.8])
        cell = np.diag(lengths)
        m = decorate.Pattern(
            "toy",
            "ortho",
            cell / np.cbrt(np.linalg.det(cell)),
            np.array([[0, 0, 0], [0.5, 0.5, 0.5]]),
            np.array([0, 1]),
        )
        blocks = [None, SimpleNamespace(motifs=[m])]
        s = Structure(cell, ["Fe", "Ni"], m.frac)
        self.assertTrue(motif_reach.potential(s, (26, 28), blocks, lengths))
        self.assertFalse(motif_reach.potential(s, (26, 28), blocks, lengths * 3))
        self.assertFalse(motif_reach.potential(s, (26, 8), blocks, lengths))

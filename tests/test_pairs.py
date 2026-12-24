"""Independent algebra checks and complementary weak peaks in a toy public catalogue."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the structural search environment",
)
class TestJoint(unittest.TestCase):
    def test_pair_closed_form(self):
        from pxrd.refit.pairs import best_pairs

        x = np.array([[1.0, 0.0, 0.0], [0.8, 0.6, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
        y = 0.75 * x[0] + 0.3 * x[1]
        edges = {(0, 1), (1, 2), (0, 2), (0, 3)}
        self.assertEqual(best_pairs(x, edges, y, 5), [(0, 1)])
        # An apparent positive score by both columns need not be an interior solution.
        self.assertFalse(best_pairs(x, {(0, 1)}, np.array([1.0, -0.01, 0.0]), 1))
        self.assertFalse(best_pairs(x, set(), y, 1))

    def test_hold_out_nuisance_space(self):
        from pxrd.refit.pairs import independent

        a = np.linspace(0.0, 1.0, 100)
        q = independent([a, 2 * a, 1 - a, np.zeros_like(a)])
        self.assertEqual(q.shape, (2, 100))
        np.testing.assert_allclose(q @ q.T, np.eye(2), atol=1.0e-10)
        np.testing.assert_allclose(a @ q.T @ q, a, atol=1.0e-10)

    def test_complementary_materials(self):
        from pxrd.common import STICK
        from pxrd.expand.sparse import ElementSets, bitpair
        from pxrd.refit.flexible import Flexible, Response
        from pxrd.refit.pairs import ARMS, update
        from pxrd.refit.retrieve import Catalogue

        names = [{"Al"}, {"Cu"}, {"Cr"}, {"Cu"}, {"Cr"}, {"Al"}]
        symbols = list(map(frozenset, names))
        pairs = np.asarray([bitpair(s) for s in symbols], dtype=np.uint64)
        groups = np.arange(len(symbols))
        sets = ElementSets(symbols, groups, pairs)
        angles = np.array(
            [[20.0, 42.0], [30.0, 51.0], [34.0, 60.0], [30.3, 53.0], [34.6, 67.0], [39.0, 54.0]]
        )
        sticks = np.zeros(angles.shape, dtype=STICK)
        sticks["bin"] = np.rint(50 * (angles - 5)).astype(int)
        sticks["value"] = [1.0, 0.65]
        bank = SimpleNamespace(
            data=sticks.view("u1").ravel(),
            groups=groups,
            spans=np.column_stack([np.arange(len(symbols)) * 12, np.full(len(symbols), 2)]),
        )
        cat = Catalogue(bank, groups, sets, frozenset.union(*symbols))
        instrument = Response(True, 0.078)
        template = Flexible(np.ones(8501), None)
        template.peaks = {i: np.column_stack([a, [1.0, 0.65]]) for i, a in enumerate(angles)}
        measured = 0.025 + np.asarray([1.0, 0.042, 0.032]) @ template.design([0, 1, 2], instrument)
        scan = Flexible(measured, None)
        scan.counts = 4000
        scan.peaks = template.peaks.copy()
        old = [0, 3, 4]
        record = dict(
            levels=[{}, {}, dict(rows=old, missing=0)],
            shortlist=[[], [], [old]],
            contrast=dict(depth=3, shape=instrument._asdict()),
        )
        choices = dict(original=old, contrast_wls=old)
        import copy

        _, registered = update(scan, cat, copy.deepcopy(record), choices, wls_only=True)
        info, out = update(scan, cat, record, choices)
        self.assertEqual(set(out), set(ARMS))
        self.assertEqual(registered, {k: out[k] for k in ("f", "joint_wls")})
        self.assertEqual(out["f"], tuple(old))
        self.assertEqual(out["joint_wls"], (0, 1, 2))
        self.assertEqual(out["joint_predictive"], (0, 1, 2))
        self.assertGreater(info["joint"]["added"], 0)
        for combo in info["shortlist"][2]:
            self.assertEqual(frozenset.union(*(symbols[i] for i in combo)), cat.elements)
            self.assertEqual(len(set(combo)), 3)

"""Tests of anonymous prototype construction and inverse powder indexing."""

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("spglib"), "needs spglib")
class TestAnonymous(unittest.TestCase):
    def test_disjoint_ids(self):
        from pxrd.prototypes.donors import blocked

        with tempfile.TemporaryDirectory() as home:
            files = [Path(home) / f"{name}.json" for name in ("train", "tune", "test")]
            for i, path in enumerate(files):
                path.write_text(json.dumps([[i], [3, 4, 5]]))
            self.assertEqual(blocked(files), set(range(1, 7)))
            files[0].write_text("[[-1]]")
            with self.assertRaises(ValueError):
                blocked(files)

    def test_remove_chemistry_and_scale(self):
        from pxrd.prototypes.donors import describe, representative

        rows = []
        for edge, z in [(4.1, [11, 17]), (5.7, [19, 35])]:
            cell = np.diag([edge] * 3)
            row = (
                np.array(z, "<i4").tobytes(),
                (np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]) @ cell).tobytes(),
                cell.tobytes(),
            )
            rows.append(describe(row))
        self.assertEqual(rows[0][0], rows[1][0])
        np.testing.assert_allclose(rows[0][1], rows[1][1])
        cell, x, sites = representative([v[1:] for v in rows])
        self.assertAlmostEqual(np.linalg.det(cell), 1)
        self.assertEqual(set(sites), {0, 1})
        self.assertEqual(x.shape, (2, 3))


@unittest.skipUnless(
    all(importlib.util.find_spec(s) for s in ["pxrd_rings", "pxrd_cpu", "pxrd_response"]),
    "requires compiled PXRD extensions",
)
class TestIndexing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    def test_recover_diagonal_metric(self):
        import pxrd_rings

        for d in (1, 2, 3):
            expected = np.array([1.05, 1.13, 0.91])[:d]
            family = np.array(
                [
                    [0.03, 0.0, 0.0],
                    [0.0, 0.051, 0.0],
                    [0.0, 0.0, 0.043],
                    [0.091, 0.041, 0.056],
                    [0.032, 0.08, 0.01],
                    [0.1, 0.022, 0.069],
                ]
            )
            family[:, d:] = 0
            family = family[np.any(family != 0, axis=1)]
            q = family[:, :d] @ expected
            signal = np.zeros((2, 8501))
            index = np.rint(200 * np.degrees(np.arcsin(np.sqrt(q))) - 500).astype(int)
            signal[:, index] = 1.0
            r = pxrd_rings.search(
                np.column_stack([family, q]), q, signal, np.ones(8501), d, 20.0, d, 1.55
            )
            full = np.repeat(expected, ([3], [2, 1], [1, 1, 1])[d - 1])
            for channel in [0, 1]:
                self.assertTrue(any(np.allclose(v, full) for v in r[r[:, 0] == channel, 2:]))
            with self.assertRaises(ValueError):
                pxrd_rings.search(family, q, signal, np.ones(8501), d, 20.0, d, 1.55)
            with self.assertRaises(ValueError):
                pxrd_rings.search(
                    np.column_stack([family, q]), -q, signal, np.ones(8501), d, 20.0, d, 1.55
                )

    def test_full_orthorhombic_fit(self):
        import pxrd_cpu
        from pymatgen.core import Structure

        from pxrd.prototypes.complete import encode
        from pxrd.prototypes.decorate import Model, from_json, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        cell = np.diag([3.17, 4.12, 4.95])
        seed = np.diag([3.3, 4.10, 5.1])
        seed /= np.linalg.det(seed) ** (1 / 3)
        data = dict(
            identifier="test",
            family="ortho",
            cell=seed.tolist(),
            frac=[[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            sites=[0, 1],
        )
        model = Model(from_json(data), (29, 79))
        h = Shape(True, 0.095)
        peaks = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
        scan = Scan(0.025 + render(peaks, h), None)
        scan.counts = 10000
        best = search(scan, (), h, {"Cu", "Au"}, patterns=[model.motif])
        self.assertIsNotNone(best)
        item = encode(*best, ())
        self.assertLess(item["dev"], 1.0)  # Less than one Poisson unit over 8,501 bins.
        generated = Structure.from_str(item["cif"], fmt="cif")
        np.testing.assert_allclose(sorted(generated.lattice.abc), np.diag(cell), atol=0.0001)
        self.assertFalse(scan.peaks)
        self.assertFalse(model.plausible(np.diag([0.5, 12.0, 9.0])))
        with self.assertRaises(ValueError):
            from_json(dict(data, sites=[0, 2]))


@unittest.skipUnless(
    all(importlib.util.find_spec(s) for s in ["pxrd_cpu", "pxrd_response"]),
    "requires compiled PXRD extensions",
)
class TestConfirmation(unittest.TestCase):
    def test_common_variance_reverses_with_order(self):
        from pxrd.prototypes.confirm import gain

        y = np.array([1.0, 0.1, 0.0])
        a = y + 0.004
        b = y + 0.08
        va = 0.08 * a**2
        vb = 0.08 * b**2
        forward = gain(y, 1000, a, b, va, vb)
        backward = gain(y, 1000, b, a, vb, va)
        self.assertLess(forward, 0.0)
        self.assertAlmostEqual(forward, -backward)
        self.assertLess(backward, gain(y, 1000, b, a, 0.0, 0.0))

    def test_preserve_accepted_template(self):
        from pxrd.prototypes.confirm import reconsider

        level = {"rows": [7], "dev": 9800.0}
        base = dict(original=[7], dev=9800.0, model={"dev": 8530.0})
        challenger = dict(base, model={"dev": 8440.0})
        selected, label = reconsider(None, None, level, base, challenger)
        self.assertEqual(label, "first")
        self.assertEqual(selected, base)
        with self.assertRaises(ValueError):
            reconsider(None, None, level, base, dict(challenger, original=[8]))
        with self.assertRaises(ValueError):
            reconsider(None, None, dict(level, dev=9890.0), base, challenger)

    def test_shift_is_a_nuisance(self):
        from pxrd.expand.precompute import init
        from pxrd.prototypes.confirm import incumbent, setup, uncertainty
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import strained

        init()
        peaks = np.array([[18.0, 0.6], [28.0, 0.8], [34.0, 1.0], [62.0, 0.2], [82.0, 0.45]])
        h = Shape(False, 0.174)
        y = render(strained(peaks, 0.02), h) + 0.03
        scan = setup(y, None)
        scan.peaks[4] = peaks
        scan.counts = 800
        state = incumbent(scan, dict(rows=[4], width=h.width, split=False, shifted=4, scale=0.02))
        self.assertLess(state.dev, 1.0e-4)
        err = uncertainty(scan, state)
        self.assertEqual(len(err), len(y))
        self.assertTrue(np.all(err >= 0))
        self.assertGreater(err.max(), 1e-3)


class PreserveAccepted(unittest.TestCase):
    def test_reuse_only_identical_baseline(self):
        from pxrd.prototypes.complete import propose

        prior = {"original": [1], "dev": 20000.0, "model": {"dev": 8540}}
        existing = {"levels": [{"rows": [1], "dev": 20000.0}]}
        fresh = propose(None, set(), existing, [1], None, accepted=prior)
        self.assertIsNone(fresh["model"])
        self.assertEqual(fresh["trials"], 0)
        with self.assertRaises(ValueError):
            propose(None, set(), existing, [1], None, accepted=dict(prior, dev=21000.0))
        with self.assertRaises(ValueError):
            propose(None, set(), existing, [1], None, accepted=dict(prior, original=[0]))

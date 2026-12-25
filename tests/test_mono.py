"""Unique-b unit cells, basis changes, and direct structure factor comparisons."""

import importlib.util
import unittest
from itertools import permutations

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires CPU diffraction kernels",
)
class MonoclinicTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    @staticmethod
    def example():
        from pxrd.prototypes import decorate, mono

        cell = mono.cell_matrix([4.35, 5.24, 6.45, -0.27])
        x = np.array(
            [
                [0, 0, 0],
                [0.5, 0.5, 0],
                [0.19, 0.25, 0.34],
                [0.81, 0.75, 0.66],
                [0.19, 0.75, 0.34],
                [0.81, 0.25, 0.66],
            ]
        )
        return cell, decorate.Pattern(
            "toy", "oblique", cell / np.cbrt(np.linalg.det(cell)), x, np.array([0, 1, 2, 2, 2, 2])
        )

    def test_index_and_recover_the_conventional_setting(self):
        import pxrd_rings

        from pxrd.prototypes import cells, mono

        hkl = np.array(
            [
                (1, 1, 0),
                (0, 1, 1),
                (1, 1, -1),
                (1, 0, 1),
                (1, 0, 0),
                (0, 2, 0),
                (1, 1, 1),
                (0, 0, 2),
                (2, 0, 1),
                (2, 0, -1),
                (0, 1, 2),
                (1, 2, 1),
                (1, 1, 2),
                (1, 1, -2),
                (1, 2, -1),
                (2, 2, 2),
                (2, 2, -2),
                (3, 1, 1),
            ]
        )
        for edges in (
            [4.35, 5.24, 6.45, -0.27],
            [5.15, 3.57, 8.72, -0.455],
            [6.13, 14.36, 7.45, -0.112],
        ):
            cell = mono.cell_matrix(edges)
            q = cells.UNIT * np.sum((hkl @ np.linalg.inv(cell).T) ** 2, axis=1)
            # Two extraneous observations, one almost coincident with a line of the last cell.
            q = np.r_[q, 0.30841, 0.01916]
            obs = np.column_stack([q, np.full(len(q), 0.00012), np.linspace(1, 0.28, len(q))])
            rows = pxrd_rings.index_mono(obs, 24)
            self.assertTrue(np.all(rows[:-1, 4] >= rows[1:, 4]))
            self.assertTrue(np.all(rows[:, 5] >= 8))
            self.assertTrue(np.all(rows[:, 0] <= rows[:, 2]))
            self.assertTrue(np.all(-2 * rows[:, 3] * rows[:, 2] <= rows[:, 0] + 1e-6))
            settings = mono.settings(rows[:1])
            self.assertLess(np.min(np.max(abs(settings / edges - 1), axis=1)), 0.001)
            # All four settings span the same unit cell volume.
            for change in settings:
                self.assertAlmostEqual(np.linalg.det(mono.cell_matrix(change)), rows[0, 6])
        self.assertEqual(pxrd_rings.index_mono(obs[:7], 1).shape, (0, 7))
        self.assertEqual(pxrd_rings.index_mono(obs[[0] * 8], 1).shape, (0, 7))
        for bad in (obs[:, :2], obs * [1, 0, 1], obs * [1, 1, np.nan]):
            with self.assertRaises(ValueError):
                pxrd_rings.index_mono(bad, 1)
        for limit in (0, 65):
            with self.assertRaises(ValueError):
                pxrd_rings.index_mono(obs, limit)

    def test_signed_reflections_match_all_atom_calculation(self):
        import pxrd_cpu
        import pxrd_rings

        from pxrd.prototypes import decorate, mono, mono_sources, screen

        _, motif = self.example()
        scale = np.cbrt(screen.REFERENCE * len(motif.sites))
        cell = motif.cell * scale
        a, b, c, cosine = mono_sources.metric(motif.cell)
        edges = np.array([a * scale, b * scale, c * scale, cosine])
        group = mono.block([motif])
        z = (26, 29, 8)
        rng = np.random.default_rng(21700)
        signal = rng.random((2, 8501))
        noise = 0.1 + rng.random(8501)
        orders = list(permutations(range(len(z))))
        args = (
            group.offsets,
            group.basis,
            orders,
            np.stack([screen.form(i) for i in z]),
            signal,
            noise,
        )
        result = pxrd_rings.rank_mono([edges], False, group.meta, *args)
        for j, order in enumerate(orders):
            model = decorate.Model(motif, tuple(z[k] for k in order))
            raw = pxrd_cpu.reciprocal(*model.vectors(cell))
            q = np.sin(np.radians(raw[:, 0] / 2)) ** 2
            _, first, family = np.unique(q.round(10), return_index=True, return_inverse=True)
            power = np.bincount(family.ravel(), weights=raw[:, 1])
            grid = np.rint(q[first] * 2**19) / 2**19
            ix = np.rint(200 * np.degrees(np.arcsin(np.sqrt(grid)))).astype(int) - 500
            scale = np.sqrt([np.sum(power**2 * noise[ix]), np.sum(power**2)])
            np.testing.assert_allclose(
                result[0, j, :, 0], (signal[:, ix] @ power) / scale, atol=2e-6
            )
        for invalid in (edges[:3], [4, 5, 6, -1], [4, 5, 6, 0.2], [5, 1, 6, -0.1]):
            with self.assertRaises(ValueError):
                pxrd_rings.rank_mono([invalid], False, group.meta, *args)
        with self.assertRaises(ValueError):
            pxrd_rings.rank_mono([edges], True, group.meta, *args)

    def test_recover_from_doublet_profile(self):
        import pxrd_cpu

        from pxrd.prototypes import decorate, mono
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional

        cell, motif = self.example()
        target = decorate.Model(motif, (26, 29, 8))
        peaks = pxrd_cpu.bragg(*target.vectors(cell), 0.0)
        shape = Shape(True, 0.12)
        scan = Scan(0.02 + render(peaks, shape), None)
        scan.counts = 1000
        co = Conditional(scan, (), shape)
        options = mono.proposals(co, {"Fe", "Cu", "O"}, {3: mono.block([motif])})
        self.assertTrue(options)
        fit, model, best = decorate.refine(scan, (), shape, co, options)
        self.assertTrue(fit.active)
        self.assertEqual(model.z, target.z)
        gram = np.array(best) @ np.array(best).T
        np.testing.assert_allclose(gram, cell @ cell.T, atol=2e-4)

    def test_preserving_cartesian_sites_at_extreme_angle(self):
        from pxrd.prototypes.mono_sources import condition, metric

        raw = np.array([[4.0, 0, 0], [0, 7.0, 0], [-3.95, 0, 1.8]])
        raw /= np.cbrt(np.linalg.det(raw))
        frac = np.array([[0.1, 0.2, 0.3], [0.78, 0.89, 0.9], [0.0, 0.0, 0.0]])
        with self.assertRaisesRegex(ValueError, "unique-b"):
            metric(raw)
        item = dict(cell=raw.tolist(), frac=frac.tolist(), sites=[0, 0, 1])
        res = condition(item)
        self.assertIsNot(res, item)
        self.assertIs(condition(res), res)
        self.assertEqual(item["sites"], res["sites"])
        self.assertAlmostEqual(np.linalg.det(res["basis"]), 1.0)
        self.assertGreater(metric(res["cell"])[3], -0.82)
        before = frac @ raw
        after = np.asarray(res["frac"]) @ res["cell"]
        shift = (after - before) @ np.linalg.inv(raw)
        np.testing.assert_allclose(shift, np.rint(shift), atol=1.0e-12)
        # Do not silently adjust normal cells, even for tiny rounding at 90 degrees.
        normal = dict(item, cell=np.eye(3).tolist())
        self.assertIs(condition(normal), normal)

"""Check independent three-axis indexing and the full-profile handoff."""

import importlib.util
import unittest
from itertools import permutations

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires native diffraction kernels",
)
class OrthorhombicTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    @staticmethod
    def motif():
        from pxrd.prototypes.decorate import Pattern

        a = np.diag([4.52, 5.32, 6.23])
        return Pattern(
            "toy",
            "ortho",
            a / np.cbrt(np.linalg.det(a)),
            np.array([[0, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.27], [0.0, 0.5, 0.73]]),
            np.array([0, 1, 2, 2]),
        )

    def test_triplets_and_distractions(self):
        import pxrd_rings

        from pxrd.prototypes.cells import UNIT

        hkl = np.array(
            [
                [1, 1, 1],
                [0, 2, 0],
                [1, 0, 1],
                [2, 0, 0],
                [1, 1, 0],
                [0, 0, 2],
                [0, 1, 1],
                [2, 1, 1],
                [2, 0, 2],
                [1, 1, 3],
                [1, 3, 2],
                [2, 2, 1],
            ]
        )
        for edges in ([3.117, 4.92, 7.09], [4.86, 5.11, 6.23]):
            q = np.r_[UNIT * ((hkl / edges) ** 2).sum(axis=1), 0.33851, 0.03515]
            obs = np.column_stack([q, np.full(len(q), 0.00012), np.linspace(1, 0.3, len(q))])
            rows = pxrd_rings.index_ortho(obs, 12)
            self.assertTrue(np.any(np.max(abs(rows[:, :3] / edges - 1), axis=1) < 1e-5))
            self.assertTrue(np.all(rows[:-1, 3] >= rows[1:, 3]))
            self.assertTrue(np.all(rows[:, 4] >= 6))
            self.assertTrue(np.all(np.diff(rows[:, :3], axis=1) >= 0))
            self.assertEqual(pxrd_rings.index_ortho(obs[:5], 1).shape, (0, 6))
            self.assertEqual(pxrd_rings.index_ortho(obs[[0] * 8], 1).shape, (0, 6))
            for bad in (obs[:, :2], obs * [1, 0, 1], obs * [1, 1, np.nan]):
                with self.assertRaises(ValueError):
                    pxrd_rings.index_ortho(bad, 1)
            with self.assertRaises(ValueError):
                pxrd_rings.index_ortho(obs, 0)

    def test_fixed_structure_factors(self):
        import pxrd_cpu
        import pxrd_rings

        from pxrd.prototypes import decorate, ortho, screen

        motif = self.motif()
        cell = motif.cell * np.cbrt(screen.REFERENCE * len(motif.sites))
        edges = np.diag(cell)
        group = ortho.block([motif])
        z = (12, 22, 8)
        rng = np.random.default_rng(1047)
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
        result = pxrd_rings.rank_ortho([edges], False, group.meta, *args)
        rooted = pxrd_rings.rank_ortho_root([edges], False, group.meta, *args)
        for j, order in enumerate(orders):
            model = decorate.Model(motif, tuple(z[k] for k in order))
            raw = pxrd_cpu.reciprocal(*model.vectors(cell))
            q0 = np.sin(np.radians(raw[:, 0] / 2)) ** 2
            _, first, family = np.unique(
                (q0[:, None] * raw[:, 2:5] ** 2).round(9),
                axis=0,
                return_index=True,
                return_inverse=True,
            )
            power = np.bincount(family.ravel(), weights=raw[:, 1])
            grid = np.rint(q0[first] * 2**19) / 2**19
            ix = np.rint(200 * np.degrees(np.arcsin(np.sqrt(grid)))).astype(int) - 500
            scale = np.sqrt([np.sum(power**2 * noise[ix]), np.sum(power**2)])
            np.testing.assert_allclose(
                result[0, j, :, 0], (signal[:, ix] @ power) / scale, atol=2e-6
            )
            scale = np.sqrt([power @ np.sqrt(noise[ix]), power.sum()])
            np.testing.assert_allclose(
                rooted[0, j, :, 0], np.sqrt(signal[:, ix]) @ np.sqrt(power) / scale, atol=1e-5
            )
        for invalid in (edges[:2], edges * [1, 0, 1], edges * [1, np.inf, 1]):
            with self.assertRaises(ValueError):
                pxrd_rings.rank_ortho([invalid], False, group.meta, *args)
        with self.assertRaises(ValueError):
            pxrd_rings.rank_ortho([edges], True, group.meta, *args)
        with self.assertRaises(ValueError):
            pxrd_rings.rank_ortho([edges], False, group.meta[:, :2], *args)

    def test_profile_to_cell(self):
        import pxrd_cpu

        from pxrd.prototypes import decorate, ortho
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional

        motif = self.motif()
        cell = np.diag([4.52, 5.32, 6.23])
        target = decorate.Model(motif, (26, 29, 8))
        peaks = pxrd_cpu.bragg(*target.vectors(cell), 0.0)
        shape = Shape(True, 0.12)
        scan = Scan(0.02 + render(peaks, shape), None)
        scan.counts = 1000
        co = Conditional(scan, (), shape)
        options = ortho.proposals(co, {"O", "Fe", "Cu"}, {3: ortho.block([motif])})
        self.assertTrue(options)
        fit, model, best = decorate.refine(scan, (), shape, co, options)
        self.assertTrue(fit.active)
        self.assertEqual(model.z, target.z)
        np.testing.assert_allclose(best, cell, atol=4e-4)

"""Check geometry-only indexing and the subsequent basis-dependent intensity ranking."""

import importlib.util
import unittest
from itertools import permutations

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires native diffraction kernels",
)
class AxialCellTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    @staticmethod
    def motif(hexagonal=False):
        from pxrd.prototypes.decorate import Pattern

        cell = np.diag([1.0, 1.0, 1.5])
        if hexagonal:
            cell[1] = [-0.5, np.sqrt(0.75), 0]
        coords = np.array([[0, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.29], [0.5, 0, 0.29]])
        return Pattern(
            "example", "axial", cell / np.cbrt(np.linalg.det(cell)), coords, np.array([0, 1, 2, 2])
        )

    def test_unassigned_peaks(self):
        import pxrd_rings

        from pxrd.prototypes.cells import UNIT

        for hexagonal in (False, True):
            a, c = 4.135, 6.72
            h = np.array([0, 1, 1, 3 if hexagonal else 2, 4, 1, 0, 4, 1])
            ell = np.array([1, 0, 1, 2, 1, 2, 3, 2, 4])
            q = UNIT * ((4 / 3 if hexagonal else 1) * h / a**2 + ell**2 / c**2)
            q = np.r_[q, 0.23817]  # an unrelated weak line
            obs = np.column_stack([q, np.full(len(q), 0.0001), np.linspace(1, 0.2, len(q))])
            rows = pxrd_rings.index_cells(obs, hexagonal, 24)
            self.assertTrue(np.any(np.linalg.norm(rows[:, :2] - [a, c], axis=1) < 1e-4))
            self.assertTrue(np.all(rows[:-1, 2] >= rows[1:, 2]))
            self.assertTrue(np.all(rows[:, 3] >= 4))
            self.assertEqual(pxrd_rings.index_cells(obs[:3], hexagonal, 1).shape, (0, 5))
            with self.assertRaises(ValueError):
                pxrd_rings.index_cells([[0.01, np.nan, 1.0]], hexagonal, 10)

    def test_diagnostic_requires_both_lengths_on_the_same_cell(self):
        from pxrd.prototypes.index_diagnostic import cell_found

        target = np.array([5.0, 10.0])
        self.assertFalse(cell_found([], target))
        self.assertFalse(cell_found(np.array([[5, 9, 2], [6, 10, 1]]), target))
        self.assertTrue(cell_found(np.array([[5.02, 10.04, 3]]), target))
        self.assertFalse(cell_found(np.array([[4.97, 10.04, 3]]), target))

    def test_fixed_metric_scores_match_direct_calculation(self):
        import pxrd_cpu
        import pxrd_rings

        from pxrd.prototypes import cells, decorate, screen

        rng = np.random.default_rng(2036)
        z = (8, 22, 47)
        permutations_z = list(permutations(range(3)))
        form = np.stack([screen.form(i) for i in z])
        signal = rng.random((2, 8501))
        noise = rng.random(8501) + 0.1
        for hexagonal in (False, True):
            motif = self.motif(hexagonal)
            trial = motif.cell * np.cbrt(screen.REFERENCE * len(motif.sites))
            a, _, c = np.linalg.norm(trial, axis=1)
            block = cells.Block.build([motif])
            args = (permutations_z, form, signal, noise)
            result = pxrd_rings.rank_cells(
                [[a, c]], hexagonal, block.meta, block.offsets, block.basis, *args
            )
            for j, order in enumerate(permutations_z):
                model = decorate.Model(motif, tuple(z[i] for i in order))
                # Compare all individual reciprocal vectors before the separate
                # 44-family truncation used by the motif-first search.
                raw = pxrd_cpu.reciprocal(*model.vectors(trial))
                q0 = np.sin(np.radians(raw[:, 0] / 2)) ** 2
                z0 = q0 * raw[:, 4] ** 2
                _, first, groups = np.unique(
                    np.column_stack([q0, z0]).round(9),
                    axis=0,
                    return_index=True,
                    return_inverse=True,
                )
                q = q0[first]
                power = np.bincount(groups.ravel(), weights=raw[:, 1])
                grid = np.rint(q * 2**19) / 2**19
                ix = np.rint(200 * np.degrees(np.arcsin(np.sqrt(grid)))).astype(int) - 500
                norm = np.sqrt([np.sum(power**2 * noise[ix]), np.sum(power**2)])
                expected = (signal[:, ix] @ power) / norm
                np.testing.assert_allclose(result[0, j, :, 0], expected, atol=2e-6)
            for offsets, basis in (([1, len(block.basis)], block.basis), ([0, 1], [[np.inf] * 7])):
                with self.assertRaises(ValueError):
                    pxrd_rings.rank_cells([[a, c]], hexagonal, block.meta, offsets, basis, *args)
            with self.assertRaises(ValueError):
                pxrd_rings.rank_cells(
                    [[a, c]],
                    hexagonal,
                    block.meta,
                    block.offsets,
                    block.basis,
                    [[1, 1, 0]],
                    form,
                    signal,
                    noise,
                )

    def test_final_fit(self):
        import pxrd_cpu

        from pxrd.prototypes import cells, decorate
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional

        motif = self.motif()
        cell = np.diag([4.15, 4.15, 6.24])
        peaks = pxrd_cpu.bragg(*decorate.Model(motif, (26, 29, 8)).vectors(cell), 0.0)
        shape = Shape(True, 0.12)
        scan = Scan(0.02 + render(peaks, shape), None)
        scan.counts = 1000
        co = Conditional(scan, (), shape)
        bank = {(3, False): cells.Block.build([motif])}
        options = cells.proposals(co, {"O", "Fe", "Cu"}, bank)
        self.assertTrue(options)
        fit, model, best = decorate.refine(scan, (), shape, co, options)
        self.assertTrue(fit.active)
        self.assertEqual(set(model.z), {8, 26, 29})
        np.testing.assert_allclose(best, cell, atol=4e-4)

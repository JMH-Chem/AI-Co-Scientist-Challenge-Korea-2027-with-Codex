"""Test a single free length for all three axes of an accepted cubic cell."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pxrd_cpu

from pxrd.expand.precompute import init
from pxrd.prototypes import decorate, isotropic
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape, render
from pxrd.refit.strain import Conditional


class IsotropicTest(unittest.TestCase):
    def setUp(self):
        init()
        self.motif = dict(
            identifier="cscl",
            family="cubic",
            cell=np.eye(3).tolist(),
            frac=[[0, 0, 0], [0.5, 0.5, 0.5]],
            sites=[0, 1],
        )

    def test_frozen_inputs_and_cubic_geometry(self):
        with TemporaryDirectory() as temp:
            file = Path(temp) / "alex.json"
            file.write_text("{}")
            with self.assertRaisesRegex(ValueError, "changed"):
                isotropic.initialize(file)
        for group in (
            [],
            [self.motif] * 2,
            [dict(self.motif, family="axial")],
            [dict(self.motif, cell=np.diag([2, 0.5, 1]).tolist())],
        ):
            with self.assertRaises(ValueError):
                isotropic.prepare(group)

    def test_independent_peak_positions_for_both_wavelength_settings(self):
        bank = isotropic.prepare([self.motif])
        model = decorate.Model(decorate.from_json(self.motif), (55, 17))
        for split in (False, True):
            cell = 4.12 * np.eye(3)
            peaks = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
            shape = Shape(split, 0.12)
            scan = Scan(0.03 + render(peaks, shape), None)
            scan.counts = 1000
            co = Conditional(scan, (), shape)
            trials = isotropic.proposals(co, {"Cs", "Cl"}, bank)
            self.assertTrue(trials)
            self.assertEqual(isotropic.proposals(co, {"Cs"}, bank), [])
            best = []
            for candidate, edges in trials:
                self.assertEqual(set(candidate.z), {55, 17})
                np.testing.assert_allclose(edges, np.eye(3) * edges[0, 0], atol=1e-10)
                fit = decorate.align(co, candidate, edges)
                if fit:
                    best.append(fit)
            fitted = max(best, key=lambda it: it[0])[2]
            np.testing.assert_allclose(fitted, cell, atol=4e-4)

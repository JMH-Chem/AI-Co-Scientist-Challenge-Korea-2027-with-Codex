"""A public host must remain intact when adding a complete new site orbit."""

import unittest
from unittest.mock import patch

import numpy as np
import pxrd_cpu
import spglib

from pxrd.expand.precompute import init
from pxrd.prototypes.interstitial import construct, fill, hosts, orbit


class TestInterstitial(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / 2
        self.z = np.full(4, 20, dtype="u1")
        self.cell = np.eye(3) * 5.46

    def test_host_coverage(self):
        groups = {(8, 22): 1, (22, 26): 2, (8, 22, 26): 3, (22,): 4}
        self.assertEqual(list(hosts([26, 8, 22], groups)), [(2, 0, 8, 0), (1, 0, 26, 0)])
        self.assertEqual(list(hosts([22], groups)), [])
        self.assertEqual(list(hosts([8, 22, 22], groups)), [])

    def test_fcc_interstices(self):
        sym = spglib.get_symmetry((self.cell, self.x, self.z), symprec=0.001)
        octa = orbit([0.5, 0.5, 0.5], sym)
        tetra = orbit([0.25, 0.25, 0.25], sym)
        np.testing.assert_array_equal(octa, orbit([-0.5, 1.5, 2.5], sym))
        self.assertEqual((len(octa), len(tetra)), (4, 8))
        proposals = list(fill(self.z, self.x, self.cell, 9))
        self.assertLessEqual(len(proposals), 4)
        self.assertTrue(any(np.array_equal(v.frac[4:], tetra) for v in proposals))
        self.assertTrue(any(np.array_equal(v.frac[4:], octa) for v in proposals))
        self.assertEqual(len({p.frac.tobytes() for p in proposals}), len(proposals))
        for model in proposals:
            self.assertEqual(model.z, (9, 20))
            np.testing.assert_array_equal(model.numbers[:4], self.z)
            np.testing.assert_array_equal(model.frac[:4], self.x)
            self.assertTrue(np.all(model.numbers[4:] == 9))
            self.assertTrue(model.plausible(self.cell))

    def test_diffraction_after_decoration_and_origin_shift(self):
        from types import SimpleNamespace

        init()
        target = np.array(
            [[i, j, k] for i in (0.25, 0.75) for j in (0.25, 0.75) for k in (0.25, 0.75)]
        )
        expected = pxrd_cpu.bragg(
            bytes([20] * 4 + [9] * 8),
            np.vstack([self.x, target]).tobytes(),
            self.cell.tobytes(),
            0.0,
        )
        co = SimpleNamespace(scan=SimpleNamespace(db=None), gain=lambda peaks, offset: len(peaks))
        for offset in (0, 0.1234):
            stored = (self.z.tobytes(), (self.x + offset).tobytes(), self.cell.tobytes())
            with patch("pxrd.prototypes.interstitial.inputs", return_value=stored):
                trials = list(construct(co, (13, 0, 9), 0))
            self.assertEqual(sorted(len(v[1].numbers) for v in trials), [8, 12])
            ((_, model, cell),) = [v for v in trials if len(v[1].numbers) == 12]
            actual = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
            np.testing.assert_allclose(actual, expected, atol=1e-7, rtol=1e-7)

    def test_guardrails(self):
        with self.assertRaises(ValueError):
            list(fill(self.z, self.x, self.cell, 20))
        with self.assertRaises(ValueError):
            list(fill(self.z, self.x[:3], self.cell, 9))
        self.assertEqual(list(fill(self.z, self.x, self.cell, 92)), [])
        self.assertEqual(list(fill(self.z, self.x, self.cell * 0.2, 9)), [])

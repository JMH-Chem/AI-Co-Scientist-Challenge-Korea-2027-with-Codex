"""Physical and chemical guards on analog substitutions in a public library."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native scattering library")
class Substitutions(unittest.TestCase):
    def test_exchange_is_simultaneous(self):
        from pxrd.prototypes.exchange import replaced

        z = bytes([22, 8, 22, 11, 8])
        self.assertEqual(replaced(z, (22, 8), (8, 22)).tolist(), [8, 22, 8, 11, 22])
        self.assertEqual(replaced(z, (22, 8), (40, 22)).tolist(), [40, 22, 40, 11, 22])
        for target in [(11, 22), (40, 40), (22, 8), (22, 0), (8,)]:
            with self.assertRaises(ValueError):
                replaced(z, (22, 8), target)

    def test_two_element_sources(self):
        from pxrd.prototypes.exchange import pairs, swaps

        indices = {(8, 22, 28): 1, (8, 40, 46): 2}
        result = list(swaps([28, 8, 22], indices))
        self.assertEqual(len(result), 3)
        for idx, old, new, _ in result:
            self.assertEqual(idx, 1)
            self.assertEqual(old, new[::-1])
        two = list(pairs([28, 8, 22], indices))
        self.assertIn((2, (40, 46), (22, 28)), [v[:3] for v in two])
        self.assertTrue(all(i == 2 for i, *_ in two))
        self.assertEqual(list(pairs([22], indices)), [])

    def test_complete_element_swap(self):
        from pxrd.prototypes.substitute import replaced

        z = bytes([22, 8, 22, 8, 8, 8])
        self.assertEqual(replaced(z, 22, 40).tolist(), [40, 8, 40, 8, 8, 8])
        with self.assertRaises(ValueError):
            replaced(z, 22, 8)
        with self.assertRaises(ValueError):
            replaced(z, 11, 13)

    def test_allowed_types(self):
        from pxrd.prototypes.substitute import replacements

        groups = {(8, 40): 0, (8, 22): 1, (17, 39): 2, (8, 2): 3}
        candidates = list(replacements([22, 8], groups))
        self.assertEqual(len(candidates), 1)
        self.assertEqual(candidates[0][:3], (0, 40, 22))

    def test_new_scattering_and_scalar_refinement(self):
        import pxrd_cpu

        from pxrd.expand.precompute import init
        from pxrd.prototypes.complete import encode
        from pxrd.prototypes.substitute import Model, align
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional

        init()
        cell = np.eye(3) * 4.18
        model = Model(np.asarray([28, 8], "u1"), np.array([[0.0] * 3, [0.5] * 3]))
        self.assertTrue(model.plausible(cell))
        self.assertFalse(model.plausible(cell * 0.2))
        a = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
        b = Model(np.asarray([40, 8], "u1"), model.frac)
        target = pxrd_cpu.bragg(*b.vectors(cell), 0.0)
        h = Shape(True, 0.08)
        self.assertFalse(np.allclose(render(a, h), render(target, h)))
        scan = Scan(0.02 + render(target, h), None)
        co = Conditional(scan, (), h)
        score, fitted, crystal, _ = align(co, b, cell * 1.0008)
        self.assertGreater(score, 0)
        self.assertEqual(fitted.z, (8, 40))
        np.testing.assert_allclose(crystal, cell, atol=2e-5)
        scan.peaks[-1] = target
        entry = encode(scan.fit((-1,), h), fitted, crystal, ())
        self.assertEqual(entry["identifier"], "substitution")
        self.assertEqual(entry["elements"], ["O", "Zr"])
        self.assertIn("_atom_site_fract_x", entry["cif"])

    def test_geometry_grid(self):
        from pxrd.prototypes.substitute import STRAIN, probes
        from pxrd.refit.profile import Shape

        y = np.zeros(8501)
        y[3000] = 1.0
        scan = SimpleNamespace(full=SimpleNamespace(root=np.ones_like(y)), var=np.ones_like(y))
        co = SimpleNamespace(scan=scan, resid=y, shape=Shape(False, 0.12))
        profiles = probes(co)
        self.assertEqual(profiles[0].shape, (len(STRAIN), 4251))
        self.assertEqual(STRAIN[profiles[0][:, 1500].argmax()], 0.0)
        self.assertTrue(np.array_equal(profiles[0], profiles[1]))

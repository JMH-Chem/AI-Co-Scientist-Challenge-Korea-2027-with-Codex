"""Small noise-free examples, with no validation labels or external database."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires compiled PXRD extensions",
)
class CubicTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    def test_radius_and_periodicity(self):
        from pxrd.prototypes.cubic import separations

        f = np.array([[0, 0, 0], [0.9, 0, 0], [0.4, 0.0, 0.0]])
        z = np.array([0, 0, 1])
        np.testing.assert_allclose(separations(f, z), [[0.1, 0.4], [0.4, 1.0]], atol=1.0e-8)

    def test_private_cubic_templates_are_not_required(self):
        from pxrd.prototypes.cubic import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        for label, syms, edge in [
            ("AB_cF8_225_a_b", {"Na", "Cl"}, 5.6308),
            ("AB3_cP4_221_a_c", {"Cu", "Au"}, 3.7419),
            ("ABC_cF12_216_b_c_a", {"Mg", "Cu", "As"}, 5.9820),
        ]:
            m = next(r for r in decorate(syms) if r.motif.identifier == label)
            for split in [False, True]:
                h = Shape(split, 0.085 if split else 0.18)
                scan = Scan(0.03 + render(m.pattern(edge), h), None)
                scan.counts = 1000
                fit, proposal, a = search(scan, (), h, syms)
                self.assertEqual(proposal.motif.identifier, label)
                self.assertAlmostEqual(a, edge, places=4)
                self.assertLess(fit.dev, 0.01)
                self.assertFalse(scan.peaks)
                self.assertEqual(set(m.z), set(proposal.z))

    def test_rare_elements_are_not_dropped_from_the_search(self):
        from pxrd.library import SYMBOL
        from pxrd.prototypes.cubic import decorate

        for model in decorate({"U", "O"}):
            self.assertEqual({SYMBOL[z] for z in model.z}, {"U", "O"})
            lo, hi = model.lengths()
            self.assertGreater(lo, 0)
            self.assertLessEqual(hi, 16)

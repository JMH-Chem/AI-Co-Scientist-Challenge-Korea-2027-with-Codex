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

    def test_supports_and_novel_elements(self):
        from pxrd.prototypes.complete import jobs, supports

        all_elements = frozenset(["Na", "Cl", "Cu", "O"])
        parent = frozenset(["Na", "Cl", "O"])
        missing = frozenset(["Cu"])
        sets = supports(all_elements, [parent], frozenset(["Cu", "Cl"]))
        self.assertEqual(sets, [missing, missing | {"Cl"}, missing | {"O"}])
        self.assertTrue(all(s | parent == all_elements for s in sets))
        tasks = list(
            jobs(dict(rows=[7, 1], drop=[5, 50], shifted=1), {7: parent, 1: missing}, all_elements)
        )
        self.assertEqual(tasks[0], ((), all_elements))
        self.assertEqual(tasks[1], ((7,), missing))
        self.assertFalse(supports(all_elements | {"Ag"}, [], frozenset()))

    def test_complete_unknown_parent_residual(self):
        from pymatgen.core import Structure

        from pxrd.prototypes.complete import choose, encode
        from pxrd.prototypes.cubic import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        h = Shape(True, 0.080)
        salt = next(m for m in decorate({"K", "Cl"}) if m.motif.identifier == "AB_cF8_225_a_b")
        metal = next(m for m in decorate({"Al"}) if m.motif.identifier == "A_cF4_225_a")
        known = metal.pattern(4.053)
        y = 0.04 + render(known, h) + 0.12 * render(salt.pattern(6.32), h)
        scan = Scan(y, None)
        scan.peaks[17] = known
        scan.counts = 10000
        item = encode(*search(scan, (17,), h, {"K", "Cl"}), (17,))
        actual = Structure.from_str(item["cif"], fmt="cif")
        self.assertEqual(set(actual.symbol_set), {"K", "Cl"})
        self.assertAlmostEqual(actual.lattice.a, 6.32, places=4)
        self.assertEqual(item["parents"], (17,))
        self.assertEqual(list(scan.peaks), [17])
        self.assertTrue(choose(dict(dev=15000, model=item), 0.9))
        self.assertFalse(choose(dict(dev=14200, model={"dev": 9900}), 0.9))
        self.assertTrue(choose(dict(dev=14200, model={"dev": 9900}), 0.6))
        self.assertFalse(choose(dict(dev=9200, model=None), 0.6))
        with self.assertRaises(ValueError):
            choose(dict(dev=9200, model=None), 1.1)


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the native PXRD build",
)
class TestAxial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import pxrd_cpu

        from pxrd.expand.precompute import init

        if not hasattr(pxrd_cpu, "reciprocal"):
            raise unittest.SkipTest("rebuild pxrd_cpu with the reciprocal-vector extension")
        init()

    def test_two_axis_indexing(self):
        from pxrd.prototypes.axial import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        for label, symbols, lengths, split in (
            ("A_hP2_194_c", ["Mg"], (3.21, 5.21), False),
            ("AB_hP4_186_b_b", ["Zn", "O"], (3.24, 5.20), True),
            ("AB_tP2_123_a_d", ["Cu", "Au"], (2.83, 3.67), True),
        ):
            model = next(m for m in decorate(symbols) if m.motif.identifier == label)
            h = Shape(split, 0.071 if split else 0.14)
            scan = Scan(0.03 + render(model.powder(lengths), h), None)
            scan.counts = 2000
            result, alternative, best = search(scan, (), h, symbols)
            self.assertLess(result.dev, 0.01)
            self.assertEqual(label, alternative.motif.identifier)
            np.testing.assert_allclose(best, lengths, atol=5e-6)
            self.assertFalse(scan.peaks)

    def test_dependent_ring_indices(self):
        from pxrd.prototypes.axial import decorate, lengths, plausible

        parent = next(m for m in decorate(["Mg"]) if m.motif.identifier == "A_hP2_194_c")
        lines = np.array([[1, 0, 1.0], [4, 0, 0.2]])
        q = np.array([0.1, 0.4])
        self.assertEqual(lengths(q, lines, parent).shape, (0, 2))
        self.assertFalse(plausible(parent, [0.4, 0.6]))

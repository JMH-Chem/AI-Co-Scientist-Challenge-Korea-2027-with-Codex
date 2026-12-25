import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires native diffraction kernels",
)
class ColorTests(unittest.TestCase):
    def test_preserves_orbits_and_covers_the_input(self):
        from pxrd.prototypes.color import assignments

        z = np.array([8, 8, 22, 8])
        orbits = [3, 3, 2, 0]
        assignments1 = list(assignments(z, orbits, {8, 22, 24}, {24}))
        self.assertEqual(len(assignments1), 11)
        self.assertEqual(len(set(map(bytes, assignments1))), 11)
        for item in assignments1:
            self.assertEqual(item[0], item[1])
            self.assertEqual(set(item) | {24}, {8, 22, 24})
            self.assertFalse(np.array_equal(item, z))
        with self.assertRaises(ValueError):
            list(assignments(z, orbits, {8, 11, 22}, set()))
        with self.assertRaises(ValueError):
            list(assignments(z, [3, 2, 2, 0], {8, 22}, set()))

    def test_limits_the_search_and_allows_a_shared_element(self):
        from pxrd.prototypes.color import assignments

        z = np.array([8, 8, 8, 22, 22, 22])
        values = list(assignments(z, range(6), {8, 22}, set()))
        self.assertEqual([row.tolist() for row in values], [[22, 22, 22, 8, 8, 8]])
        values = list(assignments(np.array([8]), [0], {8, 22}, {8, 22}))
        self.assertEqual([row.tolist() for row in values], [[22]])
        self.assertFalse(list(assignments(np.array([8]), [0], {8}, set())))

    def test_chemistry_changes_only_after_current_assignment_fails(self):
        from pymatgen.analysis.structure_matcher import FrameworkComparator, StructureMatcher
        from pymatgen.core import Structure

        from pxrd.prototypes.chemical_diagnostic import classify

        a = Structure(np.diag([5, 6, 7]), [8, 22], [[0, 0, 0], [0.5, 0.5, 0.5]])
        b = Structure(a.lattice, [7, 41], a.frac_coords)
        m = StructureMatcher()
        f = StructureMatcher(comparator=FrameworkComparator())
        self.assertEqual(classify(a, a, m, f), {"correct": 1})
        self.assertEqual(classify(a, b, m, f), {"framework": 1, "anonymous": 1})

    def test_beam_recovers_scattering_contrast_at_fixed_positions(self):
        import pxrd_cpu
        from pymatgen.core import Structure

        from pxrd.expand.precompute import init
        from pxrd.prototypes import color
        from pxrd.refit.profile import render
        from pxrd.refit.spectral import Instrument, Spectrum
        from pxrd.refit.strain import Conditional

        init()
        coords = [[0, 0, 0], [0.5, 0.5, 0.5], [0.26, 0.1, 0.4]]
        cell = np.diag([5.1, 5.3, 5.9])
        original = Structure(cell, [8, 29, 41], coords)
        truth = [41, 8, 29]
        raw = pxrd_cpu.bragg(bytes(truth), np.array(coords, "<f8").tobytes(), cell.tobytes(), 0.0)
        shape = Instrument(False, 0.10)
        scan = Spectrum(0.02 + render(raw, shape), None)
        scan.counts = 1000
        co = Conditional(scan, (), shape)
        values, count = color.candidates(original, co, set(truth), set())
        self.assertGreater(count, 1)
        self.assertLessEqual(len(values), color.FINALISTS)
        self.assertEqual(values[0][1].tolist(), truth)
        dummy = SimpleNamespace(shape=shape, amplitudes=np.array([1.0]), dev=8400)
        old = dict(parents=[2], witness=[2, 7], identifier="old", internal=2, symmetry=50)
        new = color.decorate(original, old, values[0][1], dummy, 20)
        self.assertEqual(new["witness"], old["witness"])
        self.assertEqual(new["parents"], old["parents"])
        self.assertNotIn("symmetry", new)
        self.assertEqual(new["penalty"], 20)
        s = Structure.from_str(new["cif"], fmt="cif")
        np.testing.assert_allclose(s.lattice.matrix, cell, atol=1e-6)
        for number, coord in zip(truth, coords):
            self.assertTrue(
                any(site.specie.Z == number and np.allclose(site.frac_coords, coord) for site in s)
            )

    def test_public_fallback_unchanged(self):
        from pxrd.prototypes.color import propose

        log = {"levels": [{"rows": [0], "dev": 14000}]}
        base = dict(original=[0], dev=14000, model=None)
        result, counts = propose(None, None, None, log, base)
        self.assertIs(result, base)
        self.assertFalse(counts)

"""Extra diagnostics must not double-credit one prediction in a mixture."""

import importlib.util
import unittest


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class PartialMatches(unittest.TestCase):
    def test_one_to_one(self):
        from pxrd.refit.partial import matching

        self.assertEqual(matching([[True], [True]]), (1, set(), {0, 1}))
        self.assertEqual(matching([[True, True], [True, False]]), (2, {0, 1}, {0, 1}))
        self.assertEqual(matching([[False, True], [False, False]]), (1, {0}, {0}))
        self.assertEqual(matching([[False, False]]), (0, set(), set()))
        self.assertEqual(matching([[True, True, False]]), (1, {0}, {0}))
        with self.assertRaises(ValueError):
            matching([[False] * 5])

    def test_marginal_labels(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.refit.partial import strata

        cell = Structure(Lattice.cubic(3.2), ["Si"], [[0, 0, 0]])
        self.assertEqual(strata(cell), dict(elements="1-2", sites="1-8", symmetry="cubic"))

    def test_paths(self):
        from pathlib import Path

        from pxrd.refit.partial import report

        with self.assertRaises(ValueError):
            report(Path("."), "../not-a-submission", 1)

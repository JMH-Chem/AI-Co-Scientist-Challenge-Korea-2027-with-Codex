"""A temporary fit can change only the weighted shortlist, never a geometry."""

import unittest
from collections import Counter
from unittest.mock import patch

import numpy as np
from pymatgen.core import Lattice, Structure

from pxrd.expand.precompute import init
from pxrd.prototypes import decorate, overlap, prefit, prefit_reach, sites
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional


class PrefitTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        init()

    def test_motion_affects_ranking_only(self):
        atom = Structure.from_spacegroup(
            136, Lattice.tetragonal(4.594, 2.959), ["Ti", "O"], [[0, 0, 0], [0.305, 0.305, 0]]
        )
        coordinates = sites.Coordinates.prepare(atom)
        h = Instrument(True, 0.11, 0.28, 0.64)
        z, groups = np.unique(atom.atomic_numbers, return_inverse=True)
        cell, frac = atom.lattice.matrix.copy(), atom.frac_coords.copy()
        motif = decorate.Pattern("rutile", "axial", cell / np.cbrt(atom.volume), frac, groups)
        model = decorate.Model(motif, tuple(z))
        for p, expected in (([0.10, 0.15, 0.9], True), ([0.0, 0.0, 0.0], False)):
            y = overlap.profile(coordinates.reflections(np.array(p)), h)
            co = Conditional(Spectrum(0.02 + y / y.max(), None, count_scale=15000), (), h)
            options, scores = overlap.evaluate(co, [(model, cell)])
            self.assertEqual(len(options), 1)
            trial = prefit.adjust(co, options, scores)
            self.assertEqual(trial[0, 1], scores[0, 1])
            self.assertEqual(trial[0, 0] > scores[0, 0], expected)
            result = overlap.select(options, trial)
            self.assertIs(result[0][0], model)
            self.assertIs(result[0][1], cell)
            np.testing.assert_array_equal(cell, atom.lattice.matrix)
            np.testing.assert_array_equal(motif.frac, atom.frac_coords)

    def test_limit_and_zero_signal(self):
        scores = np.ones((42, 2))
        scores[:, 0] = np.arange(42)
        with patch.object(prefit, "credit", return_value=2) as gain:
            adjusted = prefit.adjust(None, [(None, None)] * 42, scores)
            self.assertEqual(gain.call_count, 36)
            np.testing.assert_array_equal(adjusted[:6], scores[:6])
            np.testing.assert_allclose(adjusted[6:, 0] ** 2, scores[6:, 0] ** 2 + 2)
            np.testing.assert_array_equal(adjusted[:, 1], scores[:, 1])
            prefit.adjust(None, [(None, None)], np.zeros((1, 2)))
            self.assertEqual(gain.call_count, 36)
        with self.assertRaises(ValueError):
            prefit.adjust(None, [()], np.array([[0.0, np.nan]]))

    def test_summary(self):
        stats = Counter()
        prefit_reach.record(stats, False, False, True)
        prefit_reach.record(stats, True, True, False)
        self.assertEqual(stats["extra_other"], 1)
        self.assertEqual(stats["lost_other"], 0)
        self.assertEqual(stats["prefit"], 1)
        self.assertEqual(stats["overlap"], 1)

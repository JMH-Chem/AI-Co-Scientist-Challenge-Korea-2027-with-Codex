import unittest

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Lattice, Structure
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID, WAVELENGTH
from pxrd.coverage import distinct_match, formula
from pxrd.library import eligible, masks, pattern
from pxrd.partial import max_matches
from pxrd.refine import choose
from pxrd.select import normalized, pursuit, select_parts


class TestCore(unittest.TestCase):
    def test_diffraction(self):
        calculator = XRDCalculator(wavelength=WAVELENGTH)
        for lattice in (Lattice.cubic(5.6), Lattice.from_parameters(4, 5, 6, 85, 100, 110)):
            structure = Structure(lattice, ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
            pymatgen = calculator.get_pattern(structure, two_theta_range=(5, 90))
            peaks = np.rint((pymatgen.x - 5) * 50).astype(int)
            line = np.bincount(peaks, pymatgen.y, minlength=len(GRID))
            reference = normalized(gaussian_filter1d(line, 5.0, mode="constant"))
            actual = pattern(np.array([11, 17]), structure.cart_coords, lattice.matrix)
            self.assertGreater(float(reference @ actual), 0.999)

    def test_eligibility(self):
        bits = masks([{"Na", "Cl"}, {"Na", "O"}, {"O", "Cl", "Na"}])
        self.assertEqual(eligible(bits, {"Na", "Cl"}), 5)
        self.assertEqual(eligible(bits, {"O", "Cl"}), 4)
        self.assertEqual(eligible(bits, {"Zn"}), 0)

    def test_matching(self):
        self.assertTrue(distinct_match([[5, 6], [5]]))
        self.assertFalse(distinct_match([[5], [5]]))
        self.assertEqual(max_matches([[True], [True]]), 1)
        self.assertEqual(max_matches([[True, True], [True, False]]), 2)
        self.assertEqual(max_matches([[], []]), 0)
        self.assertEqual(formula([1, 1, 8]), formula([1, 8, 1, 1, 1, 8]))

    def test_retrieval(self):
        refs = np.eye(3)
        syms = [{"Na"}, {"Cl"}, {"Na", "Cl"}]
        y = np.array([1.0, 0.6, 0])
        self.assertEqual(pursuit(y, refs, syms, syms[2]), [0, 1])
        self.assertEqual(select_parts([refs[1], refs[0]], refs, syms, syms[2]), [1, 0])

    def test_dara(self):
        props = [[12, 13], [18, 19]]
        self.assertEqual(
            choose(
                props, [{"rwp": 60, "weights": [0.5, 0.5]}, {"rwp": 40, "weights": [0.999, 0.001]}]
            ),
            [18],
        )
        self.assertEqual(choose(props, [{"error": "x"}, {"error": "y"}]), [12, 13])

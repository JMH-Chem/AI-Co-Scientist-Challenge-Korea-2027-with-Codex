import unittest

from pymatgen.core import Lattice, Structure

from pxrd.refit.motif_audit import Inventory, describe


class AnonymousGeometry(unittest.TestCase):
    def test_labels_and_scale_do_not_designate_chemistry(self):
        xyz = [[0, 0, 0], [0.5, 0.5, 0.5]]
        first = Structure(Lattice.tetragonal(4, 6), ["Fe", "Co"], xyz)
        second = Structure(Lattice.tetragonal(5, 7.5), [2, 1], xyz)
        index = Inventory([second])
        key = describe(first)
        self.assertEqual(key, describe(second))
        self.assertEqual(key[0], (1, 1))
        self.assertEqual(index.outside, 0)
        result = index.coverage(first, key)
        self.assertEqual(
            result, dict(phases=1, formula=1, cell_size=1, symmetry=1, anonymous=1, unresolved=0)
        )

    def test_formula_and_count_are_not_enough(self):
        first = Structure(Lattice.tetragonal(4, 6), ["Na"], [[0, 0, 0]])
        second = Structure(Lattice.hexagonal(4, 6), [1], [[0, 0, 0]])
        excluded = Structure(Lattice.cubic(4), [1], [[0, 0, 0]])
        index = Inventory([second, excluded])
        self.assertEqual(index.outside, 1)
        result = index.coverage(first, describe(first))
        self.assertEqual(result["cell_size"], 1)
        self.assertEqual(result["symmetry"], 0)
        self.assertEqual(result["anonymous"], 0)

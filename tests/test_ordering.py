"""Small ordered crystals and reductions under parent-lattice symmetry."""

import unittest

import numpy as np

from pxrd.prototypes import decorate, ordering


class OrderingTests(unittest.TestCase):
    def test_index_enumeration(self):
        for n, count in [(1, 1), (2, 7), (3, 13), (4, 35), (6, 91)]:
            forms = list(ordering.hermite(n))
            self.assertEqual(len(forms), count)
            self.assertTrue(all(round(np.linalg.det(m)) == n for m in forms))
        for lattice, count in [("sc", 3), ("fcc", 2), ("bcc", 2)]:
            self.assertEqual(len(list(ordering.distinct(lattice, 2))), count)
        with self.assertRaises(ValueError):
            list(ordering.hermite(0))

    def test_partitions_are_unlabeled(self):
        self.assertEqual(ordering.relabel([4, 7, 4, 9]), (0, 1, 0, 2))
        self.assertEqual(len(ordering.partitions(4)), 13)  # S(4,2) + S(4,3)
        self.assertEqual(len(ordering.partitions(6)), 121)
        for n in range(2, 7):
            self.assertEqual(len(set(ordering.partitions(n))), len(ordering.partitions(n)))
            for a in ordering.partitions(n):
                self.assertEqual(a, ordering.relabel(a))
                self.assertIn(len(set(a)), [2, 3])

    def test_order_not_reduced_by_species_permutation_alone(self):
        # A translation that actually preserves labels halves ABAB. A translation
        # taking AB to BA cannot halve AB because the two species are distinct.
        shifts = [(1, 0)]
        self.assertEqual(list(ordering.arrangements([0, 1], [(0, 1), *shifts], shifts)), [(0, 1)])
        shifts = [(1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2)]
        assignments = list(ordering.arrangements(range(4), [(0, 1, 2, 3), *shifts], shifts))
        self.assertNotIn((0, 1, 0, 1), assignments)
        self.assertIn((0, 0, 1, 1), assignments)

    def test_cosets_and_translations(self):
        for name in ordering.LIMITS:
            h = np.array([[2, 0, 0], [1, 1, 0], [1, 0, 2]])
            matrix, points = ordering.expand(name, h)
            cell, base = ordering.lattice(name)
            self.assertEqual(len(points), 4 * len(base))
            np.testing.assert_allclose(np.linalg.det(matrix), 4 * np.linalg.det(cell))
            actions, shifts = ordering.permutations(matrix, points)
            self.assertEqual(len(shifts), 3)
            for op in actions:
                self.assertEqual(sorted(op), list(range(len(points))))

    def test_known_ordered_binary_crystals(self):
        report = ordering.generate({k: 2 for k in ordering.LIMITS})
        patterns = report["models"]
        self.assertEqual(len(patterns), 9)
        self.assertEqual(len({p["identifier"] for p in patterns}), 9)
        groups = {p["space_group"] for p in patterns if p["identifier"].startswith("ordered-fcc-")}
        self.assertEqual(groups, {123, 166})  # CuAu and CuPt ordering
        self.assertIn(216, {p["space_group"] for p in patterns})  # zinc blende
        for item in patterns:
            motif = decorate.from_json(item)
            self.assertEqual(motif.arity, 2)
            self.assertGreater(np.linalg.det(motif.cell), 0)

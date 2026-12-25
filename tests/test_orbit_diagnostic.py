import unittest

from pxrd.prototypes.orbit_diagnostic import possible, ratio


class OrbitDiagnosticTest(unittest.TestCase):
    def test_reduced_ratios(self):
        self.assertEqual(ratio([4, 6, 4, 6]), ratio([6, 4]))
        with self.assertRaises(ValueError):
            ratio([])
        self.assertEqual(possible([1, 2], [0, 1], [2, 1, 1, 2], [1, 2]), {"same_composition": 1})

    def test_upper_bounds_allow_overlapping_edit_classes(self):
        initial = [1, 1, 2, 2]
        case = possible(initial, [0, 1, 2, 2], [1, 2, 2], [1, 2])
        self.assertEqual(case, {"replace": 0, "remove": 1, "add": 1, "any": 1})
        fixed = possible(initial, [0, 0, 2, 2], [1, 2, 2], [1, 2])
        self.assertEqual(fixed["remove"], 0)
        change = possible(initial, [0, 0, 2, 2], [3, 2], [1, 2, 3])
        self.assertEqual(change, {"replace": 1, "remove": 0, "add": 0, "any": 1})
        with self.assertRaisesRegex(ValueError, "mixed"):
            possible([1, 2], [4, 4], [2], [1, 2])

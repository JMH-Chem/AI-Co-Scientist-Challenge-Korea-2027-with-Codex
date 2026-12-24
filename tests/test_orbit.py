"""Symmetry-complete site recoloring in an independent public prototype."""

import unittest
from unittest.mock import patch

from pxrd.prototypes.orbit import collapsed, expanded, recolor


class OrbitTests(unittest.TestCase):
    def test_change_complete_orbit_or_type(self):
        z = bytes([26, 8, 26, 26, 8])
        changed = list(recolor(z, 26, 27, [0, 1, 0, 3, 1]))
        self.assertEqual([orbit for orbit, _ in changed], [0, 3])
        self.assertEqual(changed[0][1].tolist(), [27, 8, 27, 26, 8])
        self.assertEqual(changed[1][1].tolist(), [26, 8, 26, 27, 8])
        self.assertFalse(list(recolor(z, 8, 16, [0, 1, 0, 3, 1])))
        self.assertEqual(list(recolor(z, 26, 8))[0][1].tolist(), [8] * 5)

    def test_reject_invalid_partition(self):
        z = bytes([26, 8, 26])
        for eq in (None, [0], [0, 1, 3], [0, 0, 2], [2, 1, 0], [-1, 1, 2]):
            with self.assertRaises(ValueError):
                list(recolor(z, 26, 27, eq))
        with self.assertRaises(ValueError):
            list(recolor(z, 26, 8, [0, 1, 2]))

    def test_source_sets(self):
        with patch("pxrd.prototypes.orbit.substitute.related") as related:
            related.side_effect = lambda i: {26: [(0.2, 27)], 27: [(0.3, 26)]}.get(i, [])
            groups = {(8, 26, 27): 11, (8, 26): 12}
            self.assertEqual(list(collapsed([8, 26], groups)), [(11, 27, 26, 0.2)])
            self.assertEqual(list(expanded([8, 26, 27], groups)), [(12, 26, 27, 0.3)])
            self.assertFalse(list(expanded([8], groups)))

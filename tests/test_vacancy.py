"""Order, composition and site integrity of public vacancy derivatives."""

import unittest
from unittest.mock import patch

import numpy as np

from pxrd.prototypes.vacancy import additional, construct, intact, surviving


class VacancyTests(unittest.TestCase):
    def test_target_chemistry(self):
        groups = {(8, 26): 1, (3, 8, 26): 4, (8, 26, 27): 5, (3, 8): 8}
        self.assertEqual(list(intact([26, 8], groups)), [(1, 0, 0, 0.0)])
        self.assertEqual(list(additional([26, 8], groups)), [(4, 3, 0, 0.0), (5, 27, 0, 0.0)])
        self.assertFalse(list(additional([8], groups)))

    def test_drop_only_complete_orbits_and_keep_each_type(self):
        z = bytes([8, 26, 8, 8, 26, 8])
        a, b = surviving(z, 0, [0, 1, 0, 3, 1, 3])
        self.assertEqual([a[0], b[0]], [0, 3])
        self.assertEqual(np.flatnonzero(a[1]).tolist(), [1, 3, 4, 5])
        self.assertEqual(np.flatnonzero(b[1]).tolist(), [0, 1, 2, 4])
        self.assertEqual(len(list(surviving(bytes([8] * 8), 0, np.arange(8)))), 6)
        self.assertFalse(list(surviving(z, 26)))
        self.assertFalse(list(surviving(z, 8)))
        self.assertFalse(list(surviving(bytes([8, 8, 8, 26, 26]), 0, [0, 0, 0, 3, 4])))

    def test_invalid_partitions(self):
        z = bytes([8, 26, 8])
        for eq in (None, [0], [0, 0, 2], [2, 1, 0], [0, 1, 3], [0, -1, 0]):
            with self.assertRaises(ValueError):
                list(surviving(z, 0, eq))
        with self.assertRaises(ValueError):
            list(surviving(z, 27))

    def test_rebuild_intensities_with_matching_positions(self):
        from unittest.mock import MagicMock

        co = MagicMock()
        co.gain.return_value = 2.0
        z = bytes([8, 3, 26])
        points = np.array([[0, 0, 0], [0.2, 0.7, 0.4], [0.5, 0.5, 0.5]])
        cell = np.eye(3) * 4.0
        original = z, points.tobytes(), cell.tobytes()
        with patch("pxrd.prototypes.vacancy.inputs", return_value=original):
            (test,) = construct(co, (4, 3, 0), 0.01)
        self.assertEqual(test[0], 2.0)
        self.assertEqual(test[1].numbers.tolist(), [8, 26])
        np.testing.assert_array_equal(test[1].frac, points[[0, 2]])
        np.testing.assert_allclose(test[2], cell * 1.01)
        from pxrd_cpu import bragg

        peaks = bragg(*test[1].vectors(test[2]), 0.0)
        self.assertGreater(len(peaks), 0)
        np.testing.assert_allclose(co.gain.call_args.args[0], peaks)

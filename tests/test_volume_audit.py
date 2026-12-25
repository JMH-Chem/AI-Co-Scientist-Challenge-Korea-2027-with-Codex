import unittest

import numpy as np
from pymatgen.core import Lattice, Structure

from pxrd.lattice.transfer import COLUMNS_DTYPE
from pxrd.refit.volume_audit import catalogue, codes, coincidences, signature


class VolumeTest(unittest.TestCase):
    def test_supercell_and_hexagonal_volume(self):
        cell = Lattice.hexagonal(4, 5)
        ref = Structure(cell, ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
        raw = np.zeros(2, dtype=COLUMNS_DTYPE)
        raw["lengths_angles"] = [4e-10, 4e-10, 5e-10, np.pi / 2, np.pi / 2, 2 * np.pi / 3]
        raw["z"][:, :2] = [17, 11]
        raw["counts"][:, :2] = [1, 1]
        volumes = catalogue(raw)
        self.assertEqual(len(volumes), 1)
        self.assertEqual(signature(ref), signature(ref * [1, 2, 3]))
        np.testing.assert_allclose(volumes[signature(ref)], [np.log(ref.volume / 2)])
        ref[1] = "K"
        self.assertNotIn(signature(ref), volumes)

    def test_shifted_controls_are_separate(self):
        row = coincidences(0, np.array([1e-5, 0.012, -0.024]))
        self.assertEqual(row["tight"], 0)
        self.assertEqual(row["near"], 1)
        self.assertEqual(row["tight_control_total"], 2)
        self.assertEqual(coincidences(0, None), {"phases": 1})

    def test_bad_species_padding(self):
        with self.assertRaises(ValueError):
            codes(np.ones((1, 8), int), np.zeros((1, 8), int))

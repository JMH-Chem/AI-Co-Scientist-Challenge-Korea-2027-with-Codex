"""Unit occupancies, row-vector coordinate conversion and archive filtering."""

import json
import unittest

import numpy as np

from pxrd.expand.lemat import CATALOG, atoms, cell


class HistoricalOQMDTests(unittest.TestCase):
    def setUp(self):
        symbols = ["Li", "O"]
        sites = ["O", "Li", "Li"]
        self.data = dict(
            nsites=3,
            nperiodic_dimensions=3,
            elements=symbols,
            chemical_formula_reduced="Li2O",
            species_at_sites=sites,
            species=json.dumps(
                [dict(name=s, chemical_symbols=[s], concentration=[1.0]) for s in symbols]
            ),
            lattice_vectors=[[4, 0, 0], [0.5, 4, 0], [-0.2, 0.6, 4]],
            cartesian_site_positions=[[0, 0, 0], [1, 1, 1], [2, 2, 2]],
        )

    def test_volume_and_fractional_basis(self):
        z = atoms(self.data)
        self.assertEqual(list(z), [8, 3, 3])
        out, frac, lat = cell(self.data, z, {})
        self.assertEqual(out, z)
        lattice = np.frombuffer(lat, "<f8").reshape(3, 3)
        xyz = np.frombuffer(frac, "<f8").reshape(3, 3) @ lattice
        np.testing.assert_allclose(xyz, self.data["cartesian_site_positions"])
        self.assertIsNone(cell(self.data, z, {bytes([3, 3, 8]): [np.log(64 / 3)]}))
        self.assertIsNotNone(cell(self.data, z, {bytes([3, 8]): [np.log(64 / 3)]}))

    def test_invalid_structures(self):
        for bad in [
            dict(nsites=4),
            dict(nperiodic_dimensions=2),
            dict(species_at_sites=["O", "O", "Li"]),
            dict(chemical_formula_reduced="LiO"),
            dict(species=self.data["species"].replace("1.0", "0.9")),
            dict(species=self.data["species"].replace('["O"]', '["O","N"]')),
        ]:
            with self.assertRaises(ValueError):
                atoms(dict(self.data, **bad))
        for bad in [
            dict(lattice_vectors=np.zeros((3, 3))),
            dict(cartesian_site_positions=[[np.inf, 0, 1]]),
        ]:
            with self.assertRaises(ValueError):
                cell(dict(self.data, **bad), atoms(self.data), {})

    def test_public_manifest(self):
        self.assertEqual(len(CATALOG), 23)
        self.assertEqual(sum(r["size"] for r in CATALOG.values()), 3758138741)
        for name, item in CATALOG.items():
            self.assertRegex(
                name,
                r"^(?:compatible_(?:pbe|pbesol|scan)|non_compatible)/train-\d{5}-of-\d{5}\.parquet$",
            )
            self.assertRegex(item["sha256"], r"^[0-9a-f]{64}$")

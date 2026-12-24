"""Public snapshots are read independently of development reference data."""

import bz2
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.gnome import parse


class P1Tests(unittest.TestCase):
    def setUp(self):
        self.cell = Structure(
            Lattice.from_parameters(3.0, 3.2, 5.6, 92, 99, 102),
            ["Na", "Cl"],
            [[0, 0, 0], [0.25, 0.3, 0.7]],
        )
        self.text = str(CifWriter(self.cell))

    def test_positions_in_oblique_cell(self):
        n, f, lat = parse(self.text)
        self.assertEqual(n, [11, 17])
        np.testing.assert_allclose(f, self.cell.frac_coords)
        np.testing.assert_allclose(lat, self.cell.lattice.matrix, atol=1e-8)

    def test_common_element_mask(self):
        self.assertIsNone(parse(self.text, {"Na": 2, "Cl": 1}))
        self.assertIsNotNone(parse(self.text, {"Na": 2, "Cl": 3}))

    def test_reject_bad_header_and_sites(self):
        for bad in (
            self.text.replace("_cell_volume", "_cell_volume  2\n#"),
            self.text.replace("_atom_site_fract_x", "_atom_site_Cartn_x"),
            self.text.replace("_symmetry_Int_Tables_number", "_unused  1\n#"),
            self.text.strip()[:-1] + "0.5",
        ):
            with self.assertRaises(ValueError):
                parse(bad)


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class AlexandriaReleaseTests(unittest.TestCase):
    def test_download_versions(self):
        from pxrd.expand.vintage import public_url

        name = "2023.12.29alexandria_040.json.bz2"
        self.assertEqual(
            public_url(name),
            "https://alexandria.icams.rub.de/data/pbe/2023.12.29/alexandria_040.json.bz2",
        )
        with self.assertRaises(ValueError):
            public_url("../" + name)

    def test_changed_api_page(self):
        from pxrd.expand.api_sample import snapshot

        with self.assertRaises(ValueError):
            snapshot([{}] * 100)

    def test_separate_repeated_entries(self):
        from pxrd.expand.vintage import entries

        records = [
            {
                "@module": "pymatgen.entries.computed_entries",
                "@class": "ComputedStructureEntry",
                "data": {"mat_id": f"agm{i}", "notes": "x" * (2**22 if i == 1 else 2)},
            }
            for i in range(3)
        ]
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder) / "cells.json.bz2"
            target.write_bytes(bz2.compress(json.dumps({"entries": records}).encode()))
            actual = [json.JSONDecoder().raw_decode(row.decode())[0] for row in entries(target)]
            self.assertEqual(actual, records)
            target.write_bytes(bz2.compress(b"{}"))
            with self.assertRaises(ValueError):
                list(entries(target))

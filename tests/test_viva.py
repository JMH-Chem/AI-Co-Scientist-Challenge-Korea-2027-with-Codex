"""Validate the attribution filter and the strict explicit-site CIF reader."""

import unittest

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.viva import attribution, crosscheck, parse


class VivaTests(unittest.TestCase):
    def test_requires_open_attribution_and_aflow_origin(self):
        row = dict(
            origin_source="aflow",
            licence="CC-BY-4.0",
            licence_from="nomad",
            open_source_ids=["other:e", "nomad:b", "nomad:a"],
        )
        self.assertEqual(attribution(row), ["nomad:a", "nomad:b"])
        for changed in [
            dict(origin_source="legacy-local"),
            dict(licence="unknown"),
            dict(licence_from="other"),
            dict(open_source_ids=["nomad:", "other:e"]),
        ]:
            self.assertIsNone(attribution(dict(row, **changed)))

    def test_explicit_sites_and_header_checks(self):
        cell = Lattice.from_parameters(4.3, 4.1, 6.2, 90, 98, 90)
        s = Structure(cell, ["K", "Cl"], [[0.003, 0.6, 0.1], [0.53, 0.28, 0.11]])
        cif = str(CifWriter(s))
        args = (2, cell.volume, ["Cl", "K"])
        z, f, a = parse(cif, *args)
        self.assertEqual(z, bytes(s.atomic_numbers))
        crosscheck(cif, z, f, a)
        for change in [
            (cif, 3, cell.volume, args[2]),
            (cif, 2, cell.volume * 1.01, args[2]),
            (cif, 2, cell.volume, ["K", "Br"]),
            (cif.replace(" _atom_site_occupancy", " _atom_site_unknown"), *args),
            (cif.replace("_symmetry_Int_Tables_number", "_other_number"), *args),
            (cif.replace("0.11000000  1", "0.11000000  0.5"), *args),
        ]:
            with self.assertRaises(ValueError):
                parse(*change)

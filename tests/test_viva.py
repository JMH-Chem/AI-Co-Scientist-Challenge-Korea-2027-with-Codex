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

    def test_direct_credit_requires_provider_origin_and_accession(self):
        from pxrd.expand.open_sources import GROUPS, credits

        providers = GROUPS["vnomad"][0]
        row = dict(
            origin_source="nomad",
            origin_open=True,
            licence="CC-BY-4.0",
            licence_from="nomad",
            open_source_ids=["nomad:a", "nomad:a", "other:b", "nomad: "],
        )
        self.assertEqual(credits(row, providers), ("CC-BY-4.0", "nomad", '["nomad:a"]'))
        self.assertIsNone(credits(row, GROUPS["vcollections"][0]))
        for patch in (
            dict(origin_source="aflow"),
            dict(origin_open=False),
            dict(licence_from="other"),
            dict(open_source_ids=["other:a", None]),
            dict(licence="unknown"),
        ):
            self.assertIsNone(credits(dict(row, **patch), providers))

    def test_chemistry_and_source_limits_are_jointly_enforced(self):
        from collections import Counter

        from pxrd.expand.open_sources import extract
        from pxrd.library import masks

        s = Structure(Lattice.cubic(5), ["K", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
        row = dict(
            origin_source="camd",
            origin_open=True,
            licence="CC-BY-4.0",
            licence_from="camd",
            open_source_ids=["camd:2"],
            elements=["Cl", "K"],
            n_sites=2,
            volume=s.volume,
            cif=str(CifWriter(s)),
        )
        allowed = masks([["Cl", "K"]])
        counts = Counter()
        out, provenance = extract(row, ("camd",), allowed, counts)
        self.assertEqual(out[1], bytes(s.atomic_numbers))
        self.assertEqual(provenance[1], "camd")
        for change in (
            dict(n_sites=65),
            dict(elements=["Cl", "Na"]),
            dict(volume=5),
            dict(origin_open=False),
        ):
            self.assertIsNone(extract(dict(row, **change), ("camd",), allowed, counts))
        self.assertEqual(counts, dict(rows=5, outside=2, unsupported=1, no_attribution=1))

    def test_partition_integrity_and_disjoint_providers(self):
        from pxrd.expand import open_sources, viva

        groups = open_sources.GROUPS
        self.assertFalse(set(groups["vnomad"][0]) & set(groups["vcollections"][0]))
        selected = {i for _, ids in groups.values() for i in ids}
        sources = open_sources.SOURCES
        self.assertEqual({f"data/structures-{i:05d}.parquet" for i in selected}, set(sources))
        self.assertEqual(sum(x["size"] for x in sources.values()), 1429577234)
        for key in sources.keys() & viva.SOURCES.keys():
            self.assertEqual(sources[key], viva.SOURCES[key])

    def test_compact_nomad_p1_requires_identity_only_and_unit_occupancy(self):
        cif = """data_example
_cell_length_a 4.1
_cell_length_b 4.2
_cell_length_c 5.3
_cell_angle_alpha 80.4
_cell_angle_beta 92.3
_cell_angle_gamma 111.2
_symmetry_space_group_name_H-M 'P 1'
_symmetry_Int_Tables_number 1
loop_
 _symmetry_equiv_pos_as_xyz
  'x, y, z'
loop_
 _atom_site_type_symbol
 _atom_site_label
 _atom_site_fract_x
 _atom_site_fract_y
 _atom_site_fract_z
 _atom_site_occupancy
  Na Na0 0.0 0.0 0.0 1.0
  Cl Cl1 0.5 0.5 0.5 1.0
"""
        args = 2, None, ["Na", "Cl"]
        crosscheck(cif, *parse(cif, *args, direct_nomad=True))
        with self.assertRaises(ValueError):
            parse(cif, *args)
        for changed in [
            cif.replace("0.0 1.0", "0.0 0.9"),
            cif.replace("'x, y, z'", "'x, y, z'\n  '-x, -y, -z'"),
            cif.replace("_atom_site_fract_z", "_atom_site_extra"),
            cif.replace("80.4", "185.0"),
        ]:
            with self.assertRaises(ValueError):
                parse(changed, *args, direct_nomad=True)
        with self.assertRaises(ValueError):
            parse(cif, 2, 1.0, ["Na", "Cl"], direct_nomad=True)

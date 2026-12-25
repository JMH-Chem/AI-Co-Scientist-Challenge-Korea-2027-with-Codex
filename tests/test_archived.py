"""Small public-like archive pages and synthetic geometry only."""

import math
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from pxrd.expand import archived, nomad
from pxrd.lattice import acquire
from pxrd.library import masks


def public():
    return dict(
        mainfile="public/vasprun.xml",
        external_db="OQMD",
        entry_id="a" * 28,
        optimade=dict(nsites=2),
        results=dict(
            material=dict(elements_exclusive="Na Cl", chemical_formula_reduced="ClNa"),
            properties=dict(
                structures=dict(
                    structure_original=dict(
                        lattice_parameters=dict(
                            a=4e-10,
                            b=4e-10,
                            c=4e-10,
                            alpha=np.pi / 2,
                            beta=np.pi / 2,
                            gamma=np.pi / 2,
                        )
                    )
                )
            ),
        ),
    )


def response():
    return dict(
        archive=dict(
            metadata=dict(
                mainfile="public/vasprun.xml",
                optimade=dict(
                    species_at_sites=["Cl", "Na"],
                    lattice_vectors=(4 * np.eye(3)).tolist(),
                    cartesian_site_positions=[[0, 0, 0], [-2.0, 2.0, 2.0]],
                ),
            )
        )
    )


class ArchivedTests(unittest.TestCase):
    def setUp(self):
        self.bits = masks([["K", "Na", "Cl"]])

    def test_coverage_selection_and_duplicates(self):
        row = public()
        candidate = archived.selection(row, self.bits, {})
        self.assertAlmostEqual(candidate["v"], 32.0)
        self.assertEqual(candidate["formula"], bytes([11, 17]).hex())
        values = {bytes([11, 17]): [math.log(32) + 0.000009]}
        self.assertEqual(archived.selection(row, self.bits, values), "overlap")
        self.assertEqual(archived.selection(row, masks([["Cl"], ["Na"]]), {}), "chemistry")
        row["results"].pop("properties")
        self.assertIsNone(archived.selection(row, self.bits, values)["v"])
        row["optimade"]["nsites"] = 3
        self.assertEqual(archived.selection(row, self.bits, values), "formula")
        row["optimade"]["nsites"] = 1000
        self.assertEqual(archived.selection(row, self.bits, values), "size")

    def test_check_both_metadata_and_archive(self):
        c = archived.selection(public(), self.bits, {})
        z, f, _, v = archived.decode(response(), c)
        self.assertEqual(z, bytes([17, 11]))
        self.assertAlmostEqual(v, 32.0)
        np.testing.assert_allclose(np.frombuffer(f, "<f8")[3:], 0.5)
        for item in [dict(c, file="other"), dict(c, n=3), dict(c, formula="00"), dict(c, v=33)]:
            with self.assertRaises(ValueError):
                archived.decode(response(), item)
        for a in (0.0, float("nan"), 1e10):
            r = response()
            r["archive"]["metadata"]["optimade"]["lattice_vectors"][0][0] = a
            with self.assertRaises(ValueError):
                archived.decode(r, c)

    def test_potential_suffix_does_not_override_composition(self):
        item = archived.selection(public(), self.bits, {})
        raw = response()
        atom = raw["archive"]["metadata"]["optimade"]
        atom["species_at_sites"][1] = "Na_pv"
        self.assertEqual(archived.decode(raw, item)[0], bytes([17, 11]))
        for label in ["Na_xyz", "K_pv", "X", "Na2", "Na_pv Cl"]:
            atom["species_at_sites"][1] = label
            with self.assertRaises(ValueError):
                archived.decode(raw, item)

    def test_cache_provenance(self):
        old = {"data": [dict(entry_id="old")]}
        nomad.verify_source(old, "AFLOW")
        for source in ["OQMD", "Materials Project"]:
            with self.assertRaises(ValueError):
                nomad.verify_source(old, source)
        new = {"data": [public()], "pagination": dict(total=1)}
        nomad.verify_source(new, "OQMD")
        with self.assertRaises(ValueError):
            nomad.verify_source(new, "AFLOW")
        with TemporaryDirectory() as root:
            root = Path(root)
            nomad.save(root / "meta-00000.json.gz", new)
            with self.assertRaises(ValueError):
                nomad.download(root, source="Materials Project")

    def test_fetch_sends_only_public_ids(self):
        key = public()["entry_id"]
        page = {"data": [{"entry_id": key}], "pagination": {"total": 1}}
        with (
            TemporaryDirectory() as root,
            patch.object(acquire, "request", return_value=page) as get,
            patch.object(acquire.time, "sleep"),
        ):
            acquire.download(Path(root), [key], source="OQMD")
            self.assertEqual(
                get.call_args.args[1]["query"], {"external_db": "OQMD", "entry_id:any": [key]}
            )
            acquire.download(Path(root), [key], source="OQMD")
            self.assertEqual(get.call_count, 1)
            with self.assertRaises(ValueError):
                acquire.download(Path(root), ["not_an_id"], source="OQMD")

"""Check the geometry, paired edits, translation quotient and aggregate seal."""

import hashlib
import unittest
from collections import Counter
from unittest.mock import patch

import numpy as np
from pymatgen.core import Lattice, Structure

from pxrd.prototypes import occupation as occ
from pxrd.prototypes import ordering_reach as study


class OccupancyTests(unittest.TestCase):
    def test_lattice_classes_and_complementary_cosets(self):
        frac = np.array([[0.0, 0.0, 0.0], [0.2, 0.3, 0.1]])
        bases = list(occ.supercells(np.eye(3), frac))
        self.assertEqual(len(bases), 7)
        for i, (cell, sites) in enumerate(bases):
            self.assertAlmostEqual(np.linalg.det(cell), 2.0)
            self.assertTrue(np.all((sites >= 0) & (sites < 1)))
            diff = sites @ cell - np.tile(frac, (2, 1))
            np.testing.assert_allclose(diff, np.rint(diff), atol=1e-10)
            self.assertEqual(len(set(map(tuple, sites))), 4)
            for previous, _ in bases[:i]:
                matrix = cell @ np.linalg.inv(previous)
                self.assertFalse(np.allclose(matrix, np.rint(matrix)))

    def test_two_replacements_keep_elements_when_one_cannot(self):
        atom = Structure(Lattice.cubic(4), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
        choices = list(occ.generate(atom, {11, 17}, set()))
        self.assertFalse(any(a == "single" for a, _, _ in choices))
        pair = [m.numbers.tolist() for a, _, m in choices if a == "pair"]
        self.assertEqual(pair, [[17, 11]])
        for _, cell, model in choices:
            self.assertTrue(model.plausible(cell))
            self.assertTrue(set(model.numbers) == {11, 17})
        self.assertIn("double", {c[0] for c in choices})
        with self.assertRaisesRegex(ValueError, "measured"):
            list(occ.generate(atom, {11, 17, 19}, set()))

    def test_shared_support_permits_deletion_and_relabelling(self):
        atom = Structure(Lattice.cubic(4), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
        values = list(occ.generate(atom, {11, 17}, {17}))
        rows = [tuple(map(int, model.numbers)) for a, cell, model in values if a == "single"]
        self.assertEqual(rows, [(11,), (11, 11)])

    def test_real_primitive_cell_and_image_parity(self):
        unit = Structure(Lattice.cubic(3.6), ["Cu"], [[0, 0, 0]])
        unit.make_supercell([2, 1, 1])
        cell, sites, z = occ.primitive(unit.lattice.matrix, unit.frac_coords, unit.atomic_numbers)
        self.assertEqual(len(sites), 1)
        self.assertEqual(list(z), [29])
        self.assertAlmostEqual(abs(np.linalg.det(cell)), 3.6**3)
        raw = np.array([8, 8, 8, 8, 11], "u1")
        rows = list(occ.half_patterns(raw, [(0, 1, 2, 3)], {8, 11}))
        self.assertEqual(len(rows), 16)
        self.assertEqual(len({r.tobytes() for r in rows}), len(rows))
        for row in rows:
            self.assertNotEqual(row[0], 8)
            self.assertEqual(row[5], 8)
            self.assertEqual(sum(row == 8), 4)
            np.testing.assert_array_equal((row[:4] == 8) ^ (row[5:9] == 8), [True] * 4)
        self.assertEqual(list(occ.half_patterns(raw, [tuple(range(5))], {8, 11})), [])

    def test_volume_distance_and_orbit_filters(self):
        species = np.array([11, 17], "u1")
        for scale in (1.5, 8.0):
            invalid = occ.checked(
                "pair",
                np.eye(3) * scale,
                [[0, 0, 0], [0.01, 0.02, 0.04]],
                [species],
                {11, 17},
                set(),
            )
            self.assertEqual(list(invalid), [])
        with self.assertRaisesRegex(ValueError, "mixed"):
            list(occ.groups(species, np.array([0, 0])))
        with self.assertRaises(ValueError):
            list(occ.patterns(species, [(0,), (1,)], {11, 17}, 3))


class ReachTests(unittest.TestCase):
    def test_stream_not_conditioned_on_a_target(self):
        atom = Structure(Lattice.cubic(4), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
        expected = atom.copy()
        expected.replace(1, "Na")
        counts = []
        hashes = []
        with patch.object(study.audit, "matcher", create=True) as match:
            match.fit.return_value = True
            for goal in (None, expected):
                stats = Counter()
                digest = hashlib.sha256()
                trials = occ.generate(atom, {11, 17}, {17})
                study.measure_stream(trials, digest, goal, stats)
                counts.append(stats)
                hashes.append(digest.hexdigest())
        self.assertEqual(len(set(hashes)), 1)
        for key, amount in counts[0].items():
            self.assertEqual(counts[1][key], amount)
        self.assertGreater(counts[1]["cif_single"], 0)
        self.assertFalse(any("new_" in key for key in counts[1]))

    def test_reach_is_relative_to_single_and_is_not_additive(self):
        stats = Counter()
        study.reach(stats, "cif", {"pair", "double"})
        study.reach(stats, "cif", {"pair", "single"})
        study.reach(stats, "cif", set())
        self.assertEqual(stats["cif_new_pair"], 1)
        self.assertEqual(stats["cif_new_double"], 1)
        self.assertEqual(stats["cif_pair"], 2)
        self.assertEqual(stats["cif_combination_none"], 1)
        self.assertEqual(stats["cif_combination_double+pair"], 1)
        with self.assertRaises(ValueError):
            study.reach(stats, "cif", {"other"})

    def test_seal_covers_statistics(self):
        values = dict(generated=1, tried_single=3)
        body = dict(forecast=study.INPUTS[study.SOURCE], candidates="abc", groups={"all": values})
        result = dict(body, groups={"all": dict(values, missed=1)})
        study.verify(body, result)
        with self.assertRaisesRegex(ValueError, "digest"):
            study.verify(body, dict(result, candidates="different"))
        with self.assertRaisesRegex(ValueError, "counts"):
            study.verify(body, dict(result, groups={"all": {"generated": 1}}))

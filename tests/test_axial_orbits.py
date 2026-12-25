"""Pure-symmetry templates on integer fractional coordinates."""

import hashlib
import json
import unittest
from unittest.mock import Mock, patch

import numpy as np
from pymatgen.core import Lattice

from pxrd.prototypes import orbits


class GridTest(unittest.TestCase):
    def test_settings_and_closed_orbits(self):
        self.assertEqual(len(orbits.halls()), 120)
        for number in (123, 139, 146, 186, 191, 194):
            rotations, shifts = orbits.operations(number)
            base, variable = orbits.orbits(number)
            self.assertTrue(base and variable)
            occupied = set()
            for group in base + variable:
                self.assertFalse(occupied.intersection(group))
                occupied.update(group)
                images = (rotations @ orbits.POINTS[group[0]] + shifts) % 24
                self.assertEqual(set(images @ orbits.POWERS), set(group))
        base, variable = orbits.orbits(123)
        self.assertIn((0,), base)
        self.assertIn((6, 18), variable)
        self.assertNotIn((6, 18), base)

    def test_origin_fixing_in_polar_settings(self):
        base, variable = orbits.orbits(186)
        for group in base:
            self.assertTrue(any(p % 24 == 0 for p in group))
        for group in variable:
            self.assertFalse(any(p % 24 == 0 for p in group))
        for cell in orbits.selections(base, variable):
            self.assertTrue(2 <= len(cell) <= 4)
            self.assertLessEqual(sum(map(len, cell)), 24)
            self.assertLessEqual(sum(g in variable for g in cell), 1)
            self.assertTrue(any(g in base for g in cell))

    def test_key_is_translation_rotation_and_relabel_invariant(self):
        cell = ((0, 12), (1,), (320, 1111))
        points = orbits.POINTS[[p for group in cell for p in group]]

        def canonical(x, groups, hexa):
            key, indices = orbits.normalize(x, hexa)
            return key, set(orbits.labels(groups, indices))

        for hexa in (False, True):
            expected = canonical(points, cell, hexa)
            self.assertEqual(len(expected[1]), 4)
            for rotation in orbits.point_group(hexa):
                x = (points @ rotation.T + [7, 9, 3]) % 24
                moved = x[[2, 3, 4, 1, 0]]
                self.assertEqual(canonical(moved, (cell[1], cell[2], cell[0]), hexa), expected)

    def test_minimum_image_and_volume(self):
        for hexa in (False, True):
            self.assertIsNone(orbits.pack((0, 1), hexa))
            coords = (0, 12 * 24 + 12, 12 * 24**2 + 12)
            cell = orbits.pack(coords, hexa)
            self.assertIsNotNone(cell)
            self.assertAlmostEqual(np.linalg.det(cell), 1.0)
            lattice = Lattice(cell)
            frac = orbits.POINTS[list(coords)] / 24
            d = lattice.get_all_distances(frac, frac)
            np.fill_diagonal(d, min(lattice.abc))
            self.assertGreaterEqual(d.min() * len(frac) ** (1 / 3), orbits.MINIMUM)

    def test_library_requires_frozen_geometry_only(self):
        file = Mock()
        doc = orbits.build((146,))
        doc["summary"]["statistics"]["groups"] = 120
        file.read_bytes.return_value = json.dumps(doc).encode()
        with self.assertRaisesRegex(ValueError, "changed"):
            orbits.read(file)
        with patch.object(orbits, "DIGEST", hashlib.sha256(file.read_bytes()).hexdigest()):
            self.assertEqual(len(orbits.read(file)), len(doc["models"]))
        doc["models"][0]["source_id"] = 123
        file.read_bytes.return_value = json.dumps(doc).encode()
        with patch.object(orbits, "DIGEST", hashlib.sha256(file.read_bytes()).hexdigest()):
            with self.assertRaisesRegex(ValueError, "unexpected"):
                orbits.read(file)

    def test_anonymous_color_partitions(self):
        doc = orbits.build((146,))
        self.assertGreater(len(doc["models"]), 0)
        self.assertEqual(len(doc["models"]), doc["summary"]["selected"])
        for i, model in enumerate(doc["models"]):
            self.assertEqual(model["identifier"], f"orbits-{i:06}")
            self.assertIn(len(set(model["sites"])), (2, 3))
            self.assertEqual(set(model), {"identifier", "cell", "family", "sites", "frac"})
            self.assertEqual(len(model["sites"]), len(model["frac"]))
            self.assertLessEqual(len(model["sites"]), 24)
            np.testing.assert_allclose(np.linalg.det(model["cell"]), 1)

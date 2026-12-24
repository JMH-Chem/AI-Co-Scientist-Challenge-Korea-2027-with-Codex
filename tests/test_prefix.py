"""Synthetic boundary and corruption examples for appended public banks."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires the native PXRD build")
class TestPrefix(unittest.TestCase):
    def test_same_formula_needs_different_assignments(self):
        from pxrd.expand.incremental import aggregate, boundaries

        sources = {"old": {"kept": 2}, "copies": {"duplicates": 4}, "new": {"kept": 1}}
        offsets, rank = boundaries(sources, ["old", "copies", "new"], 3)
        self.assertEqual(list(offsets.values()), [2, 2, 3])
        np.testing.assert_array_equal(rank, [0, 0, 0, 2])
        stages = aggregate([[1, 3], [1]], rank, 3)
        self.assertEqual([s["present_phases"] for s in stages], [2, 2, 2])
        self.assertEqual([s["structure"] for s in stages], [0, 0, 1])
        for cuts in (["old"], ["new", "old"], ["old", "old", "new"], ["absent", "new"]):
            with self.assertRaises(ValueError):
                boundaries(sources, cuts, 3)

    def test_line_sizes_and_damaged_prefix(self):
        from pxrd.expand.integrity import index, prefix
        from pxrd.expand.sparse import INDEX

        with tempfile.TemporaryDirectory() as tmp:
            a = Path(tmp) / "old"
            b = Path(tmp) / "new"
            a.write_bytes(b"abcd")
            b.write_bytes(b"abcdef")
            prefix(a, b)
            with self.assertRaises(ValueError):
                prefix(b, a)
            b.write_bytes(b"abcxyz")
            with self.assertRaises(ValueError):
                prefix(a, b)
            offsets = np.array([(0, 3, 0), (18, 1, 1)], dtype=INDEX)
            offsets.tofile(b)
            self.assertEqual(index(b, 2, 24, [[1], [1, 2]]), 4)
            with self.assertRaises(ValueError):
                index(b, 2, 18, [[1], [1, 2]])
            with self.assertRaises(ValueError):
                index(b, 2, 24, [[1], [1]])
            offsets["offset"][1] += 1
            offsets.tofile(b)
            with self.assertRaises(ValueError):
                index(b, 2, 24, [[1], [1, 2]])

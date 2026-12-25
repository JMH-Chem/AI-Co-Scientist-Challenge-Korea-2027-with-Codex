"""Anonymous repartitioning preserves occupied sites and complete orbits."""

import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import partitions as p


class PartitionsTest(unittest.TestCase):
    def test_set_partitions_exactly_once(self):
        for n, counts in ((3, (3, 1)), (4, (7, 6))):
            divisions = p.divisions(n)
            self.assertEqual(tuple(sum(max(d) == i for d in divisions) for i in (1, 2)), counts)
            expected = {
                p.canonical(row)
                for row in itertools.product(range(3), repeat=n)
                if len(set(row)) > 1
            }
            self.assertEqual(len(divisions), len(expected))
            self.assertEqual(set(divisions), expected)
        with self.assertRaises(ValueError):
            p.divisions(2)

    def test_same_element_occurs_on_independent_orbits(self):
        eq = [0, 1, 0, 3, 3]
        first = list(p.alternatives([1, 2, 1, 2, 2], eq, "ababb"))
        second = list(p.alternatives([5, 1, 5, 1, 1], [2, 1, 2, 4, 4], "ababb"))
        self.assertEqual(first, second)
        self.assertEqual(len(first), 3)
        for key, labels in first:
            self.assertEqual(labels[0], labels[2])
            self.assertEqual(labels[3], labels[4])
            self.assertNotEqual(labels, (0, 1, 0, 1, 1))
            self.assertEqual(sum(n for group in key for _, n in group), 5)
        with self.assertRaises(ValueError):
            list(p.alternatives([3, 3, 2, 3, 3], eq, "ababb"))

    def test_repeat_letter_preserves_multiplicity(self):
        records = dict(p.alternatives([1, 2, 3], [0, 1, 2], "aaa"))
        self.assertIn(((("a", 1),), (("a", 1), ("a", 1))), records)

    def test_collected_groups_are_order_independent(self):
        example = {
            "family": "ortho",
            "cell": np.eye(3).tolist(),
            "frac": [[0, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]],
            "sites": [0, 1, 2],
        }
        ds = SimpleNamespace(number=47, equivalent_atoms=[0, 1, 2], wyckoffs="abc")
        with patch.object(p.spglib, "get_symmetry_dataset", return_value=ds):
            rows = {str(i): dict(example, identifier=str(i)) for i in range(35)}
            forward, stats = p.collect(rows)
            reverse, _ = p.collect(dict(reversed(list(rows.items()))))
        self.assertEqual(stats["assignments"], 35 * 3)
        a, b = p.representatives(rows, forward), p.representatives(rows, reverse)
        self.assertEqual(a, b)
        self.assertEqual(len(a["ortho2"]), 3)
        for _, _, result in a["ortho2"]:
            self.assertEqual(result["frac"], example["frac"])
            self.assertEqual(result["cell"], example["cell"])

    def test_wrong_release_and_duplicate_identifier_are_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            expect = {}
            for j in (1, 2):
                data = json.dumps({"models": [dict(identifier="duplicate", sites=[j])]}).encode()
                (root / str(j)).write_bytes(data)
                expect[str(j)] = hashlib.sha256(data).hexdigest()
            with patch.object(p, "INPUTS", expect):
                with self.assertRaisesRegex(ValueError, "repeated identifier"):
                    p.sources(root)
                (root / "1").write_bytes(b"bad input")
                with self.assertRaisesRegex(ValueError, "unregistered"):
                    p.sources(root)

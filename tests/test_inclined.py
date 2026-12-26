"""Separate the original and additional monoclinic candidate quotas."""

import hashlib
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import mono, mono_sources, wyckoff


def geometry(numbers, *, right=False):
    basis = np.array([[5.0, 0, 0], [0, 4.7, 0], [0 if right else -1.8, 0, 6.1]], "<f8")
    sites = np.array([[0, 0, 0], [0.5, 0.5, 0.5]])
    return np.array(numbers, "<i4").tobytes(), (sites @ basis).tobytes(), basis.tobytes()


def sample():
    key, data = wyckoff.describe(geometry([11, 8]), monoclinic=True)
    (item,) = wyckoff.choose(key, [(-7, data)], Counter())
    model = wyckoff.representative(item, 0, monoclinic=True)
    return model


class InclinedTest(unittest.TestCase):
    def test_disjoint_systems_and_anonymity(self):
        self.assertEqual(wyckoff.describe(geometry([8, 11])), "other_system")
        self.assertEqual(
            wyckoff.describe(geometry([8, 11], right=True), monoclinic=True), "other_system"
        )
        a = wyckoff.classify((8, geometry([8, 11])), monoclinic=True)
        self.assertEqual(a, wyckoff.classify((8, geometry([14, 26])), monoclinic=True))
        self.assertTrue(3 <= a[0][0] <= 15)
        self.assertEqual(a[1], wyckoff.order(8))
        m = sample()
        self.assertEqual(set(m), {"identifier", "family", "cell", "frac", "sites"})
        self.assertEqual(set(m["sites"]), {0, 1})
        self.assertEqual(m["identifier"], "inclined-000000")
        self.assertEqual(m["family"], "oblique")
        mono_sources.metric(m["cell"])
        with self.assertRaises(ValueError):
            wyckoff.representative(dict(m, family="ortho"), 0, monoclinic=True)

    def test_distinct_pinned_collections(self):
        meta = dict(
            database=wyckoff.DB,
            mask=wyckoff.MASK,
            rows=wyckoff.ROWS,
            capacity=wyckoff.LIMIT,
            symprec=wyckoff.SYMPREC,
            minimum=wyckoff.variants.MINIMUM,
            limit=wyckoff.variants.LIMIT,
            eligible=1,
            counts={"oblique2": 1},
        )
        with tempfile.TemporaryDirectory() as folder:
            src = Path(folder) / "example.json"
            src.write_text(json.dumps(dict(summary=meta, models=[sample()])))
            pin = hashlib.sha256(src.read_bytes()).hexdigest()
            with self.assertRaises(ValueError):
                wyckoff.read(src, pin)
            with self.assertRaises(ValueError):
                mono.independent(src, src, "0" * 64)
            with self.assertRaises(ValueError):
                mono.independent(src, src, pin)
            alex = dict(sample(), identifier="alex-test")
            with patch.object(mono, "original", return_value=[alex]):
                old, new = mono.independent(src, src, pin)
            self.assertIsNot(old.library, new.library)
            self.assertEqual(old.library[2].motifs[0].identifier, "alex-test")
            self.assertEqual(new.library[2].motifs[0].identifier, "inclined-000000")
            self.assertIs(old.proposals, new.proposals)
            np.testing.assert_array_equal(old.library[2].basis, new.library[2].basis)

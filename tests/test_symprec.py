"""Symmetry restoration under known distortions, masking and bounded selection."""

import json
import sqlite3
import tempfile
import unittest
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

from pxrd.prototypes import symprec, wyckoff
from pxrd.refit.lineup import digest


class RestoreTests(unittest.TestCase):
    def test_different_symmetry_at_registered_tolerances(self):
        cells = []
        for a, b in [(5.0, 5.037), (5.0185, 5.0185)]:
            cell = np.diag([a, b, 4.1])
            atoms = np.array([22, 8, 8], "<i4")
            xyz = np.array([[0.0, 0, 0], [0.5, 0.5, 0.3], [0.5, 0.5, 0.7]])
            cells.append((atoms.tobytes(), (xyz @ cell).tobytes(), cell.tobytes()))
        a = wyckoff.describe(cells[0])
        b = symprec.classify((1, cells[0]))
        c = wyckoff.describe(cells[1])
        self.assertTrue(16 <= a[0][0] <= 74)
        self.assertEqual(b[0], c[0])
        self.assertTrue(75 <= c[0][0] <= 142)
        self.assertEqual(wyckoff.describe(cells[0]), a)
        model = list(wyckoff.choose(b[0], [(-b[1], b[2])], Counter()))[0]
        self.assertAlmostEqual(np.linalg.det(model["cell"]), 1.0)
        self.assertEqual(set(model["sites"]), {0, 1})

    def test_mask_precedes_source_extraction(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems(id integer,source text,numbers,positions,cell)")
            db.executemany(
                "insert into systems values(?,?,0,0,0)",
                enumerate(["pbe00", "mp", "alex29", "aflow", "alex00", "pbe57"], 1),
            )
            counts, skipped = Counter(), Counter()
            rows = list(symprec.eligible(db, [1, 1, 0, 1, 1, 0], counts, skipped))
        self.assertEqual([i for i, _ in rows], [1, 5])
        self.assertEqual(counts, {"alex": 2, "pbe": 2})
        self.assertEqual(skipped, {"alex": 1, "pbe": 1})

    def test_rare_group_precedes_replicates_and_frozen_schema(self):
        def geometry(i):
            return dict(sites=[0], family="ortho", cell=[], frac=[i])

        entries = [(1, b"a", 1, geometry(3)), (0, b"c", 2, geometry(2)), (0, b"b", 1, geometry(1))]
        models = symprec.compact(entries, 2)
        self.assertEqual([m["frac"] for m in models], [[1], [2]])
        self.assertEqual(symprec.compact(iter(reversed(entries)), 2), models)
        summary = dict(
            **symprec.metadata(), eligible=2, counts={"ortho1": 2}, stats={"available": 2}
        )
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "sources.json")
            path.write_text(json.dumps(dict(summary=summary, models=models)))
            pin = digest(path)
            self.assertEqual(symprec.read(path, pin), models)
            models[0]["extra_information"] = 14
            path.write_text(json.dumps(dict(summary=summary, models=models)))
            with self.assertRaisesRegex(ValueError, "changed"):
                symprec.read(path, pin)
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                symprec.read(path, digest(path))
